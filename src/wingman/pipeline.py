# SPDX-License-Identifier: GPL-3.0-or-later
"""run_pipeline(): stages 1-5, from a query to CDS records and manifest rows.

Alignment is not part of the pipeline (SPEC.md section 1); it is a separate
entry point that works on ``PipelineResult.records``.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import replace
from datetime import date
from functools import lru_cache
from pathlib import Path

from wingman import __version__, endpoints
from wingman.cds import fetch_cds
from wingman.http import Client
from wingman.idmap import map_orthologs, reference_mapping
from wingman.models import (
    MANIFEST_COLUMNS,
    STATUS_FAILED,
    STATUS_OK,
    STATUS_SKIPPED,
    CdsFailure,
    CdsRecord,
    GeneMapping,
    ManifestRow,
    Ortholog,
    PipelineOptions,
    PipelineResult,
    Progress,
    ResolvedGene,
    RunMetadata,
    TranscriptSelection,
)
from wingman.orthologs import (
    OrthologyFile,
    fetch_orthologs,
    load_orthology_file,
    orthologs_from_file,
)
from wingman.reference import (
    FLYBASE_TABLES,
    flybase_tables,
    orthology_file,
    resolve_reference_dir,
)
from wingman.resolve import FlyBaseTables, load_tables, resolve
from wingman.transcripts import select_transcripts

# Reasons that mean there is nothing to fetch; any other reason is a failure.
SKIP_REASONS = {"unmapped", "no_route", "non_coding", "no_translation", "no_refseq_rna"}
ORTHOLOGY_SOURCES = ("api", "file")
SAME_TRANSCRIPT = "same_transcript_as"  # a second gene that maps to an already-used transcript


@lru_cache(maxsize=4)
def _tables(directory: Path, release: str) -> FlyBaseTables:
    return load_tables(directory, release)


@lru_cache(maxsize=2)
def _orthology(path: Path) -> OrthologyFile:
    return load_orthology_file(path)


def flybase_release_in(directory: Path, release: str | None = None) -> str:
    """The release tag of the FlyBase tables that will be used, e.g. ``fb_2026_03``."""
    path = flybase_tables(directory, release)["fbgn_annotation"]
    match = FLYBASE_TABLES["fbgn_annotation"][1].fullmatch(path.name)
    assert match is not None
    return match.group(1)


def run_pipeline(
    query: str,
    options: PipelineOptions | None = None,
    on_progress: Progress | None = None,
    *,
    client: Client | None = None,
) -> PipelineResult:
    """Resolve ``query``, find its orthologs, and fetch their CDSs.

    Raises ``AmbiguousSymbol`` or ``UnresolvedSymbol`` for a query that does not
    name one gene, and ``ReferenceMissing`` if the FlyBase tables (or, with
    ``orthology_source="file"``, the bulk orthology file) are absent.
    A gene that cannot be mapped or fetched does not stop the run: it becomes a
    manifest row with status ``skipped`` or ``failed``. ``client`` lets a caller
    share one HTTP client (and its cache connection) across runs.
    """
    options = options or PipelineOptions()
    if options.orthology_source not in ORTHOLOGY_SOURCES:
        raise ValueError(f"orthology_source must be one of {ORTHOLOGY_SOURCES}")
    if options.orthology_source == "file" and options.stringency != "stringent":
        raise ValueError("the orthology file holds the stringent set only; "
                         "stringency 'all' needs the API")
    progress = on_progress or (lambda _stage, _done, _total: None)
    own_client = client is None
    if client is None:
        client = Client(options.cache_dir, offline=options.offline, refresh=options.refresh)
    log_start = len(client.log)
    try:
        directory = resolve_reference_dir(options.reference_dir)
        release = flybase_release_in(directory, options.flybase_release)

        progress("resolve", 0, 1)
        resolved = resolve(query, _tables(directory, release), client)
        progress("resolve", 1, 1)

        progress("orthologs", 0, 1)
        bulk = None
        if options.orthology_source == "file":
            bulk = _orthology(orthology_file(directory))
            orthologs = orthologs_from_file(bulk, resolved.fbgn, species=options.species,
                                            best_only=options.best_only)
        else:
            orthologs = fetch_orthologs(
                client, resolved.fbgn, stringency=options.stringency,
                species=options.species, best_only=options.best_only)
        progress("orthologs", 1, 1)

        mappings = [reference_mapping(resolved)] if options.reference else []
        total = len(mappings) + len(orthologs)
        progress("idmap", 0, total)
        mappings += map_orthologs(client, orthologs, options.routes,
                                  on_step=_stepper(progress, "idmap", total, len(mappings)))
        progress("idmap", total, total)

        progress("transcripts", 0, total)
        step = _stepper(progress, "transcripts", total)
        selections = []
        if options.reference:  # the reference is always one transcript
            selections += select_transcripts(client, mappings[:1], flybase_release=release,
                                             on_step=step)
        selections += select_transcripts(
            client, mappings[len(selections):], all_transcripts=options.all_transcripts,
            flybase_release=release, on_step=step)
        progress("transcripts", total, total)

        n_choices = sum(len(s.choices) for s in selections)
        progress("cds", 0, n_choices)
        step = _stepper(progress, "cds", n_choices)
        n_reference = 1 if options.reference else 0
        outcomes = fetch_cds(client, selections[:n_reference], role="query",
                             flybase_release=release, on_step=step)
        outcomes += fetch_cds(client, selections[n_reference:], flybase_release=release,
                              on_step=step)
        evidence = {o.gene_curie: o for o in orthologs}
        outcomes = [
            replace(o, ortholog=evidence.get(o.mapping.gene_curie))
            if isinstance(o, CdsRecord) and o.role == "ortholog" else o
            for o in outcomes
        ]
        outcomes = unique_seq_ids(outcomes)
        progress("cds", n_choices, n_choices)

        ensembl, _, genomes = endpoints.ensembl_release(client).partition(".")
        metadata = RunMetadata(
            tool_version=__version__,
            alliance_release=endpoints.alliance_release(client),
            ensembl_release=ensembl,
            ensembl_genomes_release=genomes,
            flybase_release=release,
            retrieved=date.today().isoformat(),
            parameters=_parameters(query, options, bulk),
        )
        rows = _rows(query, resolved, [None] * n_reference + list(orthologs), selections,
                     outcomes, metadata)
        log = [f"{key}: {value}" for key, value in metadata.parameters.items()]
        log += [f"note {s.mapping.gene_curie}: {note}"
                for s in selections for note in (*s.mapping.notes, *s.notes)]
        log += client.log[log_start:]
        return PipelineResult(
            query=query, resolved=resolved, rows=tuple(rows),
            records=tuple(o for o in outcomes if isinstance(o, CdsRecord)),
            metadata=metadata, log=tuple(log),
        )
    finally:
        if own_client:
            client.close()


def _stepper(progress: Progress, stage: str, total: int, done: int = 0) -> Callable[[], None]:
    """A callback that reports one more item of ``stage`` done each time it is called.

    It stops short of ``total``: the pipeline reports the end of a stage itself,
    once, after the work that follows the last item (batched lookups).
    """
    count = done

    def step() -> None:
        nonlocal count
        count += 1
        if count < total:
            progress(stage, count, total)

    return step


_PLACEHOLDER_SYMBOL = re.compile(r"LOC\d+$")  # NCBI's name for a gene with no symbol yet


def _standing(record: CdsRecord) -> tuple[int, int, int, int]:
    """How good a claim ``record``'s gene has on a transcript; larger is better.

    Orthology evidence first (methods that call it, best score, best reverse
    score), then a real symbol over a ``LOC`` placeholder.
    """
    ortholog = record.ortholog
    evidence = ((ortholog.method_count, int(ortholog.best), int(ortholog.best_reverse))
                if ortholog is not None else (0, 0, 0))
    return (*evidence, int(not _PLACEHOLDER_SYMBOL.match(record.mapping.symbol)))


def unique_seq_ids(outcomes: list[CdsRecord | CdsFailure]) -> list[CdsRecord | CdsFailure]:
    """Keep one record of each ``seq_id``; the order of the outcomes is unchanged.

    Two Alliance genes can map to the same Ensembl gene and so to the same
    transcript. One keeps the sequence: the gene with the better orthology
    evidence, then the one with a real symbol rather than a ``LOC`` placeholder,
    then the earlier one (rat Fau, not LOC102548890, for fly ``RpS30``). The
    others become rows with no sequence and the reason
    ``same_transcript_as:{gene}``, which keeps ``seq_id`` unique in every output.
    Records must already carry their ``ortholog`` evidence.
    """
    keeper: dict[str, CdsRecord] = {}
    for outcome in outcomes:
        if isinstance(outcome, CdsRecord):
            held = keeper.get(outcome.seq_id)
            if held is None or _standing(outcome) > _standing(held):
                keeper[outcome.seq_id] = outcome
    out: list[CdsRecord | CdsFailure] = []
    for outcome in outcomes:
        if isinstance(outcome, CdsRecord):
            owner = keeper[outcome.seq_id].mapping.gene_curie
            if owner != outcome.mapping.gene_curie:
                outcome = CdsFailure(outcome.mapping, outcome.choice,
                                     f"{SAME_TRANSCRIPT}:{owner}")
        out.append(outcome)
    return out


def _parameters(query: str, options: PipelineOptions,
                bulk: OrthologyFile | None) -> dict[str, str]:
    source = options.orthology_source
    if bulk is not None:
        source = f"file {bulk.path.name} (Alliance {bulk.release}, generated {bulk.generated})"
    return {
        "query": query,
        "species": ",".join(s.token for s in options.species),
        "stringency": options.stringency,
        "orthology_source": source,
        "best_only": _yn(options.best_only),
        "all_transcripts": _yn(options.all_transcripts),
        "reference": _yn(options.reference),
        "routes": ",".join(options.routes),
        "offline": _yn(options.offline),
        "refresh": _yn(options.refresh),
    }


def _yn(value: bool) -> str:
    return "Y" if value else "N"


def _rows(
    query: str,
    resolved: ResolvedGene,
    orthologs: list[Ortholog | None],
    selections: list[TranscriptSelection],
    outcomes: list[CdsRecord | CdsFailure],
    metadata: RunMetadata,
) -> list[ManifestRow]:
    """Manifest rows: one per chosen transcript, or one per gene that has none."""
    by_gene: dict[str, list[CdsRecord | CdsFailure]] = {}
    for outcome in outcomes:
        by_gene.setdefault(outcome.mapping.gene_curie, []).append(outcome)
    rows = []
    for ortholog, selection in zip(orthologs, selections, strict=True):
        mapping = selection.mapping
        base = _base_row(query, resolved, ortholog, mapping, metadata)
        gene_outcomes = by_gene.get(mapping.gene_curie, [])
        if not gene_outcomes:
            reason = selection.reason or mapping.reason or "no_transcript"
            status = STATUS_SKIPPED if reason in SKIP_REASONS else STATUS_FAILED
            rows.append(_row(base, status=status, reason=reason))
        for outcome in gene_outcomes:
            rows.append(_row(base, **_outcome_values(outcome)))
    return rows


def _base_row(query: str, resolved: ResolvedGene, ortholog: Ortholog | None,
              mapping: GeneMapping, metadata: RunMetadata) -> dict[str, str]:
    values = {
        "role": "ortholog" if ortholog else "query",
        "query": query,
        "query_symbol": resolved.symbol,
        "query_fbgn": resolved.fbgn,
        "species": mapping.species.token,
        "taxon": mapping.species.taxon,
        "gene_id": mapping.gene_curie,
        "symbol": mapping.symbol,
        "route": mapping.route or "",
        "source_gene_id": mapping.source_gene_id or "",
        "other_candidates": ";".join(mapping.other_candidates),
        "source": mapping.source or "",
        "retrieved": metadata.retrieved,
    }
    if ortholog:
        values |= {
            "stringency_class": ortholog.stringency_class,
            "confidence": ortholog.confidence or "",
            "best": _yn(ortholog.best),
            "best_reverse": _yn(ortholog.best_reverse),
            "methods_matched": ";".join(ortholog.methods_matched),
            "methods_matched_count": str(ortholog.method_count),
            "methods_total": str(ortholog.methods_total),
        }
    return values


def _outcome_values(outcome: CdsRecord | CdsFailure) -> dict[str, str]:
    choice = outcome.choice
    values = {
        "transcript_id": choice.transcript_id,
        "transcript_version": "" if choice.version is None else str(choice.version),
        "protein_id": choice.protein_id or "",
        "assembly": choice.assembly or "",
        "transcript_reason": choice.reason,
        "genetic_code": str(choice.genetic_code),
        "source": choice.source,
    }
    if isinstance(outcome, CdsFailure):
        skipped = outcome.reason.startswith(SAME_TRANSCRIPT)
        return values | {"status": STATUS_SKIPPED if skipped else STATUS_FAILED,
                         "reason": outcome.reason}
    analysis = outcome.analysis
    return values | {
        "seq_id": outcome.seq_id,
        "cds_length": str(len(analysis.cds_raw)),
        "protein_length": str(len(analysis.codons)),
        "terminal_stop": _yn(analysis.terminal_stop is not None),
        "qc_flags": ";".join(str(flag) for flag in analysis.flags),
        "duplicate_of": outcome.duplicate_of or "",
        "retrieved": outcome.retrieved,
        "status": STATUS_OK,
    }


def _row(base: dict[str, str], **values: str) -> ManifestRow:
    merged = base | values
    return ManifestRow({column: merged.get(column, "") for column in MANIFEST_COLUMNS})
