# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 3: map each ortholog to the gene ID its CDS is fetched by. SPEC.md stage 3."""

from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

from wingman import endpoints
from wingman.http import Client, Result
from wingman.models import REFERENCE_ROUTE, ROUTES, GeneMapping, Ortholog, ResolvedGene
from wingman.species import FLY, Species

ENSEMBL_PREFIX = "ENSEMBL:"
NCBI_PREFIX = "NCBI_Gene:"

# Names of assembled chromosomes in the species table: 1-25 and 2L/3R, X/Y/W/Z,
# and roman numerals (worm, yeast). Scaffolds (KI270728.1), haplotypes and
# patches (CHR_HSCHR6_MHC_COX_CTG1, HG2365_PATCH) do not match.
_CHROMOSOME = re.compile(r"\d{1,2}[LR]?|[XYWZ]|[IVX]+")


def is_primary_region(species: Species, seq_region_name: str) -> bool:
    """Whether a seq region is an assembled chromosome or the mitochondrial genome."""
    return (seq_region_name == species.mito_region
            or _CHROMOSOME.fullmatch(seq_region_name) is not None)


@dataclass
class _State:
    """One ortholog on its way through the routes."""

    ortholog: Ortholog
    ensembl_xrefs: list[str] = field(default_factory=list)  # from the Alliance record
    ncbi_ids: list[str] = field(default_factory=list)  # from the Alliance record
    record_reason: str | None = None  # why the Alliance record could not be read
    notes: list[str] = field(default_factory=list)
    mapping: GeneMapping | None = None

    def mapped(self, route: str, source: str, gene_id: str, others: Sequence[str]) -> None:
        o = self.ortholog
        self.mapping = GeneMapping(
            species=o.species, gene_curie=o.gene_curie, symbol=o.symbol, route=route,
            source=source, source_gene_id=gene_id, other_candidates=tuple(others),
            ncbi_gene_id=self.ncbi_ids[0] if self.ncbi_ids else None, notes=tuple(self.notes))

    def unmapped(self) -> GeneMapping:
        o = self.ortholog
        return GeneMapping(
            species=o.species, gene_curie=o.gene_curie, symbol=o.symbol, route=None,
            source=None, source_gene_id=None,
            ncbi_gene_id=self.ncbi_ids[0] if self.ncbi_ids else None,
            reason="no_route", notes=tuple(self.notes))


def map_orthologs(
    client: Client,
    orthologs: Sequence[Ortholog],
    routes: Sequence[str] = ROUTES,
    on_step: Callable[[], None] | None = None,
) -> list[GeneMapping]:
    """One ``GeneMapping`` per ortholog, in input order.

    Tries ``routes`` in order and records a note for every miss. A gene that no
    route maps gets ``route=None`` and ``reason="no_route"``. Ensembl lookups
    are batched across orthologs. ``on_step`` is called once per ortholog, when
    its Alliance record has been read (the one request made per gene).
    """
    unknown = [r for r in routes if r not in ROUTES]
    if unknown:
        raise ValueError(f"unknown route(s) {unknown}; choose from {ROUTES}")
    states = []
    for ortholog in orthologs:
        states.append(_read_alliance_record(client, ortholog))
        if on_step is not None:
            on_step()
    for route in routes:
        pending = [s for s in states if s.mapping is None]
        if route == "ncbi":
            for state in pending:
                _ncbi_route(state)
            continue
        candidates = {id(s): _candidates(client, route, s) for s in pending}
        wanted = [gene_id for ids in candidates.values() for gene_id in ids]
        found = endpoints.ensembl_lookup(client, wanted) if wanted else {}
        for state in pending:
            _choose(route, state, candidates[id(state)], found)
    return [s.mapping or s.unmapped() for s in states]


def reference_mapping(resolved: ResolvedGene) -> GeneMapping:
    """The mapping for the D. mel query gene: Ensembl, looked up by its FBgn.

    ``route`` is ``REFERENCE_ROUTE``, ``source`` is "ensembl", ``species`` is ``FLY``.
    """
    return GeneMapping(
        species=FLY, gene_curie=resolved.curie, symbol=resolved.symbol,
        route=REFERENCE_ROUTE, source="ensembl", source_gene_id=resolved.fbgn)


def _read_alliance_record(client: Client, ortholog: Ortholog) -> _State:
    """The ENSEMBL and NCBI_Gene cross-references on the ortholog's Alliance gene record."""
    state = _State(ortholog)
    result = endpoints.alliance_gene(client, ortholog.gene_curie)
    if not result.ok:
        state.record_reason = result.reason or "no_data"
        return state
    refs = (result.data.get("gene") or {}).get("crossReferences") or []
    curies = [ref.get("referencedCurie") or "" for ref in refs]
    state.ensembl_xrefs = _with_prefix(curies, ENSEMBL_PREFIX)
    state.ncbi_ids = _with_prefix(curies, NCBI_PREFIX)
    return state


def _with_prefix(curies: Sequence[str], prefix: str) -> list[str]:
    """IDs of the CURIEs that have ``prefix``, without it and without repeats, in order."""
    return list(dict.fromkeys(c[len(prefix):] for c in curies if c.startswith(prefix)))


def _candidates(client: Client, route: str, state: _State) -> list[str]:
    """Ensembl gene IDs a route proposes for one ortholog. Notes the miss if there are none."""
    o = state.ortholog
    if route == "alliance_xref":
        if state.record_reason is not None:
            state.notes.append(
                f"alliance_xref: no Alliance gene record for {o.gene_curie} "
                f"({state.record_reason})")
        elif not state.ensembl_xrefs:
            state.notes.append(
                f"alliance_xref: no ENSEMBL cross-reference on the Alliance record of "
                f"{o.gene_curie}")
        return state.ensembl_xrefs
    external_id = o.species.xref_id(o.gene_curie)
    result = endpoints.ensembl_xref_symbol(client, o.species.ensembl_name, external_id)
    where = f"/xrefs/symbol/{o.species.ensembl_name}/{external_id}"
    if not result.ok:
        state.notes.append(f"ensembl_xref: {where} failed ({result.reason})")
        return []
    ids = list(dict.fromkeys(
        x["id"] for x in result.data if x.get("type") == "gene" and x.get("id")))
    if not ids:
        state.notes.append(f"ensembl_xref: {where} returned no gene")
    return ids


def _choose(route: str, state: _State, candidates: Sequence[str],
            found: dict[str, Result]) -> None:
    """Map ``state`` to the best same-species gene among ``candidates``, or note the miss."""
    if not candidates:
        return
    species = state.ortholog.species
    same: dict[str, bool] = {}  # gene ID -> on a primary chromosome
    other_species = 0
    for gene_id in candidates:
        result = found.get(gene_id)
        if result is None or not result.ok:
            reason = result.reason if result is not None else "not_returned"
            state.notes.append(f"{route}: {gene_id} is not in Ensembl ({reason})")
        elif result.data.get("species") != species.ensembl_name:
            other_species += 1
        else:
            same[gene_id] = is_primary_region(species, str(result.data.get("seq_region_name")))
    if not same:
        if other_species:
            state.notes.append(
                f"{route}: none of {other_species} gene(s) found is in {species.ensembl_name}")
        return
    primary = sorted(g for g, is_primary in same.items() if is_primary)
    pool = primary or sorted(same)
    chosen = pool[0]
    others = sorted(g for g in same if g != chosen)
    if others:
        if len(pool) == 1:
            how = "the only one on a primary chromosome"
        elif primary:
            how = f"the lowest ID of {len(pool)} on primary chromosomes"
        else:
            how = f"the lowest ID of {len(pool)}, none on a primary chromosome"
        state.notes.append(
            f"{route}: {len(same)} {species.ensembl_name} genes; took {chosen} ({how}), "
            f"not {', '.join(others)}")
    state.mapped(route, "ensembl", chosen, others)


def _ncbi_route(state: _State) -> None:
    o = state.ortholog
    if state.record_reason is not None:
        state.notes.append(
            f"ncbi: no Alliance gene record for {o.gene_curie} ({state.record_reason})")
    elif not state.ncbi_ids:
        state.notes.append(
            f"ncbi: no NCBI_Gene cross-reference on the Alliance record of {o.gene_curie}")
    else:
        chosen, *others = state.ncbi_ids
        if others:
            state.notes.append(
                f"ncbi: {len(state.ncbi_ids)} NCBI_Gene cross-references; took {chosen} "
                f"(the first), not {', '.join(others)}")
        state.mapped("ncbi", "ncbi", chosen, others)
