# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 5: fetch each chosen transcript's CDS and build records. SPEC.md stage 5."""

from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace

from wingman import endpoints, qc
from wingman.http import CacheMiss, Client, HttpError, Result
from wingman.models import (
    CdsAnalysis,
    CdsFailure,
    CdsRecord,
    GeneMapping,
    QcFlag,
    TranscriptChoice,
    TranscriptSelection,
    make_seq_id,
)
from wingman.transcripts import flybase_records, ncbi_cds_id, parse_fasta

REQUEST_FAILED = "request_failed"  # the request itself failed; nothing was cached

_PROTEIN_ID = re.compile(r"\[protein_id=([^\]]+)\]")
_LOCATION = re.compile(r"\[location=([^\]]+)\]")


@dataclass(frozen=True)
class _Fetched:
    """One source's answer for a transcript, before QC."""

    cds: str
    retrieved: str
    source_protein: str | None = None
    protein_id: str | None = None
    partial: tuple[str, ...] = ()  # QC flag names the source itself reports


def fetch_cds(
    client: Client,
    selections: Sequence[TranscriptSelection],
    *,
    role: str = "ortholog",
    flybase_release: str | None = None,
    on_step: Callable[[], None] | None = None,
) -> list[CdsRecord | CdsFailure]:
    """One record or failure per chosen transcript, in selection order.

    Fetches CDS and source protein (batched for Ensembl), runs ``qc.analyse``,
    and builds ``seq_id`` with ``models.make_seq_id``. Within one gene, a
    transcript whose CDS is identical to an earlier one gets ``duplicate_of``.
    Selections with no choices contribute nothing.

    NCBI and FlyBase give no separate protein, so those records have no
    translation check. An NCBI record takes its protein ID, and any partial-CDS
    flags, from the FASTA header; a mitochondrial one is picked out of its
    genome's CDS FASTA by record ID. A request that fails outright gives a
    ``CdsFailure`` with reason ``request_failed``; only ``CacheMiss`` is raised.
    ``on_step`` is called once per chosen transcript, when its outcome is known.
    """
    ensembl_ids = [c.transcript_id for s in selections for c in s.choices
                   if c.source == "ensembl"]
    cds_results: dict[str, Result] = {}
    protein_results: dict[str, Result] = {}
    ensembl_failed = False
    if ensembl_ids:
        try:
            cds_results = endpoints.ensembl_sequence(client, ensembl_ids, "cds")
            protein_results = endpoints.ensembl_sequence(client, ensembl_ids, "protein")
        except CacheMiss:
            raise
        except HttpError:
            ensembl_failed = True

    out: list[CdsRecord | CdsFailure] = []
    for selection in selections:
        first_with: dict[str, str] = {}  # CDS -> seq_id of the first transcript that has it
        for choice in selection.choices:
            try:
                if choice.source == "ensembl":
                    fetched = (REQUEST_FAILED if ensembl_failed else
                               _ensembl(choice, cds_results, protein_results))
                elif choice.source == "ncbi":
                    fetched = _ncbi(client, choice)
                elif choice.source == "flybase":
                    fetched = _flybase(client, selection.mapping, choice, flybase_release)
                else:
                    fetched = "unknown_source"
            except CacheMiss:
                raise
            except HttpError:
                fetched = REQUEST_FAILED
            if isinstance(fetched, str):
                out.append(CdsFailure(selection.mapping, choice, fetched))
            else:
                record = _record(selection.mapping, choice, fetched, role)
                duplicate_of = first_with.setdefault(record.cds, record.seq_id)
                if duplicate_of != record.seq_id:
                    record = replace(record, duplicate_of=duplicate_of)
                out.append(record)
            if on_step is not None:
                on_step()
    return out


def _record(mapping: GeneMapping, choice: TranscriptChoice, fetched: _Fetched,
            role: str) -> CdsRecord:
    analysis = qc.analyse(fetched.cds, choice.genetic_code, fetched.source_protein)
    analysis = _with_flags(analysis, fetched.partial)
    if fetched.protein_id and not choice.protein_id:
        choice = replace(choice, protein_id=fetched.protein_id)
    return CdsRecord(
        seq_id=make_seq_id(mapping.species, choice.transcript_id),
        role=role,
        mapping=mapping,
        choice=choice,
        analysis=analysis,
        source_protein=fetched.source_protein,
        retrieved=fetched.retrieved,
    )


def _with_flags(analysis: CdsAnalysis, names: Sequence[str]) -> CdsAnalysis:
    """``analysis`` with the source-reported flags it does not already have."""
    present = {flag.name for flag in analysis.flags}
    extra = tuple(QcFlag(name, "flagged by source") for name in names if name not in present)
    return replace(analysis, flags=analysis.flags + extra) if extra else analysis


# ---------------------------------------------------------------------- per source
# Each returns what was fetched, or the failure reason as a string.


def _ensembl(choice: TranscriptChoice, cds_results: dict[str, Result],
             protein_results: dict[str, Result]) -> _Fetched | str:
    cds = cds_results.get(choice.transcript_id)
    if cds is None:
        return "not_returned"
    if not cds.ok:
        return cds.reason or "not_returned"
    protein = protein_results.get(choice.transcript_id)
    if protein is None or not protein.ok:
        reason = protein.reason if protein is not None else None
        return f"protein_{reason or 'not_returned'}"
    return _Fetched(cds.data["seq"], cds.retrieved, source_protein=protein.data["seq"])


def _ncbi(client: Client, choice: TranscriptChoice) -> _Fetched | str:
    """An mRNA's one CDS, or (``seq_region`` set) one CDS of a mitochondrial genome."""
    genomic = choice.seq_region is not None
    result = endpoints.ncbi_cds_fasta(client, choice.seq_region if genomic else
                                      choice.transcript_id)
    if not result.ok:
        return result.reason or "ncbi_error"
    records = parse_fasta(result.data)
    if genomic:
        records = [r for r in records if ncbi_cds_id(r[0]) == choice.transcript_id]
        if not records:
            return "not_returned"
    if len(records) != 1:
        return "ncbi_cds_count"  # an mRNA accession carries exactly one CDS
    header, sequence = records[0]
    protein_id = _PROTEIN_ID.search(header)
    return _Fetched(sequence, result.retrieved,
                    protein_id=protein_id.group(1) if protein_id else None,
                    partial=_ncbi_partial(header))


def _ncbi_partial(header: str) -> tuple[str, ...]:
    """Incomplete-end flags from the header's location: ``<`` before the start means
    the 5' end is missing, ``>`` before the end the 3' end.

    Real partial RefSeq mRNAs read ``[location=<1..516]``, ``[location=1..>900]``
    and ``[location=<1..>474]``; there is no separate partial tag.
    """
    location = _LOCATION.search(header)
    span = location.group(1) if location else ""
    flags = []
    if "<" in span:
        flags.append("cds_5prime_incomplete")
    if ">" in span:
        flags.append("cds_3prime_incomplete")
    return tuple(flags)


def _flybase(client: Client, mapping: GeneMapping, choice: TranscriptChoice,
             release: str | None) -> _Fetched | str:
    if release is None or not mapping.source_gene_id:
        return "no_flybase_release"
    result = endpoints.flybase_cds(client, mapping.source_gene_id, release)
    if not result.ok:
        return result.reason or "not_returned"
    for record in flybase_records(result.data):
        if (record["fbtr"], record["fbpp"]) == (choice.transcript_id, choice.protein_id):
            return _Fetched(record["sequence"], result.retrieved)
    return "not_returned"
