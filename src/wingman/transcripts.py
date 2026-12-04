# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 4: choose the transcript(s) for each mapped gene. SPEC.md section 3, stage 4."""

from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from dataclasses import replace
from typing import Any

from wingman import endpoints
from wingman.http import CacheMiss, Client, HttpError, Result
from wingman.models import REFERENCE_ROUTE, GeneMapping, TranscriptChoice, TranscriptSelection
from wingman.species import Species

CODING = "protein_coding"
STANDARD_CODE = 1
REFSEQ_MRNA = ("NM_", "XM_")  # in order of preference; NR_ and XR_ are never used
MANE_TAXON = "NCBITaxon:9606"  # MANE Select exists for human only
NCBI_MITOCHONDRION = "mitochondrion"  # ``geneticsource`` in the NCBI gene summary

_FBTR = re.compile(r"\bFBtr\d+\b")
_FLYBASE_REGION = re.compile(r"\bloc=([^:;\s]+):")
_ACCESSION = re.compile(r"^([A-Z]{2}_)(\d+)\.(\d+)$")
_DB_XREF = re.compile(r"\[db_xref=([^\]]*)\]")
_GENE_ID = re.compile(r"\bGeneID:(\d+)\b")


def select_transcripts(
    client: Client,
    mappings: Sequence[GeneMapping],
    *,
    all_transcripts: bool = False,
    flybase_release: str | None = None,
    on_step: Callable[[], None] | None = None,
) -> list[TranscriptSelection]:
    """One ``TranscriptSelection`` per mapping, in input order.

    Ensembl route: the stage 4 policy on the gene's lookup record. NCBI route:
    elink, esummary, then the RefSeq preference order (MANE Select, ``NM_``
    before ``XM_``, longest CDS, lowest accession); a mitochondrial gene's CDS
    comes from the mitochondrial genome record. An unmapped gene gives
    an empty selection with ``reason="unmapped"``. For the reference mapping,
    fall back to the FlyBase CDS endpoint (namespace ``flybase_release``) when
    Ensembl has no usable transcript. The genetic code is decided here, per
    transcript, from the seq region and the species table.

    A request that fails outright gives ``reason="lookup_failed"`` for the
    genes it covered; only ``CacheMiss`` is raised. ``on_step`` is called once
    per mapping, when its selection is made.
    """
    gene_ids = [m.source_gene_id for m in mappings
                if m.route is not None and m.source == "ensembl" and m.source_gene_id]
    lookups: dict[str, Result] = {}
    lookup_error = None
    if gene_ids:
        try:
            lookups = endpoints.ensembl_lookup(client, gene_ids)
        except CacheMiss:
            raise
        except HttpError as e:
            lookup_error = str(e)

    selections = []
    for mapping in mappings:
        if mapping.route is None or not mapping.source_gene_id:
            selection = TranscriptSelection(mapping, (), "unmapped")
        elif mapping.source == "ensembl":
            selection = _from_ensembl(mapping, lookups.get(mapping.source_gene_id),
                                      lookup_error, all_transcripts)
            if not selection.choices and mapping.route == REFERENCE_ROUTE:
                selection = _flybase_fallback(client, selection, all_transcripts, flybase_release)
        elif mapping.source == "ncbi":
            selection = _guarded(mapping, lambda m=mapping: _from_ncbi(client, m, all_transcripts))
        else:
            selection = TranscriptSelection(mapping, (), "unknown_source",
                                            (f"unknown source {mapping.source!r}",))
        selections.append(selection)
        if on_step is not None:
            on_step()
    return selections


def _guarded(mapping: GeneMapping, select: Any) -> TranscriptSelection:
    """``select()``, with a failed request turned into an empty selection."""
    try:
        return select()
    except CacheMiss:
        raise
    except HttpError as e:
        return TranscriptSelection(mapping, (), "lookup_failed", (str(e),))


# --------------------------------------------------------------------------- Ensembl


def _from_ensembl(mapping: GeneMapping, result: Result | None, error: str | None,
                  all_transcripts: bool) -> TranscriptSelection:
    gene_id = mapping.source_gene_id
    if result is None:
        return TranscriptSelection(mapping, (), "lookup_failed",
                                   (error or f"Ensembl lookup gave nothing for {gene_id}",))
    if not result.ok:
        return TranscriptSelection(mapping, (), "lookup_failed",
                                   (f"Ensembl lookup of {gene_id}: {result.reason}",))
    gene = result.data
    transcripts = gene.get("Transcript", [])
    coding = [t for t in transcripts if t.get("biotype") == CODING]
    if not coding:
        note = f"{gene_id}: no protein_coding transcript (gene biotype {gene.get('biotype')})"
        return TranscriptSelection(mapping, (), "non_coding", (note,))
    usable = sorted((t for t in coding if "Translation" in t), key=_longest_first)
    if not usable:
        return TranscriptSelection(mapping, (), "no_translation",
                                   (f"{gene_id}: no protein_coding transcript has a translation",))

    canonical = _canonical(gene)
    canonical_usable = canonical is not None and any(t is canonical for t in usable)
    notes = []
    if not canonical_usable:
        if canonical is None:
            notes.append(f"{gene_id}: no canonical transcript in the lookup record")
        else:
            why = ("has no translation" if canonical.get("biotype") == CODING
                   else f"has biotype {canonical.get('biotype')}")
            notes.append(f"{gene_id}: canonical transcript {canonical['id']} {why}")

    def choice(transcript: dict[str, Any], reason: str) -> TranscriptChoice:
        return _ensembl_choice(mapping.species, gene, transcript, reason,
                               canonical_usable and transcript is canonical)

    if all_transcripts:
        ordered = sorted(usable, key=lambda t: t is not canonical)  # stable: canonical first
        choices = tuple(choice(t, "canonical" if t is canonical else "all_transcripts")
                        for t in ordered)
    elif canonical_usable:
        choices = (choice(canonical, "canonical"),)
    else:
        best = usable[0]
        tied = [t["id"] for t in usable
                if t["Translation"]["length"] == best["Translation"]["length"]]
        if len(tied) > 1:
            notes.append(f"{gene_id}: {', '.join(tied)} tie on translation length; "
                         f"the smallest ID was taken")
        choices = (choice(best, "longest_protein_coding"),)
    return TranscriptSelection(mapping, choices, None, tuple(notes))


def _longest_first(transcript: dict[str, Any]) -> tuple[int, str]:
    return -int(transcript["Translation"]["length"]), transcript["id"]


def _canonical(gene: dict[str, Any]) -> dict[str, Any] | None:
    """The gene's canonical transcript record.

    ``canonical_transcript`` is ``{id}.{version}``; where transcripts have no
    version (Ensembl Metazoa and Fungi) it ends in a bare dot.
    """
    transcripts = gene.get("Transcript", [])
    for transcript in transcripts:
        if transcript.get("is_canonical"):
            return transcript
    name = gene.get("canonical_transcript")
    for transcript in transcripts:
        if name in (f"{transcript['id']}.{transcript.get('version', '')}", transcript["id"]):
            return transcript
    return None


def _ensembl_choice(species: Species, gene: dict[str, Any], transcript: dict[str, Any],
                    reason: str, is_canonical: bool) -> TranscriptChoice:
    region = transcript.get("seq_region_name", gene.get("seq_region_name"))
    return TranscriptChoice(
        source="ensembl",
        transcript_id=transcript["id"],
        version=transcript.get("version"),
        protein_id=transcript["Translation"].get("id"),
        reason=reason,
        genetic_code=species.mito_code if region == species.mito_region else STANDARD_CODE,
        assembly=transcript.get("assembly_name", gene.get("assembly_name")),
        seq_region=region,
        is_canonical=is_canonical,
    )


# --------------------------------------------------------------------------- FlyBase


def flybase_records(data: Any) -> list[dict[str, str]]:
    """The usable records of a FlyBase CDS response, longest CDS first, then lowest FBpp.

    Each has ``fbpp``, ``fbtr`` (from ``parent=FBgn…,FBtr…`` in the description),
    ``region`` (from ``loc=``; None if absent), and ``sequence``.
    """
    records = []
    for item in data.get("resultset", {}).get("result", []):
        description = item.get("description", "")
        fbtr = _FBTR.search(description)
        if not (item.get("id") and item.get("sequence") and fbtr):
            continue
        region = _FLYBASE_REGION.search(description)
        records.append({"fbpp": item["id"], "fbtr": fbtr.group(0),
                        "region": region.group(1) if region else None,
                        "sequence": item["sequence"]})
    return sorted(records, key=lambda r: (-len(r["sequence"]), r["fbpp"]))


def _flybase_fallback(client: Client, ensembl: TranscriptSelection, all_transcripts: bool,
                      release: str | None) -> TranscriptSelection:
    """FlyBase isoforms for the reference gene, or ``ensembl`` with a note on why not."""
    mapping = ensembl.mapping
    fbgn = mapping.source_gene_id

    def unchanged(note: str) -> TranscriptSelection:
        return TranscriptSelection(mapping, (), ensembl.reason, (*ensembl.notes, note))

    if release is None:
        return unchanged("FlyBase fallback skipped: no FlyBase release given")
    try:
        result = endpoints.flybase_cds(client, fbgn, release)
    except CacheMiss:
        raise
    except HttpError as e:
        return unchanged(f"FlyBase fallback failed: {e}")
    if not result.ok:
        return unchanged(f"FlyBase CDS of {fbgn}: {result.reason}")
    records = flybase_records(result.data)
    if not records:
        return unchanged(f"FlyBase has no CDS for {fbgn}")
    species = mapping.species
    choices = tuple(
        TranscriptChoice(
            source="flybase",
            transcript_id=record["fbtr"],
            version=None,
            protein_id=record["fbpp"],
            reason="flybase_longest_cds" if index == 0 else "all_transcripts",
            genetic_code=(species.mito_code if record["region"] == species.mito_region
                          else STANDARD_CODE),
            seq_region=record["region"],
        )
        for index, record in enumerate(records if all_transcripts else records[:1])
    )
    note = f"Ensembl gave no transcript ({ensembl.reason}); FlyBase CDS endpoint used"
    return TranscriptSelection(mapping, choices, None, (*ensembl.notes, note))


# ------------------------------------------------------------------------------ NCBI


def _from_ncbi(client: Client, mapping: GeneMapping,
               all_transcripts: bool) -> TranscriptSelection:
    """RefSeq mRNAs of an NCBI gene, in the order of ``_ncbi_order``.

    A gene with no RefSeq RNA at all may be mitochondrial: those have no mRNA
    record, only a CDS on the mitochondrial genome (``_ncbi_mitochondrial``).
    """
    gene_id = mapping.source_gene_id
    links = endpoints.ncbi_refseq_rna_uids(client, gene_id)
    if not links.ok:
        return TranscriptSelection(mapping, (), "lookup_failed",
                                   (f"NCBI elink for gene {gene_id}: {links.reason}",))
    uids = [str(uid) for linkset in links.data.get("linksets", [])
            for db in linkset.get("linksetdbs", []) for uid in db.get("links", [])]
    if not uids:
        return _ncbi_mitochondrial(client, mapping, all_transcripts)
    uid_of: dict[str, str] = {}  # accession -> nuccore UID
    notes = []
    for uid in dict.fromkeys(uids):
        summary = endpoints.ncbi_nuccore_summary(client, uid)
        accession = (summary.data.get("result", {}).get(uid, {}).get("accessionversion")
                     if summary.ok else None)
        if accession:
            uid_of[accession] = uid
        else:
            notes.append(f"NCBI esummary for nuccore {uid}: {summary.reason or 'no accession'}")
    mrnas = [a for a in uid_of if a.startswith(REFSEQ_MRNA)]
    if not mrnas:
        reason = "lookup_failed" if notes else "non_coding"
        notes.append(f"NCBI gene {gene_id}: no NM_ or XM_ among {', '.join(uid_of) or 'none'}")
        return TranscriptSelection(mapping, (), reason, tuple(notes))

    curated = [a for a in mrnas if a.startswith(REFSEQ_MRNA[0])]
    mane = None
    if mapping.species.taxon == MANE_TAXON and len(curated) > 1:
        mane = _mane_select(client, {a: uid_of[a] for a in curated}, notes)
    # CDS length separates candidates of the same kind; it costs one efetch each,
    # so it is only measured where it can change the choice.
    best_kind = curated or mrnas
    measured = mrnas if all_transcripts else best_kind if mane is None else []
    lengths = ({a: _ncbi_cds_length(client, a, notes) for a in measured}
               if len(measured) > 1 else {})
    ordered = sorted(mrnas, key=lambda a: _ncbi_order(a, mane, lengths))
    if len(mrnas) > 1:
        first = ordered[0]
        how = ("MANE Select" if first == mane else
               f"the longest CDS among {first[:3]}, {lengths[first]} nt" if lengths.get(first)
               else f"the lowest {first[:3]} accession")
        notes.append(f"NCBI gene {gene_id}: {len(mrnas)} RefSeq mRNAs "
                     f"({', '.join(sorted(mrnas, key=lambda a: _ncbi_order(a, None, {})))}); "
                     f"took {first} ({how})")
    choices = tuple(
        TranscriptChoice(
            source="ncbi",
            transcript_id=accession,
            version=None,
            protein_id=None,
            reason=("all_transcripts" if index else "mane_select" if accession == mane else
                    "refseq_nm" if accession.startswith("NM_") else "refseq_xm"),
            genetic_code=STANDARD_CODE,  # a RefSeq mRNA is never mitochondrial
        )
        for index, accession in enumerate(ordered if all_transcripts else ordered[:1])
    )
    return TranscriptSelection(mapping, choices, None, tuple(notes))


def _ncbi_order(accession: str, mane: str | None,
                lengths: dict[str, int]) -> tuple[bool, int, int, tuple[int, int, str]]:
    """MANE Select, then ``NM_`` before ``XM_``, then the longest CDS, then the lowest accession."""
    return (accession != mane, REFSEQ_MRNA.index(accession[:3]), -lengths.get(accession, 0),
            _accession_order(accession))


def _accession_order(accession: str) -> tuple[int, int, str]:
    match = _ACCESSION.match(accession)
    if match is None:
        return 0, 0, accession
    return int(match.group(2)), int(match.group(3)), accession


def _mane_select(client: Client, uid_of: dict[str, str], notes: list[str]) -> str | None:
    """The accession among ``uid_of`` that has the MANE Select keyword, if one does."""
    try:
        result = endpoints.ncbi_mane_select(client, uid_of.values())
    except CacheMiss:
        raise
    except HttpError as e:
        notes.append(f"NCBI MANE Select search failed: {e}")
        return None
    if not result.ok:
        notes.append(f"NCBI MANE Select search: {result.reason}")
        return None
    hits = {str(uid) for uid in result.data.get("esearchresult", {}).get("idlist", [])}
    found = sorted((a for a, uid in uid_of.items() if uid in hits), key=_accession_order)
    return found[0] if found else None


def _ncbi_cds_length(client: Client, accession: str, notes: list[str]) -> int:
    """Length of the mRNA's CDS, or 0 (with a note) if it cannot be read."""
    try:
        result = endpoints.ncbi_cds_fasta(client, accession)
    except CacheMiss:
        raise
    except HttpError as e:
        notes.append(f"NCBI CDS of {accession}: {e}")
        return 0
    records = parse_fasta(result.data) if result.ok else []
    if len(records) != 1:
        notes.append(f"NCBI CDS of {accession}: {result.reason or f'{len(records)} CDS records'}")
        return 0
    return len(records[0][1])


def _ncbi_mitochondrial(client: Client, mapping: GeneMapping,
                        all_transcripts: bool) -> TranscriptSelection:
    """The CDS of a mitochondrial gene, read from the mitochondrial genome record.

    NCBI has no RefSeq mRNA for a mitochondrial gene. The gene summary names the
    genome accession (``NC_012920.1``); its CDS FASTA holds every CDS on it,
    each tagged with its GeneID. The choice has that accession as ``seq_region``
    and the FASTA record ID as ``transcript_id``, and the species' mitochondrial
    genetic code. Any other gene without RefSeq RNA is ``no_refseq_rna``.
    """
    gene_id = mapping.source_gene_id
    missing = TranscriptSelection(mapping, (), "no_refseq_rna",
                                  (f"NCBI gene {gene_id} has no RefSeq RNA",))
    summary = endpoints.ncbi_gene_summary(client, gene_id)
    record = summary.data.get("result", {}).get(gene_id, {}) if summary.ok else {}
    if record.get("geneticsource") != NCBI_MITOCHONDRION:
        return missing
    accession = next((info.get("chraccver") for info in record.get("genomicinfo") or []
                      if info.get("chraccver")), None)
    if accession is None:
        return replace(missing, notes=(
            *missing.notes, f"NCBI gene {gene_id} is mitochondrial but has no genomic accession"))
    fasta = endpoints.ncbi_cds_fasta(client, accession)
    found = sorted((record for record in parse_fasta(fasta.data if fasta.ok else "")
                    if gene_id in ncbi_gene_ids(record[0])),
                   key=lambda record: (-len(record[1]), ncbi_cds_id(record[0])))
    if not found:
        why = fasta.reason or "not among its CDS records"
        return replace(missing, notes=(
            *missing.notes,
            f"NCBI gene {gene_id} is mitochondrial; {accession} has no CDS for it ({why})"))
    choices = tuple(
        TranscriptChoice(
            source="ncbi",
            transcript_id=ncbi_cds_id(header),
            version=None,
            protein_id=None,
            reason="all_transcripts" if index else "ncbi_mitochondrial_cds",
            genetic_code=mapping.species.mito_code,
            seq_region=accession,
        )
        for index, (header, _) in enumerate(found if all_transcripts else found[:1])
    )
    note = (f"NCBI gene {gene_id} has no RefSeq RNA; CDS taken from the mitochondrial "
            f"genome {accession}")
    return TranscriptSelection(mapping, choices, None, (note,))


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """``(header without ">", sequence)`` for each FASTA record."""
    records: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            records.append((line[1:], []))
        elif line and records:
            records[-1][1].append(line)
    return [(header, "".join(lines)) for header, lines in records]


def ncbi_cds_id(header: str) -> str:
    """The record ID of an NCBI CDS FASTA header, without the ``lcl|`` prefix."""
    return header.split(None, 1)[0].removeprefix("lcl|") if header.strip() else ""


def ncbi_gene_ids(header: str) -> set[str]:
    """The GeneIDs in the ``[db_xref=GeneID:4512,HGNC:HGNC:7419]`` tag of a CDS header."""
    xref = _DB_XREF.search(header)
    return set(_GENE_ID.findall(xref.group(1))) if xref else set()
