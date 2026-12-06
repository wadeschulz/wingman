# SPDX-License-Identifier: GPL-3.0-or-later
"""Typed models passed between pipeline stages (SPEC.md section 3).

This module is the contract between the stage modules. Stages never abort the
run for one bad gene: a failure is carried as a ``reason`` on the stage's
output and ends up as a manifest row with ``status`` ``skipped`` or ``failed``.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from wingman.species import ORTHOLOG_SPECIES, Species

# on_progress(stage, done, total); stages: resolve, orthologs, idmap, transcripts, cds
Progress = Callable[[str, int, int], None]

ROUTES: tuple[str, ...] = ("alliance_xref", "ensembl_xref", "ncbi")
REFERENCE_ROUTE = "reference"  # the D. mel query gene itself, looked up by FBgn


# ------------------------------------------------------------------ stage 1: resolve


@dataclass(frozen=True)
class ResolvedGene:
    query: str  # as typed
    fbgn: str  # primary FBgn, e.g. "FBgn0004106"
    symbol: str  # current symbol
    annotation_id: str | None  # e.g. "CG5363"; None if not in the annotation table
    # "fbgn" | "secondary_fbgn" | "annotation_id" (current or secondary) | "symbol" | "synonym"
    matched_by: str
    source: str = "flybase_tables"  # or "alliance_search"

    @property
    def curie(self) -> str:
        return f"FB:{self.fbgn}"


@dataclass(frozen=True)
class Candidate:
    """One possible meaning of an ambiguous query."""

    fbgn: str
    symbol: str
    # "synonym" (case-exact) | "symbol_case_insensitive" | "secondary_fbgn"
    # | "secondary_annotation_id" (an old ID shared by several current genes)
    matched_by: str
    matched_text: str  # the synonym, symbol, or ID that matched


class ResolveError(Exception):
    def __init__(self, query: str, message: str) -> None:
        super().__init__(message)
        self.query = query


class UnresolvedSymbol(ResolveError):
    def __init__(self, query: str) -> None:
        super().__init__(query, f"no D. melanogaster gene matches {query!r}")


class AmbiguousSymbol(ResolveError):
    def __init__(self, query: str, candidates: list[Candidate]) -> None:
        listing = ", ".join(f"{c.symbol} ({c.fbgn})" for c in candidates)
        super().__init__(query, f"{query!r} is ambiguous: {listing}")
        self.candidates = candidates


# ---------------------------------------------------------------- stage 2: orthologs


@dataclass(frozen=True)
class Ortholog:
    species: Species
    gene_curie: str  # e.g. "HGNC:1722"
    symbol: str
    best: bool  # isBestScore
    best_reverse: bool  # isBestScoreReverse
    confidence: str | None  # confidence.name
    strict_filter: bool
    moderate_filter: bool
    methods_matched: tuple[str, ...]
    methods_total: int  # matched + not matched

    @property
    def method_count(self) -> int:
        return len(self.methods_matched)

    @property
    def stringency_class(self) -> str:
        return "strict" if self.strict_filter else "moderate" if self.moderate_filter else "none"


# ----------------------------------------------------------------- stage 3: ID mapping


@dataclass(frozen=True)
class GeneMapping:
    """Where to get a gene's CDS. ``route is None`` means every route missed."""

    species: Species
    gene_curie: str  # Alliance CURIE; "FB:FBgn…" for the reference
    symbol: str
    route: str | None  # one of ROUTES, or REFERENCE_ROUTE
    source: str | None  # "ensembl" | "ncbi"
    source_gene_id: str | None  # Ensembl gene ID, or NCBI Gene ID on the ncbi route
    other_candidates: tuple[str, ...] = ()  # same-species IDs that lost a tie-break
    ncbi_gene_id: str | None = None  # from Alliance, whatever the route
    reason: str | None = None  # why unmapped, e.g. "no_route"
    notes: tuple[str, ...] = ()  # one line per route miss or tie-break, for the log


# ------------------------------------------------------- stage 4: transcript selection


@dataclass(frozen=True)
class TranscriptChoice:
    source: str  # "ensembl" | "ncbi" | "flybase"
    transcript_id: str  # Ensembl: unversioned; NCBI: accession.version; FlyBase: FBtr
    version: int | None  # Ensembl transcript version, when it has one
    protein_id: str | None  # ENSP…, FBpp…, NP_…
    reason: str  # "canonical" | "longest_protein_coding" | "all_transcripts" | NCBI/FlyBase reason
    genetic_code: int  # NCBI translation table for this sequence
    assembly: str | None = None
    seq_region: str | None = None  # NCBI: set only for a CDS on a mitochondrial genome record
    is_canonical: bool = False


@dataclass(frozen=True)
class TranscriptSelection:
    """The transcripts chosen for one mapped gene. Empty ``choices`` carries a ``reason``."""

    mapping: GeneMapping
    choices: tuple[TranscriptChoice, ...]
    # "unmapped" | "non_coding" | "no_translation" | "no_refseq_rna" | "lookup_failed"
    # | "unknown_source"
    reason: str | None = None
    notes: tuple[str, ...] = ()


# ---------------------------------------------------------------- stage 5: CDS and QC

SEVERITY_INFO = "info"
SEVERITY_WARN = "warn"
SEVERITY_EXCLUDE = "exclude"  # kept in the outputs, left out of alignment

QC_SEVERITY: dict[str, str] = {
    "no_terminal_stop": SEVERITY_INFO,
    "nonstandard_start": SEVERITY_INFO,
    "leftover_bases": SEVERITY_WARN,
    "internal_stop": SEVERITY_WARN,
    "ambiguous_bases": SEVERITY_WARN,
    "cds_5prime_incomplete": SEVERITY_WARN,
    "cds_3prime_incomplete": SEVERITY_WARN,
    "translation_mismatch": SEVERITY_WARN,
    "empty_cds": SEVERITY_EXCLUDE,
}


@dataclass(frozen=True)
class QcFlag:
    name: str  # a key of QC_SEVERITY
    detail: str = ""  # e.g. the codon or the bases

    @property
    def severity(self) -> str:
        return QC_SEVERITY[self.name]

    def __str__(self) -> str:
        return f"{self.name}({self.detail})" if self.detail else self.name


@dataclass(frozen=True)
class CdsAnalysis:
    """What qc.analyse() derives from one raw CDS. Pure data, no identifiers."""

    cds_raw: str  # upper case
    genetic_code: int
    codons: tuple[str, ...]  # complete frame-0 codons, without the terminal stop
    terminal_stop: str | None  # the stop codon, or None
    leftover: str  # trailing 0-2 bases
    protein_display: str  # translation of codons; may contain "*", "X", "U"
    sec_positions: tuple[int, ...]  # 0-based codon indexes shown as U (selenocysteine)
    flags: tuple[QcFlag, ...]


def make_seq_id(species: Species, transcript_id: str) -> str:
    """``{species_code}_{transcript_id}``, restricted to ``[A-Za-z0-9_.-]``."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", f"{species.code}_{transcript_id}")


@dataclass(frozen=True)
class CdsRecord:
    seq_id: str
    role: str  # "query" | "ortholog"
    mapping: GeneMapping
    choice: TranscriptChoice
    analysis: CdsAnalysis
    source_protein: str | None  # as given by the source, for the translation check
    retrieved: str  # ISO date
    duplicate_of: str | None = None  # seq_id of an identical CDS of the same gene
    ortholog: Ortholog | None = None  # orthology evidence; None for the query row

    @property
    def species(self) -> Species:
        return self.mapping.species

    @property
    def cds(self) -> str:
        return self.analysis.cds_raw

    @property
    def flags(self) -> tuple[QcFlag, ...]:
        return self.analysis.flags

    @property
    def alignable(self) -> bool:
        return all(f.severity != SEVERITY_EXCLUDE for f in self.flags)


@dataclass(frozen=True)
class CdsFailure:
    """A chosen transcript whose CDS could not be fetched."""

    mapping: GeneMapping
    choice: TranscriptChoice
    # the negative result's reason ("not_returned", "ncbi_error"), "request_failed",
    # "protein_<reason>", "ncbi_cds_count", or "no_flybase_release"
    reason: str


# ------------------------------------------------------------------ pipeline outputs

MANIFEST_COLUMNS: tuple[str, ...] = (
    # identity
    "seq_id", "role", "query", "query_symbol", "query_fbgn",
    "species", "taxon", "gene_id", "symbol",
    # orthology
    "stringency_class", "confidence", "best", "best_reverse",
    "methods_matched", "methods_matched_count", "methods_total",
    # mapping
    "route", "source_gene_id", "transcript_id", "transcript_version", "protein_id",
    "assembly", "other_candidates",
    # sequence
    "transcript_reason", "genetic_code", "cds_length", "protein_length",
    "terminal_stop", "qc_flags", "duplicate_of",
    # status
    "status", "reason", "source", "retrieved",
)

STATUS_OK = "ok"
STATUS_SKIPPED = "skipped"  # nothing to fetch: unmapped, non-coding
STATUS_FAILED = "failed"  # something to fetch, and it failed


@dataclass(frozen=True)
class ManifestRow:
    """One manifest line. ``values`` has exactly the keys of MANIFEST_COLUMNS, as strings.

    Booleans are "Y"/"N", lists are joined with ";", and missing values are "".
    """

    values: dict[str, str]

    def __getitem__(self, column: str) -> str:
        return self.values[column]


@dataclass(frozen=True)
class RunMetadata:
    tool_version: str
    alliance_release: str
    ensembl_release: str
    ensembl_genomes_release: str
    flybase_release: str  # e.g. "fb_2026_03"
    retrieved: str  # ISO date of the run
    parameters: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class PipelineOptions:
    species: tuple[Species, ...] = ORTHOLOG_SPECIES
    stringency: str = "stringent"  # or "all"
    orthology_source: str = "api"  # or "file": the bulk orthology file in reference_dir
    best_only: bool = False
    all_transcripts: bool = False
    reference: bool = True  # fetch the D. mel CDS as the role=query row
    routes: tuple[str, ...] = ROUTES
    reference_dir: Path | None = None  # None means reference.resolve_reference_dir()
    flybase_release: str | None = None  # None means the newest release present
    cache_dir: Path | None = None
    refresh: bool = False
    offline: bool = False


@dataclass(frozen=True)
class PipelineResult:
    query: str
    resolved: ResolvedGene
    rows: tuple[ManifestRow, ...]  # query row first, then orthologs in stage 2 order
    records: tuple[CdsRecord, ...]  # same order; only rows that have a CDS
    metadata: RunMetadata
    log: tuple[str, ...]

    @property
    def fbgn(self) -> str:
        return self.resolved.fbgn
