# SPDX-License-Identifier: GPL-3.0-or-later
"""The codon alignment model, aligner input, and back-translation (SPEC.md section 4).

Proteins are aligned and the result is threaded back onto the codons: every
aligned residue becomes its original codon and every gap becomes ``---``.
"""

from __future__ import annotations

import hashlib
import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from wingman.models import CdsRecord

if TYPE_CHECKING:
    from wingman.align.stats import ColumnStats, PairwiseStats

RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
PLACEHOLDER = "X"  # what the aligner sees for anything outside the 20 residues
GAP_CODON = "---"
GAP = "-"
MAX_PAIRWISE_LENGTH = 10_000  # residues; pairwise time and memory grow with the product
# The guide trees pyfamsa 0.7.0 accepts (tried: any other value is a ValueError there).
GUIDE_TREES = ("upgma", "sl", "slink", "nj")

REASONS = {"*": "stop", "U": "sec"}  # any other non-residue is "ambiguous"


@dataclass(frozen=True)
class Cell:
    codon: str  # "---" for a gap
    aa_display: str  # "-" for a gap; may be "*", "U", "X"
    aa_aligner: str  # what the aligner saw; "-" for a gap
    reason: str | None  # why aa_aligner is a placeholder: "stop" | "sec" | "ambiguous"
    pos: int | None  # 1-based codon index in the ungapped sequence; None for a gap

    @property
    def is_gap(self) -> bool:
        return self.pos is None


@dataclass(frozen=True)
class AlignedRow:
    record: CdsRecord
    is_reference: bool
    cells: tuple[Cell, ...]

    @property
    def seq_id(self) -> str:
        return self.record.seq_id

    @property
    def label(self) -> str:
        return f"{self.record.species.token} {self.record.mapping.symbol}"

    @property
    def protein_aligned(self) -> str:
        """The aligned protein in display characters."""
        return "".join(cell.aa_display for cell in self.cells)

    @property
    def codons_aligned(self) -> str:
        """The aligned nucleotides: three characters per column."""
        return "".join(cell.codon for cell in self.cells)


@dataclass(frozen=True)
class AlignParams:
    """Aligner settings. The defaults are the ones in SPEC.md section 4."""

    guide_tree: str = "upgma"  # MSA (FAMSA); its own default is "sl"
    open_gap_score: float = -10.0  # pairwise
    extend_gap_score: float = -0.5  # pairwise
    end_gap_score: float = 0.0  # pairwise; 0 matches EMBOSS needle's free end gaps

    def __post_init__(self) -> None:
        if self.guide_tree not in GUIDE_TREES:
            raise ValueError(f"guide tree must be one of {', '.join(GUIDE_TREES)}, "
                             f"not {self.guide_tree!r}")
        for name in ("open_gap_score", "extend_gap_score", "end_gap_score"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)) \
                    or not math.isfinite(value) or value > 0:
                raise ValueError(f"{name} must be a finite number that is zero or negative, "
                                 f"not {value!r}")

    @classmethod
    def from_penalties(cls, guide_tree: str | None = None, gap_open: float | None = None,
                       gap_extend: float | None = None) -> AlignParams:
        """Parameters from positive gap penalties, as EMBOSS needle and the command line
        give them (``gap_open=10`` is ``open_gap_score=-10``). ``None`` keeps a default."""
        changes: dict[str, str | float] = {}
        if guide_tree is not None:
            changes["guide_tree"] = guide_tree
        for name, penalty in (("open_gap_score", gap_open), ("extend_gap_score", gap_extend)):
            if penalty is None:
                continue
            if not math.isfinite(penalty) or penalty < 0:
                raise ValueError(f"a gap penalty must be a finite number that is zero or "
                                 f"positive, not {penalty!r}")
            changes[name] = 0.0 - float(penalty)  # not -penalty: that gives -0.0 for 0
        return cls(**changes)

    def key(self) -> str:
        return (f"{self.guide_tree}|{self.open_gap_score}|{self.extend_gap_score}"
                f"|{self.end_gap_score}")


@dataclass(frozen=True)
class CodonAlignment:
    mode: str  # "msa" | "pairwise"
    rows: tuple[AlignedRow, ...]  # display order: as given, the reference first if present
    columns: ColumnStats
    pairwise: PairwiseStats | None  # set in pairwise mode with two rows
    params: AlignParams
    aligner: str  # e.g. "FAMSA 2.5.2 (pyfamsa 0.7.0), PFASUM43, guide tree upgma"
    excluded: tuple[tuple[str, str], ...] = ()  # (seq_id, reason) of records left out
    warnings: tuple[str, ...] = field(default=())

    @property
    def n_columns(self) -> int:
        return len(self.rows[0].cells) if self.rows else 0

    @property
    def reference(self) -> AlignedRow | None:
        return next((row for row in self.rows if row.is_reference), None)


def aligner_input(record: CdsRecord) -> tuple[str, tuple[str | None, ...]]:
    """``protein_aligner`` and the per-residue reason for each placeholder.

    Everything outside the 20 standard residues becomes ``X``, so the aligners
    never see ``*``, ``U``, ``-`` or lower case.
    """
    residues = []
    reasons: list[str | None] = []
    for residue in record.analysis.protein_display:
        if residue in RESIDUES:
            residues.append(residue)
            reasons.append(None)
        else:
            residues.append(PLACEHOLDER)
            reasons.append(REASONS.get(residue, "ambiguous"))
    return "".join(residues), tuple(reasons)


def back_translate(record: CdsRecord, aligned: str) -> tuple[Cell, ...]:
    """Thread ``aligned`` (the aligner's row, with ``-`` gaps) back onto the codons.

    Raises ``ValueError`` if the degapped row is not the protein the aligner was given.
    """
    protein, reasons = aligner_input(record)
    if aligned.replace(GAP, "") != protein:
        raise ValueError(f"{record.seq_id}: aligned row does not match the aligner input")
    codons = record.analysis.codons
    display = record.analysis.protein_display
    cells = []
    index = 0
    for character in aligned:
        if character == GAP:
            cells.append(Cell(GAP_CODON, GAP, GAP, None, None))
        else:
            cells.append(Cell(codons[index], display[index], character, reasons[index],
                              index + 1))
            index += 1
    return tuple(cells)


def drop_empty_columns(rows: Sequence[tuple[Cell, ...]]) -> list[tuple[Cell, ...]]:
    """Remove columns in which every row is a gap."""
    if not rows:
        return []
    keep = [i for i in range(len(rows[0])) if any(not row[i].is_gap for row in rows)]
    return [tuple(row[i] for i in keep) for row in rows]


def checksum(record: CdsRecord) -> str:
    """Identifies a record's sequence and genetic code for the ``align()`` cache key."""
    text = f"{record.seq_id}|{record.analysis.genetic_code}|{record.cds}"
    return hashlib.sha256(text.encode()).hexdigest()[:16]
