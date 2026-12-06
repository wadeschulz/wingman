# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 5, pure part: derive codons, translation, and QC flags from a raw CDS."""

from __future__ import annotations

from collections import Counter

from Bio.Data import CodonTable

from wingman.models import CdsAnalysis, QcFlag

BASES = frozenset("ACGT")
SEC_CODON = "TGA"
MAX_LISTED = 5  # positions spelled out in a flag's detail before it is abbreviated


def analyse(cds: str, genetic_code: int, source_protein: str | None = None) -> CdsAnalysis:
    """Split ``cds`` into codons and flag problems (SPEC.md section 3, stage 5).

    ``source_protein`` is the protein the source gives for the same transcript,
    without a trailing stop. It drives the selenocysteine override and the
    ``translation_mismatch`` flag; with None, both are skipped.

    For every input, ``"".join(codons) + (terminal_stop or "") + leftover``
    equals ``cds_raw``. A codon with a character other than A, C, G, T is
    translated as ``X``. The N-padding test for incomplete ends looks only at
    the first and last base.
    """
    raw = cds.upper()
    table = CodonTable.unambiguous_dna_by_id[genetic_code]
    stops = frozenset(table.stop_codons)

    whole = len(raw) - len(raw) % 3
    codons = [raw[i:i + 3] for i in range(0, whole, 3)]
    leftover = raw[whole:]
    terminal_stop = None
    if not leftover and codons and codons[-1] in stops:
        terminal_stop = codons.pop()

    source = source_protein.upper() if source_protein is not None else None
    residues = []
    sec_positions = []
    for index, codon in enumerate(codons):
        if codon == SEC_CODON and source is not None and source[index:index + 1] == "U":
            residues.append("U")
            sec_positions.append(index)
        elif codon in stops:
            residues.append("*")
        else:
            residues.append(table.forward_table.get(codon, "X"))
    protein = "".join(residues)

    flags = []
    if codons:
        if terminal_stop is None:
            flags.append(QcFlag("no_terminal_stop"))
        if codons[0] not in table.start_codons:
            flags.append(QcFlag("nonstandard_start", codons[0]))
    if leftover:
        flags.append(QcFlag("leftover_bases", leftover))
    internal = [index + 1 for index, residue in enumerate(residues) if residue == "*"]
    if internal:
        flags.append(QcFlag("internal_stop", "codon " + _listing(internal)))
    other = Counter(base for base in raw if base not in BASES)
    if other:
        detail = ",".join(f"{base}:{count}" for base, count in sorted(other.items()))
        flags.append(QcFlag("ambiguous_bases", detail))
    if raw.startswith("N"):
        flags.append(QcFlag("cds_5prime_incomplete", "N-padded"))
    if raw.endswith("N"):
        flags.append(QcFlag("cds_3prime_incomplete", "N-padded"))
    if source is not None and (mismatch := _mismatch(protein, source)) is not None:
        flags.append(QcFlag("translation_mismatch", mismatch))
    if not codons:
        flags.append(QcFlag("empty_cds"))

    return CdsAnalysis(
        cds_raw=raw,
        genetic_code=genetic_code,
        codons=tuple(codons),
        terminal_stop=terminal_stop,
        leftover=leftover,
        protein_display=protein,
        sec_positions=tuple(sec_positions),
        flags=tuple(flags),
    )


def _mismatch(protein: str, source: str) -> str | None:
    """How ``protein`` differs from the source protein, or None if it agrees.

    Residues are compared from the second on. The first may differ only when
    the source has ``M``, which is what Ensembl writes for an alternative
    start codon.
    """
    differing = [index + 1 for index, (ours, theirs) in enumerate(zip(protein, source))
                 if ours != theirs and not (index == 0 and theirs == "M")]
    parts = []
    if len(protein) != len(source):
        parts.append(f"length {len(protein)} vs source {len(source)}")
    if differing:
        parts.append("residue " + _listing(differing))
    return ", ".join(parts) or None


def _listing(positions: list[int]) -> str:
    """1-based positions, comma separated, abbreviated after ``MAX_LISTED``."""
    shown = ",".join(str(p) for p in positions[:MAX_LISTED])
    extra = len(positions) - MAX_LISTED
    return f"{shown},+{extra} more" if extra > 0 else shown
