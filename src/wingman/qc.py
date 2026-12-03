"""Stage 5, pure part: derive codons, translation, and QC flags from a raw CDS."""

from __future__ import annotations

from wingman.models import CdsAnalysis


def analyse(cds: str, genetic_code: int, source_protein: str | None = None) -> CdsAnalysis:
    """Split ``cds`` into codons and flag problems (SPEC.md section 3, stage 5).

    ``source_protein`` is the protein the source gives for the same transcript,
    without a trailing stop. It drives the selenocysteine override and the
    ``translation_mismatch`` flag; with None, both are skipped.
    """
    raise NotImplementedError
