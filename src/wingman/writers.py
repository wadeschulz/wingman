"""Write a PipelineResult to disk: FASTA, manifest, run log. SPEC.md section 3, Outputs."""

from __future__ import annotations

from pathlib import Path

from wingman.models import PipelineResult


def fasta_text(result: PipelineResult) -> str:
    """The CDS FASTA: one entry per record, with the header format of the spec."""
    raise NotImplementedError


def manifest_text(result: PipelineResult) -> str:
    """The manifest TSV: a ``#`` header block, the column line, one line per row."""
    raise NotImplementedError


def log_text(result: PipelineResult) -> str:
    raise NotImplementedError


def write_outputs(result: PipelineResult, out_dir: Path) -> dict[str, Path]:
    """Write ``{FBgn}_ortholog_cds.fasta``, ``{FBgn}_manifest.tsv`` and ``{FBgn}_run.log``.

    Returns ``{"fasta": path, "manifest": path, "log": path}``.
    """
    raise NotImplementedError


def write_batch_summary(entries: list[dict[str, str]], out_dir: Path) -> Path:
    """Write ``batch_summary.tsv`` with columns query, status, fbgn, symbol, rows, message."""
    raise NotImplementedError
