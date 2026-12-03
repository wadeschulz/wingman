"""Stage 4: choose the transcript(s) for each mapped gene. SPEC.md section 3, stage 4."""

from __future__ import annotations

from collections.abc import Sequence

from wingman.http import Client
from wingman.models import GeneMapping, TranscriptSelection


def select_transcripts(
    client: Client,
    mappings: Sequence[GeneMapping],
    *,
    all_transcripts: bool = False,
    flybase_release: str | None = None,
) -> list[TranscriptSelection]:
    """One ``TranscriptSelection`` per mapping, in input order.

    Ensembl route: the stage 4 policy on the gene's lookup record. NCBI route:
    elink, esummary, then the RefSeq preference order. An unmapped gene gives
    an empty selection with ``reason="unmapped"``. For the reference mapping,
    fall back to the FlyBase CDS endpoint (namespace ``flybase_release``) when
    Ensembl has no usable transcript. The genetic code is decided here, per
    transcript, from the seq region and the species table.
    """
    raise NotImplementedError
