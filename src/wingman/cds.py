"""Stage 5: fetch each chosen transcript's CDS and build records. SPEC.md stage 5."""

from __future__ import annotations

from collections.abc import Sequence

from wingman.http import Client
from wingman.models import CdsFailure, CdsRecord, TranscriptSelection


def fetch_cds(
    client: Client,
    selections: Sequence[TranscriptSelection],
    *,
    role: str = "ortholog",
    flybase_release: str | None = None,
) -> list[CdsRecord | CdsFailure]:
    """One record or failure per chosen transcript, in selection order.

    Fetches CDS and source protein (batched for Ensembl), runs ``qc.analyse``,
    and builds ``seq_id`` with ``models.make_seq_id``. Within one gene, a
    transcript whose CDS is identical to an earlier one gets ``duplicate_of``.
    Selections with no choices contribute nothing.
    """
    raise NotImplementedError
