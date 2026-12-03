"""Stage 2: orthologs of a fly gene from the Alliance. SPEC.md section 3, stage 2."""

from __future__ import annotations

from collections.abc import Sequence

from wingman.http import Client
from wingman.models import Ortholog
from wingman.species import ORTHOLOG_SPECIES, Species


def fetch_orthologs(
    client: Client,
    fbgn: str,
    *,
    stringency: str = "stringent",
    species: Sequence[Species] = ORTHOLOG_SPECIES,
    best_only: bool = False,
) -> list[Ortholog]:
    """Orthologs in the requested species, ordered by ``species`` order, then by
    (best, best-reverse, method count) descending, then symbol.

    Pages until ``total`` records are read. An empty list is trusted only after
    ``endpoints.alliance_gene`` confirms the gene exists; an unknown gene raises
    ``ValueError``. Taxa outside ``species`` (including X. laevis) are dropped.
    """
    raise NotImplementedError
