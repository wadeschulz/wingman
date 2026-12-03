"""Stage 3: map each ortholog to the gene ID its CDS is fetched by. SPEC.md stage 3."""

from __future__ import annotations

from collections.abc import Sequence

from wingman.http import Client
from wingman.models import ROUTES, GeneMapping, Ortholog, ResolvedGene


def map_orthologs(
    client: Client,
    orthologs: Sequence[Ortholog],
    routes: Sequence[str] = ROUTES,
) -> list[GeneMapping]:
    """One ``GeneMapping`` per ortholog, in input order.

    Tries ``routes`` in order and records a note for every miss. A gene that no
    route maps gets ``route=None`` and ``reason="no_route"``. Ensembl lookups
    are batched across orthologs.
    """
    raise NotImplementedError


def reference_mapping(resolved: ResolvedGene) -> GeneMapping:
    """The mapping for the D. mel query gene: Ensembl, looked up by its FBgn.

    ``route`` is ``REFERENCE_ROUTE``, ``source`` is "ensembl", ``species`` is ``FLY``.
    """
    raise NotImplementedError
