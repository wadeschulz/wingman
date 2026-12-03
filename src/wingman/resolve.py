"""Stage 1: resolve a query (symbol, annotation ID, or FBgn) to a FlyBase gene.

SPEC.md section 3, stage 1.
"""

from __future__ import annotations

from pathlib import Path

from wingman.http import Client
from wingman.models import ResolvedGene


class FlyBaseTables:
    """The FlyBase annotation and synonym tables, loaded and indexed for lookup."""


def load_tables(reference_dir: Path, release: str | None = None) -> FlyBaseTables:
    """Load the tables from ``reference_dir`` (via ``wingman.reference.flybase_tables``).

    Raises ``wingman.reference.ReferenceMissing`` if they are not there. Never downloads.
    """
    raise NotImplementedError


def resolve(query: str, tables: FlyBaseTables, client: Client | None = None) -> ResolvedGene:
    """Apply the matching rule of stage 1.

    Raises ``AmbiguousSymbol`` (with candidates) or ``UnresolvedSymbol``. If the
    tables have no match at all and ``client`` is given, fall back to Alliance
    search (``endpoints.alliance_search``), keeping only D. melanogaster hits
    and applying the same case rules.
    """
    raise NotImplementedError
