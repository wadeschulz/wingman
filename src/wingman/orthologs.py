"""Stage 2: orthologs of a fly gene from the Alliance. SPEC.md section 3, stage 2."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from wingman import endpoints
from wingman.http import Client, HttpError
from wingman.models import Ortholog
from wingman.species import BY_TAXON, ORTHOLOG_SPECIES, Species

STRINGENCIES = ("stringent", "all")  # any other value is answered with a silent zero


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
    if stringency not in STRINGENCIES:
        raise ValueError(f"stringency must be one of {STRINGENCIES}, not {stringency!r}")
    curie = fbgn if fbgn.startswith("FB:") else f"FB:{fbgn}"
    records = _read_pages(client, curie, stringency)
    if not records:
        gene = endpoints.alliance_gene(client, curie)
        if not gene.ok:
            raise ValueError(f"the Alliance has no gene {curie} ({gene.reason})")

    rank = {s.taxon: i for i, s in enumerate(species)}
    found: dict[str, Ortholog] = {}
    for record in records:
        ortholog = _parse(record)
        if ortholog is None or ortholog.species.taxon not in rank:
            continue
        if best_only and not ortholog.best:
            continue
        found.setdefault(ortholog.gene_curie, ortholog)
    return sorted(found.values(), key=lambda o: (
        rank[o.species.taxon], not o.best, not o.best_reverse, -o.method_count,
        o.symbol, o.gene_curie))


def _read_pages(client: Client, curie: str, stringency: str) -> list[dict[str, Any]]:
    """Every ``results`` entry, following pages until ``total`` records are read."""
    records: list[dict[str, Any]] = []
    page = 1
    while True:
        result = endpoints.alliance_orthologs(client, curie, stringency, page)
        if not result.ok:
            raise HttpError(f"Alliance orthologs for {curie}, page {page}: {result.reason}")
        batch = result.data.get("results", [])
        records += batch
        total = result.data.get("total", 0)
        if len(records) >= total:
            return records
        if not batch:
            raise HttpError(
                f"Alliance orthologs for {curie}: page {page} is empty after "
                f"{len(records)} of {total} records")
        page += 1


def _parse(record: dict[str, Any]) -> Ortholog | None:
    """The ortholog in one result, or None if its taxon is not in the species table."""
    pair = record["geneToGeneOrthologyGenerated"]
    gene = pair["objectGene"]
    species = BY_TAXON.get(gene["taxon"]["curie"])
    if species is None:
        return None
    matched = tuple(m["name"] for m in pair.get("predictionMethodsMatched") or [])
    return Ortholog(
        species=species,
        gene_curie=gene["primaryExternalId"],
        symbol=gene["geneSymbol"]["displayText"],
        best=_yes(pair.get("isBestScore")),
        best_reverse=_yes(pair.get("isBestScoreReverse")),
        confidence=(pair.get("confidence") or {}).get("name"),
        strict_filter=bool(pair.get("strictFilter")),
        moderate_filter=bool(pair.get("moderateFilter")),
        methods_matched=matched,
        methods_total=len(matched) + len(pair.get("predictionMethodsNotMatched") or []),
    )


def _yes(value: dict[str, Any] | None) -> bool:
    return (value or {}).get("name") == "Yes"
