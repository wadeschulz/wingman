# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 2: orthologs of a fly gene from the Alliance. SPEC.md section 3, stage 2.

Two sources give the same ``Ortholog`` records: the live API (``fetch_orthologs``)
and the bulk orthology file (``load_orthology_file`` and ``orthologs_from_file``).
The file holds the stringent set only and can be an older release than the site.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from wingman import endpoints
from wingman.http import Client, HttpError
from wingman.models import Ortholog
from wingman.reference import ReferenceError, reading
from wingman.species import BY_TAXON, FLY, ORTHOLOG_SPECIES, Species

STRINGENCIES = ("stringent", "all")  # any other value is answered with a silent zero


def fetch_orthologs(
    client: Client,
    fbgn: str,
    *,
    stringency: str = "stringent",
    species: Sequence[Species] = ORTHOLOG_SPECIES,
    best_only: bool = False,
    page_size: int = endpoints.ORTHOLOG_PAGE,
) -> list[Ortholog]:
    """Orthologs in the requested species, ordered by ``species`` order, then by
    (best, best-reverse, method count) descending, then symbol.

    Pages (``page_size`` records each) until ``total`` records are read. An empty list is trusted only after
    ``endpoints.alliance_gene`` confirms the gene exists; an unknown gene raises
    ``ValueError``. Taxa outside ``species`` (including X. laevis) are dropped.
    """
    if stringency not in STRINGENCIES:
        raise ValueError(f"stringency must be one of {STRINGENCIES}, not {stringency!r}")
    curie = fbgn if fbgn.startswith("FB:") else f"FB:{fbgn}"
    records = _read_pages(client, curie, stringency, page_size)
    if not records:
        gene = endpoints.alliance_gene(client, curie)
        if not gene.ok:
            raise ValueError(f"the Alliance has no gene {curie} ({gene.reason})")

    parsed = (_parse(record) for record in records)
    return _select((o for o in parsed if o is not None), species, best_only)


def _select(orthologs: Iterable[Ortholog], species: Sequence[Species],
            best_only: bool) -> list[Ortholog]:
    """Filter to ``species`` (and best scores), drop repeats, and put in display order."""
    rank = {s.taxon: i for i, s in enumerate(species)}
    found: dict[str, Ortholog] = {}
    for ortholog in orthologs:
        if ortholog.species.taxon not in rank or (best_only and not ortholog.best):
            continue
        found.setdefault(ortholog.gene_curie, ortholog)
    return sorted(found.values(), key=lambda o: (
        rank[o.species.taxon], not o.best, not o.best_reverse, -o.method_count,
        o.symbol, o.gene_curie))


# ------------------------------------------------------------------ bulk orthology file

FILE_COLUMNS = (
    "Gene1ID", "Gene1Symbol", "Gene1SpeciesTaxonID", "Gene1SpeciesName",
    "Gene2ID", "Gene2Symbol", "Gene2SpeciesTaxonID", "Gene2SpeciesName",
    "Algorithms", "AlgorithmsMatch", "OutOfAlgorithms", "IsBestScore", "IsBestRevScore",
)
FILE_FILTER = "stringent"  # the only filter the bulk file is published with


@dataclass(frozen=True)
class OrthologyFile:
    """The fly rows of the Alliance bulk orthology file, indexed by fly gene CURIE."""

    path: Path
    release: str  # "Alliance Database Version" from the file header, e.g. "9.0.0"
    generated: str  # "Date file generated (UTC)" from the header
    by_gene: dict[str, tuple[Ortholog, ...]] = field(repr=False)


def load_orthology_file(path: Path) -> OrthologyFile:
    """Read the bulk file, keeping rows whose first gene is a D. melanogaster gene.

    Raises ``ReferenceError`` if the file cannot be read, the header says it is
    not the stringent set, or the column line or a row is not as expected. The file has no
    confidence value; every row passed the strict filter, so ``strict_filter``
    is True and ``moderate_filter`` is left False. Method names are sorted, as
    the API returns them.
    """
    header: dict[str, str] = {}
    by_gene: dict[str, list[Ortholog]] = {}
    columns_seen = False
    with reading(path), gzip.open(path, "rt", encoding="utf-8") as lines:
        for number, line in enumerate(lines, 1):
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                key, _, value = line.lstrip("# ").partition(":")
                header[key.strip()] = value.strip()
                continue
            fields = line.split("\t")
            if not columns_seen:
                if tuple(fields) != FILE_COLUMNS:
                    raise ReferenceError(f"{path.name}: unexpected column line at line {number}")
                columns_seen = True
                continue
            if len(fields) != len(FILE_COLUMNS):
                raise ReferenceError(f"{path.name}: line {number} has {len(fields)} fields")
            if fields[2] != FLY.taxon:
                continue
            species = BY_TAXON.get(fields[6])
            if species is None:
                continue
            by_gene.setdefault(fields[0], []).append(Ortholog(
                species=species, gene_curie=fields[4], symbol=fields[5],
                best=fields[11] == "Yes", best_reverse=fields[12] == "Yes",
                confidence=None, strict_filter=True, moderate_filter=False,
                methods_matched=tuple(sorted(fields[8].split("|"))) if fields[8] else (),
                methods_total=int(fields[10]),
            ))
    if not columns_seen:
        raise ReferenceError(f"{path.name}: no column line found")
    filter_name = header.get("Orthology Filter", "")
    if filter_name.lower() != FILE_FILTER:
        raise ReferenceError(
            f"{path.name}: orthology filter is {filter_name!r}, expected {FILE_FILTER!r}")
    return OrthologyFile(
        path=path, release=header.get("Alliance Database Version", ""),
        generated=header.get("Date file generated (UTC)", ""),
        by_gene={gene: tuple(found) for gene, found in by_gene.items()})


def orthologs_from_file(
    orthology: OrthologyFile,
    fbgn: str,
    *,
    species: Sequence[Species] = ORTHOLOG_SPECIES,
    best_only: bool = False,
) -> list[Ortholog]:
    """The same selection and order as ``fetch_orthologs``, from the bulk file.

    A gene that is not in the file has no stringent orthologs; the file cannot
    tell that apart from an unknown gene, so the caller must have resolved it.
    """
    curie = fbgn if fbgn.startswith("FB:") else f"FB:{fbgn}"
    return _select(orthology.by_gene.get(curie, ()), species, best_only)


def _read_pages(client: Client, curie: str, stringency: str,
                page_size: int = endpoints.ORTHOLOG_PAGE) -> list[dict[str, Any]]:
    """Every ``results`` entry, following pages until ``total`` records are read."""
    records: list[dict[str, Any]] = []
    page = 1
    while True:
        result = endpoints.alliance_orthologs(client, curie, stringency, page, page_size)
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
