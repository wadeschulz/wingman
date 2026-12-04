# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 1: resolve a query (symbol, annotation ID, or FBgn) to a FlyBase gene.

SPEC.md section 3, stage 1.
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

from wingman import endpoints
from wingman.http import Client
from wingman.models import AmbiguousSymbol, Candidate, ResolvedGene, UnresolvedSymbol
from wingman.reference import RELEASE_TAG, ReferenceError, flybase_tables, reading

ORGANISM = "Dmel"
SPECIES_NAME = "Drosophila melanogaster"  # as Alliance search spells it
FBGN = re.compile(r"(?:FB:)?(FBgn\d+)", re.IGNORECASE)
ALLIANCE_GENE = re.compile(r"FB:(FBgn\d+)")

ANNOTATION_COLUMNS = (
    "gene_symbol", "organism_abbreviation", "primary_FBgn#", "secondary_FBgn#(s)",
    "annotation_ID", "secondary_annotation_ID(s)",
)
SYNONYM_COLUMNS = (
    "primary_FBid", "organism_abbreviation", "current_symbol", "current_fullname",
    "fullname_synonym(s)", "symbol_synonym(s)",
)


@dataclass
class FlyBaseTables:
    """The FlyBase annotation and synonym tables, loaded and indexed for lookup.

    Only D. melanogaster genes are kept. Genes that are in the synonym table
    but not in the annotation table (no gene model) have no annotation ID.
    """

    release: str | None = None  # e.g. "fb_2026_03", from the filenames
    symbols: dict[str, str] = field(default_factory=dict)  # primary FBgn -> current symbol
    annotation_ids: dict[str, str] = field(default_factory=dict)  # primary FBgn -> CG/CR ID
    by_symbol: dict[str, str] = field(default_factory=dict)  # current symbol -> FBgn
    by_folded_symbol: dict[str, list[str]] = field(default_factory=dict)  # casefolded -> FBgns
    by_synonym: dict[str, list[str]] = field(default_factory=dict)  # symbol synonym -> FBgns
    by_annotation_id: dict[str, str] = field(default_factory=dict)  # current ID -> FBgn
    by_secondary_annotation_id: dict[str, list[str]] = field(default_factory=dict)
    by_secondary_fbgn: dict[str, list[str]] = field(default_factory=dict)

    def _add_gene(self, fbgn: str, symbol: str) -> None:
        if fbgn in self.symbols:
            return
        self.symbols[fbgn] = symbol
        self.by_symbol[symbol] = fbgn
        self.by_folded_symbol.setdefault(symbol.casefold(), []).append(fbgn)

    def gene(self, query: str, fbgn: str, matched_by: str,
             source: str = "flybase_tables") -> ResolvedGene:
        return ResolvedGene(query, fbgn, self.symbols[fbgn], self.annotation_ids.get(fbgn),
                            matched_by, source)

    def candidates(self, fbgns: list[str], matched_by: str, text: str) -> list[Candidate]:
        return [Candidate(g, self.symbols[g], matched_by, text) for g in sorted(fbgns)]


def _rows(path: Path, columns: tuple[str, ...], prefix: str = "") -> Iterator[list[str]]:
    """Data rows of a FlyBase table, optionally only those starting with ``prefix``.

    Comment lines start with ``##``; the last one with tabs in it is the column
    header, which must be ``columns``.
    """
    header: tuple[str, ...] | None = None
    with reading(path), gzip.open(path, "rt", encoding="utf-8", newline="\n") as fh:
        for number, line in enumerate(fh, 1):
            if line.startswith("##"):
                if "\t" in line:
                    header = tuple(line[2:].rstrip("\n").split("\t"))
                continue
            if not line.startswith(prefix) or not line.strip():
                continue
            if header != columns:
                raise ReferenceError(f"{path.name}: expected the column header "
                                     f"{'##' + ' '.join(columns)!r}, found {header!r}")
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(columns):
                raise ReferenceError(
                    f"{path.name} line {number}: {len(fields)} fields, expected {len(columns)}")
            yield fields
    if header != columns:
        raise ReferenceError(f"{path.name}: column header not found")


def _release(path: Path) -> str | None:
    m = RELEASE_TAG.search(path.name)
    return m.group(0) if m else None


def load_tables(reference_dir: Path, release: str | None = None) -> FlyBaseTables:
    """Load the tables from ``reference_dir`` (via ``wingman.reference.flybase_tables``).

    Raises ``wingman.reference.ReferenceMissing`` if they are not there, and
    ``ReferenceError`` if the two files are of different releases, cannot be
    read, or are not in the expected format. Never downloads.
    """
    paths = flybase_tables(Path(reference_dir), release)
    annotation, synonym = paths["fbgn_annotation"], paths["fb_synonym"]
    if _release(annotation) != _release(synonym):
        raise ReferenceError(
            f"FlyBase tables are of different releases: {annotation.name}, {synonym.name}")
    tables = FlyBaseTables(release=_release(annotation))

    for symbol, organism, fbgn, old_fbgns, ann_id, old_ann_ids in _rows(
            annotation, ANNOTATION_COLUMNS):
        if organism != ORGANISM:
            continue
        tables._add_gene(fbgn, symbol)
        for old in filter(None, old_fbgns.split(",")):
            tables.by_secondary_fbgn.setdefault(old, []).append(fbgn)
        if ann_id:
            tables.annotation_ids[fbgn] = ann_id
            tables.by_annotation_id[ann_id] = fbgn
        for old in filter(None, old_ann_ids.split(",")):
            tables.by_secondary_annotation_id.setdefault(old, []).append(fbgn)

    # The synonym table has every object type and organism: about a million rows,
    # of which the D. mel genes are a few percent.
    for fbgn, organism, symbol, _, _, synonyms in _rows(synonym, SYNONYM_COLUMNS, "FBgn"):
        if organism != ORGANISM:
            continue
        tables._add_gene(fbgn, symbol)
        for text in filter(None, synonyms.split("|")):
            genes = tables.by_synonym.setdefault(text, [])
            if fbgn not in genes:
                genes.append(fbgn)
    return tables


def _decide(query: str, candidates: list[Candidate]) -> Candidate | None:
    """Step 4: the one case-exact synonym candidate, None if there are no candidates."""
    if not candidates:
        return None
    if len(candidates) == 1 and candidates[0].matched_by == "synonym":
        return candidates[0]
    raise AmbiguousSymbol(query, candidates)


def _from_tables(query: str, text: str, tables: FlyBaseTables) -> ResolvedGene | None:
    # 1. FBgn, current or secondary. One secondary ID can belong to several current genes.
    if m := FBGN.fullmatch(text):
        fbgn = "FBgn" + m.group(1)[4:]
        if fbgn in tables.symbols:
            return tables.gene(query, fbgn, "fbgn")
        if current := tables.by_secondary_fbgn.get(fbgn):
            if len(current) > 1:
                raise AmbiguousSymbol(query, tables.candidates(current, "secondary_fbgn", fbgn))
            return tables.gene(query, current[0], "secondary_fbgn")

    # 2. Current annotation ID.
    if fbgn := tables.by_annotation_id.get(text):
        return tables.gene(query, fbgn, "annotation_id")

    # 3. Current symbol, case-sensitive. It is checked before secondary annotation
    # IDs: a gene without a gene model can have another gene's old ID as its symbol.
    if fbgn := tables.by_symbol.get(text):
        return tables.gene(query, fbgn, "symbol")

    # 3b. Secondary annotation ID. One can belong to several current genes.
    if current := tables.by_secondary_annotation_id.get(text):
        if len(current) > 1:
            raise AmbiguousSymbol(
                query, tables.candidates(current, "secondary_annotation_id", text))
        return tables.gene(query, current[0], "annotation_id")

    # 4. Case-exact synonyms and case-insensitive symbols, one candidate per gene.
    by_synonym = tables.by_synonym.get(text, [])
    by_case = [g for g in tables.by_folded_symbol.get(text.casefold(), [])
               if g not in by_synonym]
    candidates = sorted(
        tables.candidates(by_synonym, "synonym", text)
        + [Candidate(g, tables.symbols[g], "symbol_case_insensitive", tables.symbols[g])
           for g in by_case],
        key=lambda c: c.fbgn,
    )
    chosen = _decide(query, candidates)
    return tables.gene(query, chosen.fbgn, "synonym") if chosen else None


def _from_alliance(query: str, text: str, tables: FlyBaseTables,
                   client: Client) -> ResolvedGene | None:
    """The same rule on Alliance search hits for D. melanogaster genes.

    The hits are a relevance-ranked sample (at most 50), not the whole synonym
    table, so the other meaning of a symbol may be missing from them. A gene
    whose symbol matches only case-insensitively is therefore never accepted,
    even when the query is also one of its synonyms.
    """
    fbgn_query = FBGN.fullmatch(text)
    wanted = "FBgn" + fbgn_query.group(1)[4:] if fbgn_query else None
    result = endpoints.alliance_search(client, wanted or text)  # an FBgn without "FB:"
    if not result.ok:
        return None
    hits: dict[str, tuple[str, list[str]]] = {}
    for hit in result.data.get("results") or []:
        m = ALLIANCE_GENE.fullmatch(str(hit.get("id") or ""))
        if m and hit.get("species") == SPECIES_NAME and hit.get("symbol"):
            hits.setdefault(m.group(1), (hit["symbol"], hit.get("synonyms") or []))

    def gene(fbgn: str, matched_by: str) -> ResolvedGene:
        return ResolvedGene(query, fbgn, hits[fbgn][0], tables.annotation_ids.get(fbgn),
                            matched_by, "alliance_search")

    if wanted is not None:  # an ID is matched as an ID or not at all
        return gene(wanted, "fbgn") if wanted in hits else None
    exact = [g for g, (symbol, _) in hits.items() if symbol == text]
    if len(exact) == 1:
        return gene(exact[0], "symbol")

    candidates = []
    for fbgn, (symbol, synonyms) in sorted(hits.items()):
        if symbol.casefold() == text.casefold():
            candidates.append(Candidate(fbgn, symbol, "symbol_case_insensitive", symbol))
        elif text in synonyms:
            candidates.append(Candidate(fbgn, symbol, "synonym", text))
    chosen = _decide(query, candidates)
    return gene(chosen.fbgn, "synonym") if chosen else None


def resolve(query: str, tables: FlyBaseTables, client: Client | None = None) -> ResolvedGene:
    """Apply the matching rule of stage 1.

    Raises ``AmbiguousSymbol`` (with candidates) or ``UnresolvedSymbol``. If the
    tables have no match at all and ``client`` is given, fall back to Alliance
    search (``endpoints.alliance_search``), keeping only D. melanogaster hits
    and applying the same case rules.

    Surrounding whitespace is ignored. A gene that the query matches both as a
    case-exact synonym and as a case-insensitive symbol (``CDK1`` for ``Cdk1``)
    is one candidate, of the synonym kind. A secondary FBgn or secondary
    annotation ID that belongs to several current genes is ambiguous.
    """
    text = query.strip()
    if text:
        gene = _from_tables(query, text, tables)
        if gene is None and client is not None:
            gene = _from_alliance(query, text, tables, client)
        if gene is not None:
            return gene
    raise UnresolvedSymbol(query)
