"""Stage 1: the matching rule on synthetic tables, the real tables, and the Alliance fallback."""

import functools
import gzip
from pathlib import Path

import pytest

from conftest import FLYBASE_RELEASE
from wingman.http import CacheMiss
from wingman.models import AmbiguousSymbol, UnresolvedSymbol
from wingman.reference import ReferenceError, ReferenceMissing
from wingman.resolve import FlyBaseTables, load_tables, resolve

DATA = Path(__file__).parent.parent / "data"


@pytest.fixture
def tables(flybase_dir):
    return load_tables(flybase_dir, FLYBASE_RELEASE)


def ambiguous(query, tables, client=None):
    with pytest.raises(AmbiguousSymbol) as info:
        resolve(query, tables, client)
    assert info.value.query == query
    return [(c.fbgn, c.symbol, c.matched_by, c.matched_text) for c in info.value.candidates]


# ------------------------------------------------------------------------- loading


def test_load_keeps_only_dmel_genes(tables):
    assert tables.release == FLYBASE_RELEASE
    assert len(tables.symbols) == 12
    assert all(fbgn.startswith("FBgn") for fbgn in tables.symbols)
    assert "Hsap\\CDK1" not in tables.by_symbol
    assert "tin[1]" not in tables.by_symbol
    assert "onlyInHuman" not in tables.by_synonym
    assert "onlyAnAllele" not in tables.by_synonym
    assert tables.by_synonym["NK-4"] == ["FBgn0004110"]


def test_load_without_release_takes_the_newest(flybase_dir):
    assert load_tables(flybase_dir).release == FLYBASE_RELEASE


def test_load_missing_tables(tmp_path, flybase_dir):
    with pytest.raises(ReferenceMissing, match="download_reference.py"):
        load_tables(tmp_path / "empty")
    with pytest.raises(ReferenceMissing, match="--release fb_2025_01"):
        load_tables(flybase_dir, "fb_2025_01")


def test_load_rejects_mixed_releases(flybase_dir):
    (flybase_dir / f"fb_synonym_{FLYBASE_RELEASE}.tsv.gz").rename(
        flybase_dir / "fb_synonym_fb_2026_04.tsv.gz")
    with pytest.raises(ReferenceError, match="different releases"):
        load_tables(flybase_dir)


@pytest.mark.parametrize("content", [
    "## no column header\nCdk1\tDmel\tFBgn0004106\t\tCG5363\t\n",
    "##symbol\torganism\tFBgn\tsecondary\tannotation\tother\nCdk1\tDmel\tFBgn0004106\t\tCG5363\t\n",
    "",
])
def test_load_rejects_an_unexpected_format(flybase_dir, content):
    path = flybase_dir / f"fbgn_annotation_ID_{FLYBASE_RELEASE}.tsv.gz"
    path.write_bytes(gzip.compress(content.encode()))
    with pytest.raises(ReferenceError, match="column header"):
        load_tables(flybase_dir)


def test_load_rejects_a_short_row(flybase_dir):
    path = flybase_dir / f"fbgn_annotation_ID_{FLYBASE_RELEASE}.tsv.gz"
    text = gzip.decompress(path.read_bytes()).decode() + "broken\tDmel\tFBgn0099999\n"
    path.write_bytes(gzip.compress(text.encode()))
    with pytest.raises(ReferenceError, match="3 fields, expected 6"):
        load_tables(flybase_dir)


# ------------------------------------------------------------------- matching rule


@pytest.mark.parametrize(("query", "fbgn", "symbol", "annotation_id", "matched_by"), [
    # 1. FBgn, current and secondary
    ("FBgn0004106", "FBgn0004106", "Cdk1", "CG5363", "fbgn"),
    ("FB:FBgn0004106", "FBgn0004106", "Cdk1", "CG5363", "fbgn"),
    ("fbgn0004106", "FBgn0004106", "Cdk1", "CG5363", "fbgn"),
    ("FBgn0003907", "FBgn0003907", "tyl", None, "fbgn"),
    ("FBgn0002850", "FBgn0004110", "tin", "CG7895", "secondary_fbgn"),
    # 2. annotation ID, current and secondary
    ("CG5363", "FBgn0004106", "Cdk1", "CG5363", "annotation_id"),
    ("CG13505", "FBgn0000008", "a", "CG6741", "annotation_id"),
    # 3. current symbol, case-sensitive
    ("Cdk1", "FBgn0004106", "Cdk1", "CG5363", "symbol"),
    ("tin", "FBgn0004110", "tin", "CG7895", "symbol"),
    ("mt:CoI", "FBgn0013674", "mt:CoI", "CG34067", "symbol"),
    ("dl", "FBgn0260632", "dl", "CG6667", "symbol"),
    ("Delta", "FBgn0000463", "Delta", "CG3619", "symbol"),
    ("hry", "FBgn0001168", "hry", "CG6494", "symbol"),
    ("H", "FBgn0001169", "H", "CG5460", "symbol"),  # also a synonym of hry
    ("a", "FBgn0000008", "a", "CG6741", "symbol"),
    # 4. exactly one candidate, a case-exact synonym
    ("NK-4", "FBgn0004110", "tin", "CG7895", "synonym"),
    ("hairy", "FBgn0001168", "hry", "CG6494", "synonym"),
    ("l(1)10Cb", "FBgn0003907", "tyl", None, "synonym"),
    ("CDK1", "FBgn0004106", "Cdk1", "CG5363", "synonym"),  # synonym and symbol of one gene
])
def test_resolve(tables, query, fbgn, symbol, annotation_id, matched_by):
    gene = resolve(query, tables)
    assert (gene.query, gene.fbgn, gene.symbol, gene.annotation_id, gene.matched_by) == (
        query, fbgn, symbol, annotation_id, matched_by)
    assert gene.source == "flybase_tables"
    assert gene.curie == f"FB:{fbgn}"


def test_whitespace_is_ignored_but_the_query_is_kept(tables):
    gene = resolve("  tin\n", tables)
    assert (gene.query, gene.fbgn) == ("  tin\n", "FBgn0004110")


def test_synonym_against_case_insensitive_symbol(tables):
    assert ambiguous("Dl", tables) == [
        ("FBgn0000463", "Delta", "synonym", "Dl"),
        ("FBgn0260632", "dl", "synonym", "Dl"),
    ]
    assert ambiguous("h", tables) == [
        ("FBgn0001168", "hry", "synonym", "h"),
        ("FBgn0001169", "H", "synonym", "h"),
    ]
    # DELTA is no gene's synonym here; "delta" is, so only the symbol differs in case
    assert ambiguous("DELTA", tables) == [
        ("FBgn0000463", "Delta", "symbol_case_insensitive", "Delta")]


def test_a_lone_case_insensitive_symbol_match_is_not_accepted(tables):
    assert ambiguous("TIN", tables) == [("FBgn0004110", "tin", "symbol_case_insensitive", "tin")]
    assert ambiguous("MT:COI", tables) == [
        ("FBgn0013674", "mt:CoI", "symbol_case_insensitive", "mt:CoI")]


def test_synonym_and_other_genes_symbol(tables):
    # ADH is a synonym of Adh; Adhr has no synonym of that spelling
    assert resolve("ADH", tables).fbgn == "FBgn0000055"
    assert ambiguous("adhr", tables) == [
        ("FBgn0000056", "Adhr", "symbol_case_insensitive", "Adhr")]


def test_synonym_of_two_genes(tables):
    assert ambiguous("cdc2", tables) == [
        ("FBgn0001086", "fzy", "synonym", "cdc2"),
        ("FBgn0004106", "Cdk1", "synonym", "cdc2"),
    ]


def test_shared_secondary_ids_are_ambiguous(tables):
    assert ambiguous("FBgn0052954", tables) == [
        ("FBgn0000055", "Adh", "secondary_fbgn", "FBgn0052954"),
        ("FBgn0000056", "Adhr", "secondary_fbgn", "FBgn0052954"),
    ]
    assert ambiguous("CG32954", tables) == [
        ("FBgn0000055", "Adh", "secondary_annotation_id", "CG32954"),
        ("FBgn0000056", "Adhr", "secondary_annotation_id", "CG32954"),
    ]


@pytest.mark.parametrize("query", [
    "nosuchgene", "", "   ", "FBgn9999999", "CG99999",
    "onlyInHuman", "Hsap\\CDK1", "rpr",  # other organisms
    "onlyAnAllele", "tin[1]",  # not genes
    "Tinman", "Cyclin-dependent kinase 1",  # full names are not searched
    "cg5363",  # annotation IDs are case-sensitive
])
def test_unresolved(tables, query):
    with pytest.raises(UnresolvedSymbol) as info:
        resolve(query, tables)
    assert info.value.query == query
    assert repr(query) in str(info.value)


def test_ambiguous_message_lists_the_candidates(tables):
    with pytest.raises(AmbiguousSymbol, match=r"Delta \(FBgn0000463\), dl \(FBgn0260632\)"):
        resolve("Dl", tables)


# ----------------------------------------------------------------- the real tables


@functools.cache
def real_tables() -> FlyBaseTables:
    """The tables in ``data/``. A missing release raises ``ReferenceMissing`` in the test."""
    return load_tables(DATA, FLYBASE_RELEASE)


@pytest.mark.parametrize(("query", "fbgn", "symbol", "matched_by"), [
    ("Cdk1", "FBgn0004106", "Cdk1", "symbol"),
    ("tin", "FBgn0004110", "tin", "symbol"),
    ("mt:CoI", "FBgn0013674", "mt:CoI", "symbol"),
    ("rpr", "FBgn0011706", "rpr", "symbol"),
    ("CG5363", "FBgn0004106", "Cdk1", "annotation_id"),
    ("FBgn0004106", "FBgn0004106", "Cdk1", "fbgn"),
    ("FBgn0002850", "FBgn0004110", "tin", "secondary_fbgn"),
    ("dl", "FBgn0260632", "dl", "symbol"),
    ("H", "FBgn0001169", "H", "symbol"),
    ("hairy", "FBgn0001168", "hry", "synonym"),
])
def test_real_tables_resolve(query, fbgn, symbol, matched_by):
    gene = resolve(query, real_tables())
    assert (gene.fbgn, gene.symbol, gene.matched_by) == (fbgn, symbol, matched_by)
    assert gene.source == "flybase_tables"


def test_real_tables_ambiguous():
    assert [c[:2] for c in ambiguous("Dl", real_tables())] == [
        ("FBgn0000463", "Delta"), ("FBgn0260632", "dl")]
    assert [c[:2] for c in ambiguous("h", real_tables())] == [
        ("FBgn0001168", "hry"), ("FBgn0001169", "H")]


def test_real_tables_shape():
    tables = real_tables()
    assert tables.release == FLYBASE_RELEASE
    assert len(tables.annotation_ids) > 17_000  # genes with a gene model
    assert len(tables.symbols) > 30_000  # every D. mel gene
    assert set(tables.annotation_ids) <= set(tables.symbols)
    folded = {s.casefold() for s in tables.by_symbol}
    assert len(folded) == len(tables.by_symbol)  # no case collisions among current symbols


# ----------------------------------------------------------- Alliance search fallback


@pytest.mark.parametrize(("query", "fbgn"), [
    ("Cdk1", "FBgn0004106"),  # human, mouse, and rat genes share the symbol
    ("tin", "FBgn0004110"),  # zebrafish has a tin; tinc and Tina-1 are other fly genes
    ("mt:CoI", "FBgn0013674"),
    ("rpr", "FBgn0011706"),
])
def test_alliance_fallback(offline_client, query, fbgn):
    gene = resolve(query, FlyBaseTables(), offline_client)
    assert (gene.query, gene.fbgn, gene.symbol, gene.matched_by) == (query, fbgn, query, "symbol")
    assert gene.source == "alliance_search"
    assert gene.annotation_id is None  # not in the (empty) annotation table


def test_alliance_fallback_takes_the_annotation_id_from_the_tables(offline_client, tables):
    del tables.by_symbol["Cdk1"]  # as if the symbol were newer than the tables
    del tables.by_synonym["Cdk1"]
    del tables.by_folded_symbol["cdk1"]
    gene = resolve("Cdk1", tables, offline_client)
    assert (gene.fbgn, gene.annotation_id, gene.source) == (
        "FBgn0004106", "CG5363", "alliance_search")


def test_alliance_fallback_ambiguous(offline_client):
    # Delta is not among the 50 hits for "Dl", so dl is the only candidate: still not accepted
    assert ambiguous("Dl", FlyBaseTables(), offline_client) == [
        ("FBgn0260632", "dl", "symbol_case_insensitive", "dl")]
    assert ambiguous("h", FlyBaseTables(), offline_client) == [
        ("FBgn0001168", "hry", "synonym", "h"),
        ("FBgn0001169", "H", "symbol_case_insensitive", "H"),
    ]


def test_alliance_fallback_only_when_the_tables_have_nothing(offline_client, tables):
    # None of these searches is recorded: a request would raise CacheMiss.
    assert resolve("NK-4", tables, offline_client).fbgn == "FBgn0004110"
    assert ambiguous("cdc2", tables, offline_client)
    with pytest.raises(CacheMiss):
        resolve("nosuchgene", tables, offline_client)


def test_alliance_fallback_for_an_fbgn(offline_client, tables):
    """A real search by FBgn: one hit, matched by its ID."""
    gene = resolve("FBgn0004106", FlyBaseTables(), offline_client)
    assert (gene.fbgn, gene.symbol, gene.matched_by, gene.source) == (
        "FBgn0004106", "Cdk1", "fbgn", "alliance_search")
    assert gene.annotation_id is None
    del tables.symbols["FBgn0004106"]  # as if the gene were newer than the tables
    prefixed = resolve("FB:FBgn0004106", tables, offline_client)
    assert (prefixed.fbgn, prefixed.matched_by, prefixed.annotation_id) == (
        "FBgn0004106", "fbgn", "CG5363")


@pytest.mark.parametrize("query", ["notagene123", "FBgn9999999"])
def test_alliance_fallback_finds_nothing(offline_client, query):
    """Real searches without a hit: the query is unresolved, not an error."""
    with pytest.raises(UnresolvedSymbol):
        resolve(query, FlyBaseTables(), offline_client)


def test_no_client_means_no_fallback():
    with pytest.raises(UnresolvedSymbol):
        resolve("Cdk1", FlyBaseTables())


def test_real_tables_current_symbol_beats_secondary_annotation_id():
    """``CG15281`` is the symbol of one gene and an old annotation ID of another."""
    gene = resolve("CG15281", real_tables())
    assert (gene.fbgn, gene.symbol, gene.matched_by) == ("FBgn0028536", "CG15281", "symbol")
