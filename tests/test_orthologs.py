"""Stage 2: orthologs from the recorded Alliance responses and from mock transports."""

import gzip

import httpx
import pytest

from orthology_file import write_orthology_file
from wingman import endpoints as ep
from wingman.http import CacheMiss, Client, HttpError, RateLimiter
from wingman.orthologs import fetch_orthologs, load_orthology_file, orthologs_from_file
from wingman.reference import ReferenceError, ReferenceMissing, orthology_file
from wingman.species import BY_TOKEN, ORTHOLOG_SPECIES

CDK1 = "FBgn0004106"
TIN = "FBgn0004110"
MT_COI = "FBgn0013674"
RPR = "FBgn0011706"

TAXON = {s.token: s.taxon for s in ORTHOLOG_SPECIES}
XLAEVIS = "NCBITaxon:8355"


def pairs(orthologs):
    return [(o.species.token, o.symbol) for o in orthologs]


def record(taxon, curie, symbol, best="Yes", reverse="Yes", matched=2, not_matched=7):
    """One ``results`` entry in the Alliance format."""
    return {"geneToGeneOrthologyGenerated": {
        "objectGene": {"primaryExternalId": curie, "taxon": {"curie": taxon},
                       "geneSymbol": {"displayText": symbol}},
        "isBestScore": {"name": best},
        "isBestScoreReverse": {"name": reverse},
        "confidence": {"name": "high"},
        "strictFilter": True,
        "moderateFilter": False,
        "predictionMethodsMatched": [{"name": f"m{i}"} for i in range(matched)],
        "predictionMethodsNotMatched": [{"name": f"n{i}"} for i in range(not_matched)],
        "predictionMethodsNotCalled": [{"name": "ZFIN"}],
    }}


def mock_client(tmp_path, pages, gene_status=200):
    """A client whose Alliance answers ``pages`` (page number -> body). Returns (client, calls)."""
    calls = []

    def handler(request):
        path = request.url.path
        if path.endswith("/releaseInfo"):
            return httpx.Response(200, json={"releaseVersion": "9.2.0"})
        calls.append(request)
        if path.endswith("/orthologs"):
            return httpx.Response(200, json=pages[int(request.url.params["page"])])
        if gene_status == 200:
            return httpx.Response(200, json={"gene": {"primaryExternalId": "FB:FBgn0000001"}})
        return httpx.Response(gene_status, json={"errors": "not found"})

    client = Client(tmp_path, transport=httpx.MockTransport(handler),
                    limiter=lambda _host: RateLimiter(1e9))
    return client, calls


# ------------------------------------------------------------------- recorded responses


def test_cdk1_has_one_best_ortholog_per_species(offline_client):
    found = fetch_orthologs(offline_client, CDK1)
    assert pairs(found) == [
        ("human", "CDK1"), ("mouse", "Cdk1"), ("rat", "Cdk1"), ("zebrafish", "cdk1"),
        ("xtropicalis", "cdk1"), ("worm", "cdk-1"), ("yeast", "CDC28")]
    assert [o.species for o in found] == list(ORTHOLOG_SPECIES)
    assert all(o.best and o.best_reverse and o.strict_filter for o in found)
    assert all(o.confidence == "high" and o.stringency_class == "strict" for o in found)


def test_fields_are_parsed(offline_client):
    by_token = {o.species.token: o for o in fetch_orthologs(offline_client, CDK1)}
    human = by_token["human"]
    assert human.gene_curie == "HGNC:1722"
    assert human.methods_matched == (
        "Ensembl Compara", "Hieranoid", "InParanoid", "OMA", "OrthoFinder", "OrthoInspector",
        "PANTHER", "PhylomeDB", "SonicParanoid")
    assert (human.method_count, human.methods_total) == (9, 9)  # NotCalled is not counted
    yeast = by_token["yeast"]
    assert yeast.gene_curie == "SGD:S000000364"
    assert (yeast.method_count, yeast.methods_total) == (5, 9)


def test_a_curie_is_accepted_in_place_of_an_fbgn(offline_client):
    assert fetch_orthologs(offline_client, f"FB:{CDK1}") == fetch_orthologs(offline_client, CDK1)


def test_tin_stringent_set(offline_client):
    found = fetch_orthologs(offline_client, TIN)
    assert pairs(found) == [
        ("human", "NKX2-2"),
        ("mouse", "Nkx2-3"), ("mouse", "Nkx2-5"), ("mouse", "Nkx2-6"),
        ("rat", "Nkx2-3"), ("rat", "Nkx2-5"), ("rat", "Nkx2-6"), ("rat", "Nkx2-8"),
        ("zebrafish", "nkx2-5"),
        ("xtropicalis", "nkx2-2"),
        ("worm", "ceh-27"), ("worm", "ceh-28")]
    human = found[0]
    assert (human.best, human.best_reverse, human.confidence) == (True, False, "moderate")
    assert (human.method_count, human.methods_total) == (3, 9)


def test_tin_all_adds_weaker_orthologs_in_rank_order(offline_client):
    found = fetch_orthologs(offline_client, TIN, stringency="all")
    assert len(found) == 69
    assert ("human", "NKX2-5") in pairs(found)
    assert ("yeast", "HMRA1") in pairs(found)
    assert {o.stringency_class for o in found} == {"strict", "none"}
    order = [s.token for s in ORTHOLOG_SPECIES]
    keys = [(order.index(o.species.token), not o.best, not o.best_reverse, -o.method_count,
             o.symbol) for o in found]
    assert keys == sorted(keys)
    humans = [o.symbol for o in found if o.species.token == "human"]
    assert humans[0] == "NKX2-2"  # the only best-score human gene
    assert humans[1:5] == ["NKX2-3", "NKX2-5", "NKX2-6", "NKX2-8"]  # best-reverse only


def test_best_only(offline_client):
    best = fetch_orthologs(offline_client, TIN, stringency="all", best_only=True)
    assert best and all(o.best for o in best)
    assert len(best) < 69
    assert ("human", "NKX2-5") not in pairs(best)
    # Two of the three yeast genes for mt:CoI are best-reverse only (5 and 4 methods).
    assert [o.symbol for o in fetch_orthologs(offline_client, MT_COI)
            if o.species.token == "yeast"] == ["COX1", "AI5_ALPHA", "AI4"]
    assert [o.symbol for o in fetch_orthologs(offline_client, MT_COI, best_only=True)
            if o.species.token == "yeast"] == ["COX1"]


def test_species_selection_filters_and_orders(offline_client):
    chosen = (BY_TOKEN["worm"], BY_TOKEN["human"])
    found = fetch_orthologs(offline_client, TIN, species=chosen)
    assert pairs(found) == [("worm", "ceh-27"), ("worm", "ceh-28"), ("human", "NKX2-2")]


def test_gene_without_orthologs_gives_an_empty_list(offline_client):
    assert fetch_orthologs(offline_client, RPR) == []
    assert fetch_orthologs(offline_client, RPR, stringency="all") == []
    # The empty answer was checked against the gene record.
    assert any(line.startswith(f"cache hit alliance.gene|FB:{RPR}")
               for line in offline_client.log)


def test_unknown_stringency_is_rejected_before_any_request(offline_client):
    with pytest.raises(ValueError, match="stringency"):
        fetch_orthologs(offline_client, CDK1, stringency="moderate")
    assert offline_client.log == []


def test_paging_on_real_pages(offline_client):
    """Cdk1's seven orthologs recorded in pages of three: pages count from 1, keep the
    single-page order, and a page past the end has no ``results`` key."""
    whole = ep.alliance_orthologs(offline_client, f"FB:{CDK1}").data
    pages = [ep.alliance_orthologs(offline_client, f"FB:{CDK1}", "stringent", page, 3).data
             for page in (1, 2, 3)]
    assert [(p["total"], p["returnedRecords"]) for p in pages] == [(7, 3), (7, 3), (7, 1)]
    paged = [r for p in pages for r in p["results"]]
    assert ([r["geneToGeneOrthologyGenerated"]["objectGene"]["primaryExternalId"] for r in paged]
            == [r["geneToGeneOrthologyGenerated"]["objectGene"]["primaryExternalId"]
                for r in whole["results"]])
    assert fetch_orthologs(offline_client, CDK1, page_size=3) == fetch_orthologs(
        offline_client, CDK1)
    with pytest.raises(CacheMiss):  # three pages were enough: a fourth was never requested
        ep.alliance_orthologs(offline_client, f"FB:{CDK1}", "stringent", 4, 3)


def test_unknown_gene_on_the_real_response(offline_client):
    """The Alliance answers an unknown gene's orthologs with 200 and total 0, like a gene
    that has none; only the gene record (HTTP 400) tells them apart."""
    orthologs = ep.alliance_orthologs(offline_client, "FB:FBgn9999999")
    assert orthologs.ok and orthologs.data["total"] == 0 and "results" not in orthologs.data
    gene = ep.alliance_gene(offline_client, "FB:FBgn9999999")
    assert (gene.ok, gene.reason) == (False, "http_400")
    with pytest.raises(ValueError, match="no gene FB:FBgn9999999"):
        fetch_orthologs(offline_client, "FBgn9999999")


# ---------------------------------------------------------------------- mock transports


def test_unknown_gene_raises(tmp_path):
    client, calls = mock_client(tmp_path, {1: {"total": 0, "returnedRecords": 0}},
                                gene_status=404)
    with pytest.raises(ValueError, match="FB:FBgn0000001"):
        fetch_orthologs(client, "FBgn0000001")
    assert [c.url.path for c in calls] == [
        "/api/gene/FB:FBgn0000001/orthologs", "/api/gene/FB:FBgn0000001"]


def test_request_parameters(tmp_path):
    client, calls = mock_client(tmp_path, {1: {"total": 0, "returnedRecords": 0}})
    assert fetch_orthologs(client, "FBgn0000001", stringency="all") == []
    assert dict(calls[0].url.params) == {
        "filter.stringency": "all", "limit": "1000", "page": "1"}


def test_pages_until_total_is_read(tmp_path):
    pages = {
        1: {"total": 3, "returnedRecords": 2, "results": [
            record(TAXON["mouse"], "MGI:2", "Bb"), record(TAXON["human"], "HGNC:1", "AA")]},
        2: {"total": 3, "returnedRecords": 1, "results": [
            record(TAXON["worm"], "WB:WBGene3", "cc-1")]},
    }
    client, calls = mock_client(tmp_path, pages)
    found = fetch_orthologs(client, "FBgn0000001")
    assert pairs(found) == [("human", "AA"), ("mouse", "Bb"), ("worm", "cc-1")]
    assert [c.url.params["page"] for c in calls] == ["1", "2"]  # and no gene check


def test_an_empty_page_before_total_is_an_error(tmp_path):
    pages = {
        1: {"total": 3, "returnedRecords": 2, "results": [
            record(TAXON["mouse"], "MGI:2", "Bb"), record(TAXON["human"], "HGNC:1", "AA")]},
        2: {"total": 3, "returnedRecords": 0},
    }
    client, _ = mock_client(tmp_path, pages)
    with pytest.raises(HttpError, match="2 of 3"):
        fetch_orthologs(client, "FBgn0000001")


def test_other_taxa_are_dropped_and_ties_are_ordered(tmp_path):
    results = [
        record(XLAEVIS, "Xenbase:XB-GENE-1", "gene.L"),
        record("NCBITaxon:4896", "PomBase:SPAC1", "pombe1"),
        record(TAXON["human"], "HGNC:4", "D", best="No", reverse="No", matched=9),
        record(TAXON["human"], "HGNC:3", "C", best="No", reverse="Yes", matched=1),
        record(TAXON["human"], "HGNC:2", "B", matched=2),
        record(TAXON["human"], "HGNC:1", "A", matched=2),
        record(TAXON["human"], "HGNC:5", "E", matched=5),
        record(TAXON["human"], "HGNC:5", "E", matched=5),  # a repeated record is kept once
    ]
    client, calls = mock_client(tmp_path, {1: {"total": 8, "returnedRecords": 8,
                                               "results": results}})
    found = fetch_orthologs(client, "FBgn0000001")
    assert pairs(found) == [("human", s) for s in "EABCD"]
    # Everything filtered out is still a non-empty Alliance answer: no gene check needed.
    assert fetch_orthologs(client, "FBgn0000001", species=(BY_TOKEN["yeast"],)) == []
    assert all(c.url.path.endswith("/orthologs") for c in calls)


def test_missing_optional_fields(tmp_path):
    bare = {"geneToGeneOrthologyGenerated": {
        "objectGene": {"primaryExternalId": "HGNC:1", "taxon": {"curie": TAXON["human"]},
                       "geneSymbol": {"displayText": "A"}}}}
    client, _ = mock_client(tmp_path, {1: {"total": 1, "returnedRecords": 1, "results": [bare]}})
    (o,) = fetch_orthologs(client, "FBgn0000001")
    assert (o.best, o.best_reverse, o.confidence, o.stringency_class) == (
        False, False, None, "none")
    assert (o.methods_matched, o.methods_total) == ((), 0)


# ---------------------------------------------------------------- bulk orthology file


def test_file_gives_the_same_orthologs_as_the_api(tmp_path, offline_client):
    """Same genes, order, scores and method counts as the recorded stringent response."""
    bulk = load_orthology_file(write_orthology_file(tmp_path))
    assert (bulk.release, bulk.generated) == ("9.0.0", "2026-04-05 03:33")
    from_file = orthologs_from_file(bulk, CDK1)
    from_api = fetch_orthologs(offline_client, CDK1)
    assert pairs(from_file) == pairs(from_api)
    for ours, theirs in zip(from_file, from_api, strict=True):
        assert (ours.gene_curie, ours.best, ours.best_reverse, ours.methods_matched,
                ours.methods_total, ours.strict_filter) == (
            theirs.gene_curie, theirs.best, theirs.best_reverse, theirs.methods_matched,
            theirs.methods_total, theirs.strict_filter)
        assert ours.confidence is None  # the file has no confidence column


def test_file_selection_and_order(tmp_path):
    bulk = load_orthology_file(write_orthology_file(tmp_path))
    assert "xlaevis" not in {o.species.token for o in orthologs_from_file(bulk, CDK1)}
    assert orthologs_from_file(bulk, f"FB:{CDK1}", species=[BY_TOKEN["yeast"]])[0].symbol == "CDC28"
    assert [o.symbol for o in orthologs_from_file(bulk, "FBgn0099999")] == ["Ccc", "Aaa", "Bbb"]
    assert [o.symbol for o in orthologs_from_file(bulk, "FBgn0099999", best_only=True)] == [
        "Ccc", "Aaa"]
    assert orthologs_from_file(bulk, "FBgn0011706") == []  # not in the file: no orthologs
    # Only rows whose first gene is the fly gene are read; the reverse rows are not.
    assert set(bulk.by_gene) == {f"FB:{CDK1}", "FB:FBgn0099999"}


def test_file_format_is_checked(tmp_path):
    with pytest.raises(ReferenceError, match="orthology filter"):
        load_orthology_file(write_orthology_file(tmp_path, filter_name="All"))
    with pytest.raises(ReferenceError, match="column line"):
        load_orthology_file(write_orthology_file(tmp_path, columns=("Gene1ID", "Gene2ID")))
    short = tmp_path / "ORTHOLOGY-ALLIANCE_COMBINED_1.tsv.gz"
    good = gzip.decompress(write_orthology_file(tmp_path).read_bytes()).decode()
    short.write_bytes(gzip.compress((good + "FB:FBgn1\tx\n").encode()))
    with pytest.raises(ReferenceError, match="has 2 fields"):
        load_orthology_file(short)


def test_orthology_file_is_located_or_reported_missing(tmp_path):
    with pytest.raises(ReferenceMissing, match="--orthology"):
        orthology_file(tmp_path)
    path = write_orthology_file(tmp_path)
    assert orthology_file(tmp_path) == path
