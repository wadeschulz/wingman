"""Stage 3: ID mapping from the recorded responses and from mock transports."""

import json

import httpx
import pytest

from wingman import endpoints as ep
from wingman.http import Client, RateLimiter
from wingman.idmap import is_primary_region, map_orthologs, reference_mapping
from wingman.models import REFERENCE_ROUTE, ROUTES, Ortholog, ResolvedGene
from wingman.orthologs import fetch_orthologs
from wingman.species import ALL_SPECIES, BY_TOKEN, FLY

CDK1 = "FBgn0004106"
TIN = "FBgn0004110"
MT_COI = "FBgn0013674"
ENDOS = "FBgn0061515"

HUMAN = BY_TOKEN["human"]
RAT = BY_TOKEN["rat"]
YEAST = BY_TOKEN["yeast"]


def ortholog(species, curie, symbol="g"):
    return Ortholog(species, curie, symbol, True, True, "high", True, False, ("OMA",), 1)


def by_symbol(mappings):
    return {(m.species.token, m.symbol): m for m in mappings}


def gene(species_name, region="1"):
    """The parts of an Ensembl lookup record that mapping reads."""
    return {"species": species_name, "seq_region_name": region, "object_type": "Gene"}


def mock_client(tmp_path, *, alliance=None, ensembl=None, xrefs=None):
    """A client over made-up services. Returns (client, calls).

    ``alliance``: CURIE -> list of referencedCurie strings (a missing CURIE is a 404).
    ``ensembl``: gene ID -> lookup record (a missing ID comes back as null).
    ``xrefs``: "species/id" -> /xrefs/symbol body.
    """
    alliance, ensembl, xrefs = alliance or {}, ensembl or {}, xrefs or {}
    calls = []

    def handler(request):
        path = request.url.path
        if path.endswith("/releaseInfo"):
            return httpx.Response(200, json={"releaseVersion": "9.2.0"})
        if path.endswith("/info/data"):
            return httpx.Response(200, json={"releases": [116]})
        if path.endswith("/info/eg_version"):
            return httpx.Response(200, json={"version": 63})
        if path.endswith("/lookup/id"):
            ids = json.loads(request.content)["ids"]
            calls.append(("lookup", tuple(ids)))
            return httpx.Response(200, json={i: ensembl.get(i) for i in ids})
        if "/xrefs/symbol/" in path:
            key = path.split("/xrefs/symbol/", 1)[1]
            calls.append(("xref", key))
            return httpx.Response(200, json=xrefs.get(key, []))
        curie = path.rsplit("/", 1)[1]
        calls.append(("gene", curie))
        if curie not in alliance:
            return httpx.Response(404, json={"errors": "not found"})
        refs = [{"referencedCurie": c} for c in alliance[curie]]
        return httpx.Response(200, json={"gene": {"crossReferences": refs}})

    client = Client(tmp_path, transport=httpx.MockTransport(handler),
                    limiter=lambda _host: RateLimiter(1e9))
    return client, calls


# ------------------------------------------------------------------- recorded responses


def test_cdk1_maps_one_gene_per_species(offline_client):
    mappings = map_orthologs(offline_client, fetch_orthologs(offline_client, CDK1))
    assert [(m.species.token, m.route, m.source_gene_id, m.ncbi_gene_id) for m in mappings] == [
        ("human", "alliance_xref", "ENSG00000170312", "983"),
        ("mouse", "alliance_xref", "ENSMUSG00000019942", "12534"),
        ("rat", "alliance_xref", "ENSRNOG00000000632", "54237"),
        ("zebrafish", "alliance_xref", "ENSDARG00000087554", "80973"),
        ("xtropicalis", "alliance_xref", "ENSXETG00000003123", "394503"),
        ("worm", "alliance_xref", "WBGene00000405", "176374"),
        ("yeast", "ensembl_xref", "YBR160W", "852457"),
    ]
    assert all(m.source == "ensembl" and m.reason is None for m in mappings)
    assert all(m.other_candidates == () for m in mappings)  # strain genes are not candidates
    assert [m.notes for m in mappings[:6]] == [()] * 6
    (note,) = mappings[6].notes
    assert note.startswith("alliance_xref: no ENSEMBL cross-reference")


def test_output_follows_input_order_and_carries_identity(offline_client):
    orthologs = fetch_orthologs(offline_client, CDK1)[::-1]
    mappings = map_orthologs(offline_client, orthologs)
    assert [(m.species, m.gene_curie, m.symbol) for m in mappings] == [
        (o.species, o.gene_curie, o.symbol) for o in orthologs]


def test_tin_stringent_maps_every_gene_through_alliance(offline_client):
    mappings = map_orthologs(offline_client, fetch_orthologs(offline_client, TIN))
    assert len(mappings) == 12
    assert {m.route for m in mappings} == {"alliance_xref"}
    found = by_symbol(mappings)
    assert found["rat", "Nkx2-5"].source_gene_id == "ENSRNOG00000020747"
    assert found["worm", "ceh-27"].source_gene_id == "WBGene00000449"
    assert all(m.other_candidates == () and m.notes == () for m in mappings)


def test_retired_cross_reference_is_noted_and_the_current_gene_is_used(offline_client):
    orthologs = fetch_orthologs(offline_client, TIN, stringency="all")
    found = by_symbol(map_orthologs(offline_client, orthologs))
    nkx32 = found["rat", "Nkx3-2"]
    assert (nkx32.route, nkx32.source_gene_id) == ("alliance_xref", "ENSRNOG00000076257")
    assert nkx32.notes == (
        "alliance_xref: ENSRNOG00000060782 is not in Ensembl (not_returned)",)
    nkx12 = found["rat", "Nkx1-2"]
    assert (nkx12.route, nkx12.source_gene_id) == ("alliance_xref", "ENSRNOG00000071386")
    assert "ENSRNOG00000017006" in nkx12.notes[0]


def test_tin_all_routes(offline_client):
    orthologs = fetch_orthologs(offline_client, TIN, stringency="all")
    mappings = map_orthologs(offline_client, orthologs)
    assert len(mappings) == 69
    found = by_symbol(mappings)
    off_route = {key: m.route for key, m in found.items() if m.route != "alliance_xref"}
    assert off_route == {("yeast", "HMRA1"): "ensembl_xref",
                         ("xtropicalis", "LOC100485697"): "ncbi"}
    assert found["yeast", "HMRA1"].source_gene_id == "YCR097W"
    # No ENSEMBL cross-reference and nothing from /xrefs/symbol: the NCBI route takes it.
    loc = found["xtropicalis", "LOC100485697"]
    assert (loc.source, loc.source_gene_id, loc.ncbi_gene_id) == (
        "ncbi", "100485697", "100485697")
    assert [n.split(":")[0] for n in loc.notes] == ["alliance_xref", "ensembl_xref"]
    assert "returned no gene" in loc.notes[1]
    assert found["human", "NKX2-5"].source_gene_id == "ENSG00000183072"


def test_mitochondrial_orthologs_and_a_record_without_ncbi_gene(offline_client):
    found = by_symbol(map_orthologs(offline_client, fetch_orthologs(offline_client, MT_COI)))
    assert {key: (m.route, m.source_gene_id) for key, m in found.items()} == {
        ("human", "MT-CO1"): ("alliance_xref", "ENSG00000198804"),
        ("mouse", "mt-Co1"): ("alliance_xref", "ENSMUSG00000064351"),
        ("rat", "Mt-co1"): ("alliance_xref", "ENSRNOG00000034234"),
        ("zebrafish", "mt-co1"): ("alliance_xref", "ENSDARG00000063905"),
        ("yeast", "COX1"): ("ensembl_xref", "Q0045"),
        ("yeast", "AI4"): ("ensembl_xref", "Q0065"),
        ("yeast", "AI5_ALPHA"): ("ensembl_xref", "Q0070"),
    }
    assert found["zebrafish", "mt-co1"].ncbi_gene_id is None
    assert found["human", "MT-CO1"].ncbi_gene_id == "4512"


def test_ncbi_route_alone(offline_client):
    orthologs = fetch_orthologs(offline_client, CDK1)
    mappings = map_orthologs(offline_client, orthologs, routes=("ncbi",))
    assert all((m.route, m.source) == ("ncbi", "ncbi") for m in mappings)
    assert all(m.source_gene_id == m.ncbi_gene_id for m in mappings)
    assert by_symbol(mappings)["yeast", "CDC28"].source_gene_id == "852457"
    # The Ensembl services were not asked anything.
    assert not any("ensembl." in line for line in offline_client.log)


def test_ncbi_route_alone_misses_without_a_cross_reference(offline_client):
    zebrafish = [o for o in fetch_orthologs(offline_client, MT_COI)
                 if o.species.token == "zebrafish"]
    (m,) = map_orthologs(offline_client, zebrafish, routes=("ncbi",))
    assert (m.route, m.source, m.source_gene_id, m.reason) == (None, None, None, "no_route")
    assert m.notes == (
        "ncbi: no NCBI_Gene cross-reference on the Alliance record of ZFIN:ZDB-GENE-011205-14",)


def test_ensembl_xref_route_alone(offline_client):
    orthologs = fetch_orthologs(offline_client, CDK1, species=(YEAST,))
    (m,) = map_orthologs(offline_client, orthologs, routes=("ensembl_xref",))
    assert (m.route, m.source, m.source_gene_id, m.ncbi_gene_id, m.notes) == (
        "ensembl_xref", "ensembl", "YBR160W", "852457", ())


def test_alliance_route_alone_leaves_yeast_unmapped(offline_client):
    orthologs = fetch_orthologs(offline_client, CDK1, species=(YEAST,))
    (m,) = map_orthologs(offline_client, orthologs, routes=("alliance_xref",))
    assert (m.route, m.reason, m.ncbi_gene_id) == (None, "no_route", "852457")
    assert len(m.notes) == 1


def test_empty_input_makes_no_request(offline_client):
    assert map_orthologs(offline_client, []) == []
    assert offline_client.log == []


def test_unknown_route_is_rejected(offline_client):
    with pytest.raises(ValueError, match="entrez"):
        map_orthologs(offline_client, [], routes=("alliance_xref", "entrez"))


def test_reference_mapping():
    resolved = ResolvedGene("cdk1", CDK1, "Cdk1", "CG5363", "symbol")
    m = reference_mapping(resolved)
    assert (m.species, m.gene_curie, m.symbol) == (FLY, f"FB:{CDK1}", "Cdk1")
    assert (m.route, m.source, m.source_gene_id) == (REFERENCE_ROUTE, "ensembl", CDK1)
    assert (m.reason, m.notes, m.other_candidates, m.ncbi_gene_id) == (None, (), (), None)


def test_every_recorded_same_species_gene_is_on_a_primary_region(offline_client):
    orthologs = (fetch_orthologs(offline_client, TIN, stringency="all")
                 + fetch_orthologs(offline_client, MT_COI))
    assert all("primary chromosome" not in note
               for m in map_orthologs(offline_client, orthologs) for note in m.notes)


def test_primary_chromosome_tie_break_on_real_records(offline_client):
    """Human HLA-A: /xrefs/symbol gives the gene on chromosome 6 and seven copies on
    MHC haplotype regions."""
    hla = ortholog(HUMAN, "HGNC:4931", "HLA-A")
    (m,) = map_orthologs(offline_client, [hla], ("ensembl_xref",))
    assert (m.route, m.source_gene_id) == ("ensembl_xref", "ENSG00000206503")
    assert len(m.other_candidates) == 7 and m.ncbi_gene_id == "3105"
    assert m.notes == ((
        "ensembl_xref: 8 homo_sapiens genes; took ENSG00000206503 (the only one on a "
        f"primary chromosome), not {', '.join(m.other_candidates)}"),)
    regions = {g: r.data["seq_region_name"]
               for g, r in ep.ensembl_lookup(offline_client, [m.source_gene_id,
                                                              *m.other_candidates]).items()}
    assert regions.pop("ENSG00000206503") == "6"
    assert all(name.startswith("HSCHR6_MHC_") for name in regions.values())
    assert not any(is_primary_region(HUMAN, name) for name in regions.values())
    # By the default routes the Alliance record names the chromosome 6 gene alone.
    (default,) = map_orthologs(offline_client, [hla])
    assert (default.route, default.source_gene_id, default.other_candidates) == (
        "alliance_xref", "ENSG00000206503", ())


def test_two_cross_references_on_primary_chromosomes_on_real_records(offline_client):
    """Rat Arpp19 has two current Ensembl genes; a second RGD gene shares the first."""
    mappings = by_symbol(map_orthologs(offline_client, fetch_orthologs(offline_client, ENDOS)))
    arpp19, loc = mappings["rat", "Arpp19"], mappings["rat", "LOC100360828"]
    assert (arpp19.source_gene_id, arpp19.other_candidates) == (
        "ENSRNOG00000023086", ("ENSRNOG00000063103",))
    assert arpp19.notes == ((
        "alliance_xref: 2 rattus_norvegicus genes; took ENSRNOG00000023086 (the lowest ID "
        "of 2 on primary chromosomes), not ENSRNOG00000063103"),)
    assert (loc.gene_curie, loc.source_gene_id, loc.other_candidates) == (
        "RGD:2321330", "ENSRNOG00000023086", ())


# ---------------------------------------------------------------------- mock transports


@pytest.mark.parametrize("region", [
    "1", "22", "25", "X", "Y", "W", "Z", "2L", "3R", "4", "I", "IV", "XVI", "MT"])
def test_primary_regions(region):
    assert is_primary_region(HUMAN, region)


@pytest.mark.parametrize("region", [
    "CHR_HSCHR6_MHC_COX_CTG1", "HG2365_PATCH", "KI270728.1", "GL000195.1", "JACYVU010000493.1",
    "Mito", "MtDNA", "mitochondrion_genome", "Un", ""])
def test_non_primary_regions(region):
    assert not is_primary_region(HUMAN, region)


def test_each_species_mitochondrial_region_is_primary():
    assert all(is_primary_region(s, s.mito_region) for s in ALL_SPECIES)


def test_lookups_are_batched_across_orthologs(tmp_path):
    client, calls = mock_client(
        tmp_path,
        alliance={"HGNC:1": ["ENSEMBL:ENSG01", "ENSEMBL:ENSG01", "NCBI_Gene:11"],
                  "RGD:2": ["ENSEMBL:ENSRNOG02", "ENSEMBL:ENSRNOG92", "NCBI_Gene:22"]},
        ensembl={"ENSG01": gene("homo_sapiens"), "ENSRNOG02": gene("rattus_norvegicus", "20"),
                 "ENSRNOG92": gene("rattus_norvegicus_wkybbb", "20")})
    mappings = map_orthologs(client, [ortholog(HUMAN, "HGNC:1"), ortholog(RAT, "RGD:2")])
    assert [m.source_gene_id for m in mappings] == ["ENSG01", "ENSRNOG02"]
    assert [m.other_candidates for m in mappings] == [(), ()]
    assert [c for c in calls if c[0] == "lookup"] == [
        ("lookup", ("ENSG01", "ENSRNOG02", "ENSRNOG92"))]
    assert not [c for c in calls if c[0] == "xref"]


def test_primary_chromosome_wins_over_a_lower_id(tmp_path):
    client, _ = mock_client(
        tmp_path,
        alliance={"HGNC:1": ["ENSEMBL:ENSG05", "ENSEMBL:ENSG01", "ENSEMBL:ENSG03"]},
        ensembl={"ENSG01": gene("homo_sapiens", "CHR_HSCHR6_MHC_COX_CTG1"),
                 "ENSG03": gene("homo_sapiens", "KI270728.1"),
                 "ENSG05": gene("homo_sapiens", "6")})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:1")])
    assert (m.route, m.source_gene_id) == ("alliance_xref", "ENSG05")
    assert m.other_candidates == ("ENSG01", "ENSG03")
    (note,) = m.notes
    assert note == ("alliance_xref: 3 homo_sapiens genes; took ENSG05 (the only one on a "
                    "primary chromosome), not ENSG01, ENSG03")


def test_tie_on_primary_chromosomes_takes_the_lowest_id(tmp_path):
    client, _ = mock_client(
        tmp_path,
        alliance={"HGNC:1": ["ENSEMBL:ENSG07", "ENSEMBL:ENSG02", "ENSEMBL:ENSG04"]},
        ensembl={"ENSG02": gene("homo_sapiens", "HG2365_PATCH"),
                 "ENSG04": gene("homo_sapiens", "X"), "ENSG07": gene("homo_sapiens", "Y")})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:1")])
    assert m.source_gene_id == "ENSG04"
    assert m.other_candidates == ("ENSG02", "ENSG07")
    assert "the lowest ID of 2 on primary chromosomes" in m.notes[0]


def test_tie_off_primary_chromosomes_takes_the_lowest_id(tmp_path):
    client, _ = mock_client(
        tmp_path,
        alliance={"HGNC:1": ["ENSEMBL:ENSG09", "ENSEMBL:ENSG08"]},
        ensembl={"ENSG08": gene("homo_sapiens", "KI270728.1"),
                 "ENSG09": gene("homo_sapiens", "GL000195.1")})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:1")])
    assert (m.source_gene_id, m.other_candidates) == ("ENSG08", ("ENSG09",))
    assert "none on a primary chromosome" in m.notes[0]


def test_retired_and_wrong_species_ids_fall_through_to_ensembl_xref(tmp_path):
    client, calls = mock_client(
        tmp_path,
        alliance={"RGD:7": ["ENSEMBL:ENSRNOG_OLD", "ENSEMBL:ENSRNOG_WKY", "NCBI_Gene:77"]},
        ensembl={"ENSRNOG_WKY": gene("rattus_norvegicus_wkybbb"),
                 "ENSRNOG_NEW": gene("rattus_norvegicus"),
                 "ENSRNOT_X": gene("rattus_norvegicus")},
        xrefs={"rattus_norvegicus/7": [{"type": "transcript", "id": "ENSRNOT_X"},
                                       {"type": "gene", "id": "ENSRNOG_NEW"}]})
    (m,) = map_orthologs(client, [ortholog(RAT, "RGD:7")])
    assert (m.route, m.source, m.source_gene_id, m.ncbi_gene_id) == (
        "ensembl_xref", "ensembl", "ENSRNOG_NEW", "77")
    assert m.notes == (
        "alliance_xref: ENSRNOG_OLD is not in Ensembl (not_returned)",
        "alliance_xref: none of 1 gene(s) found is in rattus_norvegicus")
    assert ("xref", "rattus_norvegicus/7") in calls  # the RGD prefix is stripped
    assert ("lookup", ("ENSRNOG_NEW",)) in calls  # the transcript entry is not looked up


def test_xref_keeps_the_prefix_for_human(tmp_path):
    client, calls = mock_client(
        tmp_path, alliance={"HGNC:5": []}, ensembl={"ENSG05": gene("homo_sapiens")},
        xrefs={"homo_sapiens/HGNC:5": [{"type": "gene", "id": "ENSG05"}]})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:5")])
    assert (m.route, m.source_gene_id, m.ncbi_gene_id) == ("ensembl_xref", "ENSG05", None)
    assert ("xref", "homo_sapiens/HGNC:5") in calls


def test_routes_are_tried_in_the_order_given(tmp_path):
    client, calls = mock_client(
        tmp_path, alliance={"HGNC:1": ["ENSEMBL:ENSG01", "NCBI_Gene:11"]},
        ensembl={"ENSG01": gene("homo_sapiens")})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:1")], routes=("ncbi", "alliance_xref"))
    assert (m.route, m.source, m.source_gene_id) == ("ncbi", "ncbi", "11")
    assert calls == [("gene", "HGNC:1")]


def test_no_route_records_a_note_per_route(tmp_path):
    client, _ = mock_client(tmp_path, alliance={"SGD:S1": ["UniProtKB:P1"]})
    (m,) = map_orthologs(client, [ortholog(YEAST, "SGD:S1", "ABC1")])
    assert (m.route, m.source, m.source_gene_id, m.ncbi_gene_id, m.reason) == (
        None, None, None, None, "no_route")
    assert (m.species, m.gene_curie, m.symbol) == (YEAST, "SGD:S1", "ABC1")
    assert [n.split(":")[0] for n in m.notes] == list(ROUTES)
    assert m.notes[1] == (
        "ensembl_xref: /xrefs/symbol/saccharomyces_cerevisiae/S1 returned no gene")


def test_missing_alliance_record_still_tries_ensembl_xref(tmp_path):
    client, _ = mock_client(
        tmp_path, ensembl={"YAL001C": gene("saccharomyces_cerevisiae", "I")},
        xrefs={"saccharomyces_cerevisiae/S9": [{"type": "gene", "id": "YAL001C"}]})
    mapped, unmapped = map_orthologs(
        client, [ortholog(YEAST, "SGD:S9"), ortholog(YEAST, "SGD:S8")])
    assert (mapped.route, mapped.source_gene_id) == ("ensembl_xref", "YAL001C")
    assert mapped.notes == ("alliance_xref: no Alliance gene record for SGD:S9 (http_404)",)
    assert unmapped.reason == "no_route"
    assert unmapped.notes[0] == "alliance_xref: no Alliance gene record for SGD:S8 (http_404)"
    assert unmapped.notes[2] == "ncbi: no Alliance gene record for SGD:S8 (http_404)"


def test_several_ncbi_cross_references(tmp_path):
    client, _ = mock_client(tmp_path, alliance={"HGNC:1": ["NCBI_Gene:30", "NCBI_Gene:12"]})
    (m,) = map_orthologs(client, [ortholog(HUMAN, "HGNC:1")], routes=("ncbi",))
    assert (m.source_gene_id, m.ncbi_gene_id, m.other_candidates) == ("30", "30", ("12",))
    assert "took 30 (the first), not 12" in m.notes[0]
