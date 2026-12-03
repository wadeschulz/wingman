"""The recorded HTTP cache (tests/fixtures/http) holds what the test queries need.

These tests read the fixtures through wingman.endpoints in offline mode. They
check the facts that later phases rely on, not pipeline behaviour.
"""

import pytest
from Bio.Seq import Seq

from conftest import FLYBASE_RELEASE
from wingman import endpoints as ep
from wingman.http import CacheMiss
from wingman.species import BY_ENSEMBL_NAME, BY_TAXON, ORTHOLOG_SPECIES

CDK1 = "FBgn0004106"
TIN = "FBgn0004110"
MT_COI = "FBgn0013674"
RPR = "FBgn0011706"


def orthologs(client, fbgn, stringency="stringent"):
    """(species, CURIE, symbol) for each ortholog."""
    page = ep.alliance_orthologs(client, f"FB:{fbgn}", stringency).data
    assert page["total"] == page["returnedRecords"]
    genes = [r["geneToGeneOrthologyGenerated"]["objectGene"] for r in page.get("results", [])]
    return [(BY_TAXON[g["taxon"]["curie"]], g["primaryExternalId"],
             g["geneSymbol"]["displayText"]) for g in genes]


def ensembl_genes(client, species, curie):
    """Ensembl gene records for an ortholog, split into (same species, the rest)."""
    refs = ep.alliance_gene(client, curie).data["gene"].get("crossReferences", [])
    ids = sorted({r["referencedCurie"].split(":", 1)[1] for r in refs
                  if r["referencedCurie"].startswith("ENSEMBL:")})
    if not ids:
        xref = ep.ensembl_xref_symbol(client, species.ensembl_name, species.xref_id(curie))
        ids = [x["id"] for x in xref.data]
    found = ep.ensembl_lookup(client, ids)
    same = [r.data for r in found.values() if r.ok and r.data["species"] == species.ensembl_name]
    rest = [r for r in found.values() if not (r.ok and r.data["species"] == species.ensembl_name)]
    return same, rest


def canonical(gene):
    tid = gene["canonical_transcript"]
    return tid.split(".", 1)[0] if tid.startswith("ENS") else tid.rstrip(".")


def sequences(client, gene):
    """(genetic code table, CDS, source protein) for a gene's canonical transcript."""
    species = BY_ENSEMBL_NAME[gene["species"]]
    table = species.mito_code if gene["seq_region_name"] == species.mito_region else 1
    tid = canonical(gene)
    cds = ep.ensembl_sequence(client, [tid], "cds")[tid].data["seq"]
    protein = ep.ensembl_sequence(client, [tid], "protein")[tid].data["seq"]
    return table, cds, protein


def translate(cds, table):
    return str(Seq(cds).translate(table=table))


def lookup(client, gene_id):
    return ep.ensembl_lookup(client, [gene_id])[gene_id].data


def test_release_versions_are_recorded(offline_client):
    assert ep.alliance_release(offline_client) == "9.2.0"
    assert ep.ensembl_release(offline_client) == "116.63"


def test_cdk1_has_one_clean_ortholog_per_species(offline_client):
    found = orthologs(offline_client, CDK1)
    assert sorted(s.token for s, _, _ in found) == sorted(s.token for s in ORTHOLOG_SPECIES)
    genes = [lookup(offline_client, CDK1)]
    for species, curie, _ in found:
        same, _ = ensembl_genes(offline_client, species, curie)
        assert len(same) == 1, curie
        genes += same
    assert len(genes) == 8
    for gene in genes:
        table, cds, protein = sequences(offline_client, gene)
        assert table == 1 and len(cds) % 3 == 0 and cds.startswith("ATG")
        assert translate(cds, 1) == protein + "*", gene["id"]


def test_rat_cross_references_include_strain_assemblies(offline_client):
    rat = next(x for x in orthologs(offline_client, CDK1) if x[0].token == "rat")
    same, rest = ensembl_genes(offline_client, rat[0], rat[1])
    assert [g["id"] for g in same] == ["ENSRNOG00000000632"]
    assert sorted(r.data["species"] for r in rest) == [
        "rattus_norvegicus_shrspbbbutx", "rattus_norvegicus_shrutx", "rattus_norvegicus_wkybbb"]


def test_retired_ensembl_ids_are_cached_negatives(offline_client):
    result = ep.ensembl_lookup(offline_client, ["ENSRNOG00000060782"])["ENSRNOG00000060782"]
    assert (result.ok, result.reason, result.from_cache) == (False, "not_returned", True)


def test_all_cdk1_protein_coding_transcripts_are_recorded(offline_client):
    human = lookup(offline_client, "ENSG00000170312")
    coding = [t["id"] for t in human["Transcript"]
              if t["biotype"] == "protein_coding" and "Translation" in t]
    assert len(coding) > 1
    assert all(r.ok for r in ep.ensembl_sequence(offline_client, coding, "cds").values())


def test_tin_ortholog_sets(offline_client):
    stringent = orthologs(offline_client, TIN)
    assert len(stringent) == 12
    assert "yeast" not in {s.token for s, _, _ in stringent}
    assert ("human", "NKX2-5") not in {(s.token, sym) for s, _, sym in stringent}
    everything = orthologs(offline_client, TIN, "all")
    assert len(everything) == 69
    nkx25 = next(c for s, c, sym in everything if (s.token, sym) == ("human", "NKX2-5"))
    same, _ = ensembl_genes(offline_client, BY_TAXON["NCBITaxon:9606"], nkx25)
    _, cds, protein = sequences(offline_client, same[0])
    assert translate(cds, 1) == protein + "*"


def test_mitochondrial_genes_translate_with_their_own_code(offline_client):
    genes = [lookup(offline_client, MT_COI)]
    for species, curie, _ in orthologs(offline_client, MT_COI):
        genes += ensembl_genes(offline_client, species, curie)[0]
    assert len(genes) == 8
    tables = set()
    for gene in genes:
        table, cds, protein = sequences(offline_client, gene)
        tables.add(table)
        translated = translate(cds, table)
        assert translated.endswith("*") and "*" not in translated[:-1], gene["id"]
        # Ensembl writes M for an alternative start codon (zebrafish GTG); the rest must agree.
        assert translated[1:-1] == protein[1:], gene["id"]
        # The standard code would put stops inside every one of these.
        assert "*" in translate(cds, 1)[:-1]
    assert tables == {2, 3, 5}
    assert sequences(offline_client, genes[0])[1].startswith("TCG")  # fly: non-ATG start


def test_worm_mitochondrial_region_name(offline_client):
    gene = lookup(offline_client, "WBGene00010964")
    assert gene["seq_region_name"] == "MtDNA"
    table, cds, protein = sequences(offline_client, gene)
    assert table == 5
    translated = translate(cds, 5)
    assert "*" not in translated  # no terminal stop codon in the CDS
    assert translated[1:] == protein[1:] and (cds[:3], translated[0], protein[0]) == ("ATT", "I", "M")


def test_selenoprotein_has_u_at_an_in_frame_tga(offline_client):
    _, cds, protein = sequences(offline_client, lookup(offline_client, "ENSG00000233276"))
    position = protein.index("U")
    assert position == 48 and protein.count("U") == 1
    assert cds[position * 3:position * 3 + 3] == "TGA"
    assert translate(cds, 1) == protein.replace("U", "*") + "*"


def test_no_ortholog_gene(offline_client):
    assert ep.alliance_gene(offline_client, f"FB:{RPR}").ok
    for stringency in ("stringent", "all"):
        page = ep.alliance_orthologs(offline_client, f"FB:{RPR}", stringency).data
        assert page["total"] == 0 and "results" not in page
    _, cds, protein = sequences(offline_client, lookup(offline_client, RPR))
    assert translate(cds, 1) == protein + "*"


def test_ncbi_route_gives_the_same_cds_as_ensembl(offline_client):
    links = ep.ncbi_refseq_rna_uids(offline_client, "852457").data["linksets"][0]
    (uid,) = links["linksetdbs"][0]["links"]
    summary = ep.ncbi_nuccore_summary(offline_client, uid).data["result"][uid]
    assert summary["accessionversion"] == "NM_001178508.3"
    fasta = ep.ncbi_cds_fasta(offline_client, "NM_001178508.3").data
    header, *lines = fasta.strip().split("\n")
    assert header.startswith(">") and "GeneID:852457" in header
    ensembl = ep.ensembl_sequence(offline_client, ["YBR160W_mRNA"], "cds")["YBR160W_mRNA"]
    assert "".join(lines) == ensembl.data["seq"]


def test_flybase_cds_matches_ensembl(offline_client):
    result = ep.flybase_cds(offline_client, CDK1, FLYBASE_RELEASE).data["resultset"]
    assert result["data_version"] == "FB2026_03"
    (record,) = result["result"]
    assert record["id"] == "FBpp0079641"
    ensembl = ep.ensembl_sequence(offline_client, ["FBtr0080051"], "cds")["FBtr0080051"]
    assert record["sequence"] == ensembl.data["seq"]


@pytest.mark.parametrize("symbol", ["Cdk1", "tin", "mt:CoI", "rpr", "endos", "Dl", "h"])
def test_search_is_recorded_for_every_test_query(offline_client, symbol):
    assert ep.alliance_search(offline_client, symbol).data["total"] > 0


def test_unrecorded_item_is_a_cache_miss(offline_client):
    with pytest.raises(CacheMiss):
        ep.alliance_gene(offline_client, "FB:FBgn0000001")
