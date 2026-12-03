"""Stage 4 tests: the recorded cache, plus mock transports for what it lacks."""

import json

import httpx
import pytest

from conftest import FLYBASE_RELEASE
from wingman import endpoints as ep
from wingman.http import CacheMiss, Client, RateLimiter
from wingman.models import REFERENCE_ROUTE, GeneMapping
from wingman.species import BY_TOKEN, FLY
from wingman.transcripts import flybase_records, select_transcripts

CDK1_GENES = [
    ("fly", "FBgn0004106", "FBtr0080051", None, "FBpp0079641", "BDGP6.54", "2L"),
    ("human", "ENSG00000170312", "ENST00000395284", 8, "ENSP00000378699", "GRCh38", "10"),
    ("mouse", "ENSMUSG00000019942", "ENSMUST00000020099", 13, "ENSMUSP00000020099",
     "GRCm39", "10"),
    ("rat", "ENSRNOG00000000632", "ENSRNOT00000086806", 3, "ENSRNOP00000072365", "GRCr8", "20"),
    ("zebrafish", "ENSDARG00000087554", "ENSDART00000122407", 3, "ENSDARP00000109027",
     "GRCz11", "17"),
    ("xtropicalis", "ENSXETG00000003123", "ENSXETT00000120699", 1, "ENSXETP00000110418",
     "UCB_Xtro_10.0", "7"),
    ("worm", "WBGene00000405", "T05G5.3.1", None, "T05G5.3.1", "WBcel235", "III"),
    ("yeast", "YBR160W", "YBR160W_mRNA", None, "YBR160W", "R64-1-1", "II"),
]
# mt:CoI and its stringent orthologs; yeast has three.
MT_COI_GENES = [
    ("fly", "FBgn0013674", "FBtr0100861", 5),
    ("human", "ENSG00000198804", "ENST00000361624", 2),
    ("mouse", "ENSMUSG00000064351", "ENSMUST00000082402", 2),
    ("rat", "ENSRNOG00000034234", "ENSRNOT00000050156", 2),
    ("zebrafish", "ENSDARG00000063905", "ENSDART00000093606", 2),
    ("yeast", "Q0045", "Q0045_mRNA", 3),
    ("yeast", "Q0065", "Q0065_mRNA", 3),
    ("yeast", "Q0070", "Q0070_mRNA", 3),
]


def mapping(token, gene_id, source="ensembl", route=None):
    """A hand-made stage 3 result. The fly gene is the reference."""
    species = BY_TOKEN[token]
    if route is None:
        route = REFERENCE_ROUTE if species is FLY else "ncbi" if source == "ncbi" else \
            "alliance_xref"
    return GeneMapping(species, f"{species.prefix}{gene_id}", gene_id, route, source, gene_id)


def unmapped(token="rat"):
    species = BY_TOKEN[token]
    return GeneMapping(species, f"{species.prefix}1", "x", None, None, None, reason="no_route")


# ---------------------------------------------------------------------- mock services


def transcript(tid, biotype="protein_coding", aa=None, canonical=False, version=None,
               region="1", protein_id=None):
    record = {"id": tid, "biotype": biotype, "is_canonical": int(canonical),
              "seq_region_name": region, "assembly_name": "ASM1", "object_type": "Transcript"}
    if version is not None:
        record["version"] = version
    if aa is not None:
        record["Translation"] = {"id": protein_id or tid.replace("T", "P", 1), "length": aa}
    return record


def gene(gene_id, transcripts, biotype="protein_coding", region="1"):
    canonical = next((t for t in transcripts if t["is_canonical"]), None)
    name = f"{canonical['id']}.{canonical.get('version', '')}" if canonical else None
    return {"id": gene_id, "biotype": biotype, "seq_region_name": region,
            "assembly_name": "ASM1", "canonical_transcript": name, "Transcript": transcripts}


def flybase_body(isoforms, region="2L"):
    """A FlyBase CDS response for ``[(FBpp, FBtr, sequence), ...]``."""
    return {"resultset": {"data_version": "FB2026_03", "result": [
        {"id": fbpp, "sequence": sequence,
         "description": f"x-PA type=CDS; loc={region}:1..{len(sequence)}; name=x-RA; "
                        f"length={len(sequence)}; parent=FBgn0000001,{fbtr}; species=Dmel; "}
        for fbpp, fbtr, sequence in isoforms]}}


def mock_client(tmp_path, *, genes=(), cds=None, protein=None, flybase=None, links=None,
                accessions=None, fasta=None, broken=()):
    """A client on canned services. ``broken`` lists URL fragments that answer HTTP 500."""
    genes = {g["id"]: g for g in genes}
    sequences = {"cds": cds or {}, "protein": protein or {}}

    def handler(request):
        url = str(request.url)
        path = request.url.path
        params = request.url.params
        if any(fragment in url for fragment in broken):
            return httpx.Response(500)
        if path == "/info/data":
            return httpx.Response(200, json={"releases": [116]})
        if path == "/info/eg_version":
            return httpx.Response(200, json={"version": 63})
        if path == "/lookup/id":
            ids = json.loads(request.content)["ids"]
            return httpx.Response(200, json={i: genes.get(i) for i in ids})
        if path == "/sequence/id":
            ids = json.loads(request.content)["ids"]
            known = sequences[params["type"]]
            return httpx.Response(200, json=[{"query": i, "id": i, "seq": known[i]}
                                             for i in ids if i in known])
        if path.endswith("/CDS"):
            fbgn = path.split("/")[-2]
            if fbgn in (flybase or {}):
                return httpx.Response(200, json=flybase[fbgn])
            return httpx.Response(404, json={"error": "not found"})
        if path.endswith("/elink.fcgi"):
            linkset = {"dbfrom": "gene", "ids": [params["id"]]}
            if params["id"] in (links or {}):
                linkset["linksetdbs"] = [{"dbto": "nuccore", "links": links[params["id"]]}]
            return httpx.Response(200, json={"linksets": [linkset]})
        if path.endswith("/esummary.fcgi"):
            uid = params["id"]
            return httpx.Response(200, json={"result": {
                "uids": [uid], uid: {"uid": uid, "accessionversion": accessions[uid]}}})
        if path.endswith("/efetch.fcgi"):
            return httpx.Response(200, text=(fasta or {}).get(params["id"], "Error: bad id\n"))
        raise AssertionError(f"unexpected request {url}")

    return Client(tmp_path, transport=httpx.MockTransport(handler), sleep=lambda s: None,
                  limiter=lambda host: RateLimiter(1e9), max_tries=1)


# ----------------------------------------------------------------- the recorded cache


def test_cdk1_canonical_transcripts(offline_client):
    mappings = [mapping(token, gene_id) for token, gene_id, *_ in CDK1_GENES]
    selections = select_transcripts(offline_client, mappings, flybase_release=FLYBASE_RELEASE)
    assert [s.mapping for s in selections] == mappings
    for selection, (_, _, tid, version, protein_id, assembly, region) in zip(
            selections, CDK1_GENES, strict=True):
        (choice,) = selection.choices
        assert selection.reason is None and selection.notes == ()
        assert (choice.source, choice.reason, choice.is_canonical) == ("ensembl", "canonical", True)
        assert (choice.transcript_id, choice.version, choice.protein_id) == (
            tid, version, protein_id)
        assert (choice.assembly, choice.seq_region, choice.genetic_code) == (assembly, region, 1)


def test_transcript_ids_are_unversioned(offline_client):
    genes = ["ENSG00000233276", "FBgn0004106", "WBGene00010964", "YBR160W"]
    tokens = ["human", "fly", "worm", "yeast"]
    raw = [ep.ensembl_lookup(offline_client, [g])[g].data["canonical_transcript"] for g in genes]
    assert raw == ["ENST00000419783.3", "FBtr0080051.", "MTCE.26.1.", "YBR160W_mRNA."]
    selections = select_transcripts(offline_client, [mapping(t, g) for t, g in zip(tokens, genes)])
    assert [(s.choices[0].transcript_id, s.choices[0].version) for s in selections] == [
        ("ENST00000419783", 3), ("FBtr0080051", None), ("MTCE.26.1", None),
        ("YBR160W_mRNA", None)]


def test_mitochondrial_genes_get_their_species_code(offline_client):
    mappings = [mapping(token, gene_id) for token, gene_id, _, _ in MT_COI_GENES]
    mappings.append(mapping("worm", "WBGene00010964"))
    selections = select_transcripts(offline_client, mappings)
    got = [(s.choices[0].transcript_id, s.choices[0].genetic_code) for s in selections]
    assert got == [(tid, code) for _, _, tid, code in MT_COI_GENES] + [("MTCE.26.1", 5)]
    regions = {s.mapping.species.token: s.choices[0].seq_region for s in selections}
    assert regions == {"fly": "mitochondrion_genome", "human": "MT", "mouse": "MT", "rat": "MT",
                       "zebrafish": "MT", "yeast": "Mito", "worm": "MtDNA"}


def test_all_transcripts_returns_every_coding_transcript_canonical_first(offline_client):
    human = mapping("human", "ENSG00000170312")
    (selection,) = select_transcripts(offline_client, [human], all_transcripts=True)
    record = ep.ensembl_lookup(offline_client, ["ENSG00000170312"])["ENSG00000170312"].data
    coding = {t["id"] for t in record["Transcript"]
              if t["biotype"] == "protein_coding" and "Translation" in t}
    ids = [c.transcript_id for c in selection.choices]
    assert len(ids) == 16 and set(ids) == coding and len(coding) < len(record["Transcript"])
    assert ids[0] == "ENST00000395284"
    assert [c.is_canonical for c in selection.choices] == [True] + [False] * 15
    assert [c.reason for c in selection.choices] == ["canonical"] + ["all_transcripts"] * 15
    # After the canonical transcript: longest translation first, then by ID.
    lengths = {t["id"]: t["Translation"]["length"] for t in record["Transcript"]
               if "Translation" in t}
    rest = ids[1:]
    assert rest == sorted(rest, key=lambda i: (-lengths[i], i))
    # Without the option, the same gene gives the canonical transcript alone.
    (single,) = select_transcripts(offline_client, [human])
    assert single.choices == selection.choices[:1]


def test_ncbi_route(offline_client):
    (selection,) = select_transcripts(offline_client, [mapping("yeast", "852457", "ncbi")])
    (choice,) = selection.choices
    assert (choice.source, choice.transcript_id, choice.reason) == (
        "ncbi", "NM_001178508.3", "refseq_nm")
    assert (choice.version, choice.protein_id, choice.genetic_code) == (None, None, 1)


def test_unmapped_and_retired_genes_give_empty_selections(offline_client):
    retired = mapping("rat", "ENSRNOG00000060782")
    good = mapping("rat", "ENSRNOG00000000632")
    missing = unmapped()
    selections = select_transcripts(offline_client, [missing, retired, good])
    assert [s.mapping for s in selections] == [missing, retired, good]
    assert [(s.choices == (), s.reason) for s in selections] == [
        (True, "unmapped"), (True, "lookup_failed"), (False, None)]
    assert selections[1].notes == ("Ensembl lookup of ENSRNOG00000060782: not_returned",)


def test_unrecorded_gene_is_a_cache_miss(offline_client):
    with pytest.raises(CacheMiss):
        select_transcripts(offline_client, [mapping("human", "ENSG00000000001")])


def test_flybase_records_from_the_recorded_response(offline_client):
    data = ep.flybase_cds(offline_client, "FBgn0013674", FLYBASE_RELEASE).data
    (record,) = flybase_records(data)
    assert (record["fbpp"], record["fbtr"], record["region"]) == (
        "FBpp0100176", "FBtr0100861", "mitochondrion_genome")
    assert len(record["sequence"]) == 1536


# ------------------------------------------------------------------ Ensembl policy


def test_non_coding_gene_is_skipped(tmp_path):
    rna = gene("ENSG01", [transcript("ENST01", "lncRNA", canonical=True, version=2)], "lncRNA")
    client = mock_client(tmp_path, genes=[rna])
    (selection,) = select_transcripts(client, [mapping("human", "ENSG01")])
    assert selection.choices == () and selection.reason == "non_coding"
    assert "lncRNA" in selection.notes[0]


def test_coding_transcripts_without_a_translation(tmp_path):
    client = mock_client(tmp_path, genes=[
        gene("ENSG01", [transcript("ENST01", canonical=True, version=1)])])
    (selection,) = select_transcripts(client, [mapping("human", "ENSG01")])
    assert selection.choices == () and selection.reason == "no_translation"


def test_unusable_canonical_falls_back_to_the_longest_translation(tmp_path):
    transcripts = [
        transcript("ENST01", "nonsense_mediated_decay", aa=400, canonical=True, version=1),
        transcript("ENST02", aa=120, version=4),
        transcript("ENST05", aa=300, version=2),
        transcript("ENST03", aa=300, version=7),
        transcript("ENST04", "retained_intron", version=1),
    ]
    client = mock_client(tmp_path, genes=[gene("ENSG01", transcripts)])
    (selection,) = select_transcripts(client, [mapping("human", "ENSG01")])
    (choice,) = selection.choices
    assert (choice.transcript_id, choice.version, choice.protein_id) == ("ENST03", 7, "ENSP03")
    assert (choice.reason, choice.is_canonical) == ("longest_protein_coding", False)
    assert selection.notes == (
        "ENSG01: canonical transcript ENST01 has biotype nonsense_mediated_decay",
        "ENSG01: ENST03, ENST05 tie on translation length; the smallest ID was taken")
    (everything,) = select_transcripts(client, [mapping("human", "ENSG01")],
                                       all_transcripts=True)
    assert [(c.transcript_id, c.reason, c.is_canonical) for c in everything.choices] == [
        ("ENST03", "all_transcripts", False), ("ENST05", "all_transcripts", False),
        ("ENST02", "all_transcripts", False)]


def test_canonical_without_translation_is_not_usable(tmp_path):
    transcripts = [transcript("ENST01", canonical=True, version=1), transcript("ENST02", aa=50)]
    client = mock_client(tmp_path, genes=[gene("ENSG01", transcripts)])
    (selection,) = select_transcripts(client, [mapping("human", "ENSG01")])
    assert [c.transcript_id for c in selection.choices] == ["ENST02"]
    assert selection.choices[0].reason == "longest_protein_coding"
    assert selection.notes == ("ENSG01: canonical transcript ENST01 has no translation",)


def test_genetic_code_follows_the_transcript_region_and_species(tmp_path):
    genes = [gene("ENSG01", [transcript("ENST01", aa=9, canonical=True, region="MT")], region="MT"),
             gene("WBGene01", [transcript("W1.1", aa=9, canonical=True, region="MT")], region="MT"),
             gene("Q01", [transcript("Q01_mRNA", aa=9, canonical=True, region="Mito")],
                  region="Mito")]
    client = mock_client(tmp_path, genes=genes)
    selections = select_transcripts(client, [mapping("human", "ENSG01"),
                                             mapping("worm", "WBGene01"), mapping("yeast", "Q01")])
    # "MT" is not the worm's mitochondrial region name, so the worm gene gets table 1.
    assert [s.choices[0].genetic_code for s in selections] == [2, 1, 3]


def test_failed_lookup_request_does_not_raise(tmp_path):
    client = mock_client(tmp_path, broken=["/lookup/id"])
    selections = select_transcripts(client, [mapping("human", "ENSG01"), unmapped()])
    assert [s.reason for s in selections] == ["lookup_failed", "unmapped"]
    assert "HTTP 500" in selections[0].notes[0]


# --------------------------------------------------------------- FlyBase fallback

ISOFORMS = [("FBpp0000030", "FBtr0000003", "ATGAAATAA"),
            ("FBpp0000020", "FBtr0000002", "ATGAAAGGTCCCTAA"),
            ("FBpp0000010", "FBtr0000001", "ATGAAAGGTGGGTAA"),
            ("FBpp0000040", "FBtr0000004", "ATGAAAGGTCCCTAA")]


def test_reference_falls_back_to_flybase(tmp_path):
    client = mock_client(tmp_path, flybase={"FBgn0000001": flybase_body(ISOFORMS)})
    reference = mapping("fly", "FBgn0000001")
    (selection,) = select_transcripts(client, [reference], flybase_release=FLYBASE_RELEASE)
    (choice,) = selection.choices  # longest CDS, then lowest FBpp
    assert (choice.source, choice.transcript_id, choice.protein_id) == (
        "flybase", "FBtr0000001", "FBpp0000010")
    assert (choice.reason, choice.genetic_code, choice.seq_region) == (
        "flybase_longest_cds", 1, "2L")
    assert selection.reason is None
    assert selection.notes == (
        "Ensembl lookup of FBgn0000001: not_returned",
        "Ensembl gave no transcript (lookup_failed); FlyBase CDS endpoint used")
    (everything,) = select_transcripts(client, [reference], all_transcripts=True,
                                       flybase_release=FLYBASE_RELEASE)
    assert [c.protein_id for c in everything.choices] == [
        "FBpp0000010", "FBpp0000020", "FBpp0000040", "FBpp0000030"]


def test_flybase_fallback_after_a_non_coding_ensembl_record(tmp_path):
    rna = gene("FBgn0000001", [transcript("FBtr0000009", "ncRNA", canonical=True)], "ncRNA")
    body = flybase_body(ISOFORMS[:1], region="mitochondrion_genome")
    client = mock_client(tmp_path, genes=[rna], flybase={"FBgn0000001": body})
    (selection,) = select_transcripts(client, [mapping("fly", "FBgn0000001")],
                                      flybase_release=FLYBASE_RELEASE)
    (choice,) = selection.choices
    assert (choice.source, choice.transcript_id, choice.genetic_code) == (
        "flybase", "FBtr0000003", 5)


def test_flybase_fallback_is_for_the_reference_only(tmp_path):
    client = mock_client(tmp_path, flybase={"FBgn0000001": flybase_body(ISOFORMS)})
    ortholog = mapping("fly", "FBgn0000001", route="alliance_xref")
    (selection,) = select_transcripts(client, [ortholog], flybase_release=FLYBASE_RELEASE)
    assert selection.choices == () and selection.reason == "lookup_failed"


def test_flybase_fallback_that_finds_nothing_keeps_the_ensembl_reason(tmp_path):
    client = mock_client(tmp_path)
    reference = mapping("fly", "FBgn0000001")
    (missing,) = select_transcripts(client, [reference], flybase_release=FLYBASE_RELEASE)
    assert missing.choices == () and missing.reason == "lookup_failed"
    assert missing.notes[-1] == "FlyBase CDS of FBgn0000001: http_404"
    (skipped,) = select_transcripts(client, [reference])
    assert skipped.choices == () and skipped.reason == "lookup_failed"
    assert skipped.notes[-1] == "FlyBase fallback skipped: no FlyBase release given"


# ------------------------------------------------------------------------------ NCBI

ACCESSIONS = {"1": "XM_000000100.1", "2": "NR_000000001.1", "3": "NM_000000300.2",
              "4": "NM_000000200.5", "5": "XR_000000002.1", "6": "NM_000001000.1"}


def test_ncbi_prefers_nm_then_the_lowest_accession(tmp_path):
    client = mock_client(tmp_path, links={"77": list(ACCESSIONS)}, accessions=ACCESSIONS)
    gene_77 = mapping("human", "77", "ncbi")
    (selection,) = select_transcripts(client, [gene_77])
    (choice,) = selection.choices
    assert (choice.transcript_id, choice.reason, choice.genetic_code) == (
        "NM_000000200.5", "refseq_nm", 1)
    assert len(selection.notes) == 1 and "4 RefSeq mRNAs" in selection.notes[0]
    (everything,) = select_transcripts(client, [gene_77], all_transcripts=True)
    assert [c.transcript_id for c in everything.choices] == [
        "NM_000000200.5", "NM_000000300.2", "NM_000001000.1", "XM_000000100.1"]


def test_ncbi_uses_xm_only_without_an_nm(tmp_path):
    client = mock_client(tmp_path, links={"77": ["1", "2"]}, accessions=ACCESSIONS)
    (selection,) = select_transcripts(client, [mapping("human", "77", "ncbi")])
    assert [(c.transcript_id, c.reason) for c in selection.choices] == [
        ("XM_000000100.1", "refseq_xm")]


def test_ncbi_never_uses_non_coding_rna(tmp_path):
    client = mock_client(tmp_path, links={"77": ["2", "5"]}, accessions=ACCESSIONS)
    (selection,) = select_transcripts(client, [mapping("human", "77", "ncbi")])
    assert selection.choices == () and selection.reason == "non_coding"


def test_ncbi_gene_without_refseq_rna(tmp_path):
    client = mock_client(tmp_path)
    (selection,) = select_transcripts(client, [mapping("human", "77", "ncbi")])
    assert selection.choices == () and selection.reason == "no_refseq_rna"


def test_ncbi_request_failure_does_not_raise(tmp_path):
    client = mock_client(tmp_path, links={"77": ["3"]}, accessions=ACCESSIONS,
                         broken=["esummary"])
    (failed,) = select_transcripts(client, [mapping("human", "77", "ncbi")])
    assert failed.choices == () and failed.reason == "lookup_failed"
    assert "HTTP 500" in failed.notes[0]
