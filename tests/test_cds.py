"""Stage 5 tests: CDS fetching and record building, offline and against mock transports."""

from dataclasses import replace

import pytest

from conftest import FLYBASE_RELEASE
from test_transcripts import (
    CDK1_GENES,
    MT_COI_GENES,
    flybase_body,
    gene,
    mapping,
    mock_client,
    transcript,
    unmapped,
)
from wingman import endpoints as ep
from wingman.cds import fetch_cds, parse_fasta
from wingman.http import CacheMiss
from wingman.models import (
    SEVERITY_INFO,
    SEVERITY_WARN,
    CdsFailure,
    CdsRecord,
    TranscriptChoice,
    TranscriptSelection,
)
from wingman.transcripts import select_transcripts


def records_for(client, mappings, **kw):
    selections = select_transcripts(client, mappings, flybase_release=FLYBASE_RELEASE, **kw)
    return fetch_cds(client, selections, flybase_release=FLYBASE_RELEASE)


def flags(record):
    return [str(f) for f in record.flags]


def assert_consistent(record):
    a = record.analysis
    assert "".join(a.codons) + (a.terminal_stop or "") + a.leftover == a.cds_raw == record.cds
    assert a.genetic_code == record.choice.genetic_code


def selection_of(token, gene_id, *transcript_ids, code=1):
    """An Ensembl selection made by hand, for sequences served by a mock."""
    choices = tuple(TranscriptChoice("ensembl", tid, None, None, "canonical", code)
                    for tid in transcript_ids)
    return TranscriptSelection(mapping(token, gene_id), choices)


# ----------------------------------------------------------------- the recorded cache


def test_cdk1_records_are_clean(offline_client):
    records = records_for(offline_client, [mapping(t, g) for t, g, *_ in CDK1_GENES])
    assert [r.seq_id for r in records] == [
        "Dmel_FBtr0080051", "Hsap_ENST00000395284", "Mmus_ENSMUST00000020099",
        "Rnor_ENSRNOT00000086806", "Drer_ENSDART00000122407", "Xtro_ENSXETT00000120699",
        "Cele_T05G5.3.1", "Scer_YBR160W_mRNA"]
    for record in records:
        assert isinstance(record, CdsRecord)
        assert_consistent(record)
        assert record.flags == () and record.alignable and record.duplicate_of is None
        assert record.analysis.genetic_code == 1 and record.analysis.terminal_stop is not None
        assert record.analysis.protein_display == record.source_protein
        assert record.cds.startswith("ATG") and record.role == "ortholog"
        assert record.retrieved == "2026-12-03"
    assert [len(r.cds) for r in records] == [894, 894, 894, 894, 909, 909, 999, 897]


def test_role_is_passed_through(offline_client):
    selections = select_transcripts(offline_client, [mapping("fly", "FBgn0004106")])
    (record,) = fetch_cds(offline_client, selections, role="query")
    assert (record.role, record.seq_id, record.species.token) == (
        "query", "Dmel_FBtr0080051", "fly")


def test_mt_coi_records_have_no_warnings(offline_client):
    records = records_for(offline_client, [mapping(t, g) for t, g, _, _ in MT_COI_GENES])
    assert len(records) == 8
    by_id = {r.seq_id: r for r in records}
    for record, (_, _, tid, code) in zip(records, MT_COI_GENES, strict=True):
        assert_consistent(record)
        assert record.choice.transcript_id == tid and record.analysis.genetic_code == code
        assert all(f.severity == SEVERITY_INFO for f in record.flags)
        assert record.analysis.terminal_stop is not None
        assert "*" not in record.analysis.protein_display
        assert record.analysis.protein_display[1:] == record.source_protein[1:]
    assert {r.seq_id: flags(r) for r in records if r.flags} == {
        "Dmel_FBtr0100861": ["nonstandard_start(TCG)"]}
    # Fly starts TCG and Ensembl gives S; zebrafish starts GTG and Ensembl gives M.
    fly, fish = by_id["Dmel_FBtr0100861"], by_id["Drer_ENSDART00000093606"]
    assert (fly.cds[:3], fly.analysis.protein_display[0], fly.source_protein[0]) == (
        "TCG", "S", "S")
    assert (fish.cds[:3], fish.analysis.protein_display[0], fish.source_protein[0]) == (
        "GTG", "V", "M")
    # Human MT-CO1 ends AGA, a stop only in the vertebrate mitochondrial code.
    assert by_id["Hsap_ENST00000361624"].analysis.terminal_stop == "AGA"


def test_mitochondrial_cds_under_the_standard_code_is_flagged(offline_client):
    (selection,) = select_transcripts(offline_client, [mapping("human", "ENSG00000198804")])
    wrong = replace(selection, choices=(replace(selection.choices[0], genetic_code=1),))
    (record,) = fetch_cds(offline_client, [wrong])
    names = {f.name for f in record.flags}
    assert {"internal_stop", "translation_mismatch", "no_terminal_stop"} <= names
    assert any(f.severity == SEVERITY_WARN for f in record.flags)


def test_worm_ctc1_has_no_stop_codon(offline_client):
    (record,) = records_for(offline_client, [mapping("worm", "WBGene00010964")])
    assert record.seq_id == "Cele_MTCE.26.1" and record.analysis.genetic_code == 5
    assert flags(record) == ["no_terminal_stop"]
    assert record.analysis.terminal_stop is None and record.cds.endswith("AAT")
    assert (record.cds[:3], record.analysis.protein_display[0], record.source_protein[0]) == (
        "ATT", "I", "M")
    assert len(record.analysis.codons) * 3 == len(record.cds) == 1575


def test_selenoprotein_shows_u(offline_client):
    (record,) = records_for(offline_client, [mapping("human", "ENSG00000233276")])
    analysis = record.analysis
    assert analysis.sec_positions == (48,) and analysis.codons[48] == "TGA"
    assert analysis.protein_display == record.source_protein
    assert analysis.protein_display[48] == "U" and record.flags == ()


def test_all_transcripts_marks_identical_cds_within_a_gene(offline_client):
    records = records_for(offline_client, [mapping("human", "ENSG00000170312"),
                                           mapping("mouse", "ENSMUSG00000019942")],
                          all_transcripts=True)
    assert len(records) == 16 + 10 and len({r.seq_id for r in records}) == 26
    by_id = {r.seq_id: r for r in records}
    for record in records:
        assert_consistent(record)
        if record.duplicate_of is not None:
            first = by_id[record.duplicate_of]
            assert first.cds == record.cds and first.duplicate_of is None
            assert first.mapping == record.mapping
            assert records.index(first) < records.index(record)
    human = [r for r in records if r.species.token == "human"]
    assert sum(r.duplicate_of is None for r in human) == 8
    assert len({r.cds for r in human}) == 8
    assert by_id["Hsap_ENST00000856537"].duplicate_of == "Hsap_ENST00000395284"
    assert by_id["Hsap_ENST00000395284"].duplicate_of is None
    # The two CDSs that stop short of a stop codon are the only flagged ones.
    assert {r.seq_id: flags(r) for r in records if r.flags} == {
        "Hsap_ENST00000519078": ["no_terminal_stop", "leftover_bases(AT)"],
        "Mmus_ENSMUST00000152448": ["no_terminal_stop", "leftover_bases(AA)"]}


def test_ncbi_record_matches_ensembl(offline_client):
    ncbi, ensembl = records_for(offline_client, [mapping("yeast", "852457", "ncbi"),
                                                 mapping("yeast", "YBR160W")])
    assert (ncbi.seq_id, ncbi.choice.source) == ("Scer_NM_001178508.3", "ncbi")
    assert ncbi.choice.protein_id == "NP_009718.3" and ncbi.source_protein is None
    assert ncbi.cds == ensembl.cds and ncbi.flags == ()
    assert ncbi.analysis.protein_display == ensembl.source_protein
    assert ncbi.duplicate_of is None  # duplicates are marked within one gene only
    assert ncbi.retrieved == "2026-12-03"


@pytest.mark.parametrize("fbgn, fbtr, fbpp, code, expected_flags", [
    ("FBgn0004106", "FBtr0080051", "FBpp0079641", 1, []),
    ("FBgn0013674", "FBtr0100861", "FBpp0100176", 5, ["nonstandard_start(TCG)"]),
])
def test_flybase_record_matches_ensembl(offline_client, fbgn, fbtr, fbpp, code, expected_flags):
    reference = mapping("fly", fbgn)
    choice = TranscriptChoice("flybase", fbtr, None, fbpp, "flybase_longest_cds", code)
    (flybase,) = fetch_cds(offline_client, [TranscriptSelection(reference, (choice,))],
                           role="query", flybase_release=FLYBASE_RELEASE)
    (ensembl,) = records_for(offline_client, [reference])
    assert flybase.cds == ensembl.cds and flybase.seq_id == ensembl.seq_id == f"Dmel_{fbtr}"
    assert flybase.source_protein is None and flags(flybase) == expected_flags
    assert flybase.analysis.protein_display == ensembl.analysis.protein_display
    assert flybase.retrieved == "2026-12-03"


def test_empty_selections_contribute_nothing(offline_client):
    selections = select_transcripts(offline_client, [
        unmapped(), mapping("rat", "ENSRNOG00000060782"), mapping("rat", "ENSRNOG00000000632")])
    records = fetch_cds(offline_client, selections)
    assert [r.seq_id for r in records] == ["Rnor_ENSRNOT00000086806"]
    assert fetch_cds(offline_client, []) == []


def test_unrecorded_transcript_is_a_cache_miss(offline_client):
    with pytest.raises(CacheMiss):
        fetch_cds(offline_client, [selection_of("human", "ENSG01", "ENST00000000001")])


def test_ncbi_partial_cds_on_real_records(offline_client):
    """Partial X. tropicalis RefSeq mRNAs: the only marker is ``<`` or ``>`` in the location."""
    expected = {
        "XM_031893897.1": ("<1..516", ["cds_5prime_incomplete"]),
        "XM_002938763.3": ("1..>900", ["cds_3prime_incomplete"]),
        "XM_031906400.1": ("<1..>474", ["cds_5prime_incomplete", "cds_3prime_incomplete"]),
    }
    for accession, (location, _) in expected.items():
        (header, _), = parse_fasta(ep.ncbi_cds_fasta(offline_client, accession).data)
        assert f"[location={location}]" in header and "partial" not in header
    choices = tuple(TranscriptChoice("ncbi", accession, None, None, "refseq_xm", 1)
                    for accession in expected)
    records = fetch_cds(offline_client, [
        TranscriptSelection(mapping("xtropicalis", "1", "ncbi"), choices)])
    for record, (location, names) in zip(records, expected.values(), strict=True):
        assert_consistent(record)
        source = [f.name for f in record.flags if f.detail == "flagged by source"]
        assert source == names and record.alignable
        assert all(f.severity == SEVERITY_WARN for f in record.flags if f.name in names)
        assert len(record.cds) == int(location.split("..")[1].lstrip(">"))
        assert record.choice.protein_id.startswith("XP_")
    five, three, both = records
    # The sequence itself shows the missing ends: no start codon, no stop codon.
    assert five.cds[:3] != "ATG" and five.analysis.terminal_stop is not None
    assert three.cds[:3] == "ATG" and three.analysis.terminal_stop is None
    assert both.analysis.terminal_stop is None


def test_ncbi_mitochondrial_cds_matches_ensembl(offline_client):
    """MT-CO1 through NCBI: the genome's CDS record, under the mitochondrial code."""
    genes = [("human", "4512", "ENSG00000198804"), ("mouse", "17708", "ENSMUSG00000064351"),
             ("rat", "26195", "ENSRNOG00000034234"), ("yeast", "854598", "Q0045")]
    identical = {}
    for token, ncbi_id, ensembl_id in genes:
        ncbi, ensembl = records_for(offline_client, [mapping(token, ncbi_id, "ncbi"),
                                                     mapping(token, ensembl_id)])
        assert_consistent(ncbi)
        assert ncbi.choice.source == "ncbi" and ncbi.choice.seq_region.startswith("NC_")
        assert ncbi.analysis.genetic_code == ensembl.analysis.genetic_code != 1
        assert ncbi.choice.protein_id[:3] in ("YP_", "NP_")
        assert all(f.severity == SEVERITY_INFO for f in ncbi.flags)
        assert "*" not in ncbi.analysis.protein_display
        # Same protein, apart from strain differences between the two genome records.
        ours, theirs = ncbi.analysis.protein_display[1:], ensembl.source_protein[1:]
        same = sum(a == b for a, b in zip(ours, theirs, strict=True))
        assert same >= len(theirs) - 5
        identical[token] = ours == theirs
    assert identical["human"] and identical["yeast"]
    # Under the standard code the same CDS would be mistranslated.
    (selection,) = select_transcripts(offline_client, [mapping("human", "4512", "ncbi")])
    wrong = replace(selection, choices=(replace(selection.choices[0], genetic_code=1),))
    (record,) = fetch_cds(offline_client, [wrong])
    assert "internal_stop" in {f.name for f in record.flags}


# -------------------------------------------------------------------- mock transports


def test_failed_sequence_fetch_becomes_a_failure(tmp_path):
    client = mock_client(tmp_path, cds={"ENST01": "ATGAAATAA", "ENST03": "ATGGGTTAA"},
                         protein={"ENST01": "MK"})
    selection = selection_of("human", "ENSG01", "ENST01", "ENST02", "ENST03")
    good, missing, no_protein = fetch_cds(client, [selection])
    assert isinstance(good, CdsRecord) and good.seq_id == "Hsap_ENST01" and good.flags == ()
    assert isinstance(missing, CdsFailure)
    assert (missing.reason, missing.choice.transcript_id, missing.mapping) == (
        "not_returned", "ENST02", selection.mapping)
    assert isinstance(no_protein, CdsFailure) and no_protein.reason == "protein_not_returned"


def test_failed_request_becomes_a_failure_for_that_source(tmp_path):
    fasta = {"NM_000000001.1": ">lcl|NM_000000001.1_cds_NP_000000001.1_1 [location=1..9]\n"
                               "ATGAAA\nTAA\n"}
    client = mock_client(tmp_path, fasta=fasta, broken=["/sequence/id"])
    ncbi = TranscriptSelection(mapping("human", "77", "ncbi"), (
        TranscriptChoice("ncbi", "NM_000000001.1", None, None, "refseq_nm", 1),))
    failed, fetched = fetch_cds(client, [selection_of("human", "ENSG01", "ENST01"), ncbi])
    assert isinstance(failed, CdsFailure) and failed.reason == "request_failed"
    assert isinstance(fetched, CdsRecord) and fetched.cds == "ATGAAATAA"


def test_duplicates_are_marked_within_one_gene_only(tmp_path):
    same = "ATGAAAGGTTAA"
    client = mock_client(
        tmp_path, cds={"ENST01": same, "ENST02": "ATGAAATAA", "ENST03": same, "ENST09": same},
        protein={"ENST01": "MKG", "ENST02": "MK", "ENST03": "MKG", "ENST09": "MKG"})
    records = fetch_cds(client, [selection_of("human", "ENSG01", "ENST01", "ENST02", "ENST03"),
                                 selection_of("human", "ENSG02", "ENST09")])
    assert [r.duplicate_of for r in records] == [None, None, "Hsap_ENST01", None]


def test_n_padded_ensembl_cds_is_flagged_incomplete(tmp_path):
    client = mock_client(tmp_path, cds={"ENST01": "NNGAAAGGTTAA"}, protein={"ENST01": "XKG"})
    (record,) = fetch_cds(client, [selection_of("human", "ENSG01", "ENST01")])
    assert flags(record) == ["nonstandard_start(NNG)", "ambiguous_bases(N:2)",
                             "cds_5prime_incomplete(N-padded)"]
    assert record.alignable


def test_translation_mismatch_and_empty_cds(tmp_path):
    client = mock_client(tmp_path, cds={"ENST01": "ATGAAAGGTTAA", "ENST02": "TAA"},
                         protein={"ENST01": "MRG", "ENST02": ""})
    wrong, empty = fetch_cds(client, [selection_of("human", "ENSG01", "ENST01", "ENST02")])
    assert flags(wrong) == ["translation_mismatch(residue 2)"] and wrong.alignable
    assert flags(empty) == ["empty_cds"] and not empty.alignable


def test_ncbi_error_text_becomes_a_failure(tmp_path):
    client = mock_client(tmp_path)
    ncbi = TranscriptSelection(mapping("human", "77", "ncbi"), (
        TranscriptChoice("ncbi", "NM_000000009.1", None, None, "refseq_nm", 1),))
    (failure,) = fetch_cds(client, [ncbi])
    assert isinstance(failure, CdsFailure) and failure.reason == "ncbi_error"


def test_ncbi_partial_cds_and_multiple_cds(tmp_path):
    fasta = {
        "XM_000000001.1": ">lcl|XM_000000001.1_cds_XP_000000001.1_1 [protein_id=XP_000000001.1] "
                          "[location=<1..9] [gbkey=CDS]\nGGTAAATAA\n",
        "XM_000000002.1": ">lcl|XM_000000002.1_cds_XP_000000002.1_1 [protein_id=XP_000000002.1] "
                          "[location=1..>6] [gbkey=CDS]\nATGAAA\n",
        "NM_000000003.1": ">lcl|NM_000000003.1_cds_NP_1_1 [location=1..9]\nATGAAATAA\n"
                          ">lcl|NM_000000003.1_cds_NP_2_2 [location=20..28]\nATGGGTTAA\n",
    }
    client = mock_client(tmp_path, fasta=fasta)
    choices = tuple(TranscriptChoice("ncbi", accession, None, None, "refseq_xm", 1)
                    for accession in fasta)
    five, three, two = fetch_cds(client, [
        TranscriptSelection(mapping("human", "77", "ncbi"), choices)])
    assert flags(five) == ["nonstandard_start(GGT)", "cds_5prime_incomplete(flagged by source)"]
    assert five.choice.protein_id == "XP_000000001.1"
    assert flags(three) == ["no_terminal_stop", "cds_3prime_incomplete(flagged by source)"]
    assert isinstance(two, CdsFailure) and two.reason == "ncbi_cds_count"


def test_parse_fasta():
    assert parse_fasta(">a b\nAC\nGT\n\n>c\nTT\n") == [("a b", "ACGT"), ("c", "TT")]
    assert parse_fasta("") == []


def test_reference_through_the_flybase_fallback(tmp_path):
    isoforms = [("FBpp0000020", "FBtr0000002", "ATGAAAGGTTAA"),
                ("FBpp0000010", "FBtr0000001", "ATGAAAGGTTAA"),
                ("FBpp0000030", "FBtr0000003", "ATGAAATAA")]
    rna = gene("FBgn0000001", [transcript("FBtr0000009", "ncRNA", canonical=True)], "ncRNA")
    client = mock_client(tmp_path, genes=[rna], flybase={"FBgn0000001": flybase_body(isoforms)})
    reference = mapping("fly", "FBgn0000001")
    selections = select_transcripts(client, [reference], flybase_release=FLYBASE_RELEASE)
    (record,) = fetch_cds(client, selections, role="query", flybase_release=FLYBASE_RELEASE)
    assert (record.seq_id, record.role, record.choice.source) == (
        "Dmel_FBtr0000001", "query", "flybase")
    assert record.cds == "ATGAAAGGTTAA" and record.choice.protein_id == "FBpp0000010"
    assert record.flags == () and record.source_protein is None

    everything = select_transcripts(client, [reference], all_transcripts=True,
                                    flybase_release=FLYBASE_RELEASE)
    records = fetch_cds(client, everything, role="query", flybase_release=FLYBASE_RELEASE)
    assert [(r.seq_id, r.duplicate_of) for r in records] == [
        ("Dmel_FBtr0000001", None), ("Dmel_FBtr0000002", "Dmel_FBtr0000001"),
        ("Dmel_FBtr0000003", None)]
    # Without the release there is no cache namespace to read the record from.
    (failure,) = fetch_cds(client, selections, role="query")
    assert isinstance(failure, CdsFailure) and failure.reason == "no_flybase_release"


def test_ensembl_records_in_the_recorded_cache_match_the_endpoint(offline_client):
    (record,) = records_for(offline_client, [mapping("zebrafish", "ENSDARG00000087554")])
    tid = record.choice.transcript_id
    raw = ep.ensembl_sequence(offline_client, [tid], "cds")[tid].data["seq"]
    assert record.cds == raw.upper() and record.choice.version == 3
