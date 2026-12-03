"""Whole-pipeline tests: the recorded HTTP cache plus the real FlyBase tables in data/.

They fail with the ReferenceMissing message if the pinned release is not in
data/ (run ``python scripts/download_reference.py --release fb_2026_03``).
"""

from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest

from conftest import FIXTURES, FLYBASE_RELEASE
from orthology_file import write_orthology_file
from wingman.http import CacheMiss
from wingman.models import MANIFEST_COLUMNS, AmbiguousSymbol, PipelineOptions
from wingman.pipeline import run_pipeline, unique_seq_ids
from wingman.reference import ReferenceMissing
from wingman.species import BY_TOKEN, ORTHOLOG_SPECIES

DATA = Path(__file__).resolve().parents[1] / "data"


def options(**kw):
    return PipelineOptions(reference_dir=DATA, flybase_release=FLYBASE_RELEASE,
                           cache_dir=FIXTURES / "http", offline=True, **kw)


def column(result, name):
    return [row[name] for row in result.rows]


def test_cdk1_one_clean_row_per_species():
    stages = []
    result = run_pipeline("Cdk1", options(), lambda *call: stages.append(call))
    assert (result.fbgn, result.resolved.symbol) == ("FBgn0004106", "Cdk1")
    assert column(result, "role") == ["query"] + ["ortholog"] * 7
    assert column(result, "species") == ["fly"] + [s.token for s in ORTHOLOG_SPECIES]
    assert set(column(result, "status")) == {"ok"}
    assert set(column(result, "qc_flags")) == {""}
    assert set(column(result, "terminal_stop")) == {"Y"}
    assert Counter(column(result, "route")) == {
        "reference": 1, "alliance_xref": 6, "ensembl_xref": 1}
    assert all(tuple(row.values) == MANIFEST_COLUMNS for row in result.rows)
    assert [r.seq_id for r in result.records] == column(result, "seq_id")
    assert len(set(column(result, "seq_id"))) == 8
    assert [r.role for r in result.records] == ["query"] + ["ortholog"] * 7
    meta = result.metadata
    assert (meta.alliance_release, meta.ensembl_release, meta.ensembl_genomes_release,
            meta.flybase_release) == ("9.2.0", "116", "63", FLYBASE_RELEASE)
    assert [s for s, done, total in stages if done == total] == [
        "resolve", "orthologs", "idmap", "transcripts", "cds"]
    assert stages[-1] == ("cds", 8, 8)
    assert any(line.startswith("cache hit") for line in result.log)


def test_query_forms_reach_the_same_gene():
    for query in ("FBgn0004106", "CG5363", "CDK1"):
        result = run_pipeline(query, options(species=(BY_TOKEN["yeast"],)))
        assert result.fbgn == "FBgn0004106" and result.query == query
        assert column(result, "symbol") == ["Cdk1", "CDC28"]
        assert column(result, "query") == [query, query]


def test_tin_stringent_matches_the_recorded_set():
    result = run_pipeline("tin", options())
    found = sorted(zip(column(result, "species")[1:], column(result, "symbol")[1:], strict=True))
    assert found == sorted([
        ("human", "NKX2-2"),
        ("mouse", "Nkx2-3"), ("mouse", "Nkx2-5"), ("mouse", "Nkx2-6"),
        ("rat", "Nkx2-3"), ("rat", "Nkx2-5"), ("rat", "Nkx2-6"), ("rat", "Nkx2-8"),
        ("zebrafish", "nkx2-5"), ("xtropicalis", "nkx2-2"),
        ("worm", "ceh-27"), ("worm", "ceh-28"),
    ])
    assert set(column(result, "status")) == {"ok"}
    assert not any(flag for flag in column(result, "qc_flags"))


def test_tin_all_includes_an_ncbi_route_gene():
    result = run_pipeline("tin", options(stringency="all"))
    assert len(result.rows) == 70 and set(column(result, "status")) == {"ok"}
    assert ("human", "NKX2-5") in set(zip(column(result, "species"), column(result, "symbol"),
                                          strict=True))
    (ncbi,) = [row for row in result.rows if row["route"] == "ncbi"]
    assert (ncbi["species"], ncbi["source"]) == ("xtropicalis", "ncbi")
    assert ncbi["seq_id"].startswith("Xtro_") and int(ncbi["cds_length"]) > 0
    # Retired rat Ensembl IDs are noted, and their genes still map.
    assert any("ENSRNOG00000060782" in line for line in result.log)


def test_mitochondrial_query_has_no_false_internal_stops():
    result = run_pipeline("mt:CoI", options())
    assert len(result.rows) == 8 and set(column(result, "status")) == {"ok"}
    assert set(column(result, "genetic_code")) == {"2", "3", "5"}
    assert column(result, "qc_flags") == ["nonstandard_start(TCG)"] + [""] * 7
    assert result.records[0].seq_id == "Dmel_FBtr0100861"


def test_zero_orthologs_is_a_result_with_the_query_row_only():
    result = run_pipeline("rpr", options())
    assert column(result, "role") == ["query"] and len(result.records) == 1
    bare = run_pipeline("rpr", options(reference=False))
    assert bare.rows == () and bare.records == ()


def test_all_transcripts_marks_identical_cds():
    result = run_pipeline("Cdk1", options(all_transcripts=True))
    assert len(result.rows) == 36 and set(column(result, "status")) == {"ok"}
    assert column(result, "role").count("query") == 1  # the reference stays one transcript
    duplicates = [row for row in result.rows if row["duplicate_of"]]
    assert duplicates
    by_id = {record.seq_id: record for record in result.records}
    for row in duplicates:
        assert by_id[row["seq_id"]].cds == by_id[row["duplicate_of"]].cds
        assert by_id[row["seq_id"]].mapping.gene_curie == \
            by_id[row["duplicate_of"]].mapping.gene_curie


def test_forced_ncbi_route_gives_the_same_cds():
    yeast = (BY_TOKEN["yeast"],)
    ensembl = run_pipeline("Cdk1", options(species=yeast, reference=False))
    ncbi = run_pipeline("Cdk1", options(species=yeast, reference=False, routes=("ncbi",)))
    (row,) = ncbi.rows
    assert (row["route"], row["source"], row["transcript_id"]) == (
        "ncbi", "ncbi", "NM_001178508.3")
    assert ncbi.records[0].cds == ensembl.records[0].cds
    assert ensembl.rows[0]["route"] == "ensembl_xref"


def test_best_only_and_species_filter():
    result = run_pipeline("mt:CoI", options(best_only=True, species=(BY_TOKEN["yeast"],)))
    assert column(result, "symbol") == ["mt:CoI", "COX1"]


def test_ambiguous_query_raises_with_candidates():
    with pytest.raises(AmbiguousSymbol) as error:
        run_pipeline("Dl", options())
    assert {c.symbol for c in error.value.candidates} == {"Delta", "dl"}
    with pytest.raises(AmbiguousSymbol):
        run_pipeline("h", options())


def test_unknown_symbol_offline_is_a_cache_miss():
    """The Alliance search fallback cannot run offline, so the miss is reported as such."""
    with pytest.raises(CacheMiss, match="alliance.search"):
        run_pipeline("no_such_gene_xyz", options())


def test_missing_tables_raise_reference_missing(tmp_path):
    with pytest.raises(ReferenceMissing, match="download_reference.py"):
        run_pipeline("Cdk1", PipelineOptions(reference_dir=tmp_path, offline=True,
                                             cache_dir=FIXTURES / "http"))


def test_two_genes_on_one_transcript_keep_seq_id_unique():
    result = run_pipeline("Cdk1", options(species=(BY_TOKEN["human"],), reference=False))
    (record,) = result.records
    alias = replace(record, mapping=replace(record.mapping, gene_curie="HGNC:0", symbol="ALIAS"))
    kept, dropped = unique_seq_ids([record, alias])
    assert kept is record
    assert (dropped.reason, dropped.mapping.symbol) == ("same_transcript_as:HGNC:1722", "ALIAS")
    assert unique_seq_ids([record, record]) == [record, record]  # same gene: left alone


def test_orthologs_from_the_bulk_file(flybase_dir):
    """Synthetic FlyBase tables and orthology file; everything after stage 2 from the cache."""
    write_orthology_file(flybase_dir)
    common = {"reference_dir": flybase_dir, "cache_dir": FIXTURES / "http", "offline": True}
    from_file = run_pipeline("Cdk1", PipelineOptions(orthology_source="file", **common))
    from_api = run_pipeline("Cdk1", PipelineOptions(**common))
    assert column(from_file, "seq_id") == column(from_api, "seq_id")
    assert [r.cds for r in from_file.records] == [r.cds for r in from_api.records]
    assert column(from_file, "methods_matched") == column(from_api, "methods_matched")
    assert set(column(from_file, "stringency_class")[1:]) == {"strict"}
    assert set(column(from_file, "confidence")) == {""}
    source = from_file.metadata.parameters["orthology_source"]
    assert source.startswith("file ORTHOLOGY-ALLIANCE_COMBINED_99.tsv.gz (Alliance 9.0.0")
    assert from_api.metadata.parameters["orthology_source"] == "api"
    # No ortholog request was made: the log has no orthologs endpoint line.
    assert not any("alliance.orthologs" in line for line in from_file.log)


def test_bulk_file_limits(flybase_dir):
    common = {"reference_dir": flybase_dir, "cache_dir": FIXTURES / "http", "offline": True}
    with pytest.raises(ReferenceMissing, match="--orthology"):
        run_pipeline("Cdk1", PipelineOptions(orthology_source="file", **common))
    with pytest.raises(ValueError, match="stringent set only"):
        run_pipeline("Cdk1", PipelineOptions(orthology_source="file", stringency="all",
                                             **common))
    with pytest.raises(ValueError, match="orthology_source"):
        run_pipeline("Cdk1", PipelineOptions(orthology_source="guess", **common))
