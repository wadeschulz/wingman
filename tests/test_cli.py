"""The wingman command, offline: recorded HTTP cache plus the real FlyBase tables."""

from pathlib import Path

import pytest

from conftest import FIXTURES, FLYBASE_RELEASE
from wingman import cli
from wingman.writers import read_manifest

DATA = Path(__file__).resolve().parents[1] / "data"


def run(*args, out):
    return cli.main([*args, "--offline", "--cache-dir", str(FIXTURES / "http"),
                     "--reference-dir", str(DATA), "--flybase-release", FLYBASE_RELEASE,
                     "--out", str(out)])


def manifest(path):
    return read_manifest(path.read_text(encoding="utf-8"))


def test_single_query_writes_three_files(tmp_path, capsys):
    assert run("Cdk1", out=tmp_path) == 0
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "FBgn0004106_manifest.tsv", "FBgn0004106_ortholog_cds.fasta", "FBgn0004106_run.log"]
    header, rows = manifest(tmp_path / "FBgn0004106_manifest.tsv")
    assert header["alliance_release"] == "9.2.0" and header["flybase_release"] == FLYBASE_RELEASE
    assert len(rows) == 8 and {row["status"] for row in rows} == {"ok"}
    fasta = (tmp_path / "FBgn0004106_ortholog_cds.fasta").read_text()
    assert fasta.count(">") == 8
    assert fasta.startswith(">Dmel_FBtr0080051 species=fly gene=FB:FBgn0004106 symbol=Cdk1 ")
    assert "FBgn0004106" in capsys.readouterr().out


def test_symbol_with_awkward_characters_uses_fbgn_filenames(tmp_path):
    assert run("mt:CoI", "--species", "human", "yeast", "--best-only", out=tmp_path) == 0
    _, rows = manifest(tmp_path / "FBgn0013674_manifest.tsv")
    assert [row["symbol"] for row in rows] == ["mt:CoI", "MT-CO1", "COX1"]
    assert not any("internal_stop" in row["qc_flags"] for row in rows)


def test_zero_orthologs_is_success(tmp_path):
    assert run("rpr", out=tmp_path) == 0
    _, rows = manifest(tmp_path / "FBgn0011706_manifest.tsv")
    assert [row["role"] for row in rows] == ["query"]
    assert run("rpr", "--no-reference", out=tmp_path) == 0
    assert manifest(tmp_path / "FBgn0011706_manifest.tsv")[1] == []


def test_ambiguous_query_exits_1_and_lists_candidates(tmp_path, capsys):
    assert run("Dl", out=tmp_path) == 1
    err = capsys.readouterr().err
    assert "FBgn0000463" in err and "FBgn0260632" in err and "Delta" in err
    assert list(tmp_path.iterdir()) == []


def test_batch_continues_past_an_ambiguous_query(tmp_path):
    batch = tmp_path / "queries.txt"
    batch.write_text("# test queries\nCdk1\n\nDl  # two meanings\nrpr\n")
    out = tmp_path / "out"
    assert run("--batch", str(batch), out=out) == 1
    lines = (out / "batch_summary.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["query", "status", "fbgn", "symbol", "rows", "message"]
    summary = [line.split("\t") for line in lines[1:]]
    assert [(row[0], row[1], row[2], row[4]) for row in summary] == [
        ("Cdk1", "ok", "FBgn0004106", "8"), ("Dl", "ambiguous", "", ""),
        ("rpr", "ok", "FBgn0011706", "1")]
    assert (out / "FBgn0004106_manifest.tsv").is_file()
    assert (out / "FBgn0011706_manifest.tsv").is_file()


def test_batch_of_good_queries_exits_0(tmp_path):
    batch = tmp_path / "queries.txt"
    batch.write_text("FBgn0004106\nrpr\n")
    assert run("--batch", str(batch), out=tmp_path / "out") == 0


def test_item_not_in_the_cache_exits_1(tmp_path, capsys):
    assert run("no_such_gene_xyz", out=tmp_path) == 1
    assert "not cached" in capsys.readouterr().err


def test_missing_reference_tables_exit_1(tmp_path, capsys):
    code = cli.main(["Cdk1", "--offline", "--cache-dir", str(FIXTURES / "http"),
                     "--reference-dir", str(tmp_path), "--out", str(tmp_path)])
    assert code == 1
    assert "download_reference.py" in capsys.readouterr().err


@pytest.mark.parametrize("args", [
    [], ["Cdk1", "--batch", "x.txt"], ["--batch", "/no/such/file"],
    ["Cdk1", "--offline", "--refresh"], ["Cdk1", "--species", "dog"],
    ["Cdk1", "--stringency", "loose"],
    ["Cdk1", "--orthologs", "file", "--stringency", "all"], ["Cdk1", "--orthologs", "web"],
])
def test_usage_errors_exit_2(args, capsys):
    with pytest.raises(SystemExit) as error:
        cli.main(args)
    assert error.value.code == 2


def test_read_batch_comments(tmp_path):
    path = tmp_path / "b.txt"
    path.write_text("# header\n\n  tin  \nmt:CoI # mitochondrial\nodd#name\n\t# indented comment\n")
    assert cli.read_batch(path) == ["tin", "mt:CoI", "odd#name"]
