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
    ["Cdk1", "--align", "local"], ["Cdk1", "--pair", "a", "b"],
    ["Cdk1", "--align", "msa", "--pair", "a", "b"], ["Cdk1", "--align", "pairwise", "--pair", "a"],
    ["Cdk1", "--html"], ["Cdk1", "--align", "none", "--html"],
    ["Cdk1", "--tree"], ["Cdk1", "--align", "pairwise", "--tree"],
    ["Cdk1", "--align", "msa", "--html-scheme", "none"], ["Cdk1", "--html-nt-colours"],
    ["Cdk1", "--align", "msa", "--html", "--html-scheme", "rainbow"],
    ["Cdk1", "--align", "msa", "--html", "--html-highlight", "120"],
    ["Cdk1", "--align", "msa", "--html", "--html-level", "codon"],
    ["Cdk1", "--align", "msa", "--html", "--html-layout", "scroll", "--html-wrap", "60"],
    ["Cdk1", "--align", "msa", "--html", "--html-layout", "wrapped", "--html-window", "1", "50"],
    ["Cdk1", "--align", "msa", "--html", "--html-window", "1", "0"],
    ["Cdk1", "--align", "msa", "--html", "--html-wrap", "0"],
    ["Cdk1", "--guide-tree", "nj"], ["Cdk1", "--align", "pairwise", "--guide-tree", "nj"],
    ["Cdk1", "--align", "msa", "--guide-tree", "mst"],
    ["Cdk1", "--gap-open", "12"], ["Cdk1", "--align", "msa", "--gap-extend", "1"],
    ["Cdk1", "--align", "pairwise", "--gap-open", "-10"],
    ["Cdk1", "--align", "pairwise", "--gap-extend", "nan"],
    ["Cdk1", "--align", "pairwise", "--gap-open", "ten"],
])
def test_usage_errors_exit_2(args, capsys):
    with pytest.raises(SystemExit) as error:
        cli.main(args)
    assert error.value.code == 2


def aligned(path):
    """seq_id -> sequence for an aligned FASTA file."""
    out = {}
    for block in path.read_text(encoding="utf-8").strip().split(">")[1:]:
        header, *lines = block.split("\n")
        out[header.split()[0]] = "".join(lines)
    return out


def test_align_msa_writes_the_aligned_fasta_files(tmp_path, capsys):
    assert run("Cdk1", "--align", "msa", out=tmp_path) == 0
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "FBgn0004106_codon_aligned.fasta", "FBgn0004106_manifest.tsv",
        "FBgn0004106_ortholog_cds.fasta", "FBgn0004106_protein_aligned.fasta",
        "FBgn0004106_run.log"]
    proteins = aligned(tmp_path / "FBgn0004106_protein_aligned.fasta")
    codons = aligned(tmp_path / "FBgn0004106_codon_aligned.fasta")
    _, rows = manifest(tmp_path / "FBgn0004106_manifest.tsv")
    assert list(proteins) == list(codons) == [row["seq_id"] for row in rows]
    (width,) = {len(sequence) for sequence in proteins.values()}
    assert {len(sequence) for sequence in codons.values()} == {3 * width}
    assert proteins["Dmel_FBtr0080051"].replace("-", "").startswith("MEDFEKIEKIGEGTYGVVYKG")
    out = capsys.readouterr().out
    assert "msa: 8 sequences" in out and "pyfamsa" in out


def test_align_pairwise_default_and_named_pair(tmp_path, capsys):
    assert run("Cdk1", "--align", "pairwise", out=tmp_path) == 0
    stem = "FBgn0004106_Dmel_FBtr0080051_vs_Hsap_ENST00000395284"
    assert list(aligned(tmp_path / f"{stem}_protein_aligned.fasta")) == [
        "Dmel_FBtr0080051", "Hsap_ENST00000395284"]
    assert (tmp_path / f"{stem}_codon_aligned.fasta").is_file()
    assert "identity 71.7% (213/297)" in capsys.readouterr().out

    assert run("Cdk1", "--align", "pairwise", "--pair", "Scer_YBR160W_mRNA",
               "Cele_T05G5.3.1", out=tmp_path) == 0
    named = tmp_path / "FBgn0004106_Scer_YBR160W_mRNA_vs_Cele_T05G5.3.1_protein_aligned.fasta"
    assert list(aligned(named)) == ["Scer_YBR160W_mRNA", "Cele_T05G5.3.1"]


def test_align_parameters_reach_the_aligner(tmp_path, capsys):
    assert run("tin", "--align", "msa", "--guide-tree", "nj", out=tmp_path / "nj") == 0
    assert "guide tree nj" in capsys.readouterr().out
    assert run("tin", "--align", "msa", out=tmp_path / "upgma") == 0
    assert "guide tree upgma" in capsys.readouterr().out

    assert run("tin", "--align", "pairwise", out=tmp_path / "default") == 0
    assert "gap open -10.0, extend -0.5" in capsys.readouterr().out
    assert run("tin", "--align", "pairwise", "--gap-open", "25", "--gap-extend", "2",
               out=tmp_path / "harsh") == 0
    assert "gap open -25.0, extend -2.0" in capsys.readouterr().out
    default, harsh = (aligned(next((tmp_path / d).glob("*_protein_aligned.fasta")))
                      for d in ("default", "harsh"))
    assert list(default) == list(harsh) and default != harsh
    assert {k: v.replace("-", "") for k, v in default.items()} == \
        {k: v.replace("-", "") for k, v in harsh.items()}


def test_align_with_an_unknown_pair_fails_after_writing_the_fetch_outputs(tmp_path, capsys):
    assert run("Cdk1", "--align", "pairwise", "--pair", "Dmel_FBtr0080051", "nope",
               out=tmp_path) == 1
    assert "nope" in capsys.readouterr().err
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "FBgn0004106_manifest.tsv", "FBgn0004106_ortholog_cds.fasta", "FBgn0004106_run.log"]


def test_align_with_one_sequence_is_success_and_writes_no_alignment(tmp_path, capsys):
    assert run("rpr", "--align", "msa", out=tmp_path) == 0
    assert "no alignment: 1 alignable sequence(s)" in capsys.readouterr().out
    assert not list(tmp_path.glob("*aligned*"))


def test_batch_with_align(tmp_path):
    batch = tmp_path / "queries.txt"
    batch.write_text("Cdk1\nrpr\nmt:CoI\n")
    out = tmp_path / "out"
    assert run("--batch", str(batch), "--align", "msa", out=out) == 0
    assert sorted(p.name for p in out.glob("*_protein_aligned.fasta")) == [
        "FBgn0004106_protein_aligned.fasta", "FBgn0013674_protein_aligned.fasta"]


def test_read_batch_comments(tmp_path):
    path = tmp_path / "b.txt"
    path.write_text("# header\n\n  tin  \nmt:CoI # mitochondrial\nodd#name\n\t# indented comment\n")
    assert cli.read_batch(path) == ["tin", "mt:CoI", "odd#name"]


# ------------------------------------------------------------------- error states


def test_empty_query_and_unusable_batch_files_are_usage_errors(tmp_path, capsys):
    empty = tmp_path / "empty.txt"
    empty.write_text("# nothing here\n\n")
    binary = tmp_path / "binary.txt"
    binary.write_bytes(b"\xff\xfe Cdk1\n")
    for args, message in ((["  "], "QUERY is empty"),
                          (["--batch", str(empty)], "has no queries"),
                          (["--batch", str(binary)], "as UTF-8 text")):
        with pytest.raises(SystemExit) as error:
            run(*args, out=tmp_path / "out")
        assert error.value.code == 2
        assert message in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_output_directory_that_cannot_be_used_fails_before_any_work(tmp_path, capsys,
                                                                    monkeypatch):
    monkeypatch.setattr(cli, "run_pipeline", lambda *a, **kw: pytest.fail("pipeline ran"))
    blocked = tmp_path / "file"
    blocked.write_text("x")
    for out in (blocked, blocked / "sub"):
        assert run("Cdk1", out=out) == 1
        err = capsys.readouterr().err
        assert "cannot write the output files" in err and "Traceback" not in err


def test_damaged_cache_and_reference_table_exit_1_with_one_line(tmp_path, capsys):
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "http_cache.sqlite").write_text("not a database")
    code = cli.main(["Cdk1", "--offline", "--cache-dir", str(cache), "--reference-dir",
                     str(DATA), "--flybase-release", FLYBASE_RELEASE, "--out", str(tmp_path)])
    err = capsys.readouterr().err
    assert code == 1 and err.startswith("error: cannot read the HTTP cache") and err.count("\n") == 1

    reference = tmp_path / "reference"
    reference.mkdir()
    for path in DATA.glob(f"*_{FLYBASE_RELEASE}.tsv.gz"):
        content = path.read_bytes()
        truncated = path.name.startswith("fbgn_annotation")
        (reference / path.name).write_bytes(content[:20000] if truncated else content)
    code = cli.main(["Cdk1", "--offline", "--cache-dir", str(FIXTURES / "http"),
                     "--reference-dir", str(reference), "--out", str(tmp_path)])
    err = capsys.readouterr().err
    assert code == 1 and "cannot be read" in err and "download_reference.py --force" in err
    assert err.count("\n") == 1


def test_a_bug_in_one_query_does_not_stop_a_batch(tmp_path, capsys, monkeypatch):
    real = cli.run_pipeline

    def flaky(query, *args, **kw):
        if query == "tin":
            raise KeyError("surprise")
        return real(query, *args, **kw)

    monkeypatch.setattr(cli, "run_pipeline", flaky)
    batch = tmp_path / "queries.txt"
    batch.write_text("tin\nCdk1\n")
    assert run("--batch", str(batch), out=tmp_path / "out") == 1
    err = capsys.readouterr().err
    assert "error: tin: unexpected KeyError: 'surprise'" in err and "--verbose" in err
    assert "Traceback" not in err
    lines = [line.split("\t") for line in
             (tmp_path / "out" / "batch_summary.tsv").read_text().splitlines()[1:]]
    assert [(line[0], line[1]) for line in lines] == [("tin", "failed"), ("Cdk1", "ok")]
    assert "unexpected KeyError" in lines[0][5]
    assert run("--batch", str(batch), "-v", out=tmp_path / "out") == 1
    assert "Traceback" in capsys.readouterr().err


def test_interrupt_exits_130_without_a_traceback(tmp_path, capsys, monkeypatch):
    real = cli.run_pipeline

    def interrupted(query, *args, **kw):
        if query == "tin":
            raise KeyboardInterrupt
        return real(query, *args, **kw)

    monkeypatch.setattr(cli, "run_pipeline", interrupted)
    batch = tmp_path / "queries.txt"
    batch.write_text("Cdk1\ntin\nrpr\n")
    assert run("--batch", str(batch), out=tmp_path) == 130
    assert "interrupted after 1 of 3 queries" in capsys.readouterr().err
    assert (tmp_path / "FBgn0004106_manifest.tsv").is_file()
    assert not (tmp_path / "batch_summary.tsv").exists()


def test_large_html_page_is_announced(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(cli, "MAX_FULL_CELLS", 1000)
    assert run("Cdk1", "--align", "msa", "--html", out=tmp_path) == 0
    assert "note: the HTML page holds 2,688 codon cells" in capsys.readouterr().err
    assert (tmp_path / "FBgn0004106_alignment.html").is_file()


def test_tree_files(tmp_path, capsys):
    assert run("Cdk1", "--align", "msa", "--tree", out=tmp_path) == 0
    svg = (tmp_path / "FBgn0004106_tree.svg").read_text(encoding="utf-8")
    assert svg.startswith('<svg xmlns="http://www.w3.org/2000/svg"')
    assert svg.count('class="wm-tree-leaf') == 8 and "<script" not in svg
    newick = (tmp_path / "FBgn0004106_tree.nwk").read_text(encoding="utf-8")
    codons = aligned(tmp_path / "FBgn0004106_codon_aligned.fasta")
    assert newick.endswith(";\n") and all(f"{seq_id}:" in newick for seq_id in codons)
    out = capsys.readouterr().out
    assert "FBgn0004106_tree.svg" in out and "FBgn0004106_tree.nwk" in out

    # Fewer than three aligned sequences: the run succeeds and says why there is no tree.
    two = tmp_path / "two"
    assert run("Cdk1", "--species", "human", "--align", "msa", "--tree", out=two) == 0
    assert "no tree: it needs at least 3 aligned sequences" in capsys.readouterr().out
    assert not list(two.glob("*_tree.*")) and (two / "FBgn0004106_codon_aligned.fasta").is_file()
