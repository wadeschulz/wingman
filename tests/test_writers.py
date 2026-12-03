"""Output writers: FASTA, manifest, run log, batch summary."""

from __future__ import annotations

import csv
import io
from dataclasses import replace

import pandas as pd
import pytest

from wingman import writers
from wingman.models import (
    MANIFEST_COLUMNS,
    REFERENCE_ROUTE,
    STATUS_FAILED,
    STATUS_OK,
    STATUS_SKIPPED,
    CdsAnalysis,
    CdsRecord,
    GeneMapping,
    ManifestRow,
    PipelineResult,
    QcFlag,
    ResolvedGene,
    RunMetadata,
    TranscriptChoice,
    make_seq_id,
)
from wingman.species import BY_TOKEN, FLY, Species

FBGN = "FBgn0004106"
RETRIEVED = "2026-12-03"


def make_record(
    species: Species,
    curie: str,
    symbol: str,
    transcript_id: str,
    *,
    role: str = "ortholog",
    cds: str = "ATGAAATAA",
    flags: tuple[QcFlag, ...] = (),
) -> CdsRecord:
    reference = role == "query"
    mapping = GeneMapping(
        species=species,
        gene_curie=curie,
        symbol=symbol,
        route=REFERENCE_ROUTE if reference else "alliance_xref",
        source="ensembl",
        source_gene_id=curie.split(":", 1)[1] if reference else f"ENSG_{symbol}",
    )
    choice = TranscriptChoice(
        source="ensembl",
        transcript_id=transcript_id,
        version=None if reference else 4,
        protein_id=None,
        reason="canonical",
        genetic_code=1,
        is_canonical=True,
    )
    body = cds[:-3] if cds else ""
    analysis = CdsAnalysis(
        cds_raw=cds,
        genetic_code=1,
        codons=tuple(body[i : i + 3] for i in range(0, len(body), 3)),
        terminal_stop=cds[-3:] or None,
        leftover="",
        protein_display="M" + "K" * max(len(body) // 3 - 1, 0) if body else "",
        sec_positions=(),
        flags=flags,
    )
    return CdsRecord(
        seq_id=make_seq_id(species, transcript_id),
        role=role,
        mapping=mapping,
        choice=choice,
        analysis=analysis,
        source_protein=None,
        retrieved=RETRIEVED,
    )


def make_row(query: str, resolved: ResolvedGene, **values: str) -> ManifestRow:
    row = dict.fromkeys(MANIFEST_COLUMNS, "")
    row.update(query=query, query_symbol=resolved.symbol, query_fbgn=resolved.fbgn)
    row.update(retrieved=RETRIEVED, status=STATUS_OK)
    unknown = set(values) - set(MANIFEST_COLUMNS)
    assert not unknown, unknown
    row.update(values)
    return ManifestRow(row)


def row_for(query: str, resolved: ResolvedGene, record: CdsRecord, **values: str) -> ManifestRow:
    base = {
        "seq_id": record.seq_id,
        "role": record.role,
        "species": record.species.token,
        "taxon": record.species.taxon,
        "gene_id": record.mapping.gene_curie,
        "symbol": record.mapping.symbol,
        "route": record.mapping.route or "",
        "source_gene_id": record.mapping.source_gene_id or "",
        "transcript_id": record.choice.transcript_id,
        "transcript_reason": record.choice.reason,
        "genetic_code": str(record.choice.genetic_code),
        "cds_length": str(len(record.cds)),
        "protein_length": str(len(record.analysis.codons)),
        "terminal_stop": "Y" if record.analysis.terminal_stop else "N",
        "qc_flags": ";".join(str(flag) for flag in record.flags),
        "source": record.choice.source,
    }
    return make_row(query, resolved, **{**base, **values})


def make_result(
    *,
    query: str = "Cdk1",
    symbol: str = "Cdk1",
    fbgn: str = FBGN,
    orthologs: bool = True,
    extra_rows: tuple[dict[str, str], ...] = (),
    parameters: dict[str, str] | None = None,
) -> PipelineResult:
    """A query record, optionally two ortholog records, plus any record-less rows."""
    resolved = ResolvedGene(query, fbgn, symbol, "CG5363", "symbol")
    query_record = make_record(FLY, f"FB:{fbgn}", symbol, "FBtr0080051", role="query")
    records = [query_record]
    rows = [row_for(query, resolved, query_record)]
    if orthologs:
        human = make_record(
            BY_TOKEN["human"], "HGNC:1722", "CDK1", "ENST00000395284", cds="ATG" + "GCT" * 49 + "TGA"
        )
        mouse = make_record(BY_TOKEN["mouse"], "MGI:88351", "Cdk1", "ENSMUST00000020099")
        records += [human, mouse]
        orthology = {"stringency_class": "strict", "confidence": "high"}
        rows.append(
            row_for(
                query, resolved, human, best="Y", best_reverse="Y",
                methods_matched="OMA;PANTHER;Ensembl Compara",
                methods_matched_count="3", methods_total="12", transcript_version="4", **orthology,
            )
        )
        rows.append(
            row_for(
                query, resolved, mouse, best="Y", best_reverse="N",
                methods_matched="OMA", methods_matched_count="1", methods_total="11", **orthology,
            )
        )
    rows += [make_row(query, resolved, **values) for values in extra_rows]
    metadata = RunMetadata(
        tool_version="0.1.0",
        alliance_release="9.2.0",
        ensembl_release="116",
        ensembl_genomes_release="63",
        flybase_release="fb_2026_03",
        retrieved=RETRIEVED,
        parameters=parameters
        if parameters is not None
        else {"species": "human,mouse", "stringency": "stringent", "best_only": "False"},
    )
    log = ("resolve: Cdk1 -> FBgn0004106 (symbol)", "orthologs: 2 kept", "cds: 3 fetched")
    return PipelineResult(query, resolved, tuple(rows), tuple(records), metadata, log)


def fasta_entries(text: str) -> list[tuple[str, list[str]]]:
    entries: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        if line.startswith(">"):
            entries.append((line[1:], []))
        else:
            entries[-1][1].append(line)
    return entries


def read_with_pandas(text: str) -> pd.DataFrame:
    return pd.read_csv(
        io.StringIO(text),
        sep="\t",
        skiprows=writers.manifest_header_lines(text),
        dtype=str,
        keep_default_na=False,
        quoting=csv.QUOTE_NONE,
    )


SKIPPED = {
    "role": "ortholog", "species": "yeast", "taxon": "NCBITaxon:559292",
    "gene_id": "SGD:S000000364", "symbol": "CDC28", "status": STATUS_SKIPPED,
    "reason": "no_route",
}
FAILED = {
    "role": "ortholog", "species": "worm", "taxon": "NCBITaxon:6239",
    "gene_id": "WB:WBGene00000405", "symbol": "cdk-1", "route": "alliance_xref",
    "transcript_id": "T05G5.3.1", "status": STATUS_FAILED, "reason": "not_returned",
}


# ------------------------------------------------------------------------------ FASTA


def test_fasta_headers_follow_the_spec_format():
    headers = [header for header, _ in fasta_entries(writers.fasta_text(make_result()))]
    fly = "Dmel_FBtr0080051 species=fly gene=FB:FBgn0004106 symbol=Cdk1 transcript=FBtr0080051"
    human = "Hsap_ENST00000395284 species=human gene=HGNC:1722 symbol=CDK1"
    mouse = "Mmus_ENSMUST00000020099 species=mouse gene=MGI:88351 symbol=Cdk1"
    assert headers == [
        f"{fly} best=NA best_rev=NA methods=NA",
        f"{human} transcript=ENST00000395284 best=Y best_rev=Y methods=3/12",
        f"{mouse} transcript=ENSMUST00000020099 best=Y best_rev=N methods=1/11",
    ]


def test_fasta_first_token_is_the_unique_seq_id():
    result = make_result()
    first_tokens = [header.split(" ")[0] for header, _ in fasta_entries(writers.fasta_text(result))]
    assert first_tokens == [record.seq_id for record in result.records]
    assert len(set(first_tokens)) == len(first_tokens)


def test_fasta_sequence_is_wrapped_at_60_columns():
    result = make_result()
    entries = fasta_entries(writers.fasta_text(result))
    for record, (_, lines) in zip(result.records, entries, strict=True):
        assert "".join(lines) == record.cds
        assert all(len(line) == 60 for line in lines[:-1])
        assert 0 < len(lines[-1]) <= 60
    assert [len(line) for line in entries[1][1]] == [60, 60, 33]


def test_fasta_sequence_of_exactly_60_bases_has_no_blank_line():
    result = make_result(orthologs=False)
    record = make_record(FLY, f"FB:{FBGN}", "Cdk1", "FBtr0080051", role="query", cds="ATG" * 20)
    text = writers.fasta_text(replace(result, records=(record,)))
    assert text.splitlines()[1:] == ["ATG" * 20]
    assert text.endswith("ATG\n")


@pytest.mark.parametrize("symbol", ["mt:CoI", "l(1)10Cb"])
def test_fasta_header_keeps_awkward_symbol_characters(symbol):
    text = writers.fasta_text(make_result(query=symbol, symbol=symbol, orthologs=False))
    header = text.splitlines()[0]
    assert f" symbol={symbol} " in header
    assert len(header.split(" ")) == 8


def test_fasta_header_values_never_contain_whitespace():
    record = make_record(BY_TOKEN["human"], "HGNC:1 2", "odd\tsym bol\n", "ENST 1")
    header = writers.fasta_header(record)
    fields = header.split(" ")
    assert len(header.split()) == len(fields) == 8
    assert fields[0] == "Hsap_ENST_1"
    assert fields[2:5] == ["gene=HGNC:1_2", "symbol=odd_sym_bol", "transcript=ENST_1"]
    assert fields[5:] == ["best=NA", "best_rev=NA", "methods=NA"]


def test_fasta_leaves_out_rows_without_a_record():
    result = make_result(extra_rows=(SKIPPED, FAILED))
    text = writers.fasta_text(result)
    assert len(result.rows) == 5
    assert text.count(">") == 3
    assert "CDC28" not in text and "cdk-1" not in text


def test_fasta_record_with_empty_cds_is_a_header_only():
    result = make_result(orthologs=False)
    empty = make_record(
        BY_TOKEN["human"], "HGNC:1722", "CDK1", "ENST1", cds="", flags=(QcFlag("empty_cds"),)
    )
    text = writers.fasta_text(replace(result, records=(*result.records, empty)))
    assert text.splitlines()[-1].startswith(">Hsap_ENST1 ")
    assert "\n\n" not in text


# --------------------------------------------------------------------------- manifest


def test_manifest_layout():
    result = make_result(extra_rows=(SKIPPED, FAILED))
    lines = writers.manifest_text(result).split("\n")
    assert lines[-1] == ""
    n_header = writers.manifest_header_lines("\n".join(lines))
    assert n_header == 12
    assert all(line.startswith("# ") for line in lines[:n_header])
    assert lines[n_header].split("\t") == list(MANIFEST_COLUMNS)
    body = lines[n_header + 1 : -1]
    assert len(body) == len(result.rows) == 5
    assert all(len(line.split("\t")) == len(MANIFEST_COLUMNS) for line in body)


def test_manifest_header_block_names_releases_query_and_parameters():
    metadata, _ = writers.read_manifest(writers.manifest_text(make_result()))
    assert metadata == {
        "wingman_version": "0.1.0",
        "alliance_release": "9.2.0",
        "ensembl_release": "116",
        "ensembl_genomes_release": "63",
        "flybase_release": "fb_2026_03",
        "retrieved": RETRIEVED,
        "query": "Cdk1",
        "query_fbgn": FBGN,
        "query_symbol": "Cdk1",
        "param.species": "human,mouse",
        "param.stringency": "stringent",
        "param.best_only": "False",
    }


def test_manifest_round_trips_through_read_manifest():
    result = make_result(extra_rows=(SKIPPED, FAILED))
    _, rows = writers.read_manifest(writers.manifest_text(result))
    assert rows == [row.values for row in result.rows]
    assert [row["status"] for row in rows] == ["ok", "ok", "ok", "skipped", "failed"]
    assert rows[3]["seq_id"] == "" and rows[3]["reason"] == "no_route"


def test_manifest_round_trips_through_pandas():
    result = make_result(extra_rows=(SKIPPED, FAILED))
    text = writers.manifest_text(result)
    frame = read_with_pandas(text)
    assert list(frame.columns) == list(MANIFEST_COLUMNS)
    assert frame.to_dict("records") == [row.values for row in result.rows]
    commented = pd.read_csv(
        io.StringIO(text), sep="\t", comment="#", dtype=str, keep_default_na=False
    )
    assert commented.to_dict("records") == [row.values for row in result.rows]


def test_manifest_value_with_hash_or_quote_survives_when_the_header_block_is_skipped():
    awkward = {**SKIPPED, "symbol": 'l(2)#5 "x', "reason": "NA"}
    result = make_result(query="#Cdk1: x", extra_rows=(awkward,))
    text = writers.manifest_text(result)
    expected = [row.values for row in result.rows]

    metadata, rows = writers.read_manifest(text)
    assert metadata["query"] == "#Cdk1: x"
    assert rows == expected
    assert read_with_pandas(text).to_dict("records") == expected

    # comment="#" cuts every line at the first "#", wherever it is: not a safe way to read.
    commented = pd.read_csv(
        io.StringIO(text), sep="\t", comment="#", dtype=str, keep_default_na=False,
        quoting=csv.QUOTE_NONE,
    )
    assert commented.to_dict("records") != expected


@pytest.mark.parametrize("symbol", ["mt:CoI", "l(1)10Cb"])
def test_manifest_keeps_awkward_symbols(symbol):
    result = make_result(query=symbol, symbol=symbol)
    metadata, rows = writers.read_manifest(writers.manifest_text(result))
    assert metadata["query"] == metadata["query_symbol"] == symbol
    assert {row["query_symbol"] for row in rows} == {symbol}
    assert rows[0]["symbol"] == symbol


def test_manifest_with_zero_orthologs_has_the_query_row_only():
    result = make_result(orthologs=False)
    text = writers.manifest_text(result)
    _, rows = writers.read_manifest(text)
    assert len(rows) == 1
    assert rows[0]["role"] == "query" and rows[0]["seq_id"] == "Dmel_FBtr0080051"
    assert len(read_with_pandas(text)) == 1
    assert writers.fasta_text(result).count(">") == 1


def test_manifest_sanitises_tabs_and_line_breaks():
    dirty = {**FAILED, "reason": "http_500\tbad\r\ngateway", "symbol": "a b"}
    result = make_result(
        query="Cdk1\t\n", extra_rows=(dirty,), parameters={"spe cies": "human\tmouse\nrat"}
    )
    text = writers.manifest_text(result)
    assert "\r" not in text and " " not in text
    metadata, rows = writers.read_manifest(text)
    assert metadata["query"] == "Cdk1"
    assert metadata["param.spe_cies"] == "human mouse rat"
    assert rows[-1]["reason"] == "http_500 bad gateway"
    assert rows[-1]["symbol"] == "a b"
    assert rows[0]["query"] == "Cdk1 "
    assert len(rows) == len(result.rows)
    assert len(read_with_pandas(text)) == len(result.rows)


def test_manifest_with_no_parameters():
    metadata, rows = writers.read_manifest(writers.manifest_text(make_result(parameters={})))
    assert not any(key.startswith("param.") for key in metadata)
    assert len(rows) == 3


def test_read_manifest_rejects_a_malformed_file():
    text = writers.manifest_text(make_result())
    with pytest.raises(ValueError, match="fields"):
        writers.read_manifest(text + "too\tfew\n")
    with pytest.raises(ValueError, match="column line"):
        writers.read_manifest("# query: Cdk1\n")


# -------------------------------------------------------------------------------- log


def test_log_has_parameters_releases_then_log_lines():
    result = make_result()
    lines = writers.log_text(result).split("\n")
    for expected in (
        "wingman_version: 0.1.0", "alliance_release: 9.2.0", "ensembl_release: 116",
        "ensembl_genomes_release: 63", "flybase_release: fb_2026_03", f"query_fbgn: {FBGN}",
        "param.stringency: stringent", "param.species: human,mouse",
    ):
        assert expected in lines
    blank = lines.index("")
    assert lines[blank + 1 : -1] == list(result.log)
    assert lines[-1] == ""


def test_log_keeps_one_line_per_log_entry():
    result = replace(make_result(), log=("first\nsecond", "third"))
    assert writers.log_text(result).endswith("\nfirst second\nthird\n")


# ------------------------------------------------------------------------------ files


def test_write_outputs_writes_three_files_named_by_fbgn(tmp_path):
    result = make_result(extra_rows=(SKIPPED,))
    out_dir = tmp_path / "nested" / "out"
    paths = writers.write_outputs(result, out_dir)
    assert paths == {
        "fasta": out_dir / f"{FBGN}_ortholog_cds.fasta",
        "manifest": out_dir / f"{FBGN}_manifest.tsv",
        "log": out_dir / f"{FBGN}_run.log",
    }
    assert sorted(p.name for p in out_dir.iterdir()) == sorted(p.name for p in paths.values())
    assert paths["fasta"].read_bytes() == writers.fasta_text(result).encode("utf-8")
    assert paths["manifest"].read_bytes() == writers.manifest_text(result).encode("utf-8")
    assert paths["log"].read_bytes() == writers.log_text(result).encode("utf-8")
    assert all(b"\r" not in path.read_bytes() for path in paths.values())
    frame = pd.read_csv(
        paths["manifest"], sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE,
        skiprows=writers.manifest_header_lines(paths["manifest"].read_text(encoding="utf-8")),
    )
    assert len(frame) == 4


@pytest.mark.parametrize(
    ("symbol", "fbgn"), [("mt:CoI", "FBgn0013674"), ("l(1)10Cb", "FBgn0001491")]
)
def test_write_outputs_filenames_use_the_fbgn_not_the_symbol(tmp_path, symbol, fbgn):
    result = make_result(query=symbol, symbol=symbol, fbgn=fbgn, orthologs=False)
    paths = writers.write_outputs(result, tmp_path)
    names = sorted(path.name for path in tmp_path.iterdir())
    assert names == sorted(
        [f"{fbgn}_manifest.tsv", f"{fbgn}_ortholog_cds.fasta", f"{fbgn}_run.log"]
    )
    assert f"symbol={symbol} " in paths["fasta"].read_text(encoding="utf-8")


def test_write_outputs_is_utf8_and_overwrites(tmp_path):
    result = make_result(query="Cdk1 éβ")
    writers.write_outputs(make_result(extra_rows=(SKIPPED, FAILED)), tmp_path)
    paths = writers.write_outputs(result, tmp_path)
    text = paths["manifest"].read_bytes().decode("utf-8")
    assert text == writers.manifest_text(result)
    assert "Cdk1 éβ" in text


def test_write_batch_summary(tmp_path):
    entries = [
        {"query": "Cdk1", "status": "ok", "fbgn": FBGN, "symbol": "Cdk1", "rows": "8",
         "message": ""},
        {"query": "Dl", "status": "ambiguous", "message": "'Dl' is ambiguous:\tDl, dl\n"},
        {"query": "nope", "status": "unresolved", "message": "no gene matches", "extra": "x"},
    ]
    path = writers.write_batch_summary(entries, tmp_path / "batch")
    assert path == tmp_path / "batch" / "batch_summary.tsv"
    lines = path.read_text(encoding="utf-8").split("\n")
    assert lines[0].split("\t") == ["query", "status", "fbgn", "symbol", "rows", "message"]
    assert lines[1].split("\t") == ["Cdk1", "ok", FBGN, "Cdk1", "8", ""]
    assert lines[2].split("\t") == ["Dl", "ambiguous", "", "", "", "'Dl' is ambiguous: Dl, dl "]
    assert lines[3].split("\t") == ["nope", "unresolved", "", "", "", "no gene matches"]
    assert lines[4:] == [""]


def test_write_batch_summary_with_no_entries(tmp_path):
    path = writers.write_batch_summary([], tmp_path)
    assert path.read_text(encoding="utf-8") == "query\tstatus\tfbgn\tsymbol\trows\tmessage\n"
