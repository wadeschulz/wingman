"""Stage 6: alignment invariants, statistics, and the pairwise/MSA agreement check.

Real records come from the pipeline run offline on the recorded cache (needs
the FlyBase tables of the pinned release in data/); edge cases are synthetic.
"""

import math
import random
import re
import shutil
import subprocess
from dataclasses import replace
from functools import cache
from pathlib import Path

import pytest
from Bio.Data import CodonTable
from Bio.Seq import Seq

import wingman.align as align_module
from conftest import FIXTURES, FLYBASE_RELEASE
from wingman import qc
from wingman.align import GUIDE_TREES, AlignParams, align, alignment_key, msa, pairwise
from wingman.align.stats import (
    GAPPED,
    IDENTICAL,
    NONSYNONYMOUS,
    SYNONYMOUS,
    codon_class,
    column_stats,
    pairwise_stats,
    representatives,
)
from wingman.align.translate import AlignedRow, Cell, aligner_input, back_translate
from wingman.cds import fetch_cds
from wingman.http import Client
from wingman.models import (
    CdsRecord,
    GeneMapping,
    Ortholog,
    PipelineOptions,
    TranscriptChoice,
    make_seq_id,
)
from wingman.pipeline import run_pipeline
from wingman.species import BY_TOKEN, FLY
from wingman.transcripts import select_transcripts
from wingman.writers import codon_aligned_text, protein_aligned_text

DATA = Path(__file__).resolve().parents[1] / "data"
CODON = {aa: codon for codon, aa in sorted(
    CodonTable.unambiguous_dna_by_id[1].forward_table.items(), reverse=True)}


@cache
def run(query, **kw):
    return run_pipeline(query, PipelineOptions(
        reference_dir=DATA, flybase_release=FLYBASE_RELEASE, cache_dir=FIXTURES / "http",
        offline=True, **kw))


def make_record(name, cds, *, species="human", code=1, source_protein=None, role="ortholog",
                ortholog=None):
    sp = FLY if species == "fly" else BY_TOKEN[species]
    mapping = GeneMapping(sp, f"TEST:{name}", name, "alliance_xref", "ensembl", f"G{name}")
    choice = TranscriptChoice("ensembl", f"T{name}", None, None, "canonical", code)
    return CdsRecord(make_seq_id(sp, f"T{name}"), role, mapping, choice,
                     qc.analyse(cds, code, source_protein), source_protein, "2026-12-03",
                     ortholog=ortholog)


def from_protein(name, protein, **kw):
    """A record whose CDS encodes ``protein`` (standard code), with a stop codon."""
    return make_record(name, "".join(CODON[aa] for aa in protein) + "TAA", **kw)


def rows_from(aligned, reference=0, species=None):
    """AlignedRows for hand-written aligned proteins (``-`` for gaps)."""
    species = species or ["fly", "human", "mouse", "rat", "zebrafish", "worm", "yeast"]
    rows = []
    for index, text in enumerate(aligned):
        record = from_protein(f"r{index}", text.replace("-", ""), species=species[index],
                              role="query" if index == reference else "ortholog")
        rows.append(AlignedRow(record, index == reference, back_translate(record, text)))
    return rows


@cache
def gpx1():
    """Human GPX1 from the recorded cache: a selenoprotein with U at an in-frame TGA."""
    mapping = GeneMapping(BY_TOKEN["human"], "HGNC:4553", "GPX1", "alliance_xref", "ensembl",
                          "ENSG00000233276")
    with Client(FIXTURES / "http", offline=True) as client:
        (record,) = fetch_cds(client, select_transcripts(client, [mapping]))
    return record


def check_invariants(alignment):
    """I1-I4 of SPEC.md section 4."""
    rows = alignment.rows
    n = alignment.n_columns
    for row in rows:
        analysis = row.record.analysis
        cells = row.cells
        # I1: same column count; nucleotide row is 3C long.
        assert len(cells) == n and len(row.codons_aligned) == 3 * n
        present = [c for c in cells if not c.is_gap]
        # I2a: degapped aligner row equals the aligner input.
        assert "".join(c.aa_aligner for c in present) == aligner_input(row.record)[0]
        # I2b: translating the non-gap codons gives protein_display, apart from U overrides.
        translated = str(Seq("".join(c.codon for c in present)).translate(
            table=analysis.genetic_code)) if all(set(c.codon) <= set("ACGT") for c in present) \
            else None
        display = "".join(c.aa_display for c in present)
        assert display == analysis.protein_display
        if translated is not None:
            expected = "".join("U" if i in analysis.sec_positions else aa
                               for i, aa in enumerate(translated))
            assert expected == display
        # I3: the CDS is recovered from the cells plus the stop and the leftover bases.
        assert ("".join(c.codon for c in present) + (analysis.terminal_stop or "")
                + analysis.leftover) == analysis.cds_raw
        # I4: positions run 1..n over the non-gap cells; gap cells have none.
        assert [c.pos for c in present] == list(range(1, len(present) + 1))
        for c in cells:
            if c.is_gap:
                assert (c.codon, c.aa_display, c.aa_aligner, c.pos) == ("---", "-", "-", None)
            assert set(c.aa_aligner) <= set("ACDEFGHIKLMNPQRSTVWYX-")
    # I1: no column is all gaps.
    for column in range(n):
        assert any(not row.cells[column].is_gap for row in rows)
    # Statistics have one value per column.
    cols = alignment.columns
    assert {len(cols.occupancy), len(cols.identity), len(cols.consensus),
            len(cols.conservation), len(cols.reliable)} == {n}


# ------------------------------------------------------------------------ invariants


@pytest.mark.parametrize("query, kw, n", [
    ("Cdk1", {}, 8), ("mt:CoI", {}, 8), ("tin", {}, 13),
])
def test_invariants_msa_on_recorded_queries(query, kw, n):
    alignment = align(run(query, **kw).records, "msa")
    assert len(alignment.rows) == n and alignment.mode == "msa" and alignment.pairwise is None
    assert alignment.reference.record.role == "query" and alignment.rows[0].is_reference
    assert [row.seq_id for row in alignment.rows] == [r.seq_id for r in run(query).records]
    check_invariants(alignment)


def test_invariants_pairwise_for_every_reference_pair():
    for query in ("Cdk1", "mt:CoI", "tin"):
        records = run(query).records
        for other in records[1:]:
            alignment = align(records, "pairwise", pair=(records[0].seq_id, other.seq_id))
            assert [row.seq_id for row in alignment.rows] == [records[0].seq_id, other.seq_id]
            assert alignment.rows[0].is_reference and not alignment.rows[1].is_reference
            assert alignment.pairwise.length == alignment.n_columns
            check_invariants(alignment)


def test_mitochondrial_rows_keep_their_own_genetic_code():
    alignment = align(run("mt:CoI").records, "msa")
    assert {row.record.analysis.genetic_code for row in alignment.rows} == {2, 3, 5}
    # No row was translated with a stop inside it, so no placeholder came from a stop.
    assert not any(cell.reason == "stop" for row in alignment.rows for cell in row.cells)


def test_all_transcripts_collapses_identical_cds_and_keeps_leftover_bases():
    records = run("Cdk1", all_transcripts=True).records
    alignment = align(records, "msa")
    duplicates = [r.seq_id for r in records if r.duplicate_of]
    assert duplicates and len(alignment.rows) == len(records) - len(duplicates)
    assert {seq_id for seq_id, _ in alignment.excluded} == set(duplicates)
    assert all(reason.startswith("identical_to:") for _, reason in alignment.excluded)
    leftover = [row for row in alignment.rows if row.record.analysis.leftover]
    assert len(leftover) == 2  # the real 3'-truncated human and mouse transcripts
    check_invariants(alignment)


@pytest.mark.parametrize("mode", ["msa", "pairwise"])
def test_selenocysteine_is_a_placeholder_for_the_aligner_and_u_for_display(mode):
    human = gpx1()
    protein = human.analysis.protein_display
    variant = from_protein("variant", protein.replace("U", "C")[:150] + "GS" + protein[150:],
                           species="mouse")
    alignment = align([human, variant], mode)
    check_invariants(alignment)
    (sec,) = [c for c in alignment.rows[0].cells if c.reason == "sec"]
    assert (sec.aa_display, sec.aa_aligner, sec.codon, sec.pos) == ("U", "X", "TGA", 49)
    assert "U" in protein_aligned_text(alignment)
    if mode == "pairwise":  # U against C is neither identical nor similar
        partner = alignment.rows[1].cells[alignment.rows[0].cells.index(sec)]
        assert partner.aa_display == "C"
        assert alignment.pairwise.identical == len(protein) - 1


@pytest.mark.parametrize("mode", ["msa", "pairwise"])
def test_internal_stop_leftover_and_ambiguous_bases(mode):
    base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    cds = "".join(CODON[aa] for aa in base)
    stop = make_record("stop", cds[:30] + "TAG" + cds[33:] + "TAA", species="mouse")
    left = make_record("left", cds + "AC", species="rat")
    ambiguous = make_record("amb", cds[:12] + "NNK" + cds[15:] + "TAA", species="zebrafish")
    clean = from_protein("clean", base, species="fly", role="query")
    assert [f.name for f in stop.flags] == ["internal_stop"]
    assert {f.name for f in left.flags} == {"no_terminal_stop", "leftover_bases"}
    records = [clean, stop, left, ambiguous]
    if mode == "msa":
        alignments = [align(records, "msa")]
    else:
        alignments = [align(records, "pairwise", pair=(clean.seq_id, r.seq_id))
                      for r in records[1:]]
    reasons = {}
    for alignment in alignments:
        check_invariants(alignment)
        for row in alignment.rows:
            for cell in row.cells:
                if cell.reason:
                    reasons[row.record.mapping.symbol] = (cell.reason, cell.aa_display,
                                                          cell.aa_aligner, cell.codon)
    assert reasons == {"stop": ("stop", "*", "X", "TAG"),
                       "amb": ("ambiguous", "X", "X", "NNK")}


# ------------------------------------------------------------------ align() behaviour


def test_row_order_does_not_change_the_alignment():
    records = list(run("tin").records)
    expected = {row.seq_id: row.protein_aligned for row in align(records, "msa").rows}
    shuffled = records[:1] + random.Random(7).sample(records[1:], len(records) - 1)
    again = align(shuffled, "msa")
    assert [row.seq_id for row in again.rows] == [r.seq_id for r in shuffled]
    assert {row.seq_id: row.protein_aligned for row in again.rows} == expected
    assert alignment_key(shuffled, "msa") == alignment_key(records, "msa")


def test_subset_is_realigned_and_has_no_empty_columns():
    records = run("Cdk1").records
    full = align(records, "msa")
    subset = align(records[:3], "msa")
    assert subset.n_columns < full.n_columns  # the worm N-terminal extension is gone
    check_invariants(subset)
    assert alignment_key(records[:3], "msa") != alignment_key(records, "msa")


def test_reference_rules():
    records = run("Cdk1").records
    no_query = align(records[1:], "msa")
    assert [row.is_reference for row in no_query.rows] == [True] + [False] * 6
    default_pair = align(records, "pairwise")
    assert [row.seq_id for row in default_pair.rows] == [records[0].seq_id, records[1].seq_id]
    swapped = align(records, "pairwise", pair=(records[2].seq_id, records[0].seq_id))
    assert swapped.rows[0].seq_id == records[2].seq_id and swapped.rows[0].is_reference


def test_fewer_than_two_sequences_calls_no_aligner(monkeypatch):
    def boom(*args, **kw):
        raise AssertionError("aligner called")
    monkeypatch.setattr(msa, "align_proteins", boom)
    monkeypatch.setattr(pairwise, "align_pair", boom)
    records = run("rpr").records
    for mode in ("msa", "pairwise"):
        one = align(records, mode)
        assert len(one.rows) == 1 and one.rows[0].is_reference and one.pairwise is None
        assert one.rows[0].protein_aligned == records[0].analysis.protein_display
        check_invariants(one)
        none = align([], mode)
        assert none.rows == () and none.n_columns == 0 and none.reference is None


def test_empty_cds_is_excluded():
    empty = make_record("empty", "TAA")
    assert not empty.alignable
    alignment = align([*run("Cdk1").records[:2], empty], "msa")
    assert len(alignment.rows) == 2 and alignment.excluded == ((empty.seq_id, "empty_cds"),)


def test_bad_arguments():
    records = run("Cdk1").records
    with pytest.raises(ValueError, match="mode"):
        align(records, "local")
    with pytest.raises(ValueError, match="not among"):
        align(records, "pairwise", pair=(records[0].seq_id, "nope"))
    with pytest.raises(ValueError, match="two different"):
        align(records, "pairwise", pair=(records[0].seq_id, records[0].seq_id))
    with pytest.raises(ValueError, match="pairwise mode only"):
        align(records, "msa", pair=(records[0].seq_id, records[1].seq_id))


def test_size_guard_leaves_long_proteins_out_of_pairwise(monkeypatch):
    monkeypatch.setattr(align_module, "MAX_PAIRWISE_LENGTH", 300)
    records = run("Cdk1").records  # the zebrafish protein has 302 residues
    alignment = align(records, "pairwise", pair=(records[0].seq_id, "Drer_ENSDART00000122407"))
    assert len(alignment.rows) == 1 and alignment.pairwise is None
    assert alignment.excluded == (("Drer_ENSDART00000122407", "too_long_for_pairwise"),)
    assert "longer than 300" in alignment.warnings[0]


def test_aligners_refuse_gaps_and_empty_input():
    params = AlignParams()
    for bad in (["MKT", ""], ["MK-T", "MKT"]):
        with pytest.raises(ValueError):
            msa.align_proteins(bad, params)
        with pytest.raises(ValueError):
            pairwise.align_pair(bad[0], bad[1], params)
    with pytest.raises(ValueError):
        msa.align_proteins(["MKT"], params)
    assert msa.align_proteins(["MKTAYIAK", "MKTAYIAK", "MKTYIAK"], params) == [
        "MKTAYIAK", "MKTAYIAK", "MKT-YIAK"]  # input order, duplicates kept


def test_parameters_are_recorded_and_change_the_key():
    records = run("Cdk1").records[:2]
    alignment = align(records, "pairwise")
    assert "BLOSUM62" in alignment.aligner and "end gaps 0.0" in alignment.aligner
    assert "guide tree upgma" in align(records, "msa").aligner
    harsh = AlignParams(open_gap_score=-20.0)
    assert alignment_key(records, "pairwise", harsh) != alignment_key(records, "pairwise")
    assert alignment_key(records, "pairwise") != alignment_key(records, "msa")
    assert alignment_key(records, "pairwise", pair=(records[1].seq_id, records[0].seq_id)) != \
        alignment_key(records, "pairwise")


def test_every_guide_tree_is_accepted_by_famsa_and_no_other():
    records = run("tin").records
    for guide_tree in GUIDE_TREES:
        alignment = align(records, "msa", AlignParams(guide_tree=guide_tree))
        assert f"guide tree {guide_tree}" in alignment.aligner
        check_invariants(alignment)
    for bad in ("UPGMA", "mst", "parttree", ""):
        with pytest.raises(ValueError, match="guide tree must be one of"):
            AlignParams(guide_tree=bad)


def test_gap_scores_are_validated_and_used():
    for name in ("open_gap_score", "extend_gap_score", "end_gap_score"):
        for bad in (1.0, math.nan, -math.inf, "10", True):
            with pytest.raises(ValueError, match=name):
                AlignParams(**{name: bad})
    assert AlignParams.from_penalties() == AlignParams()
    assert AlignParams.from_penalties("nj", 12, 1) == AlignParams("nj", -12.0, -1.0)
    assert str(AlignParams.from_penalties(gap_open=0).open_gap_score) == "0.0"  # not -0.0
    for bad in (-1.0, math.nan, math.inf):
        with pytest.raises(ValueError, match="gap penalty"):
            AlignParams.from_penalties(gap_extend=bad)
    # A dearer gap opening leaves fewer gaps between fly tin and its first ortholog.
    records = run("tin").records
    default = align(records, "pairwise").pairwise
    harsh = align(records, "pairwise", AlignParams.from_penalties(gap_open=25)).pairwise
    assert harsh.gap_openings < default.gap_openings


# ------------------------------------------------------------------------ statistics


def test_column_statistics_on_a_hand_alignment():
    rows = rows_from(["MKAW-", "MKGWL", "MRGW-", "MR-W-"])
    stats = column_stats(rows)
    assert stats.occupancy == (1.0, 1.0, 0.75, 1.0, 0.25)
    assert stats.identity == (1.0, 0.5, 0.5, 1.0, 0.25)
    # Column 2: K and R tie, the reference has K. Column 3: G is modal. Column 5: too empty.
    assert stats.consensus == "MKGW-"
    assert stats.conservation[0] == 1.0 and stats.conservation[4] == 0.25
    assert 0 < stats.conservation[1] < 1
    assert stats.reliable[4] is False


def test_consensus_tie_breaks_without_the_reference_residue():
    # I and L tie with V against a reference A; BLOSUM62 favours I or L over each other
    # equally, so the sum decides, then the alphabet.
    stats = column_stats(rows_from(["A", "I", "I", "L", "L", "V"],
                                   species=["fly", "human", "mouse", "rat", "zebrafish", "worm"]))
    assert stats.consensus in ("I", "L")
    assert column_stats(rows_from(["A", "W", "W", "C", "C"])).consensus == "W"  # W-W scores 11


def test_placeholder_never_wins_consensus_or_counts_as_identity():
    human = gpx1()
    copies = [replace(human, seq_id=f"copy{i}",
                      mapping=replace(human.mapping, species=BY_TOKEN[token]))
              for i, token in enumerate(["mouse", "rat"])]
    alignment = align([human, *copies], "msa")
    column = next(i for i, c in enumerate(alignment.rows[0].cells) if c.reason == "sec")
    assert alignment.columns.consensus[column] == "-"
    assert alignment.columns.identity[column] == 0.0
    assert alignment.columns.identity[column - 1] == 1.0


def test_reliability_mask_follows_similarity_to_the_reference():
    good = "MKTAYIAKQRQISFVKSHFSRQ"
    junk = "WWWWWWWWWWWWWWWWWWWWWW"
    rows = rows_from([good + good, good + junk])
    reliable = column_stats(rows).reliable
    assert all(reliable[:15]) and not any(reliable[-15:])


def test_one_representative_per_species():
    def evidence(best, reverse, methods):
        return Ortholog(BY_TOKEN["mouse"], "MGI:1", "x", best, reverse, None, True, False,
                        tuple("abcdefghi"[:methods]), 9)
    protein = "MKTAYIAKQR"
    rows = [
        AlignedRow(r, r.role == "query", back_translate(r, protein)) for r in (
            from_protein("fly", protein, species="fly", role="query"),
            from_protein("m1", protein, species="mouse", ortholog=evidence(False, True, 9)),
            from_protein("m2", protein, species="mouse", ortholog=evidence(True, False, 2)),
            from_protein("m3", protein, species="mouse", ortholog=evidence(True, True, 1)),
            from_protein("h1", protein, species="human", ortholog=evidence(True, True, 3)),
        )]
    assert representatives(rows) == [0, 3, 4]
    assert column_stats(rows).representatives == tuple(rows[i].seq_id for i in (0, 3, 4))
    # tin has several mouse and rat co-orthologs; each species is counted once.
    stats = align(run("tin").records, "msa").columns
    assert len(stats.representatives) == 7


def test_codon_classes_and_base_identity():
    def cell(codon, aa="A"):
        return Cell(codon, aa, aa, None, 1)
    gap = Cell("---", "-", "-", None, None)
    assert codon_class(cell("GCT"), cell("GCT")) == IDENTICAL
    assert codon_class(cell("GCT"), cell("GCC")) == SYNONYMOUS
    assert codon_class(cell("GCT"), cell("GGT", "G")) == NONSYNONYMOUS
    assert codon_class(cell("GCT"), gap) == GAPPED and codon_class(gap, cell("GCT")) == GAPPED
    # ATA is I in the standard code and M in the vertebrate mitochondrial code.
    assert codon_class(cell("ATG", "M"), cell("ATA", "M"), 1, 2) == SYNONYMOUS
    assert codon_class(cell("ATA", "I"), cell("ATA", "M"), 1, 2) == NONSYNONYMOUS
    assert codon_class(cell("GCT"), cell("GCN", "X")) == NONSYNONYMOUS
    stats = column_stats(rows_from(["MKA-", "MRAW"]))
    assert stats.codon_class[0] == (IDENTICAL, IDENTICAL, IDENTICAL, GAPPED)
    assert stats.codon_class[1] == (IDENTICAL, NONSYNONYMOUS, IDENTICAL, GAPPED)
    assert stats.base_identity[1] == (3, 2, 3, None)


def test_pairwise_statistics_on_a_hand_alignment():
    #      identical: M K . . . . W     similar (BLOSUM62 > 0): + I/V, K/R
    a, b = rows_from(["MKI--KW", "MKVAAR-"])
    stats = pairwise_stats(a, b, 12.5)
    assert (stats.length, stats.aligned, stats.identical, stats.similar) == (7, 4, 2, 4)
    assert (stats.gaps, stats.gap_openings, stats.score) == (3, 2, 12.5)
    assert stats.identity_pct == pytest.approx(100 * 2 / 7)
    assert stats.identity_aligned_pct == pytest.approx(50.0)
    assert stats.similarity_pct == pytest.approx(100 * 4 / 7)
    assert (stats.coverage_a, stats.coverage_b) == (pytest.approx(4 / 5), pytest.approx(4 / 6))
    assert len(stats.identity_window) == 7 and not stats.low_identity


def test_pairwise_headline_numbers_for_cdk1():
    records = run("Cdk1").records
    stats = align(records, "pairwise", pair=(records[0].seq_id, records[1].seq_id)).pairwise
    assert (stats.length, stats.identical, stats.gaps) == (297, 213, 0)
    assert stats.identity_pct == pytest.approx(71.7, abs=0.05)
    assert stats.coverage_a == stats.coverage_b == 1.0


def test_low_identity_warning():
    # The rule is identity over aligned columns below 30%. Real orthologs stay above it
    # (fly tin against human NKX2-5 is 37% over its aligned columns, 18% over all columns),
    # so the low case is two unrelated proteins: fly Cdk1 and human NKX2-5.
    unrelated = [run("Cdk1").records[0], run("tin").records[1]]
    alignment = align(unrelated, "pairwise")
    assert alignment.pairwise.low_identity
    assert alignment.pairwise.identity_aligned_pct < 30
    assert "low identity" in alignment.warnings[0]
    tin = align(run("tin").records, "pairwise")
    assert not tin.pairwise.low_identity and tin.pairwise.identity_pct < 30
    assert not align(run("Cdk1").records, "pairwise").warnings


def unrelated_pairs():
    """Fly Cdk1 against the cytochrome oxidase and the NK homeobox rows: no homology."""
    cdk1 = run("Cdk1").records[0]
    return [(cdk1, other) for other in
            (*run("mt:CoI").records, *run("tin", stringency="all").records)]


def test_low_coverage_warning():
    # Free end gaps let two unrelated proteins overlap on a few columns, where identity
    # means nothing: fly Cdk1 against human MT-CO1 is 1 identical column of 3.
    cdk1, co1 = run("Cdk1").records[0], run("mt:CoI").records[1]
    alignment = align([cdk1, co1], "pairwise")
    stats = alignment.pairwise
    assert (stats.aligned, stats.identical) == (3, 1)
    assert stats.low_coverage and not stats.low_identity
    (warning,) = alignment.warnings
    assert warning.startswith("low coverage (3 aligned columns: 1% of Dmel_")
    assert co1.seq_id in warning and "unrelated" in warning
    # Both warnings can fire, low identity first.
    both = align([cdk1, run("tin").records[1]], "pairwise")
    assert both.pairwise.low_identity and both.pairwise.low_coverage
    assert [w.split(" (")[0] for w in both.warnings] == ["low identity", "low coverage"]
    # The rule needs both sequences to be poorly covered. A short protein inside a long
    # one is one domain of a real ortholog, not a sign of unrelated sequences.
    a, b = rows_from(["MKTAYIAKQR" + "-" * 30, "MKTAYIAKQR" + "W" * 30])
    assert not pairwise_stats(a, b, 0.0).low_coverage
    a, b = rows_from(["A" * 11 + "MKTAYIAKQR" + "-" * 11, "-" * 11 + "MKTAYIAKQR" + "W" * 11])
    assert pairwise_stats(a, b, 0.0).low_coverage  # 10 of 21 residues in each


def test_low_coverage_never_fires_on_a_recorded_ortholog_pair():
    # The threshold comes from these measurements (SPEC.md section 4, Statistics).
    best = []
    for query, kw in (("Cdk1", {}), ("mt:CoI", {}), ("tin", {}), ("tin", {"stringency": "all"})):
        records = run(query, **kw).records
        for other in records[1:]:
            stats = align(records, "pairwise", pair=(records[0].seq_id, other.seq_id)).pairwise
            assert not stats.low_coverage, other.seq_id
            best.append(max(stats.coverage_a, stats.coverage_b))
    assert len(best) == 95 and min(best) == pytest.approx(0.58, abs=0.005)


def test_unrelated_pairs_mostly_warn():
    flagged = {"low_coverage": 0, "either": 0}
    pairs = unrelated_pairs()
    for a, b in pairs:
        stats = align([a, b], "pairwise").pairwise
        flagged["low_coverage"] += stats.low_coverage
        flagged["either"] += stats.low_coverage or stats.low_identity
    # Not a detector of non-homology: a few unrelated pairs align over most of one
    # sequence at just over 30% identity and get neither warning.
    assert len(pairs) == 78
    assert flagged["low_coverage"] / len(pairs) > 0.6
    assert flagged["either"] / len(pairs) > 0.85


# -------------------------------------------------------------------- agreement test


def residue_pairs(alignment, a, b):
    row_a = next(r for r in alignment.rows if r.seq_id == a.seq_id)
    row_b = next(r for r in alignment.rows if r.seq_id == b.seq_id)
    return {(x.pos, y.pos) for x, y in zip(row_a.cells, row_b.cells, strict=True)
            if x.pos and y.pos}


def projected_identity(alignment, a, b):
    """Identity of two rows of an MSA over the columns where either has a residue."""
    row_a = next(r for r in alignment.rows if r.seq_id == a.seq_id)
    row_b = next(r for r in alignment.rows if r.seq_id == b.seq_id)
    columns = [(x, y) for x, y in zip(row_a.cells, row_b.cells, strict=True)
               if not (x.is_gap and y.is_gap)]
    same = sum(1 for x, y in columns if not x.is_gap and x.aa_aligner == y.aa_aligner)
    return 100.0 * same / len(columns)


def test_pairwise_and_msa_agree_where_they_should():
    """SPEC.md section 4, "Agreement test", on the NKX2-5 orthologs of tin."""
    everything = {(r.species.token, r.mapping.symbol): r
                  for r in run("tin", stringency="all").records}
    human, mouse = everything["human", "NKX2-5"], everything["mouse", "Nkx2-5"]
    fly = run("tin").records[0]
    multiple = align([*run("tin").records, human], "msa")

    # Close pair: nearly every residue pair of the pairwise alignment is in the MSA.
    close = align([human, mouse], "pairwise")
    pairs = residue_pairs(close, human, mouse)
    shared = len(pairs & residue_pairs(multiple, human, mouse)) / len(pairs)
    assert shared >= 0.95  # measured 0.987
    assert abs(close.pairwise.identity_pct - projected_identity(multiple, human, mouse)) < 2

    # Divergent pair: agreement is only expected inside the homeodomain.
    start = human.analysis.protein_display.index("RRKPRVLFSQ") + 1
    assert start == 138  # the annotated homeodomain is residues 138-197
    distant = residue_pairs(align([fly, human], "pairwise"), fly, human)
    in_msa = residue_pairs(multiple, fly, human)
    homeodomain = {p for p in distant if start <= p[1] < start + 60}
    assert len(homeodomain) == 60
    assert len(homeodomain & in_msa) / len(homeodomain) >= 0.90  # measured 1.0
    overall = len(distant & in_msa) / len(distant)
    print(f"fly-human whole-length agreement: {overall:.2f}")  # about 0.34; not asserted
    assert overall < 0.9


# --------------------------------------------------------------------- aligned FASTA


def parse_fasta(text):
    out = {}
    for block in text.strip().split(">")[1:]:
        header, *lines = block.split("\n")
        out[header.split()[0]] = "".join(lines)
    return out


def test_aligned_fasta_round_trips():
    records = run("mt:CoI").records
    alignment = align(records, "msa")
    proteins = parse_fasta(protein_aligned_text(alignment))
    codons = parse_fasta(codon_aligned_text(alignment))
    assert list(proteins) == list(codons) == [r.seq_id for r in records]
    for record in records:
        analysis = record.analysis
        assert len(proteins[record.seq_id]) == alignment.n_columns
        assert len(codons[record.seq_id]) == 3 * alignment.n_columns
        assert proteins[record.seq_id].replace("-", "") == analysis.protein_display
        # Codon-wise degapping: drop "---" cells, never single dashes.
        cells = [codons[record.seq_id][i:i + 3] for i in range(0, 3 * alignment.n_columns, 3)]
        assert "".join(c for c in cells if c != "---") == "".join(analysis.codons)
    assert protein_aligned_text(alignment).startswith(
        ">Dmel_FBtr0100861 species=fly symbol=mt:CoI\n")


# ------------------------------------------------------- independent check (EMBOSS)


def needle(tmp_path, a, b, aformat):
    """Run EMBOSS needle on the aligner input of two records; returns its output."""
    if shutil.which("needle") is None:
        pytest.fail("EMBOSS needle is not on PATH. The -m emboss tests need an EMBOSS "
                    "install (it is not a wingman dependency); add its bin directory to PATH.")
    for name, record in (("a", a), ("b", b)):
        (tmp_path / f"{name}.fasta").write_text(f">{name}\n{aligner_input(record)[0]}\n")
    out = tmp_path / f"needle.{aformat}"
    done = subprocess.run(
        ["needle", "-auto", "-asequence", str(tmp_path / "a.fasta"),
         "-bsequence", str(tmp_path / "b.fasta"), "-gapopen", "10", "-gapextend", "0.5",
         "-datafile", "EBLOSUM62", "-aformat3", aformat, "-outfile", str(out)],
        capture_output=True, text=True, timeout=120, check=False)
    assert done.returncode == 0, done.stderr
    return out.read_text()


@pytest.mark.emboss
@pytest.mark.parametrize("pair, score", [
    ((("fly", "tin"), ("human", "NKX2-5")), 246.5),
    ((("mouse", "Nkx2-5"), ("human", "NKX2-5")), 1469.0),
])
def test_pairwise_alignment_is_identical_to_emboss_needle(tmp_path, pair, score):
    """SPEC.md section 7, "Independent check". Run with ``pytest -m emboss``."""
    everything = {(r.species.token, r.mapping.symbol): r
                  for r in run("tin", stringency="all").records}
    a, b = (everything[key] for key in pair)
    ours = align([a, b], "pairwise", pair=(a.seq_id, b.seq_id))
    assert ours.params == AlignParams() and ours.pairwise.score == score

    theirs = parse_fasta(needle(tmp_path, a, b, "fasta"))
    # Every column: the aligned rows are the same strings.
    assert theirs["a"] == "".join(c.aa_aligner for c in ours.rows[0].cells)
    assert theirs["b"] == "".join(c.aa_aligner for c in ours.rows[1].cells)

    report = needle(tmp_path, a, b, "srspair")
    def figure(label):
        return re.search(rf"^# {label}:\s+(\S+)", report, re.MULTILINE).group(1)
    stats = ours.pairwise
    assert int(figure("Length")) == stats.length
    assert figure("Identity") == f"{stats.identical}/{stats.length}"
    assert figure("Similarity") == f"{stats.similar}/{stats.length}"
    assert figure("Gaps") == f"{stats.gaps}/{stats.length}"
    assert float(figure("Score")) == stats.score


def test_reorder_changes_only_the_row_order():
    alignment = align(run("Cdk1").records, "msa")
    ids = [row.seq_id for row in alignment.rows]
    order = [ids[0], *reversed(ids[1:])]
    moved = align_module.reorder(alignment, order)
    assert [row.seq_id for row in moved.rows] == order
    assert moved.reference.seq_id == alignment.reference.seq_id
    check_invariants(moved)
    stats, before = moved.columns, alignment.columns
    assert (stats.identity, stats.consensus, stats.reliable) == (
        before.identity, before.consensus, before.reliable)
    for new, seq_id in enumerate(order):
        old = ids.index(seq_id)
        assert stats.codon_class[new] == before.codon_class[old]
        assert stats.base_identity[new] == before.base_identity[old]
    for bad in (ids[:-1], [*ids, ids[0]], [*ids[:-1], "nope"]):
        with pytest.raises(ValueError):
            align_module.reorder(alignment, bad)
