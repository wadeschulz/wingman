"""Unit tests for wingman.qc.analyse: codons, translation, and QC flags. No I/O."""

import random

import pytest

from wingman.models import QC_SEVERITY, SEVERITY_EXCLUDE, SEVERITY_INFO, SEVERITY_WARN
from wingman.qc import analyse


def flags(analysis):
    return [str(f) for f in analysis.flags]


def rebuilt(analysis):
    return "".join(analysis.codons) + (analysis.terminal_stop or "") + analysis.leftover


def test_clean_cds():
    a = analyse("ATGAAAGGTTAA", 1, "MKG")
    assert a.cds_raw == "ATGAAAGGTTAA" and a.genetic_code == 1
    assert a.codons == ("ATG", "AAA", "GGT")
    assert (a.terminal_stop, a.leftover, a.protein_display) == ("TAA", "", "MKG")
    assert a.sec_positions == () and a.flags == ()


def test_input_is_upper_cased():
    a = analyse("atgaaaTaa", 1)
    assert a.cds_raw == "ATGAAATAA" and a.codons == ("ATG", "AAA") and a.flags == ()


INVARIANT_CASES = ["", "A", "AT", "ATG", "TAA", "TAAT", "ATGTAA", "ATGAAATAAC", "atgnnntga",
                   "NNATGAAATAA", "ATGAAATAANN", "ATG-AATAA", "ATGTGATAATAA", "ATGAAAUAA"]


@pytest.mark.parametrize("table", [1, 2, 3, 5])
def test_invariant_holds_for_every_input(table):
    rng = random.Random(table)
    cases = INVARIANT_CASES + ["".join(rng.choice("ACGTNacgt") for _ in range(rng.randrange(40)))
                               for _ in range(300)]
    for cds in cases:
        a = analyse(cds, table)
        assert rebuilt(a) == a.cds_raw == cds.upper(), cds
        assert all(len(c) == 3 for c in a.codons) and len(a.leftover) < 3
        assert len(a.protein_display) == len(a.codons)
        assert all(f.name in QC_SEVERITY for f in a.flags)
        assert ("empty_cds" in {f.name for f in a.flags}) == (not a.codons)


def test_no_terminal_stop_is_info():
    a = analyse("ATGAAAGGT", 1)
    assert a.terminal_stop is None and a.codons == ("ATG", "AAA", "GGT")
    assert flags(a) == ["no_terminal_stop"]
    assert a.flags[0].severity == SEVERITY_INFO


def test_nonstandard_start_reports_the_codon():
    a = analyse("TCGAAATAA", 1)
    assert flags(a) == ["nonstandard_start(TCG)"]
    assert a.flags[0].severity == SEVERITY_INFO
    assert a.protein_display == "SK"  # translated literally, not as M


@pytest.mark.parametrize("table, codon, flagged", [
    (1, "ATG", False), (1, "CTG", False), (1, "GTG", True), (1, "ATT", True),
    (2, "GTG", False), (2, "ATT", False), (2, "TCG", True),
    (3, "ATA", False), (3, "ATT", True),
    (5, "ATT", False), (5, "TTG", False), (5, "TCG", True),
])
def test_start_codons_come_from_the_sequence_table(table, codon, flagged):
    names = {f.name for f in analyse(codon + "AAATAA", table).flags}
    assert ("nonstandard_start" in names) == flagged


def test_leftover_bases_are_reported_and_block_the_terminal_stop():
    a = analyse("ATGAAATAAC", 1)
    assert a.leftover == "C" and a.terminal_stop is None
    assert a.codons == ("ATG", "AAA", "TAA") and a.protein_display == "MK*"
    assert flags(a) == ["no_terminal_stop", "leftover_bases(C)", "internal_stop(codon 3)"]
    assert analyse("ATGAAAGG", 1).leftover == "GG"
    assert QC_SEVERITY["leftover_bases"] == SEVERITY_WARN


def test_internal_stop():
    a = analyse("ATGTAGAAATGATAA", 1)
    assert a.protein_display == "M*K*" and a.terminal_stop == "TAA"
    assert flags(a) == ["internal_stop(codon 2,4)"]
    assert a.flags[0].severity == SEVERITY_WARN


def test_internal_stop_listing_is_abbreviated():
    a = analyse("ATG" + "TAG" * 8 + "TAA", 1)
    assert flags(a) == ["internal_stop(codon 2,3,4,5,6,+3 more)"]


def test_ambiguous_bases_translate_to_x():
    a = analyse("ATGNNNGCRAAATAA", 1)
    assert a.protein_display == "MXXK"
    assert flags(a) == ["ambiguous_bases(N:3,R:1)"]
    assert a.flags[0].severity == SEVERITY_WARN


def test_n_padded_ends_are_incomplete():
    five = analyse("NNGAAAGGTTAA", 1)
    assert five.codons[0] == "NNG" and five.protein_display == "XKG"
    assert flags(five) == ["nonstandard_start(NNG)", "ambiguous_bases(N:2)",
                           "cds_5prime_incomplete(N-padded)"]
    three = analyse("ATGAAAGGNN", 1)
    assert three.leftover == "N" and three.protein_display == "MKX"
    assert flags(three) == ["no_terminal_stop", "leftover_bases(N)", "ambiguous_bases(N:2)",
                            "cds_3prime_incomplete(N-padded)"]
    assert QC_SEVERITY["cds_5prime_incomplete"] == QC_SEVERITY["cds_3prime_incomplete"] == "warn"
    # An N elsewhere is ambiguous but says nothing about the ends.
    assert flags(analyse("ATGANATAA", 1)) == ["ambiguous_bases(N:1)"]


@pytest.mark.parametrize("cds, expected", [
    ("", ["empty_cds"]),
    ("AT", ["leftover_bases(AT)", "empty_cds"]),
    ("TAA", ["empty_cds"]),  # a stop codon alone leaves nothing to align
])
def test_empty_cds(cds, expected):
    a = analyse(cds, 1)
    assert a.codons == () and a.protein_display == ""
    assert flags(a) == expected
    assert a.flags[-1].severity == SEVERITY_EXCLUDE


def test_selenocysteine_is_shown_where_the_source_has_u():
    cds = "ATGTGAAAATGAGGTTAA"
    a = analyse(cds, 1, "MUK*G")
    assert a.protein_display == "MUK*G" and a.sec_positions == (1,)
    assert flags(a) == ["internal_stop(codon 4)"]  # the TGA the source does not read as U
    clean = analyse("ATGTGAAAATAA", 1, "MUK")
    assert clean.protein_display == "MUK" and clean.sec_positions == (1,) and clean.flags == ()


def test_selenocysteine_needs_the_source_protein_and_a_tga():
    without = analyse("ATGTGAAAATAA", 1)
    assert without.protein_display == "M*K" and without.sec_positions == ()
    assert flags(without) == ["internal_stop(codon 2)"]
    # U in the source over a codon that is not TGA is a disagreement, not an override.
    other = analyse("ATGTGCAAATAA", 1, "MUK")
    assert other.protein_display == "MCK" and other.sec_positions == ()
    assert flags(other) == ["translation_mismatch(residue 2)"]


def test_translation_check_accepts_m_at_an_alternative_start():
    assert analyse("GTGAAATAA", 2, "MK").flags == ()
    assert analyse("GTGAAATAA", 2, "MK").protein_display == "VK"
    assert analyse("ATTAAA", 5, "MK").protein_display == "IK"
    assert flags(analyse("ATTAAA", 5, "MK")) == ["no_terminal_stop"]
    # A literal first residue from the source is fine too (fly mt:CoI: TCG, S).
    assert flags(analyse("TCGAAATAA", 5, "SK")) == ["nonstandard_start(TCG)"]


def test_translation_mismatch():
    first = analyse("GTGAAATAA", 2, "LK")  # first residue differs and the source is not M
    assert flags(first) == ["translation_mismatch(residue 1)"]
    later = analyse("ATGAAAGGTTAA", 1, "MRG")
    assert flags(later) == ["translation_mismatch(residue 2)"]
    assert later.flags[0].severity == SEVERITY_WARN
    length = analyse("ATGAAAGGTTAA", 1, "MKGA")
    assert flags(length) == ["translation_mismatch(length 3 vs source 4)"]
    both = analyse("ATGAAAGGTTAA", 1, "MR")
    assert flags(both) == ["translation_mismatch(length 3 vs source 2, residue 2)"]
    assert analyse("ATGAAAGGTTAA", 1, None).flags == ()
    assert analyse("ATGAAAGGTTAA", 1, "mkg").flags == ()


def test_mitochondrial_tables():
    # AGA ends a vertebrate mitochondrial CDS; in the standard code it is arginine.
    assert analyse("ATGAAAAGA", 2).terminal_stop == "AGA"
    standard = analyse("ATGAAAAGA", 1)
    assert standard.terminal_stop is None and standard.protein_display == "MKR"
    # TGA is tryptophan in tables 2, 3, and 5, and a stop in table 1.
    for table in (2, 3, 5):
        a = analyse("ATGTGAAAATAA", table)
        assert a.protein_display == "MWK" and a.flags == ()
    assert flags(analyse("ATGTGAAAATAA", 1)) == ["internal_stop(codon 2)"]
    # ATA: M in 2, 3, 5. CTA: T in yeast (3). AGA: S in invertebrate (5), stop in 2.
    assert analyse("ATGATACTAAGAAAATAA", 1).protein_display == "MILRK"
    assert analyse("ATGATACTAAGAAAATAA", 2).protein_display == "MML*K"
    assert analyse("ATGATACTAAGAAAATAA", 3).protein_display == "MMTRK"
    assert analyse("ATGATACTAAGAAAATAA", 5).protein_display == "MMLSK"
    # TGA is never a terminal stop in a mitochondrial table.
    assert analyse("ATGAAATGA", 5).terminal_stop is None
    assert analyse("ATGAAATGA", 1).terminal_stop == "TGA"


def test_unknown_genetic_code_is_an_error():
    with pytest.raises(KeyError):
        analyse("ATGTAA", 99)
