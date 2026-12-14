"""Tests for geneware.sequence_analysis — composition + translation."""

import pytest

from geneware import sequence_analysis as sa


def test_composition_stats():
    # 30 bp: 10 each of A,C,G,T -> GC 40%, AT 40%? A+T=20 -> 66.7% AT.
    seq = "ACGT" * 8  # 32 bp
    a = sa.analyze_sequence(seq)
    assert a["length"] == 32
    assert a["base_counts"] == {"A": 8, "C": 8, "G": 8, "T": 8}
    assert a["gc_percent"] == 50.0
    assert a["ambiguous_count"] == 0


def test_ambiguous_and_u_normalisation():
    a = sa.analyze_sequence("ACGTNNUU")
    # U->T normalised; N counts as ambiguous.
    assert a["length"] == 8
    assert a["base_counts"].get("T") == 3  # 1 T + 2 U->T
    assert a["ambiguous_count"] == 2


def test_reverse_complement():
    seq = "ATGCGTACGT"[:10]
    a = sa.analyze_sequence(seq)
    # revcomp("ATGCGTACGT") = "ACGTACGCAT"
    assert a["reverse_complement"] == "ACGTACGCAT"
    assert a["complement"] == "TACGCATGCA"


def test_translation_known_orf():
    # ATG AAA TAA -> M K stop  (frame 1)
    a = sa.analyze_sequence("ATGAAATAA")
    f1 = a["frames"][0]
    assert f1["strand"] == "+" and f1["frame"] == 1
    assert f1["protein"].startswith("MK*")
    assert f1["stop_count"] >= 1


def test_six_frames_present():
    a = sa.analyze_sequence("ATGAAACCCGGGTTT")
    assert len(a["frames"]) == 6
    strands = {f["strand"] for f in a["frames"]}
    assert strands == {"+", "-"}


def test_orf_detection():
    # ATG + 4 codons + TAA => clean 5-aa ORF on the + strand.
    a = sa.analyze_sequence("CCCATGAAACCCGGGTTTTAA" + "GGG")
    orfs = [o for o in a["top_orfs"] if o["sequence"].startswith("ATG")]
    assert orfs, "expected at least one ORF"
    assert orfs[0]["length_aa"] >= 5


def test_gc_windows_cover_sequence():
    seq = "GC" * 500  # 1000 bp
    a = sa.analyze_sequence(seq)
    assert a["gc_windows"]
    covered = sum(w["end"] - w["start"] for w in a["gc_windows"])
    assert covered == a["length"]
    assert all(w["gc_percent"] == 100.0 for w in a["gc_windows"])


def test_invalid_sequence_rejected():
    with pytest.raises(Exception):
        sa.analyze_sequence("ACGT123!!!")
    with pytest.raises(Exception):
        sa.analyze_sequence("   ")


def test_longest_homopolymer():
    a = sa.analyze_sequence("AAACCCGGGTTT")
    assert a["longest_homopolymer"] == 3
