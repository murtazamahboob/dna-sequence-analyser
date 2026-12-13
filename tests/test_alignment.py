"""Tests for Needleman-Wunsch and Smith-Waterman alignment."""

import pytest

from dnaseq.alignment import Scoring, needleman_wunsch, smith_waterman


def _rescore(aligned_a, aligned_b, scoring=Scoring()):
    score = 0
    for x, y in zip(aligned_a, aligned_b):
        if x == "-" or y == "-":
            score += scoring.gap
        elif x == y:
            score += scoring.match
        else:
            score += scoring.mismatch
    return score


def test_nw_identical():
    r = needleman_wunsch("ACGTACGT", "ACGTACGT")
    assert r.score == 8
    assert r.aligned_a == r.aligned_b == "ACGTACGT"
    assert r.identity == 1.0


def test_nw_hand_computed_cases():
    # match +1, mismatch -1, gap -2.
    assert needleman_wunsch("ACGT", "ACGT").score == 4
    assert needleman_wunsch("ACGT", "ACCT").score == 2   # 3 matches, 1 mismatch
    assert needleman_wunsch("ACGT", "ACGGT").score == 2  # 4 matches, 1 gap
    assert needleman_wunsch("AAAA", "TTTT").score == -4  # 4 mismatches
    assert needleman_wunsch("A", "T").score == -1


def test_nw_traceback_reconstructs_inputs():
    pairs = [("ACGTTGCA", "ACGTCGCA"), ("ACGTACGTAC", "ACGACGT"),
             ("GGGGCCCC", "GGCCCC"), ("ACGT", "ACGGTACGT")]
    for a, b in pairs:
        r = needleman_wunsch(a, b)
        assert r.aligned_a.replace("-", "") == a
        assert r.aligned_b.replace("-", "") == b
        assert len(r.aligned_a) == len(r.aligned_b)
        assert _rescore(r.aligned_a, r.aligned_b) == r.score


def test_nw_custom_scoring():
    scoring = Scoring(match=2, mismatch=-3, gap=-5)
    r = needleman_wunsch("ACGT", "ACGT", scoring)
    assert r.score == 8
    r2 = needleman_wunsch("ACGT", "ACCT", scoring)
    assert r2.score == 2 * 3 - 3


def test_nw_is_deterministic():
    first = needleman_wunsch("ACGTTGCAACG", "ACGTCGCAACGT")
    second = needleman_wunsch("ACGTTGCAACG", "ACGTCGCAACGT")
    assert first == second


def test_sw_finds_exact_substring():
    r = smith_waterman("TTTACGTAAA", "ACGT")
    assert r.score == 4
    assert (r.a_start, r.a_end) == (3, 7)
    assert (r.b_start, r.b_end) == (0, 4)
    assert r.aligned_a == r.aligned_b == "ACGT"
    assert r.identity == 1.0


def test_sw_traceback_reconstructs_substrings():
    a, b = "GGGACGTTGCAACGTTT", "ACGTACGT"
    r = smith_waterman(a, b)
    assert r.aligned_a.replace("-", "") == a[r.a_start:r.a_end]
    assert r.aligned_b.replace("-", "") == b[r.b_start:r.b_end]
    assert _rescore(r.aligned_a, r.aligned_b) == r.score


def test_sw_no_positive_alignment():
    r = smith_waterman("AAAA", "TTTT")
    assert r.score == 0
    assert r.aligned_a == "" and r.aligned_b == ""


def test_alignment_rejects_invalid_bases():
    with pytest.raises(ValueError):
        needleman_wunsch("ACGT", "ACGX")
    with pytest.raises(ValueError):
        smith_waterman("", "ACGT")
