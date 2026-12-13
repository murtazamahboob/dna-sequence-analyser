"""Tests for mutation comparison and effect reporting."""

from dnaseq.mutation import compare_sequences, mutation_report
from dnaseq.synthetic import demo_reference_and_variant


def test_identical_sequences_have_no_mutations():
    assert compare_sequences("ATGGCTTAA", "ATGGCTTAA") == []
    assert "identical" in mutation_report("ATGGCTTAA", "ATGGCTTAA")


def test_seeded_substitutions_and_effects():
    reference, variant, expected = demo_reference_and_variant()
    found = compare_sequences(reference, variant)
    assert len(found) == len(expected)
    for mut, exp in zip(found, expected):
        assert mut.kind == "substitution"
        assert mut.position == exp["position"]
        assert mut.ref == exp["ref"] and mut.var == exp["var"]
        assert mut.effect == exp["effect"]
        assert mut.ref_codon == exp["ref_codon"]
        assert mut.var_codon == exp["var_codon"]
        assert mut.ref_aa == exp["ref_aa"] and mut.var_aa == exp["var_aa"]


def test_stop_lost_effect():
    # Reference stop TAA -> CAA (Gln) in the variant.
    found = compare_sequences("ATGTAA", "ATGCAA")
    assert len(found) == 1
    assert found[0].effect == "stop_lost"


def test_insertion_frameshift_vs_in_frame():
    # Inserted T bases do not occur in the reference, so the alignment
    # places them as a single unambiguous insertion run.
    ref = "ACGACGACGACG"
    one_base = compare_sequences(ref, "ACGTACGACGACG")   # +1 base (T)
    assert len(one_base) == 1
    assert one_base[0].kind == "insertion"
    assert one_base[0].var == "T"
    assert one_base[0].effect == "frameshift"
    three_bases = compare_sequences(ref, "ACGTTTACGACGACG")  # +3 bases (TTT)
    assert len(three_bases) == 1
    assert three_bases[0].kind == "insertion"
    assert three_bases[0].var == "TTT"
    assert three_bases[0].effect == "in_frame_indel"


def test_deletion_frameshift():
    found = compare_sequences("ATGGCTTAA", "ATGGCTAA")  # -1 base
    assert len(found) == 1
    assert found[0].kind == "deletion"
    assert found[0].effect == "frameshift"


def test_report_mentions_frame_assumption():
    reference, variant, _ = demo_reference_and_variant()
    report = mutation_report(reference, variant)
    assert "frame 0" in report
    assert "differences found: 3" in report
    assert "synonymous" in report and "missense" in report
    assert "nonsense" in report
