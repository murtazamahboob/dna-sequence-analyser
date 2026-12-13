"""Tests for core sequence tools."""

import pytest

from dnaseq.sequences import (CODON_TABLE, find_orfs, gc_content,
                              kmer_frequencies, kmer_profile, primer_tm,
                              restriction_sites, reverse_complement,
                              transcribe, translate, validate)
from dnaseq.synthetic import (SEEDED_ORF_PROTEIN, make_reference_gene,
                              seeded_orf_sequence)


def test_validate_normalizes_and_rejects():
    assert validate(" acgt\nACGT ") == "ACGTACGT"
    with pytest.raises(ValueError):
        validate("")
    with pytest.raises(ValueError):
        validate("ACGTX")
    with pytest.raises(ValueError):
        validate("ACGN")  # N not allowed by default
    assert validate("ACGN", allow_n=True) == "ACGN"


def test_gc_content():
    assert gc_content("ACGT") == 0.5
    assert gc_content("GGCC") == 1.0
    assert gc_content("AATT") == 0.0
    assert gc_content("ACGTN") == 0.5  # N excluded from denominator


def test_kmer_profile_and_frequencies():
    assert kmer_profile("ACACAC", 2) == {"AC": 3, "CA": 2}
    assert kmer_profile("ACG", 5) == {}
    freqs = kmer_frequencies("ACACAC", 2)
    assert freqs["AC"] == pytest.approx(3 / 5)
    with pytest.raises(ValueError):
        kmer_profile("ACGT", 0)


def test_reverse_complement_and_transcribe():
    assert reverse_complement("ACGT") == "ACGT"
    assert reverse_complement("AAACCG") == "CGGTTT"
    assert reverse_complement(reverse_complement("ACGTTGCA")) == "ACGTTGCA"
    assert transcribe("ACGT") == "ACGU"


def test_translate_matches_codon_table():
    assert translate("ATGGCTTAA") == "MA*"
    assert translate("CATGGCT", frame=1) == "MA"
    for codon, aa in CODON_TABLE.items():
        assert translate(codon) == aa
    with pytest.raises(ValueError):
        translate("ACGT", frame=3)


def test_find_orfs_recovers_seeded_orf():
    seq, start, end = seeded_orf_sequence()
    orfs = find_orfs(seq, min_length_nt=30)
    seeded = [o for o in orfs if o.start == start and o.end == end
              and o.strand == "+" and o.frame == 0]
    assert len(seeded) == 1
    assert seeded[0].protein == SEEDED_ORF_PROTEIN
    assert seeded[0].length_nt == end - start


def test_find_orfs_min_length_and_reverse_strand():
    seq, start, end = seeded_orf_sequence()
    # A threshold above the seeded ORF length must exclude it.
    long_orfs = find_orfs(seq, min_length_nt=(end - start) + 3)
    assert all(not (o.start == start and o.end == end) for o in long_orfs)
    # The reverse complement of the seeded sequence must contain the same
    # ORF on the minus strand with the same protein.
    rc_orfs = find_orfs(reverse_complement(seq), min_length_nt=30)
    assert any(o.strand == "-" and o.protein == SEEDED_ORF_PROTEIN
               for o in rc_orfs)
    with pytest.raises(ValueError):
        find_orfs(seq, min_length_nt=3)


def test_restriction_sites():
    seq = "AAAGAATTCGGGATCCAAAAAGCTT"
    sites = restriction_sites(seq)
    assert sites["EcoRI"] == [3]
    assert sites["BamHI"] == [10]
    assert sites["HindIII"] == [19]
    assert sites["NotI"] == []
    # Overlapping occurrences are all reported.
    assert restriction_sites("GAATTCGAATTC")["EcoRI"] == [0, 6]


def test_primer_tm():
    # Wallace rule below 14 nt: 2*(A+T) + 4*(G+C).
    assert primer_tm("ACGTACGT") == 2 * 4 + 4 * 4
    # Basic formula at/above 14 nt.
    primer = "ACGTACGTACGTACGTACGT"
    expected = 64.9 + 41.0 * (10 - 16.4) / 20
    assert primer_tm(primer) == pytest.approx(expected)
    with pytest.raises(ValueError):
        primer_tm("ACGTX")


def test_reference_gene_is_deterministic():
    gene_a = make_reference_gene()
    gene_b = make_reference_gene()
    assert gene_a == gene_b
    assert gene_a.startswith("ATG")
    assert gene_a.endswith("TAA")
    assert len(gene_a) == 90
    protein = translate(gene_a)
    assert protein.startswith("M") and protein.endswith("*")
    assert "*" not in protein[:-1]
