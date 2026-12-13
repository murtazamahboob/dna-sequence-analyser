"""Seeded fictional sequences with known ground truth, for demo and tests.

Every sequence here is invented in code from a fixed seed. No real genome,
gene, or organism sequence is used anywhere in this project.
"""

from __future__ import annotations

import random

from .sequences import CODON_TABLE

_BASES = "ACGT"
_NON_STOP_CODONS = sorted(c for c, aa in CODON_TABLE.items() if aa != "*")


def make_reference_gene(seed: int = 37, n_codons: int = 30) -> str:
    """A fictional coding sequence: ATG, seeded sense codons, stop codon."""
    rng = random.Random(seed)
    codons = ["ATG"]
    for _ in range(n_codons - 2):
        codons.append(rng.choice(_NON_STOP_CODONS))
    codons.append("TAA")
    return "".join(codons)


# The seeded ORF embedded by seeded_orf_sequence: ATG + 9 sense codons + TAA.
SEEDED_ORF_CODONS = ["ATG", "GCT", "AAA", "CAA", "GGT", "TCT",
                     "GAA", "CTT", "GTT", "CCT", "TAA"]
SEEDED_ORF = "".join(SEEDED_ORF_CODONS)
SEEDED_ORF_PROTEIN = "MAKQGSELVP*"


def seeded_orf_sequence() -> tuple[str, int, int]:
    """Return (sequence, orf_start, orf_end) with a known ORF embedded.

    Flanking bases are poly-A / poly-C runs chosen so the seeded ORF is the
    only complete ATG-to-stop ORF in frame 0 of the forward strand; other
    frames may still contain ORFs, which the tests account for.
    """
    left = "A" * 12
    right = "C" * 12
    seq = left + SEEDED_ORF + right
    return seq, len(left), len(left) + len(SEEDED_ORF)


def _mutate(seq: str, positions: list[int], rng: random.Random) -> str:
    chars = list(seq)
    for pos in positions:
        choices = [b for b in _BASES if b != chars[pos]]
        chars[pos] = rng.choice(choices)
    return "".join(chars)


def demo_taxa(seed: int = 37) -> dict[str, str]:
    """Five fictional taxa with a known tree: ((A,B),C) versus (D,E).

    A shared ancestor sequence is mutated along each branch with disjoint
    seeded positions, so pairwise distances respect the known topology:
    A-B closest, then D-E, then (A,B)-C, then the two groups farthest apart.
    """
    rng = random.Random(seed)
    ancestor = "".join(rng.choice(_BASES) for _ in range(120))
    positions = list(range(120))
    rng.shuffle(positions)

    def take(n: int) -> list[int]:
        taken, rest = positions[:n], positions[n:]
        positions[:] = rest
        return taken

    # Branch mutations (counts chosen so UPGMA recovers the known tree).
    abc_ancestor = _mutate(ancestor, take(10), rng)   # shared by A, B, C
    ab_ancestor = _mutate(abc_ancestor, take(6), rng)  # shared by A, B
    de_ancestor = _mutate(ancestor, take(10), rng)    # shared by D, E
    taxa = {
        "TaxonA": _mutate(ab_ancestor, take(2), rng),
        "TaxonB": _mutate(ab_ancestor, take(2), rng),
        "TaxonC": _mutate(abc_ancestor, take(8), rng),
        "TaxonD": _mutate(de_ancestor, take(3), rng),
        "TaxonE": _mutate(de_ancestor, take(3), rng),
    }
    return taxa


EXPECTED_CLADES = {
    frozenset({"TaxonA", "TaxonB"}),
    frozenset({"TaxonD", "TaxonE"}),
    frozenset({"TaxonA", "TaxonB", "TaxonC"}),
    frozenset({"TaxonA", "TaxonB", "TaxonC", "TaxonD", "TaxonE"}),
}


def demo_reference_and_variant() -> tuple[str, str, list[dict]]:
    """A reference/variant pair with three seeded substitutions.

    Codon 1 GCT (Ala) -> GCC (Ala): synonymous.
    Codon 2 AAA (Lys) -> AGA (Arg): missense.
    Codon 3 CAA (Gln) -> TAA (stop): nonsense.
    Returns (reference, variant, expected) where expected describes each
    seeded change in order.
    """
    ref_codons = ["ATG", "GCT", "AAA", "CAA", "GGT", "TCT", "GAA", "TAA"]
    var_codons = ["ATG", "GCC", "AGA", "TAA", "GGT", "TCT", "GAA", "TAA"]
    reference = "".join(ref_codons)
    variant = "".join(var_codons)
    expected = [
        {"position": 5, "ref": "T", "var": "C", "effect": "synonymous",
         "ref_codon": "GCT", "var_codon": "GCC", "ref_aa": "A", "var_aa": "A"},
        {"position": 7, "ref": "A", "var": "G", "effect": "missense",
         "ref_codon": "AAA", "var_codon": "AGA", "ref_aa": "K", "var_aa": "R"},
        {"position": 9, "ref": "C", "var": "T", "effect": "nonsense",
         "ref_codon": "CAA", "var_codon": "TAA", "ref_aa": "Q", "var_aa": "W"},
    ]
    return reference, variant, expected
