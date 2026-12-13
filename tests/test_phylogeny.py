"""Tests for distances and UPGMA phylogeny."""

import math

import pytest

from dnaseq.phylogeny import (clades, distance_matrix, jukes_cantor,
                              leaf_order, p_distance, to_newick, to_svg, upgma)
from dnaseq.synthetic import EXPECTED_CLADES, demo_taxa


def test_p_distance():
    assert p_distance("ACGT", "ACGT") == 0.0
    assert p_distance("ACGT", "ACCT") == 0.25
    assert p_distance("AAAA", "TTTT") == 1.0
    # Unequal lengths go through global alignment (1 gap in 5 columns).
    assert p_distance("ACGT", "ACGGT") == pytest.approx(0.2)


def test_jukes_cantor():
    assert jukes_cantor(0.0) == 0.0
    assert jukes_cantor(0.25) == pytest.approx(-0.75 * math.log(1 - 1 / 3))
    assert jukes_cantor(0.75) == 3.0  # saturated sentinel
    assert jukes_cantor(0.1) > 0.1    # correction exceeds raw p-distance
    with pytest.raises(ValueError):
        jukes_cantor(-0.1)


def test_distance_matrix_is_symmetric():
    names, matrix = distance_matrix(demo_taxa())
    assert names == sorted(demo_taxa())
    for i in range(len(names)):
        assert matrix[i][i] == 0.0
        for j in range(len(names)):
            assert matrix[i][j] == matrix[j][i]


def test_upgma_recovers_known_topology():
    names, matrix = distance_matrix(demo_taxa())
    tree = upgma(names, matrix)
    assert clades(tree) == EXPECTED_CLADES
    assert sorted(leaf_order(tree)) == sorted(demo_taxa())


def test_upgma_newick_and_svg():
    names, matrix = distance_matrix(demo_taxa())
    tree = upgma(names, matrix)
    newick = to_newick(tree)
    assert newick.endswith(";")
    for name in names:
        assert name in newick
    assert newick.count("(") == newick.count(")")
    svg = to_svg(tree)
    assert svg.startswith("<svg")
    assert svg.endswith("</svg>")
    for name in names:
        assert name in svg


def test_upgma_two_taxa_and_errors():
    names, matrix = distance_matrix({"X": "ACGT", "Y": "ACCT"})
    tree = upgma(names, matrix)
    assert clades(tree) == {frozenset({"X", "Y"})}
    with pytest.raises(ValueError):
        upgma(["only"], [[0.0]])


def test_upgma_is_deterministic():
    taxa = demo_taxa()
    names, matrix = distance_matrix(taxa)
    assert to_newick(upgma(names, matrix)) == to_newick(upgma(names, matrix))
