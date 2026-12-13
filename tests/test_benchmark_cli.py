"""Tests for the benchmark and the CLI."""

import os

from dnaseq.benchmark import format_report, run_benchmark
from dnaseq.cli import main


def test_benchmark_all_pass():
    results = run_benchmark()
    assert results["all_pass"] is True
    assert results["nw_identical_score"] == 4
    assert results["nw_one_mismatch_score"] == 2
    assert results["sw_local_score"] == 4
    assert results["sw_local_span"] == (3, 7)
    assert results["orf_seeded_found"] is True
    assert results["upgma_topology_ok"] is True
    assert results["mutation_effects_ok"] is True
    report = format_report(results)
    assert "ALL PASS: True" in report
    assert "fictional" in report


def test_cli_demo_writes_reports(tmp_path):
    out = str(tmp_path / "out")
    assert main(["--out", out, "demo"]) == 0
    demo_report = open(os.path.join(out, "demo_report.txt"),
                       encoding="utf-8").read()
    assert "DNA Sequence Analyser demo" in demo_report
    assert "Newick:" in demo_report
    svg = open(os.path.join(out, "tree.svg"), encoding="utf-8").read()
    assert svg.startswith("<svg")


def test_cli_benchmark(tmp_path):
    out = str(tmp_path / "out")
    assert main(["--out", out, "benchmark"]) == 0
    report = open(os.path.join(out, "benchmark_report.txt"),
                  encoding="utf-8").read()
    assert "ALL PASS: True" in report


def test_cli_analyse_align_tree_mutate(tmp_path, capsys):
    out = str(tmp_path / "out")
    assert main(["--out", out, "analyse", "ATGGCTTAA"]) == 0
    text = capsys.readouterr().out
    assert "GC content:" in text and "protein (frame 0): MA*" in text

    assert main(["--out", out, "align", "ACGT", "ACCT"]) == 0
    text = capsys.readouterr().out
    assert "score: 2" in text

    assert main(["--out", out, "align", "--local", "TTTACGTAAA", "ACGT"]) == 0
    text = capsys.readouterr().out
    assert "score: 4" in text

    assert main(["--out", out, "tree"]) == 0
    text = capsys.readouterr().out
    assert "TaxonA" in text and text.strip().endswith("tree.svg")

    assert main(["--out", out, "mutate"]) == 0
    text = capsys.readouterr().out
    assert "differences found: 3" in text


def test_cli_invalid_sequence_returns_2(capsys):
    assert main(["analyse", "ACGTX"]) == 2
    assert "error:" in capsys.readouterr().err
