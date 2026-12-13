"""Command-line interface: demo, benchmark, analyse, align, tree, mutate."""

from __future__ import annotations

import argparse
import os
import sys

from .alignment import needleman_wunsch, smith_waterman
from .benchmark import format_report, run_benchmark
from .mutation import mutation_report
from .phylogeny import distance_matrix, to_newick, to_svg, upgma
from .sequences import (find_orfs, gc_content, kmer_profile, primer_tm,
                        restriction_sites, translate)
from .synthetic import (demo_reference_and_variant, demo_taxa,
                        make_reference_gene, seeded_orf_sequence)


def _run_demo(out_dir: str) -> int:
    gene = make_reference_gene()
    seq, start, end = seeded_orf_sequence()
    orfs = find_orfs(seq, min_length_nt=30)
    taxa = demo_taxa()
    names, matrix = distance_matrix(taxa)
    tree = upgma(names, matrix)
    reference, variant, _ = demo_reference_and_variant()

    lines = [
        "DNA Sequence Analyser demo (fictional sequences only)",
        "",
        f"Reference gene (seeded, {len(gene)} nt): {gene}",
        f"  GC content: {gc_content(gene):.4f}",
        f"  protein: {translate(gene)}",
        f"  3-mer profile (top 5): "
        f"{sorted(kmer_profile(gene, 3).items(), key=lambda kv: (-kv[1], kv[0]))[:5]}",
        f"  restriction sites: {restriction_sites(gene)}",
        f"  primer Tm for first 20 nt: {primer_tm(gene[:20]):.2f} C (estimate)",
        "",
        f"Seeded ORF sequence ({len(seq)} nt), ORF at [{start}, {end}):",
    ]
    for orf in orfs:
        lines.append(
            f"  ORF {orf.strand} frame {orf.frame} [{orf.start}, {orf.end}) "
            f"{orf.length_nt} nt protein {orf.protein}")
    lines += [
        "",
        "UPGMA tree of 5 fictional taxa (known truth: ((A,B),C) vs (D,E)):",
        f"  Newick: {to_newick(tree)}",
        "",
        mutation_report(reference, variant),
    ]
    report = "\n".join(lines)
    print(report)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "demo_report.txt"), "w", encoding="utf-8") as fh:
        fh.write(report + "\n")
    with open(os.path.join(out_dir, "tree.svg"), "w", encoding="utf-8") as fh:
        fh.write(to_svg(tree) + "\n")
    return 0


def _run_benchmark(out_dir: str) -> int:
    results = run_benchmark()
    report = format_report(results)
    print(report)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "benchmark_report.txt"), "w",
              encoding="utf-8") as fh:
        fh.write(report + "\n")
    return 0 if results["all_pass"] else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="dnaseq",
        description="DNA sequence analyser from scratch (fictional data only).")
    parser.add_argument("--out", default="outputs",
                        help="output directory for demo/benchmark reports")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("demo", help="run the bundled demo")
    sub.add_parser("benchmark", help="run the ground-truth benchmark")
    p_analyse = sub.add_parser("analyse", help="analyse one DNA sequence")
    p_analyse.add_argument("sequence")
    p_align = sub.add_parser("align", help="align two DNA sequences")
    p_align.add_argument("a")
    p_align.add_argument("b")
    p_align.add_argument("--local", action="store_true",
                         help="Smith-Waterman local alignment instead of global")
    sub.add_parser("tree", help="UPGMA tree of the demo taxa (Newick + SVG)")
    sub.add_parser("mutate", help="mutation report for the demo pair")

    args = parser.parse_args(argv)
    try:
        if args.command == "demo":
            return _run_demo(args.out)
        if args.command == "benchmark":
            return _run_benchmark(args.out)
        if args.command == "analyse":
            seq = args.sequence
            print(f"length: {len(seq)}")
            print(f"GC content: {gc_content(seq):.4f}")
            print(f"protein (frame 0): {translate(seq)}")
            print(f"restriction sites: {restriction_sites(seq)}")
            for orf in find_orfs(seq, min_length_nt=30):
                print(f"ORF {orf.strand} frame {orf.frame} "
                      f"[{orf.start}, {orf.end}) protein {orf.protein}")
            return 0
        if args.command == "align":
            if args.local:
                r = smith_waterman(args.a, args.b)
                print(f"score: {r.score}")
                print(f"a[{r.a_start}:{r.a_end}] {r.aligned_a}")
                print(f"b[{r.b_start}:{r.b_end}] {r.aligned_b}")
                print(f"identity: {r.identity:.4f}")
            else:
                r = needleman_wunsch(args.a, args.b)
                print(f"score: {r.score}")
                print(r.aligned_a)
                print(r.aligned_b)
                print(f"identity: {r.identity:.4f}")
            return 0
        if args.command == "tree":
            taxa = demo_taxa()
            names, matrix = distance_matrix(taxa)
            tree = upgma(names, matrix)
            print(to_newick(tree))
            os.makedirs(args.out, exist_ok=True)
            with open(os.path.join(args.out, "tree.svg"), "w",
                      encoding="utf-8") as fh:
                fh.write(to_svg(tree) + "\n")
            print(f"SVG written to {os.path.join(args.out, 'tree.svg')}")
            return 0
        if args.command == "mutate":
            reference, variant, _ = demo_reference_and_variant()
            print(mutation_report(reference, variant))
            return 0
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    sys.exit(main())
