"""Benchmark: does each tool recover the seeded ground truth?"""

from __future__ import annotations

from .alignment import needleman_wunsch, smith_waterman
from .mutation import compare_sequences
from .phylogeny import clades, distance_matrix, to_newick, upgma
from .sequences import find_orfs, gc_content, translate
from .synthetic import (EXPECTED_CLADES, SEEDED_ORF_PROTEIN,
                        demo_reference_and_variant, demo_taxa,
                        make_reference_gene, seeded_orf_sequence)


def run_benchmark() -> dict:
    results: dict[str, object] = {}

    # 1. Hand-computed alignment cases (match +1, mismatch -1, gap -2).
    identical = needleman_wunsch("ACGT", "ACGT")
    results["nw_identical_score"] = identical.score  # expect 4
    one_mismatch = needleman_wunsch("ACGT", "ACCT")
    results["nw_one_mismatch_score"] = one_mismatch.score  # expect 2
    local = smith_waterman("TTTACGTAAA", "ACGT")
    results["sw_local_score"] = local.score  # expect 4
    results["sw_local_span"] = (local.a_start, local.a_end)  # expect (3, 7)

    # 2. ORF finder recovers the seeded ORF with the known protein.
    seq, start, end = seeded_orf_sequence()
    orfs = find_orfs(seq, min_length_nt=30)
    seeded = [o for o in orfs if o.start == start and o.end == end
              and o.strand == "+"]
    results["orf_seeded_found"] = len(seeded) == 1
    results["orf_seeded_protein_ok"] = bool(
        seeded and seeded[0].protein == SEEDED_ORF_PROTEIN)

    # 3. UPGMA recovers the known topology of the demo taxa.
    taxa = demo_taxa()
    names, matrix = distance_matrix(taxa)
    tree = upgma(names, matrix)
    results["upgma_topology_ok"] = clades(tree) == EXPECTED_CLADES
    results["upgma_newick"] = to_newick(tree)

    # 4. Mutation comparison recovers the three seeded effects.
    reference, variant, expected = demo_reference_and_variant()
    found = compare_sequences(reference, variant)
    results["mutation_count"] = len(found)
    results["mutation_effects"] = [m.effect for m in found]
    results["mutation_effects_ok"] = (
        [m.effect for m in found] == [e["effect"] for e in expected]
        and [m.position for m in found] == [e["position"] for e in expected])

    # 5. Translation of the seeded reference gene starts with M, ends with *.
    gene = make_reference_gene()
    protein = translate(gene)
    results["gene_protein_starts_m"] = protein.startswith("M")
    results["gene_protein_ends_stop"] = protein.endswith("*")
    results["gene_gc_content"] = round(gc_content(gene), 4)

    results["all_pass"] = bool(
        results["nw_identical_score"] == 4
        and results["nw_one_mismatch_score"] == 2
        and results["sw_local_score"] == 4
        and results["sw_local_span"] == (3, 7)
        and results["orf_seeded_found"]
        and results["orf_seeded_protein_ok"]
        and results["upgma_topology_ok"]
        and results["mutation_effects_ok"]
        and results["gene_protein_starts_m"]
        and results["gene_protein_ends_stop"])
    return results


def format_report(results: dict | None = None) -> str:
    r = run_benchmark() if results is None else results
    lines = [
        "DNA Sequence Analyser benchmark (fictional sequences only)",
        f"  NW identical ACGT/ACGT score: {r['nw_identical_score']} (expect 4)",
        f"  NW one-mismatch ACGT/ACCT score: {r['nw_one_mismatch_score']} (expect 2)",
        f"  SW local score: {r['sw_local_score']} (expect 4), "
        f"span on a: {r['sw_local_span']} (expect (3, 7))",
        f"  seeded ORF found: {r['orf_seeded_found']}, "
        f"protein ok: {r['orf_seeded_protein_ok']}",
        f"  UPGMA recovers known topology: {r['upgma_topology_ok']}",
        f"  UPGMA Newick: {r['upgma_newick']}",
        f"  seeded mutations found: {r['mutation_count']} "
        f"effects {r['mutation_effects']} ok: {r['mutation_effects_ok']}",
        f"  reference gene protein starts M: {r['gene_protein_starts_m']}, "
        f"ends stop: {r['gene_protein_ends_stop']}, "
        f"GC content: {r['gene_gc_content']}",
        f"  ALL PASS: {r['all_pass']}",
        "  Note: every sequence is fictional and generated in code; these",
        "  checks prove the algorithms recover seeded ground truth, not any",
        "  real-world biological accuracy.",
    ]
    return "\n".join(lines)
