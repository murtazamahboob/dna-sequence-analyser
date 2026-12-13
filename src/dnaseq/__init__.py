"""DNA Sequence Analyser: bioinformatics tools from scratch.

Standard library only, fully offline, fictional sequences only.
"""

from .alignment import needleman_wunsch, smith_waterman
from .mutation import compare_sequences, mutation_report
from .phylogeny import distance_matrix, to_newick, to_svg, upgma
from .sequences import (find_orfs, gc_content, kmer_profile, primer_tm,
                        restriction_sites, reverse_complement, transcribe,
                        translate)

__version__ = "1.0.0"

__all__ = [
    "compare_sequences",
    "distance_matrix",
    "find_orfs",
    "gc_content",
    "kmer_profile",
    "mutation_report",
    "needleman_wunsch",
    "primer_tm",
    "restriction_sites",
    "reverse_complement",
    "smith_waterman",
    "to_newick",
    "to_svg",
    "transcribe",
    "translate",
    "upgma",
]
