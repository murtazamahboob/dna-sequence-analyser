"""Mutation comparison with codon-level amino-acid effect reporting.

The reference sequence is treated as a coding sequence read in frame 0
(starting at position 0). That assumption is stated in every report so the
effect labels are never presented as more than they are.
"""

from __future__ import annotations

from dataclasses import dataclass

from .alignment import needleman_wunsch
from .sequences import CODON_TABLE, validate


@dataclass(frozen=True)
class Mutation:
    kind: str            # 'substitution', 'insertion' or 'deletion'
    position: int        # 0-based position on the reference sequence
    ref: str             # reference base(s), '-' for an insertion
    var: str             # variant base(s), '-' for a deletion
    effect: str          # synonymous / missense / nonsense / stop_lost /
                         # frameshift / in_frame_indel
    codon_index: int | None = None
    ref_codon: str | None = None
    var_codon: str | None = None
    ref_aa: str | None = None
    var_aa: str | None = None

    def describe(self) -> str:
        if self.kind == "substitution":
            return (f"position {self.position}: {self.ref}->{self.var} "
                    f"codon {self.codon_index} {self.ref_codon}->{self.var_codon} "
                    f"({self.ref_aa}->{self.var_aa}) {self.effect}")
        if self.kind == "insertion":
            return (f"position {self.position}: insertion of {self.var} "
                    f"({self.effect})")
        return (f"position {self.position}: deletion of {self.ref} "
                f"({self.effect})")


def _substitution_effect(ref_codon: str, var_codon: str) -> tuple[str, str, str]:
    ref_aa = CODON_TABLE[ref_codon]
    var_aa = CODON_TABLE[var_codon]
    if ref_aa == var_aa:
        effect = "synonymous"
    elif var_aa == "*":
        effect = "nonsense"
    elif ref_aa == "*":
        effect = "stop_lost"
    else:
        effect = "missense"
    return ref_aa, var_aa, effect


def compare_sequences(reference: str, variant: str) -> list[Mutation]:
    """List the differences between a reference and a variant sequence.

    Equal-length sequences are compared position by position. Sequences of
    different lengths are globally aligned first, and runs of gap columns
    become single insertion/deletion events.
    """
    ref = validate(reference)
    var = validate(variant)
    mutations: list[Mutation] = []

    if len(ref) == len(var):
        for pos, (r, v) in enumerate(zip(ref, var)):
            if r == v:
                continue
            codon_index = pos // 3
            codon_start = codon_index * 3
            ref_codon = ref[codon_start:codon_start + 3]
            var_codon = var[codon_start:codon_start + 3]
            if len(ref_codon) == 3 and len(var_codon) == 3:
                ref_aa, var_aa, effect = _substitution_effect(ref_codon, var_codon)
            else:
                ref_aa = var_aa = None
                effect = "missense"
            mutations.append(Mutation(
                kind="substitution", position=pos, ref=r, var=v,
                effect=effect, codon_index=codon_index,
                ref_codon=ref_codon, var_codon=var_codon,
                ref_aa=ref_aa, var_aa=var_aa))
        return mutations

    aligned = needleman_wunsch(ref, var)
    ref_pos = 0
    i = 0
    aligned_ref, aligned_var = aligned.aligned_a, aligned.aligned_b
    while i < len(aligned_ref):
        r, v = aligned_ref[i], aligned_var[i]
        if r == v:
            ref_pos += 1
            i += 1
        elif r == "-":
            j = i
            inserted = []
            while j < len(aligned_ref) and aligned_ref[j] == "-":
                inserted.append(aligned_var[j])
                j += 1
            seq_ins = "".join(inserted)
            effect = "frameshift" if len(seq_ins) % 3 else "in_frame_indel"
            mutations.append(Mutation(
                kind="insertion", position=ref_pos, ref="-", var=seq_ins,
                effect=effect))
            i = j
        elif v == "-":
            j = i
            deleted = []
            while j < len(aligned_ref) and aligned_var[j] == "-":
                deleted.append(aligned_ref[j])
                j += 1
            seq_del = "".join(deleted)
            effect = "frameshift" if len(seq_del) % 3 else "in_frame_indel"
            mutations.append(Mutation(
                kind="deletion", position=ref_pos, ref=seq_del, var="-",
                effect=effect))
            ref_pos += len(seq_del)
            i = j
        else:
            codon_index = ref_pos // 3
            codon_start = codon_index * 3
            ref_codon = ref[codon_start:codon_start + 3]
            var_codon_chars = list(ref_codon)
            offset = ref_pos - codon_start
            if len(var_codon_chars) == 3:
                var_codon_chars[offset] = v
                var_codon = "".join(var_codon_chars)
                ref_aa, var_aa, effect = _substitution_effect(ref_codon, var_codon)
            else:
                var_codon, ref_aa, var_aa, effect = None, None, None, "missense"
            mutations.append(Mutation(
                kind="substitution", position=ref_pos, ref=r, var=v,
                effect=effect, codon_index=codon_index,
                ref_codon=ref_codon, var_codon=var_codon,
                ref_aa=ref_aa, var_aa=var_aa))
            ref_pos += 1
            i += 1
    return mutations


def mutation_report(reference: str, variant: str) -> str:
    mutations = compare_sequences(reference, variant)
    lines = [
        "Mutation report (reference read in frame 0; fictional sequences only)",
        f"reference length: {len(validate(reference))}",
        f"variant length: {len(validate(variant))}",
        f"differences found: {len(mutations)}",
    ]
    for mut in mutations:
        lines.append(f"  - {mut.describe()}")
    if not mutations:
        lines.append("  (sequences are identical)")
    return "\n".join(lines)
