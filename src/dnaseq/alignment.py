"""Pairwise sequence alignment from scratch.

Needleman-Wunsch (global) and Smith-Waterman (local) dynamic programming
with deterministic traceback. Tie-breaking order in traceback is fixed:
diagonal first, then up (gap in b), then left (gap in a), so identical
inputs always produce identical alignments.
"""

from __future__ import annotations

from dataclasses import dataclass

from .sequences import validate


@dataclass(frozen=True)
class Scoring:
    match: int = 1
    mismatch: int = -1
    gap: int = -2


@dataclass(frozen=True)
class AlignmentResult:
    score: int
    aligned_a: str
    aligned_b: str
    matches: int

    @property
    def identity(self) -> float:
        """Matches divided by aligned length (gaps count in the length)."""
        if not self.aligned_a:
            return 0.0
        return self.matches / len(self.aligned_a)


@dataclass(frozen=True)
class LocalAlignmentResult:
    score: int
    aligned_a: str
    aligned_b: str
    a_start: int
    a_end: int   # exclusive, on the original a sequence
    b_start: int
    b_end: int   # exclusive, on the original b sequence
    matches: int

    @property
    def identity(self) -> float:
        if not self.aligned_a:
            return 0.0
        return self.matches / len(self.aligned_a)


def _count_matches(aligned_a: str, aligned_b: str) -> int:
    return sum(1 for x, y in zip(aligned_a, aligned_b) if x == y and x != "-")


def needleman_wunsch(a: str, b: str,
                     scoring: Scoring = Scoring()) -> AlignmentResult:
    """Global alignment of two DNA sequences."""
    sa, sb = validate(a), validate(b)
    n, m = len(sa), len(sb)
    # DP table: rows over a, columns over b.
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = dp[i - 1][0] + scoring.gap
    for j in range(1, m + 1):
        dp[0][j] = dp[0][j - 1] + scoring.gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = dp[i - 1][j - 1] + (
                scoring.match if sa[i - 1] == sb[j - 1] else scoring.mismatch)
            up = dp[i - 1][j] + scoring.gap
            left = dp[i][j - 1] + scoring.gap
            dp[i][j] = max(diag, up, left)
    # Traceback with fixed preference: diagonal, up, left.
    i, j = n, m
    rev_a, rev_b = [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            diag = dp[i - 1][j - 1] + (
                scoring.match if sa[i - 1] == sb[j - 1] else scoring.mismatch)
            if dp[i][j] == diag:
                rev_a.append(sa[i - 1])
                rev_b.append(sb[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + scoring.gap:
            rev_a.append(sa[i - 1])
            rev_b.append("-")
            i -= 1
            continue
        # Remaining move must be left.
        rev_a.append("-")
        rev_b.append(sb[j - 1])
        j -= 1
    aligned_a = "".join(reversed(rev_a))
    aligned_b = "".join(reversed(rev_b))
    return AlignmentResult(dp[n][m], aligned_a, aligned_b,
                           _count_matches(aligned_a, aligned_b))


def smith_waterman(a: str, b: str,
                   scoring: Scoring = Scoring()) -> LocalAlignmentResult:
    """Local alignment of two DNA sequences (best-scoring substring pair)."""
    sa, sb = validate(a), validate(b)
    n, m = len(sa), len(sb)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    best_score, best_i, best_j = 0, 0, 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = dp[i - 1][j - 1] + (
                scoring.match if sa[i - 1] == sb[j - 1] else scoring.mismatch)
            up = dp[i - 1][j] + scoring.gap
            left = dp[i][j - 1] + scoring.gap
            dp[i][j] = max(0, diag, up, left)
            if dp[i][j] > best_score:
                best_score, best_i, best_j = dp[i][j], i, j
    # Traceback from the best cell until a 0 cell is reached.
    i, j = best_i, best_j
    rev_a, rev_b = [], []
    while i > 0 and j > 0 and dp[i][j] > 0:
        diag = dp[i - 1][j - 1] + (
            scoring.match if sa[i - 1] == sb[j - 1] else scoring.mismatch)
        if dp[i][j] == diag:
            rev_a.append(sa[i - 1])
            rev_b.append(sb[j - 1])
            i -= 1
            j -= 1
        elif dp[i][j] == dp[i - 1][j] + scoring.gap:
            rev_a.append(sa[i - 1])
            rev_b.append("-")
            i -= 1
        else:
            rev_a.append("-")
            rev_b.append(sb[j - 1])
            j -= 1
    aligned_a = "".join(reversed(rev_a))
    aligned_b = "".join(reversed(rev_b))
    return LocalAlignmentResult(
        score=best_score,
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        a_start=i,
        a_end=best_i,
        b_start=j,
        b_end=best_j,
        matches=_count_matches(aligned_a, aligned_b),
    )
