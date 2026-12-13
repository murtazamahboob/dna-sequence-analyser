"""Distance-based phylogeny from scratch: p-distance, Jukes-Cantor, UPGMA.

UPGMA tie-breaking is deterministic: among equally close pairs, the pair
whose sorted member names are lexicographically smallest is merged first.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .alignment import needleman_wunsch
from .sequences import validate


@dataclass
class Node:
    name: str | None          # leaf name, None for internal nodes
    left: "Node | None" = None
    right: "Node | None" = None
    height: float = 0.0       # distance from this node down to its leaves
    members: tuple[str, ...] = ()

    @property
    def is_leaf(self) -> bool:
        return self.left is None and self.right is None


def p_distance(a: str, b: str) -> float:
    """Proportion of differing sites between two sequences.

    Equal-length sequences are compared directly. Unequal-length sequences
    are first globally aligned; gap columns count as differences.
    """
    sa, sb = validate(a), validate(b)
    if len(sa) != len(sb):
        result = needleman_wunsch(sa, sb)
        sa, sb = result.aligned_a, result.aligned_b
    if not sa:
        return 0.0
    diffs = sum(1 for x, y in zip(sa, sb) if x != y)
    return diffs / len(sa)


def jukes_cantor(p: float) -> float:
    """Jukes-Cantor corrected distance from an observed p-distance."""
    if p < 0:
        raise ValueError("p-distance cannot be negative")
    if p >= 0.75:
        # Saturated: the correction is undefined; return a large sentinel
        # distance so UPGMA still has a finite number to work with.
        return 3.0
    return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)


def distance_matrix(sequences: dict[str, str],
                    *, corrected: bool = True) -> tuple[list[str], list[list[float]]]:
    """Pairwise distance matrix for a name -> sequence mapping."""
    names = sorted(sequences)
    matrix = [[0.0] * len(names) for _ in names]
    for i, name_i in enumerate(names):
        for j, name_j in enumerate(names):
            if i < j:
                p = p_distance(sequences[name_i], sequences[name_j])
                d = jukes_cantor(p) if corrected else p
                matrix[i][j] = matrix[j][i] = d
    return names, matrix


def upgma(names: list[str], matrix: list[list[float]]) -> Node:
    """Build a UPGMA tree from a distance matrix."""
    if len(names) < 2:
        raise ValueError("UPGMA needs at least two taxa")
    # Each cluster: node, member names, size. Distances keyed by index pairs.
    clusters: list[Node] = [Node(name=n, members=(n,)) for n in names]
    sizes: list[int] = [1] * len(names)
    dist: list[list[float]] = [row[:] for row in matrix]

    while len(clusters) > 1:
        # Find the closest pair with deterministic tie-breaking.
        best: tuple[float, tuple[str, ...], int, int] | None = None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                key = tuple(sorted(clusters[i].members + clusters[j].members))
                candidate = (dist[i][j], key, i, j)
                if best is None or candidate < best:
                    best = candidate
        assert best is not None
        d, _, i, j = best
        merged = Node(
            name=None,
            left=clusters[i],
            right=clusters[j],
            height=d / 2.0,
            members=tuple(sorted(clusters[i].members + clusters[j].members)),
        )
        # New distance row: size-weighted average (the UPGMA rule).
        new_distances = []
        for k in range(len(clusters)):
            if k in (i, j):
                continue
            avg = (dist[i][k] * sizes[i] + dist[j][k] * sizes[j]) / (sizes[i] + sizes[j])
            new_distances.append(avg)
        keep = [k for k in range(len(clusters)) if k not in (i, j)]
        new_matrix = [[dist[a][b] for b in keep] for a in keep]
        for row, value in zip(new_matrix, new_distances):
            row.append(value)
        new_matrix.append(new_distances + [0.0])
        clusters = [clusters[k] for k in keep] + [merged]
        sizes = [sizes[k] for k in keep] + [sizes[i] + sizes[j]]
        dist = new_matrix
    return clusters[0]


def _newick(node: Node, parent_height: float) -> str:
    branch = parent_height - node.height
    if node.is_leaf:
        return f"{node.name}:{branch:.4f}"
    left = _newick(node.left, node.height)  # type: ignore[arg-type]
    right = _newick(node.right, node.height)  # type: ignore[arg-type]
    return f"({left},{right}):{branch:.4f}"


def to_newick(root: Node) -> str:
    """Newick string for the tree (root branch length 0)."""
    if root.is_leaf:
        return f"{root.name};"
    left = _newick(root.left, root.height)  # type: ignore[arg-type]
    right = _newick(root.right, root.height)  # type: ignore[arg-type]
    return f"({left},{right});"


def clades(root: Node) -> set[frozenset[str]]:
    """All member sets of internal nodes with at least two leaves."""
    found: set[frozenset[str]] = set()

    def walk(node: Node) -> None:
        if node.is_leaf:
            return
        if len(node.members) >= 2:
            found.add(frozenset(node.members))
        walk(node.left)  # type: ignore[arg-type]
        walk(node.right)  # type: ignore[arg-type]

    walk(root)
    return found


def leaf_order(root: Node) -> list[str]:
    order: list[str] = []

    def walk(node: Node) -> None:
        if node.is_leaf:
            order.append(node.name or "")
            return
        walk(node.left)  # type: ignore[arg-type]
        walk(node.right)  # type: ignore[arg-type]

    walk(root)
    return order


def to_svg(root: Node, width: int = 640, row_height: int = 28) -> str:
    """Render a simple cladogram as a deterministic SVG string."""
    leaves = leaf_order(root)
    height_px = max(row_height * (len(leaves) + 1), row_height * 2)
    max_height = root.height if root.height > 0 else 1.0
    margin_left, margin_right = 20, 140
    plot_width = width - margin_left - margin_right

    def x_of(node: Node) -> float:
        # Leaves sit at the right edge; the root at the left.
        return margin_left + (1.0 - node.height / max_height) * plot_width

    leaf_y: dict[str, float] = {
        name: row_height * (idx + 1) for idx, name in enumerate(leaves)
    }
    lines: list[str] = []

    def y_of(node: Node) -> float:
        if node.is_leaf:
            return leaf_y[node.name or ""]
        return (y_of(node.left) + y_of(node.right)) / 2.0  # type: ignore[arg-type]

    def draw(node: Node) -> None:
        if node.is_leaf:
            lines.append(
                f'<text x="{x_of(node) + 8:.1f}" y="{y_of(node) + 4:.1f}" '
                f'font-family="monospace" font-size="13">{node.name}</text>')
            return
        for child in (node.left, node.right):
            assert child is not None
            lines.append(
                f'<line x1="{x_of(node):.1f}" y1="{y_of(node):.1f}" '
                f'x2="{x_of(node):.1f}" y2="{y_of(child):.1f}" '
                f'stroke="black" stroke-width="1.5"/>')
            lines.append(
                f'<line x1="{x_of(node):.1f}" y1="{y_of(child):.1f}" '
                f'x2="{x_of(child):.1f}" y2="{y_of(child):.1f}" '
                f'stroke="black" stroke-width="1.5"/>')
            draw(child)

    draw(root)
    body = "\n".join(lines)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height_px}" viewBox="0 0 {width} {height_px}">\n'
            f'<rect width="100%" height="100%" fill="white"/>\n{body}\n</svg>')
