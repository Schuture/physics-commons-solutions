#!/usr/bin/env python3
"""Integer checks for the scope of Theorem 2(c). Python standard library only."""

from itertools import combinations, product


def boundary_rank(simplices, omit=frozenset()):
    """Rank over Q (equivalently R) of boundaries, skipping rows in omit.

    Eliminate on the lexicographically largest face. Each saved column has a
    different leading face. All leading coefficients in these examples are
    units, so every step is exact with integers and no field reduction.
    """
    pivots = {}
    for simplex in simplices:
        col = {simplex[:i] + simplex[i+1:]: (-1)**i for i in range(len(simplex))}
        if omit:
            col = {f: a for f, a in col.items() if f not in omit}
        while col:
            key = max(col)
            if key not in pivots:
                if abs(col[key]) != 1:
                    raise ArithmeticError("this example needs a non-unit pivot")
                pivots[key] = col
                break
            other = pivots[key]
            multiple = col[key] * other[key]  # reciprocal of +1 or -1 is itself
            for face, value in other.items():
                entry = col.get(face, 0) - multiple * value
                if entry:
                    col[face] = entry
                else:
                    col.pop(face, None)
    return len(pivots)


def counts(n, edges):
    """Enumerate the 2-skeleton of the clique complex and compute beta_1."""
    adj = [set() for _ in range(n)]
    for i, j in edges:
        assert 0 <= i < j < n
        adj[i].add(j)
    # Only higher-numbered neighbors are stored, giving i < j < k once.
    triangles = [(i, j, k) for i, j in sorted(edges) for k in sorted(adj[i] & adj[j])]
    r1 = boundary_rank(sorted(edges))
    r2 = boundary_rank(triangles)
    return n, len(edges), len(triangles), r1, r2, len(edges) - r1 - r2


def check_scope():
    # First petal 0-1-2-3-0, second 0-4-5-6-0. No edge 0-2.
    bowtie = {(0, 1), (1, 2), (2, 3), (0, 3), (0, 4), (4, 5), (5, 6), (0, 6)}
    t, F = 16, 16  # lambda=1/4, t*lambda^2 = t/F = 1
    base = bowtie | set(product((0, 2), range(7, 7 + t)))
    # Copy register vertices into cliques, retaining just one of each private vertex.
    blocks = [range(v * F, (v + 1) * F) for v in range(7)]
    blocks += [[7 * F + j] for j in range(t)]
    lifts = {edge for block in blocks for edge in combinations(block, 2)}
    for u, v in base:
        lifts.update(product(blocks[u], blocks[v]))

    rows = [counts(7, bowtie), counts(7 + t, base), counts(7 * F + t, lifts)]
    assert rows == [(7, 8, 0, 6, 0, 2), (23, 40, 0, 22, 0, 18),
                    (128, 3400, 38480, 127, 3255, 18)]
    print("case         vertices edges triangles rank(d1) rank(d2) beta_1")
    for name, row in zip(("register", "attached", "blow-up"), rows):
        print(f"{name:12}", *row)
    m, beta = rows[-1][1], rows[-1][-1]
    assert m == 8 * F**2 + 7 * F * (F - 1) // 2 + 2 * t * F
    assert beta * F**2 > m
    print(f"Identity filtration outside kernel transfer: {beta}/{m} > 1/{F**2}")


if __name__ == "__main__":
    check_scope()
