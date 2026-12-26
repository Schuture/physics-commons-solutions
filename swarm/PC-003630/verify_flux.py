#!/usr/bin/env python3
"""Check Theorem 4A from actual signed cut crossings.

For each line, read its entire list of crossings from the two constant-phase
coverings. Accumulate a histogram of vectors with one entry for every x-cut.
This computation does not assume that the entries become equal, or predict
the flux from the number of lines. It also avoids enumerating 2**28 full
coverings on the larger test. Compare the result to (1) only at the end.

For L=4,6 also construct and inspect the full torus for every phase assignment.
For each larger L do the latter for one assignment at every attainable flux.
"""

from collections import Counter
from itertools import product
from math import comb

from verify_theorems import (
    build_patched_2layer,
    check_cubic_n4_and_W,
    line_family,
    line_prediction,
    phases_for_flux,
)


def check_patch_tables():
    """Read the printed starts in Section 6.1 and check every local neighborhood.

    Represent A_0,A_1,A_2 by 0,1,2 and U_0,...,U_3 by 3,4,5,6.
    At a pair of labels, a slice can emit 'y', 'z' or neither.
    """
    from pathlib import Path
    import re

    text = Path(__file__).with_name("solution.md").read_text(encoding="utf-8")
    text = text.split("#### Patches for item 3")[1].split("**Local check")[0]
    rows = [r.split("|")[2:4] for r in text.splitlines() if r.startswith("| $M_")]
    assert len(rows) == 4

    def points(cell):
        return [(int(i), int(j)) for i, j in re.findall(r"\((\d+),(\d+)\)", cell)]

    seam_sites = points(next(r for r in text.splitlines() if r.startswith("Here $S$")))
    lines = {(y, z) for y, z in product(range(3), repeat=2) if (y + z) % 3 == 0}
    lines.update((3 + i, j) for i, j in seam_sites)
    lines.update((j, 3 + i) for i, j in seam_sites)
    emissions = [dict(), dict()]
    for x in (0, 1):
        for y, z in product(range(3), repeat=2):
            if (y + z) % 3 == 1:
                emissions[x][y, z] = "yz"[x]
        for axis, cell in enumerate(rows[x]):
            for i, j in points(cell):
                assert i < 4 and j < 3
                assert (3 + i, j) not in emissions[x] and (j, 3 + i) not in emissions[1 - x]
                emissions[x][3 + i, j] = "yz"[axis]
                emissions[1 - x][j, 3 + i] = "zy"[axis]
        for axis, cell in enumerate(rows[x + 2]):
            for i, j in points(cell):
                assert i < 4 and j < 4 and (3 + i, 3 + j) not in emissions[x]
                emissions[x][3 + i, 3 + j] = "yz"[axis]

    pairs = {(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 6), (6, 0)}
    for (prev_y, y), (prev_z, z) in product(pairs, repeat=2):
        site = (y, z)
        if site in lines:
            assert (prev_y, z) not in lines and (y, prev_z) not in lines
        for outgoing in emissions:
            degree = (
                (site in outgoing)
                + (outgoing.get((prev_y, z)) == "y")
                + (outgoing.get((y, prev_z)) == "z")
            )
            assert degree == int(site not in lines), site
            if outgoing.get(site) == "y":
                assert outgoing.get((y, prev_z)) != "y"
            if outgoing.get(site) == "z":
                assert outgoing.get((prev_y, z)) != "z"
        if site in emissions[0]:
            assert emissions[0][site] != emissions[1].get(site)

    # Compare the table-driven check to the separate coordinate-based builder.
    for L, seams, labels in [(10, [6], "0120123456"), (14, [3, 10], "01234560123456")]:
        labels = list(map(int, labels))
        assert len(labels) == L
        assert set(zip(labels, labels[1:] + labels[:1])) <= pairs
        S, m0, m1 = build_patched_2layer(L, seams)
        assert S == {
            (i, j) for i, j in product(range(L), repeat=2) if (labels[i], labels[j]) in lines
        }
        for outgoing, edges in zip(emissions, (m0, m1)):
            expected = set()
            for i, j in product(range(L), repeat=2):
                axis = outgoing.get((labels[i], labels[j]))
                if axis:
                    target = ((i + (axis == "y")) % L, (j + (axis == "z")) % L)
                    expected.add(frozenset(((i, j), target)))
            assert len(edges) == len(expected) and set(map(frozenset, edges)) == expected
    print(
        f"  Section 6.1 tables: all {len(pairs) ** 2} pairs of label transitions passed. "
        "L=10,14 agree with the coordinate builder."
    )


def crossing_histogram(L, keys, build):
    """Combine independent lines by addition of their measured flux vectors."""
    covers = [build(dict.fromkeys(keys, a)) for a in (0, 1)]
    vectors = Counter({(0,) * L: 1})
    for y, z in keys:
        sites = [(x * L + y) * L + z for x in range(L)]
        options = []
        for pt in covers:
            contribution = tuple(
                (-1) ** (x + y + z) if pt[u] == sites[(x + 1) % L] else 0
                for x, u in enumerate(sites)
            )
            assert contribution.count(0) == L // 2
            options.append(contribution)
        extended = Counter()
        for v, mult in vectors.items():
            for delta in options:
                extended[tuple(a + b for a, b in zip(v, delta))] += mult
        vectors = extended
    assert all(len(set(v)) == 1 for v in vectors), "cut dependence"
    assert sum(vectors.values()) == 2 ** len(keys)
    return Counter({v[0]: mult for v, mult in vectors.items()})


def verify_family(L, kind):
    keys, build = line_family(L, kind)
    s = len(keys)
    hist = crossing_histogram(L, keys, build)
    expected = Counter({k - s // 2: comb(s, k) for k in range(s + 1)})
    assert hist == expected, (L, kind, hist, expected)
    if L <= 6:
        phases = (dict(zip(keys, a)) for a in product((0, 1), repeat=s))
    else:
        phases = (phases_for_flux(keys, w) for w in sorted(hist))

    measured = Counter()
    for choice in phases:
        xs, ys, zs = check_cubic_n4_and_W(L, build(choice))
        assert ys == zs == {0} and len(xs) == 1
        w = next(iter(xs))
        assert w == line_prediction(choice)
        measured[w] += 1
    if L <= 6:
        assert measured == hist
    else:
        assert measured == Counter(hist.keys())
    print(
        f"  {kind:9} L={L:2}, s={s:2}, full tori checked={sum(measured.values())}, "
        f"phases in histogram={sum(hist.values())}"
    )
    print(f"    Wx={min(hist)}..{max(hist)}: {[hist[w] for w in sorted(hist)]}")
    print(f"    counts at 0, +1, s/2: {hist[0]}, {hist[1]}, {hist[s // 2]}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("=== THEOREM 4A. SIGNED CUT HISTOGRAMS ===")
    check_patch_tables()
    for size, family in [
        (4, "quarter"),
        (6, "third"),
        (8, "quarter"),
        (10, "one seam"),
        (14, "two seams"),
    ]:
        verify_family(size, family)
    print("All cut vectors are constant and all histograms agree with (1).")
