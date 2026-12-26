#!/usr/bin/env python3
"""Recompute matching populations without listing all matchings or generating flips.

The recursion pairs the first retained vertex and sums over its possible mates.
For bipartite tori it accumulates the signed displacement of all dimers. For
parity sectors it measures at different cuts from the two C++ enumerators.
Compare these numbers to both archives and check the sector summaries in JSON.
"""

from collections import Counter
from functools import lru_cache
import json
from math import comb
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent


def counts(lattice, width, height, depth=1):
    # Pack x more tightly than y for the small rectangles in the archive.
    layers = 2 if lattice == "honeycomb" else depth
    n = width * height * layers
    adjacency = [[] for _ in range(n)]

    def vertex(x, y, z=0):
        return (y % height * width + x % width) * layers + z

    def edge(a, b, tag):
        adjacency[a].append((1 << b, tag))
        adjacency[b].append((1 << a, tag))

    for y in range(height):
        for x in range(width):
            if lattice == "honeycomb":
                for dx, dy in ((0, 0), (-1, 0), (0, -1)):
                    edge(vertex(x, y, 0), vertex(x + dx, y + dy, 1), (dx, dy))
                continue
            for z in range(depth):
                a = vertex(x, y, z)
                if lattice == "cubic" and z == 0:
                    assert depth == 2
                    edge(a, vertex(x, y, 1), 0)
                steps = ((1, 0), (0, 1))
                if lattice == "triangular":
                    steps += ((1, -1),)
                for dx, dy in steps:
                    if lattice == "square":
                        s = (-1) ** (x + y)
                        tag = (s * dx, s * dy)
                    else:
                        # Count crossings on the cuts 0 to 1.
                        tag = 2 * int(dx == 1 and x == 0) + int(
                            (dy == 1 and y == 0) or (dy == -1 and y == 1)
                        )
                    edge(a, vertex(x + dx, y + dy, z), tag)

    @lru_cache(maxsize=None)
    def signed(g):
        if not g:
            return (((0, 0), 1),)
        bit = g & -g
        rest = g ^ bit
        result = Counter()
        for b, (dx, dy) in adjacency[bit.bit_length() - 1]:
            if rest & b:
                for (sx, sy), m in signed(rest ^ b):
                    result[sx + dx, sy + dy] += m
        return tuple(result.items())

    @lru_cache(maxsize=None)
    def parity(g):
        if not g:
            return (1, 0, 0, 0)
        bit = g & -g
        rest = g ^ bit
        a0 = a1 = a2 = a3 = 0
        for b, t in adjacency[bit.bit_length() - 1]:
            if rest & b:
                r = parity(rest ^ b)
                a0 += r[t]
                a1 += r[t ^ 1]
                a2 += r[t ^ 2]
                a3 += r[t ^ 3]
        return a0, a1, a2, a3

    full = (1 << n) - 1
    if lattice in ("square", "honeycomb"):
        result = {}
        for (dx, dy), m in signed(full):
            assert dx % width == 0 and dy % height == 0
            result[dx // width, dy // height] = m
        signed.cache_clear()
    else:
        result = {}
        for i, m in enumerate(parity(full)):
            w = (i // 2, i % 2) if lattice == "triangular" else (i // 2, i % 2, 0)
            if m:
                result[w] = m
        parity.cache_clear()
    return result


def parse_sizes(text):
    sizes = []
    for term in text.split(","):
        multiplicity, _, size = term.rpartition("x")
        sizes.extend([int(size)] * int(multiplicity or 1))
    return sizes


def check_bipartite(lattice, shape, sector, sizes):
    if lattice not in ("square", "honeycomb"):
        return
    w, h = shape
    x, y = sector
    if lattice == "square":
        excess = 2 * (abs(x) * w + abs(y) * h) - w * h
        assert excess <= 0
        if excess < 0:
            assert len(sizes) == 1
        elif w == h:
            assert sizes == [1] * comb(w // 2, abs(y))
        else:
            assert shape == (4, 6) and (x == 0 or y == 0) and sizes == [1]
    if lattice == "honeycomb":
        assert w == h
        k = sorted([w + x + y, -x, -y])
        assert min(k) >= 0
        if min(k) > 0:
            assert len(sizes) == 1
        else:
            assert sizes == [1] * comb(w, k[1])


def read_enumeration():
    """Check every sector entry against the matching recurrence."""
    triangular = {}
    blocks = (BASE / "enum_results.txt").read_text().split(">>> ./dimer_enum ")[1:]
    assert len(blocks) == 12
    for block in blocks:
        command = block.splitlines()[0]
        args, lengths = command.split(" --ells ")
        lattice, *dims = args.split()
        dims = tuple(map(int, dims))
        pop = counts(lattice, *dims)
        assert int(re.search(r"Total matchings: (\d+)", block)[1]) == sum(pop.values())
        assert int(re.search(r"Winding sectors: (\d+)", block)[1]) == len(pop)
        tables = {}
        for line in block.splitlines():
            if line.startswith("=== ell"):
                ell = int(line.split()[3])
                tables[ell] = {}
            elif line.startswith("  W="):
                w, m, nc, terms = (field.split("=")[1] for field in line.split())
                sector = tuple(map(int, w[1:-1].split(",")))
                sizes = parse_sizes(terms)
                assert sum(sizes) == int(m) == pop[sector]
                assert len(sizes) == int(nc)
                assert sector not in tables[ell]
                tables[ell][sector] = sizes
                check_bipartite(lattice, dims, sector, sizes)
        assert sorted(tables) == list(map(int, lengths.split(",")))
        for table in tables.values():
            assert table.keys() == pop.keys()
        if lattice == "triangular":
            triangular[dims] = tables
        print(f"  {args}: {sum(pop.values())} states in {len(pop)} sectors")
    return triangular


def check_lozenges(enumerated):
    data = json.loads((BASE / "result.json").read_text())["triangular_enumeration"]
    order = [(0, 0), (0, 1), (1, 0), (1, 1)]
    assert data["sector_order"] == ["00", "01", "10", "11"]
    blocks = (BASE / "tri_components.txt").read_text().strip().splitlines()
    assert len(blocks) == 25
    shapes = set()
    for j in range(0, len(blocks), 5):
        shape, total, _ = blocks[j].split()
        w, h = map(int, shape.split("x"))
        shapes.add((w, h))
        sizes = {}
        for line in blocks[j + 1 : j + 5]:
            s, nc, terms = line.split()
            sec = tuple(map(int, s))
            sizes[sec] = list(map(int, terms.split("=")[1].split(",")))
            assert len(sizes[sec]) == int(nc.split("=")[1])
        assert sorted(sizes) == order
        # The four singleton translates for each fitting orientation.
        frozen = Counter()
        if h % 4 == 0:
            frozen[(h // 4) % 2, (w // 2) % 2] += 4
        if w % 4 == 0:
            frozen[(h // 2) % 2, (w // 4) % 2] += 4
        if h % 4 == w % 4 == 0:
            frozen[(h // 4) % 2, (w // 4) % 2] += 4
        pop = {s: sum(sizes[s]) for s in order}
        for s in order:
            assert sizes[s][0] > 1 and sizes[s][1:] == [1] * frozen[s]
        if (w, h) in enumerated:
            exact = enumerated[w, h]
            assert exact[4] == exact[6] == sizes
            assert exact[8] == {s: [pop[s]] for s in order}
        else:
            assert (w, h) == (8, 8) and pop == counts("triangular", 8, 8)
            assert data[shape]["sector_populations"] == [pop[s] for s in order]
        assert sum(pop.values()) == int(total.split("=")[1]) == data[shape]["matchings"]
        assert [len(sizes[s]) for s in order] == data[shape]["N4_equal_N6"]
        assert data[shape]["N8"] == [1] * 4
        print(
            f"  Triangular {shape}: populations {[pop[s] for s in order]}, "
            f"lozenge components {[len(sizes[s]) for s in order]}"
        )
    assert shapes == set(enumerated) | {(8, 8)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("=== MATCHING POPULATIONS AND COMPONENT TABLES ===")
    check_lozenges(read_enumeration())
    print("All population and archive comparisons passed.")
