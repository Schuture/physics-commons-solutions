#!/usr/bin/env python3
"""Exhaustive checks of the two finite filling statements in Section 5.3.

These checks deal only with existence on a rectangle and a band. Connectivity
on the cut-open graph uses Xu v4, Theorem 3.2, as explained in the proof.
"""
from functools import lru_cache


def matching_parities(width, height, cylinder):
    """Return a function of the retained subset with bit p for parity p.

    Sites are x*height+y. Only the cylinder wraps in x. Tag both horizontal
    and diagonal edges crossing its x seam. A rectangle has no seam.
    """
    adjacency = [[] for _ in range(width * height)]
    for x in range(width):
        for y in range(height):
            u = x * height + y
            for dx, dy in ((1, 0), (0, 1), (1, -1)):
                X, Y = x + dx, y + dy
                if not 0 <= Y < height:
                    continue
                seam = X == width
                if seam and not cylinder:
                    continue
                v = (X % width) * height + Y
                adjacency[u].append((1 << v, seam))
                adjacency[v].append((1 << u, seam))

    @lru_cache(maxsize=500000)
    def possible(mask):
        if mask == 0:
            return 1                      # empty matching has parity 0
        first = mask & -mask
        others = mask ^ first
        result = 0
        for partner, seam in adjacency[first.bit_length() - 1]:
            if others & partner:
                sub = possible(others ^ partner)
                if seam:
                    sub = ((sub & 1) << 1) | (sub >> 1)
                result |= sub
                if result == (3 if cylinder else 1):
                    break
        return result

    return possible


def retained_subsets(n, optional):
    """Every subset obtained by deleting any of the given optional sites."""
    full = (1 << n) - 1
    deletable = sum(1 << site for site in optional)
    deletion = deletable
    while True:
        yield full ^ deletion
        if not deletion:
            return
        deletion = (deletion - 1) & deletable


def check_half():
    # A is column 0. B,C,D may only lose their end-row sites.
    possible = matching_parities(4, 8, cylinder=False)
    optional = list(range(8)) + [8*x+y for x in (1, 2, 3) for y in (0, 7)]
    even = odd = skipped = 0
    for mask in retained_subsets(32, optional):
        if mask & 1 and not mask & ((1 << 1) | (1 << 8)):
            skipped += 1                  # A0 present, both A1 and B0 absent
            continue
        if bin(mask).count("1") % 2 == 0:
            assert possible(mask) == 1, hex(mask)
            even += 1
        else:
            for j in (3, 4):              # left and half-turned right halves
                target = 1 << (24+j)
                assert mask & target and possible(mask ^ target) == 1, (hex(mask), j)
            odd += 1
    assert (even, odd, skipped) == (7168, 7168, 2048)
    print(f"4x8 planar halves: {even} even filled, {odd} odd filled with either "
          f"D3 or D4 removed, {skipped} violate corner condition")
    possible.cache_clear()


def check_band():
    possible = matching_parities(8, 4, cylinder=True)
    optional = [4*x+y for x in range(8) for y in (0, 3)]
    even = 0
    for mask in retained_subsets(32, optional):
        if bin(mask).count("1") % 2 == 0:
            assert possible(mask) == 3, hex(mask)
            even += 1
    assert even == 32768
    print(f"8x4 cylindrical bands: {even} even deletions, both x parities for every one")
    possible.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_half()
    check_band()
