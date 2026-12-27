"""Check the two displayed paths in Lemma 3(2) using only (3.1) and locality.

Run with python3 verify_legs.py. A positive two-digit integer ij means W_ij.
A minus sign denotes its adjoint. No numerical libraries are needed.
"""
from itertools import product
from pathlib import Path
import re


def legs(factor):
    i, j = divmod(abs(factor), 10)
    assert 1 <= i <= 6 and 1 <= j <= 6 and i != j
    return {i, j}


def U(i, j, k, l):
    return (-(10*j + k), 10*k + i, -(10*j + l))


def swap(word, a, b):
    """Interchange adjacent operators only on disjoint supports."""
    assert legs(a).isdisjoint(legs(b)), (a, b, "shared leg")
    return replace(word, (a, b), (b, a))


def replace(word, before, after):
    index, = (i for i in range(len(word)) if word[i:i+len(before)] == before)
    return word[:index] + after + word[index+len(before):]


def pentagon(word, i, j, k, form):
    """The pentagon, its adjoint and a rearrangement using unitarity."""
    assert len({i, j, k}) == 3
    a, b, c = 10*i + j, 10*i + k, 10*j + k
    # c a = a b c. In particular a* c = b c a*, so c a* = b* a* c.
    before, after = {
        "direct": ((c, a), (a, b, c)),
        "adjoint": ((-a, -c), (-c, -b, -a)),
        "mixed": ((c, -a), (-b, -a, c)),
    }[form]
    return replace(word, before, after)


def displayed_words():
    """Read the factors in each line so a faulty intermediate line fails."""
    text = Path(__file__).with_name("solution.md").read_text(encoding="utf-8")
    section = text.split("**(2) Coassociative normal", 1)[1].split("**(3) Restriction", 1)[0]
    rows = []
    for line in section.splitlines():
        if line.lstrip().startswith("&="):
            factors = re.findall(r"W_\{([1-6][1-6])\}(\^\*)?", line)
            rows.append(tuple(-int(ij) if star else int(ij) for ij, star in factors))
    return rows


def act(word, point):
    """Pullback shears on functions on (Z/3)^6. The leftmost acts on x first."""
    x = list(point)
    for f in word:
        i, j = divmod(abs(f), 10)
        x[i-1] = (x[i-1] + (1 if f > 0 else -1) * x[j-1]) % 3
    return tuple(x)


def verify(verbose=False):
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    left = U(1, 2, 3, 4) + U(3, 4, 5, 6)
    right = U(3, 4, 5, 6) + U(1, 2, 5, 6)
    L = [left]
    # Move W31 right. The order of W45* and W53 stays fixed.
    w = swap(swap(left, 31, -24), 31, -45)
    L.append(w)
    w = pentagon(w, 5, 3, 1, "direct")
    w = pentagon(w, 2, 4, 5, "adjoint")
    L.append(w)
    w = swap(swap(w, -24, 53), -24, 51)
    w = swap(w, 31, -46)
    L.append(w)
    w = pentagon(w, 2, 4, 6, "adjoint")
    L.append(swap(w, -24, 31))

    R = [right]
    w = swap(swap(right, -46, -25), -46, 51)
    R.append(w)
    w = pentagon(w, 2, 5, 3, "mixed")
    R.append(w)
    V = swap(w, -45, -23)
    assert V == (-23, -45, -25, 53, 51, -46, -26)
    assert L[-1] == V + (31, -24)
    assert (legs(31) | legs(-24)).isdisjoint({5, 6})
    printed = displayed_words()
    assert printed == L + R, (printed, L + R)
    if verbose:
        for side, rows in (("L", L), ("R", R)):
            for index, row in enumerate(rows, 1):
                print(f"{side}{index}", *row)
        print("V ", *V)
        print("L = V 31 -24, R = V. The suffix is disjoint from legs 5 and 6.")

    # Independent finite example. This tests the algebra of the display.
    # It is not a model for the quantum dilogarithm.
    old = (-23, 31, 53, -24, -45, -46)
    assert legs(53) & legs(-45) == {5}
    failed = 0
    for point in product(range(3), repeat=6):
        assert act((23, 12), point) == act((12, 13, 23), point)
        assert all(act(row, point) == act(left, point) for row in L)
        assert all(act(row, point) == act(V, point) for row in R)
        assert act(left, point) == act(V + (31, -24), point)
        failed += act(old, point) != act(left, point)
    witness = (0, 0, 1, 0, 0, 0)
    assert act(left, witness)[3] == 0 and act(old, witness)[3] == 2
    assert failed > 0
    if verbose:
        print(f"Mod 3 test on {3**6} points: all displayed lines agree on each side.")
        print(f"Old intermediate word differs from L on {failed} points.")
        print(f"At {witness}, the fourth coordinate is 0 for L and 2 for the old word.")
    return failed


if __name__ == "__main__":
    verify(verbose=True)
