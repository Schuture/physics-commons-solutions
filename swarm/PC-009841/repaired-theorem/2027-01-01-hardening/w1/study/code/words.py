"""Numerical regression of T7a at planted regular roots.

Route A uses a chronological moving flow in the algebra of square-free
polynomials. Route B sums Leibniz forests of ordered constant-direction
derivatives of the moving coefficients, and acts on the full ket via
creation and annihilation before imposing the threshold. The two routes
also use different algorithms for computing the sector amplitudes.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial
import argparse
import time
import numpy as np
from root import planted, bundle, norm
from jets import const
from fock import state, selected, dg, amplitudes


def vertex(h, letter):
    """Letters 1/2/3 stand for B_i, P their sum, x/y ordinary insertions."""
    def projector(a):
        return a @ a.H

    if letter in "123":
        i = int(letter)-1
        return projector(h.e[i]), -h.omega[i]
    if letter == "P":
        return sum(map(projector, h.e)), -sum(h.omega)
    if letter == "x":
        return projector((h.e[0]+1j*h.e[1]+h.e[2])/2), h.eta[2:3, 1:2]/5
    if letter == "y":
        return projector(h.C[1]), 0.1*h.eta[3:4, 0:1]
    if letter == "s":
        return projector(h.C[0])*0, h.p0
    raise ValueError(letter)


def chronological(ref, n, word):
    # d/dt at 0 along iG/m is i L_G. Multiply each derivative by -i.
    # With a zeroth order factor b, multiply instead by (-i + t b).
    g = const(ref.U, 1)
    weight = const(1., 1)
    for v in word:
        G, b = vertex(bundle(g, ref), v)
        g = g.extend(1j * G @ g / ref.m)
        weight = (-1j*weight).extend(weight*b)
    return np.array([(weight * amp).a[-1,0,0] for amp in amplitudes(g, ref, n)])


def forests(word):
    """Each vertex chooses one later parent, or the state (the slot j)."""
    j = len(word)
    for parents in product(*(range(i+1,j+1) for i in range(j))):
        nodes = [[] for _ in range(j+1)]
        for i, target in enumerate(parents):
            nodes[target].append((word[i], tuple(nodes[i])))
        yield tuple(nodes[j])


def evaluator(ref, n):
    ket = state(ref.U, ref, n)
    ids = selected(ref, n)

    @lru_cache(None)
    def contracted(node):
        # Children contribute directions in the original invariant order.
        # Each derivative costs -i and each G is Hermitian before this scalar.
        letter, children = node
        U = const(ref.U, 1)
        for child in children:
            G = contracted(child)[0]
            assert norm(G-G.conj().T) < 2e-9*(1+norm(G))
            U = U.extend(1j*G@U/ref.m)
        h = bundle(U, ref) if children else ref.h
        a, b = vertex(h, letter)
        return a.a[-1], b.a[-1,0,0]

    @lru_cache(maxsize=12000)
    def act(nodes):
        if not nodes:
            return ket
        x = act(nodes[:-1])
        G, b = contracted(nodes[-1])
        return dg(G, x, ref.m, n)/ref.m + b*x

    def run(word, verbose=True):
        start = time.monotonic()
        direct = chronological(ref, n, word)
        multiplicities = Counter(forests(word))
        j = len(word)
        assert sum(multiplicities.values()) == factorial(j)
        parts = np.zeros((j, len(direct)), dtype=complex)
        mass = 0.
        for roots, count in multiplicities.items():
            e = j-len(roots)
            term = (-1j)**e * count * act(roots)[ids]
            parts[e] += term
            mass += norm(term)
        error = norm(direct-parts.sum(axis=0))
        rel = error/max(1e-30, mass)
        assert rel < 5e-9, (ref.m, word, rel, mass)
        if len(set(word)) == 1 and word[0] in "P3":
            G = ref.P3 if word[0]=="3" else ref.P0
            omega = ref.h.omega[2] if word[0]=="3" else sum(ref.h.omega)
            x = ket.copy()
            for _ in word:
                x = dg(G, x, ref.m, n)/ref.m-omega.a.item()*x
            assert norm(parts[0] - x[ids]) < 5e-10*(1+norm(parts[0]))
        if verbose:
            print(f"m={ref.m:2} n={n} word={word:10} {factorial(j):8} forests "
                  f"{len(multiplicities):6} distinct  |unfrozen|={norm(direct):.4e} "
                  f"|edge sum|={norm(parts[1:].sum(axis=0)):.4e} err/L1={rel:.3g} "
                  f"{time.monotonic()-start:.2f}s", flush=True)
        return rel
    return run


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, default=8)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--seed", type=int, default=8759)
    p.add_argument("--words", nargs="+",
                   default=["P", "33", "yx1", "123", "PPPP", "3x12", "x2s13", "P"*6])
    a = p.parse_args()
    f = evaluator(planted(a.m, a.seed), a.n)
    for w in a.words:
        f(w)
