#!/usr/bin/env python3
"""Exact checks for Theorem 1, Steps 2, 4 and 5b of solution.md.

Uses Python integers, Fraction and SymPy. The small sectors test the quadratic
forms in the proof. They do not test uniqueness by sampling Hamiltonians.
"""
from fractions import Fraction as Fr
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

import sympy as sp


def symbolic_checks():
    """Check the rational identities for arbitrary n, m, k."""
    # Equation (1). Sum binomial(l,2)*z**(l-3) from l=3 using
    # half the second derivative of sum_{l>=3} z**l, divided by z.
    z = sp.Symbol("z")
    tail = sp.diff(z**3/(1-z), z, 2)/(2*z)
    bound = tail.subs(z, sp.Rational(1, 2))
    assert bound == 14
    n, m, k = sp.symbols("n m k")
    x = m**2
    atom = [(n + e*m) / (2*n) / (4*(e*m - 1)) for e in (1, -1)]
    row = [((n-1)**2 - (m-e)**2) / ((n-1)*(n-2)) for e in (1, -1)]
    like = [2*(n+e*m)*(n+e*m-2) / (4*n*(n-1)) / (8*(e*m-2))
            for e in (1, -1)]
    expected = [(x+n)/(4*n*(x-1)),
                (n*n-x)*(x+n-2)/(4*n*(n-1)*(n-2)*(x-1)),
                (x+n-2)/(4*(n-1)*(x-4))]
    for a, b in zip([sum(atom), sum(w*r for w, r in zip(atom, row)), sum(like)], expected):
        assert sp.cancel(a-b) == 0
    residues = [sp.cancel((x-1)*expected[0]).subs(m, 1),
                sp.cancel((x-1)*expected[1]).subs(m, 1),
                sp.cancel((x-1)*(x-4)*expected[2]).subs(m, 2)]
    assert all(sp.cancel(a-b) == 0 for a, b in zip(residues, (
        (n+1)/(4*n), (n**2-1)/(4*n*(n-2)), 3*(n+2)/(4*(n-1)))))

    # Spin 1 and spin 2 components under the collective adjoint Casimir.
    j, ell = sp.symbols("j ell")
    for f, lam in ((ell, 2), (3*ell**2-j*(j+1), 6)):
        got = ((j-ell)*(j+ell+1)*(f-f.subs(ell, ell+1)) +
               (j+ell)*(j-ell+1)*(f-f.subs(ell, ell-1)))
        assert sp.expand(got - lam*f) == 0
    d2 = n*(n-3)/2
    h = sp.factor(4*(n-1-(n-2/(n-1))/(n-2))/((n-2)*d2))
    w = sp.factor(16*(2-2/(n-2))/((n-2)*d2))
    assert sp.cancel(h-8/((n-1)*(n-2))) == 0
    assert sp.cancel(w-64/(n*(n-2)**2)) == 0
    terms = (sp.factor(h/(4*(n-2))-2/((n-1)*n**2)), sp.factor(w/(4*(n-2))))
    assert sp.cancel(terms[0]-8/(n**2*(n-2)**2)) == 0
    assert sp.cancel(terms[1]-16/(n*(n-2)**3)) == 0

    def g(a):
        p = (a+1)/(2*a+1)
        return 16*p*(1-p)/(4*(2*a+1))

    top = -k*g((k-1)/2)/(2*(k-1)*(k+1))
    mid = -k*(g((k-1)/2)+(k-2)*g((k-3)/2))/(2*(k-1)**3)
    diff = sp.factor(top-mid)
    assert sp.cancel(diff-2*(k-3)/(k*(k-2)**2*(k-1))) == 0
    return {
        "trace_tail_bound": int(bound),
        "step2_three_weights": [str(sp.factor(z)) for z in expected],
        "step2_pole_tests": [str(sp.factor(z)) for z in residues],
        "step4_casimir_recurrence": True,
        "step4_two_down_h_w": [str(h), str(w)],
        "step4_positive_h_w": [str(t) for t in terms],
        "step5b_top_minus_mid": str(diff)
    }


def gram(rows, weights=None):
    """Column Gram matrix for real entries, optionally with signed row weights."""
    mat = sp.Matrix(rows)
    if weights is None:
        return mat.T * mat
    weighted = sp.Matrix([[w*z for z in v] for w, v in zip(weights, rows)])
    return mat.T * weighted


def step2_slice(n, dual, m):
    """Direct matrix elements in the computational basis on |D_*|=m.

    By permutation of the active sites we need one representative of each
    flip set. Include both real and imaginary quadratures and every row
    contrast, so mixed terms are tested too. Spectator signs are independent.
    """
    active = n - int(dual)
    states = [z for z in product((-1, 1), repeat=n)
              if abs(sum(z[:active])+int(dual)) == m]
    assert len(states) == (1 + (m > 0))*comb(n, (n-m)//2)
    x = m*m
    w_a = Fr(x+n, 4*n*(x-1))
    w_b = Fr((n*n-x)*(x+n-2), 4*n*(n-1)*(n-2)*(x-1))
    w_c = Fr(x+n-2, 4*(n-1)*(x-4))
    single, both, like, ds, dl = [], [], [], [], []

    for z in states:
        q = sum(z[:active]) + int(dual)
        # Scalar amplitudes of X_0, Y_0, and the row contrasts.
        anchor = 1 if dual else z[-1]
        vec = [z[-1] if dual else 1] + [z[j]-anchor for j in range(1, n-1)]
        single.extend((vec + [0]*len(vec), [0]*len(vec) + [z[0]*a for a in vec]))
        ds.extend([Fr(1, len(states)*(m*m-(q-2*z[0])**2))]*2)
        if dual:
            # XX, YY, XY, YX on the active site and spectator.
            both.extend(([1, -z[0]*z[-1], 0, 0], [0, 0, z[-1], z[0]]))
        if z[0] == z[1]:
            # XX-YY and XY+YX, each with Pauli norm squared 2.
            like.extend(([2, 0], [0, 2*z[0]]))
            dl.extend([Fr(1, len(states)*(m*m-(q-4*z[0])**2))]*2)

    expected = sp.diag(sp.Rational(w_a), sp.Rational(w_b)*(sp.eye(n-2)+sp.ones(n-2)))
    assert gram(single, ds) == sp.diag(expected, expected)
    if dual:
        assert gram(both, ds) == sp.Rational(w_a)*sp.eye(4)
    assert gram(like, dl) == 2*sp.Rational(w_c)*sp.eye(2)
    return len(states)


def subsets(n, r):
    """Bit masks of a fixed signed weight n-2r."""
    return [sum(1 << i for i in t) for t in combinations(range(n), r)]


def spin_square_shift(states, k):
    """Q_k in a fixed weight subspace, via Omega_ij = 2 swap_ij - I."""
    ids = {z: r for r, z in enumerate(states)}
    M = k*(k-1)*sp.eye(len(states))
    for col, z in enumerate(states):
        for i, j in combinations(range(k), 2):
            if ((z >> i) ^ (z >> j)) & 1:
                M[col, col] -= 4
                M[ids[z ^ (1 << i) ^ (1 << j)], col] += 4
    return M


def energy(k, two_j):
    return two_j*(two_j+2)-3*k


def spin_projector(M, k, r, level):
    """Lagrange interpolation for spin k/2-level with at most r down."""
    E = [energy(k, k-2*s) for s in range(r+1)]
    I = sp.eye(M.rows)
    P = I
    for s, e in enumerate(E):
        if s != level:
            P = P*(M-e*I)/(E[level]-e)
    assert P.T == P and P*P == P and M*P == E[level]*P
    return P


def hw_and_d_bases(n):
    """Spanning contrasts for h, row-balanced w and total-zero d in (9)."""
    edges = list(combinations(range(n), 2))
    last = n-1
    h = [{i: 1, last: -1} for i in range(last)]
    w = [{(i, j): 1, (j, last): 1, (i, last): -1}
         for i, j in combinations(range(last), 2)]
    d = [{e: 1, edges[-1]: -1} for e in edges[:-1]]
    return (h, w, d), edges


def apply_on_columns(states, cols, kind, coeff):
    """Apply H, W/i or D of (9) to a real matrix, using integer bit flips."""
    ids = {z: r for r, z in enumerate(states)}
    vals = cols.tolist()
    out = [[0]*cols.cols for _ in states]
    for col, z in enumerate(states):
        diag = 0
        if kind == 'H':
            diag = sum(h*(1-2*((z >> i) & 1)) for i, h in coeff.items())
        else:
            for (i, j), a in coeff.items():
                zi = 1-2*((z >> i) & 1)
                zj = 1-2*((z >> j) & 1)
                if kind == 'D':
                    diag += a*zi*zj
                if zi != zj:
                    dest = ids[z ^ (1 << i) ^ (1 << j)]
                    amp = a*(zj-zi) if kind == 'W' else -a
                    out[dest] = [x+amp*y for x, y in zip(out[dest], vals[col])]
        if diag:
            out[col] = [x+diag*y for x, y in zip(out[col], vals[col])]
    return sp.Matrix(out)


def step4_sectors(n):
    """Check (10)-(14) for coefficient bases using exact weight matrices."""
    groups, edges = hw_and_d_bases(n)
    store = {s: [] for s in 'HWD'}
    one_down_u = None
    h_bound, w_bound = None, None
    for r in (1, 2, 3):
        states = subsets(n, r)
        m = n-2*r
        # Coordinate columns from lowering |i>-|n-1> to r down spins.
        X = sp.Matrix([[((z >> i) & 1)-((z >> (n-1)) & 1) for i in range(n-1)]
                       for z in states])
        scale = comb(n-2, r-1)
        assert X.T*X == scale*(sp.eye(n-1)+sp.ones(n-1))
        Q = spin_square_shift(states, n)
        assert Q*X == energy(n, n-2)*X
        if r < 3:
            P1 = spin_projector(Q, n, r, 1)
            P0 = spin_projector(Q, n, r, 0)
            assert P1.trace() == n-1
            if r == 2:
                P2 = spin_projector(Q, n, r, 2)
                assert P2.trace() == n*(n-3)//2
        for kind, vectors in zip('HWD', groups):
            transitions = []
            for l, coeff in enumerate(vectors):
                AX = apply_on_columns(states, X, kind, coeff)
                compressed = X.T*AX/scale
                if r == 1:
                    store[kind].append(compressed)
                else:
                    def factor(t):
                        return 3*t*t-n*(n-2) if kind == 'D' else t
                    assert factor(n-2)*compressed == factor(m)*store[kind][l]
                if r < 3 and kind != 'D':
                    Y = apply_on_columns(states, sp.ones(len(states), 1), kind, coeff)
                    if r == 1:
                        transitions.append(list(P1*Y))
                    else:
                        assert P2*Y == sp.zeros(len(states), 1)
                        # Use the exact orthogonal projector obtained from Q.
                        transitions.append(list(P2*apply_on_columns(states, P1, kind, coeff)))
            if r < 3 and kind != 'D':
                labels = list(range(n)) if kind == 'H' else edges
                coeff_gram = gram([[a.get(i, 0) for a in vectors] for i in labels])
                T = sp.Matrix(transitions)
                if r == 1:
                    got = T*T.T/n
                    if kind == 'H':
                        one_down_u = sp.Rational(4, n)
                        assert got == one_down_u*coeff_gram
                    else:
                        assert got == sp.zeros(len(vectors))
                else:
                    got = T*T.T/P2.trace()
                    if kind == 'H':
                        h_bound = sp.Rational(8, (n-1)*(n-2))
                        assert got == h_bound*coeff_gram
                    else:
                        w_bound = sp.Rational(64, n*(n-2)**2)
                        assert got == w_bound*coeff_gram
    hollow_rank = sp.Matrix([list(M) for M in store['D']]).to_DM().rank()
    assert hollow_rank == comb(n, 2)-1
    pos_h = h_bound/(4*(n-2))-2*one_down_u/(4*n*(n-1))
    pos_w = w_bound/(4*(n-2))
    assert pos_h == sp.Rational(8, n**2*(n-2)**2)
    assert pos_w == sp.Rational(16, n*(n-2)**3)
    return {"signed_weights": [n-2*r for r in (1, 2, 3)],
            "h_w_d_dimensions": [len(a) for a in groups],
            "hollow_rank": hollow_rank, "step4_positive_h_w": [str(pos_h), str(pos_w)]}


def step5b_branches(k):
    """Trace over exact joint projections on one weight in each total spin.

    Use b=e_0-e_1, of norm squared 2. Permutation invariance makes its
    quadratic coefficient representative on the whole zero-sum subspace.
    """
    m = k+1
    shifts = {}
    for r in (0, 1, 2):
        states = subsets(m, r)
        Qm = spin_square_shift(states, m)
        Qk = spin_square_shift(states, k)
        Jproj = spin_projector(Qm, m, r, r)
        V = sp.zeros(len(states))
        ids = {z: i for i, z in enumerate(states)}
        for i, a in ((0, 1), (1, -1)):
            for col, z in enumerate(states):
                # V = 2 (swap_0k - swap_1k)
                diff = ((z >> i) ^ (z >> k)) & 1
                target = z ^ ((1 << i) | (1 << k)) if diff else z
                V[ids[target], col] += 2*a
        assert V*Qm == Qm*V
        for l in (0, 1):
            if r not in (l, l+1):
                continue
            P = Jproj*spin_projector(Qk, k, r, l)
            assert P.trace() == (1 if l == 0 else k-1)
            assert (P*V).trace() == 0
            total = 0
            for s in range(r+1):
                if s != l:
                    R = spin_projector(Qk, k, r, s)
                    total += (P*V*R*V).trace()/(energy(k,k-2*l)-energy(k,k-2*s))
            shifts[l, r] = total/P.trace()/2
    f = [(shifts[l, l]-shifts[l, l+1])/(2*(k-2*l+1)) for l in (0, 1)]
    assert f[0] == -sp.Rational(1, 2*k**2)
    assert f[0]-f[1] == sp.Rational(2*(k-3), k*(k-2)**2*(k-1))
    return {"top": str(f[0]), "next": str(f[1]), "difference": str(f[0]-f[1])}


def main():
    if not __debug__:
        raise RuntimeError("Please run without -O so that all checks execute")
    result = {"identities": symbolic_checks(), "step2": {}, "step4": {}, "step5b": {}}
    for n, weights in ((8, (0, 4, 6, 8)), (9, (3, 5, 7, 9)), (11, (3, 5, 7, 9))):
        for dual in (False, True):
            label = "dual" if dual else "standard"
            counts = {str(m): step2_slice(n, dual, m) for m in weights}
            result["step2"][f"n{n}_{label}_slice_sizes"] = counts
        print(f"Step 2 passed at n={n}", flush=True)
        result["step4"][str(n)] = step4_sectors(n)
        print(f"Step 4 passed at n={n}", flush=True)
    for k in (4, 5, 6, 7):
        result["step5b"][str(k)] = step5b_branches(k)
        print(f"Step 5b passed at k={k}", flush=True)
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print("Exact finite-scale coefficient checks passed.")


if __name__ == "__main__":
    main()
