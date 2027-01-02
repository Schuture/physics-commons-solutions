"""Deterministic small tests for identities, samplers, and exact law propagation."""
from math import comb, factorial, prod, ceil
from fractions import Fraction as F
import argparse
import json
import numpy as np

from common import haar, indices, pair, tv
from native import moment_series
from spin import two_copy, marker_coefficients
from dense import dense, powers, compositions
from rect import frames, harmonics, operator
from field import fit, parameters, equations
from chain import Local
from reference import exact, exact_mpf, fock, independent
from closed import all_scores, Reject, score_row, law, path_draw, path_law
from excursion import unitary_path, bridge, draw, arrival, pooled, horizontal
from fresh import lower_probability
from finite import IntegerFallback, integral_reading, finite_cutoff, precision
from bench import DATA, CLOSED, circuit


def references(rng):
    fockerr, mperr, independerr, cerr = [], [], [], []
    for m, k, nu in ((2, 1, .5), (2, 2, 1.), (3, 2, 4.), (4, 1, .5), (5, 4, 2.)):
        R = haar(m, rng)[:, :k]
        N = 4
        P, c, stats = exact(R, nu, N)
        zero, marg, _ = exact(R, nu, 0)
        assert tv(marg, c) < 1.e-13 and tv(zero, P[:, :1]) < 1.e-13
        p, a = exact_mpf(R, nu, N)
        mperr.extend([tv(P, p), tv(c, a)])
        fockerr.append(tv(P, fock(R, nu, N)))
        q = independent(R, nu)
        for i in range(m):
            bit = (np.arange(1 << m) >> i) & 1
            independerr.append(abs((c-q) @ bit))
        for mask in range(1 << m):
            ix = indices(mask)
            if not len(ix):
                continue
            A = pair(R)[np.ix_(ix, ix)]
            u = moment_series(A[None], N, 3)[0]
            for j, v in enumerate(powers(A, 2*N)):
                expected = [sum(abs(v)**2)]
                occ = compositions(2*j, len(ix))
                for d in (2, 3):
                    expected.append(sum(abs(y)**2*sum(comb(x, d) for x in row)
                                        for y, row in zip(v, occ)))
                cerr.append(np.max(abs(u[:, j]-expected)))
    assert max(mperr+fockerr+independerr) < 2.e-13 and max(cerr) < 2.e-10
    # Two-mode family in Appendix A.
    U = haar(2, rng)
    X = 2*(U[0, 0]*U[0, 1].conjugate()).imag
    T = (.5*np.sqrt(2/(1+X*X))-.5)
    assert tv(exact(U, 1., 1)[1], np.array([.5, T, T, .5-2*T])) < 1.e-13
    return dict(fock_tv=max(fockerr), mp_tv=max(mperr),
                singleton=max(independerr), markers=max(cerr), marker_rows=len(cerr))


def spin_test():
    assert two_copy(2, 2, 2, 2, 0) == (F(9, 5), F(1), F(4, 5))
    count = 0
    # For rank one compute the same Haar integrals directly on the simplex.
    for n in [2, 4, 6, 8]:
        m = 5
        for h in range(1, min(n, 4)+1):
            D = comb(m+n-1, n)
            occ = compositions(n, h)
            for d in (0, 2, 3):
                c = marker_coefficients(n, h, d)
                terms = []
                for row in occ:
                    q = c[0]+sum(c[i-1]*sum(comb(x, i) for x in row) for i in (2, 3))
                    scale = F(D*factorial(n), prod(factorial(x) for x in row))
                    terms.append((scale*F(min(row)>0, comb(n-1, h-1)),
                                  scale*q/comb(n+h-1, n)))
                L2 = A2 = diff = F(0)
                for x, (a, b) in zip(occ, terms):
                    for y, (u, v) in zip(occ, terms):
                        moment = F(factorial(m-1)*prod(factorial(i+j) for i, j in zip(x, y)),
                                   factorial(m+2*n-1))
                        L2 += a*u*moment
                        A2 += b*v*moment
                        diff += (a-b)*(u-v)*moment
                assert (L2, A2, diff) == two_copy(m, 1, n, h, d)
                count += 1
    return count


def rectangle(rng):
    errors, raw, higher, proj, jac = [], [], [], [], []
    for k in (3, 4, 5):
        m = 8
        R = haar(m, rng)[:, :k]
        D = pair(R)
        P = exact(R, 1., 3)[0]
        for h in (2, 3, 4):
            ix = np.sort(rng.choice(m, h, replace=False))
            a, b, info = fit(R, D, ix, parameters(.5, .5))
            parts = frames(R, ix, a, b)
            C, M, E, residual = parts
            H = harmonics(ix, parts, 3, 4)
            higher.append(np.max(abs(H-harmonics(ix, parts, 3, 4, extended=True))))
            proj.append(np.max(abs(D[np.ix_(ix, ix)]-M-(E[ix] @ residual) @ (E[ix] @ residual).T)))
            for n in (4, 6):
                x = dense(ix, parts, n, (0, 2, 4, n*2))
                errors.append(np.max(abs(x[:-1]-H[:, n//2])))
                mask = sum(1 << int(i) for i in ix)
                raw.append(abs(P[mask, n//2]*2**((n+k)/2)-x[-1]))
            K = .6*operator(D[np.ix_(ix, ix)], True)
            z, u = rng.normal(size=(2, 2*h))
            jp = equations(z, K, .13, True) @ u
            delta = 1.e-6
            fd = (equations(z+delta*u, K, .13)[0]-equations(z-delta*u, K, .13)[0])/(2*delta)
            jac.append(np.max(abs(jp-fd)))
    assert max(errors+raw+higher+proj) < 1.e-10 and max(jac) < 5.e-8
    return dict(dense_harmonic=max(errors), dense_full=max(raw), ext=max(higher),
                reconstruct=max(proj), jacobian=max(jac), blocks=len(errors))


def local(rng):
    err = []
    for m in (1, 3, 5, 7):
        w = rng.random(1 << m)**3
        P = horizontal(w)
        p = rng.random(len(w))
        p /= p.sum()
        K = Local(w)
        f = rng.random(len(w))
        err.extend([tv(K.apply(p), p @ P), max(abs(K.backward(f)-P @ f)),
                    tv(K.apply(w), w)])
        W = w[:, None]*P.toarray()
        assert np.max(abs(W-W.T)) < 1.e-12
    # Check all-zero fibers with a sparse support.
    w = np.zeros(32)
    w[0] = 1
    p = np.ones(32)/32
    assert abs(Local(w).apply(p).sum()-1) < 1.e-13
    assert max(err) < 1.e-11
    return max(err)


def paths(rng):
    U = haar(8, rng)
    G = unitary_path(U, rng)
    assert len(G) == 16 and np.array_equal(G[-1], U)
    err = []
    prev = np.ones((0, 0))
    for V in G:
        A = np.eye(len(V), dtype=complex)
        A[:len(prev), :len(prev)] = prev
        rank = np.sum(np.linalg.svdvals(A-V) > 1.e-9)
        assert rank <= 2
        err.append(np.max(abs(V.conj().T@V-np.eye(len(V)))))
        prev = V
    # Independently build the killed chain for m=2, using explicit edges.
    wt = [np.ones(1)] + [rng.random(n) for n in [2, 4, 4, 4]]
    offsets = np.cumsum([0]+[len(w) for w in wt])
    P = np.zeros((offsets[-1], offsets[-1]))
    P[0, 0] = 1
    for i, w in enumerate(wt[1:], 1):
        a = offsets[i]
        P[a:a+len(w), a:a+len(w)] = .5*horizontal(w).toarray()+.5*np.eye(len(w))
        for s in range(len(wt[i-1])):
            b, c = offsets[i-1]+s, a+s
            for e, f in ((b, c), (c, b)):
                u = .25*min(1., np.concatenate(wt)[f]/np.concatenate(wt)[e])
                P[e, f] += u
                P[e, e] -= u
    p = P[0].copy()
    p[0] = 0
    P[0] = np.eye(len(P))[0]
    P[-4:] = np.eye(len(P))[-4:]
    for steps in [1, 2, 4, 15, 40]:
        v = p @ np.linalg.matrix_power(P, steps-1)
        mu, _ = arrival(wt, steps, stop=0.)
        err.append(tv(v[-4:], mu))
    assert max(err) < 1.e-11
    assert abs(lower_probability(1, 1)-1/1024) < 1.e-12
    return max(err)


def online(rng):
    """Exercise actual samplers, checking a small alphabet against laws."""
    U = haar(3, rng)
    S = all_scores(U, 9)
    worst = 0.
    for d, score in S.items():
        q, diag = law(score, 3, 3, .5, M=2, tries=2)
        alg = Reject(U, .5, 9, d, M=2, tries=2)
        hist = np.zeros_like(q)
        for j in range(6000):
            n, s = alg.draw(rng)
            hist[s, n//2] += 1.
        worst = max(worst, tv(hist/hist.sum(), q))
        assert abs(alg.timeouts/6000-diag["timeout"]) < .03
        for s in range(8):
            x = score_row(pair(U), 3, s, 9, d)
            assert max(abs(x-score[s])) < 1.e-10
        path_draw(U, .5, 9, d, rng, stages=2, steps=5)
        assert abs(path_law(score, 3, 3, .5, stages=2, steps=5)[0].sum()-1) < 1.e-12
    # Actual P3 with a fixed independent path, including timeout.
    path = bridge(U, 1, .25, 1., 3, rng)
    target, _ = pooled([path])
    freq = np.zeros_like(target)
    for _ in range(1200):
        n, s, *_ = draw(U, 1, .25, 1., 3, rng, [path])
        freq[s, n//2] += 1
    sample_tv = tv(freq/freq.sum(), target)
    assert worst < .075 and sample_tv < .09
    return dict(closed_histogram_tv=worst, excursion_histogram_tv=sample_tv)


def check_switch():
    """Sufficient rational failure test on our closed grid, eps=delta=1/64."""
    tau = F(1, 1 << 20)
    minratio2 = None
    for m in (4, 6, 8, 10, 12, 14, 16):
        for a, v in CLOSED:
            k, nu = ceil(a*m), F(v)
            b1sq = (F(k, 2)*nu/(1+nu))**2 / (1+nu)**k
            lb2 = b1sq*(F(m-1, m+1)/(4*m))**2
            assert lb2 > tau**2
            minratio2 = min(minratio2 or lb2, lb2)
            # S4 uses G = 17(1+v0)/2. Apply Bernoulli's inequality
            # to the first mixing charge, with density bound at least one.
            v0 = nu+3*F(m,k)**2
            assert 1-F(m,17)/(1+v0) > F(1,256) > tau
    return str(minratio2/(tau*tau))


def fallback():
    data = []
    for m, k, nu in ((4, 4, F(2)), (6, 3, F(1, 2)), (8, 4, F(4)),
                     (10, 4, F(1)), (12, 6, F(1, 2))):
        U = circuit(m, 0)
        A, B, gram = integral_reading(U)
        N = finite_cutoff(k, nu)
        charges = precision(m, k, nu, 40, 48, N, 64)
        bound = sum(charges.values())
        assert bound < F(1, 1 << 20)
        f = IntegerFallback(A[:, :k], B[:, :k], 40, nu, N)
        words = f.word_masses()
        q = words.astype(float)*2.**-64
        P, c, diag = exact(U[:, :k], float(nu), N)
        t = tv(q, P)+diag["tail"]/2
        assert t < float(bound)+diag["ref_l1"]
        # Verify every positive word interval by its two boundary words.
        low = 0
        for (s, j), size in np.ndenumerate(words):
            if size:
                assert f.draw(low) == f.draw(low+size-1) == (2*j, s)
            low += size
        data.append(dict(m=m, k=k, nu=str(nu), N=N, gram2=gram, bits=f.total.bit_length(),
                         charges={name: float(x) for name, x in charges.items()},
                         bound=float(bound), observed=t, example=f.draw(0xDEADBEEF12345678)))
    return data


def run(full=True):
    rng = np.random.default_rng(31337)
    out = dict(references=references(rng), spin=spin_test(), rectangle=rectangle(rng),
               local=local(rng), path=paths(rng), switch_ratio_sq=check_switch())
    if full:
        out["online"] = online(rng)
        out["fallback"] = fallback()
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fast", action="store_true")
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    result = json.dumps(run(not opts.fast), indent=2)
    print(result)
    if opts.write and not opts.fast:
        (DATA/"checks.json").write_text(result+"\n")

