#!/usr/bin/env python3
"""Numerical coherent kernel and two-mode contraction tests.

The analytic side uses the signed exponentials and the marker routine.
The reference side multiplies Fock matrices. The counts are projected
on the analytic side by a finite Fourier rule, not by Monte Carlo.
The test removes matched modes, setting E to the whole two-mode space.
"""
from markers import comps, fact, gaussian_coeff, marker_value
import itertools
import math
import time
import numpy as np


def ladders(K):
    a = np.diag(np.sqrt(np.arange(1, K, dtype=float)), 1)
    return a, a.T


def series(M):
    # Triangular matrix with zero diagonal.
    K = len(M)
    result = np.eye(K, dtype=complex)
    term = result
    for i in range(1,K):
        term = term @ M/i
        result += term
    return result


def W(tilt, h, zeta, click, K):
    a, ad = ladders(K)
    g = math.sqrt(tilt)
    # S|z)) = exp(-g conj(h) z) Pi |zeta+g z))
    S = series(zeta*ad) @ np.diag(g**np.arange(K)) @ series((-g*h.conjugate())*a)
    if click:
        S[0,:] = 0
    else:
        S[1:,:] = 0
    return S/np.linalg.norm(S)


def norm(tilt, h, zeta, click):
    t = 1-tilt
    d = zeta-tilt*h
    return math.exp(tilt*abs(h)**2/2)*(math.sqrt(math.exp(abs(d)**2/t)/t-1) if click else 1.)


def local(params, xi, displacement):
    """Signed sum of local terms (scalar, symmetric matrix, linear vector)."""
    tilt, h, z, click = params
    g, e, b = math.sqrt(tilt), np.exp(1j*xi), displacement
    divisor = math.prod(norm(tilt,h[i],z[i],click) for i in range(2))
    terms = []
    for j,sign in ([(1,1),(0,-1)] if click else [(0,1)]):
        den = 1-j*tilt*e
        o = -g*h[0].conjugate()*e + j*g*z[1].conjugate()*e
        q = -abs(b)**2/2 + o*b + j*z[1].conjugate()*z[0]
        f = o-b.conjugate()
        c = -g*h[1] + j*g*(z[0]+g*e*b)
        s = sign*np.exp(q+f*c/den)/(den*divisor)
        vec = np.array([f+f*j*tilt*e/den,c/den],complex)
        H = np.array([[0,j*tilt*e/den],[j*tilt*e/den,0]],complex)
        terms.append((s,H,vec))
    return terms


def eval_terms(terms, Z, Y):
    v = np.array([Z,Y])
    return sum(s*np.exp(v@G@v/2+h@v) for s,G,h in terms)


def test_local():
    rng = np.random.default_rng(97)
    rnd = lambda n: 0.23*(rng.normal(size=n)+1j*rng.normal(size=n))
    worst = 0
    cases = 0
    for K in (24,48,72):
        errs = []
        rng = np.random.default_rng(97)
        a,ad = ladders(K)
        for i in range(16):
            h = rnd(2)
            z = rnd(2)
            b,Z,Y = rnd(3)*.65
            xi = rng.normal()
            params = (0.25,h,z,bool(i%2))
            first, second = [W(params[0],h[j],z[j],params[3],K) for j in range(2)]
            F = second.T.conj() @ first @ np.diag(np.exp(1j*xi*np.arange(K)))
            displacement = math.exp(-abs(b)**2/2)*series(b*ad)@series(-b.conjugate()*a)
            ref = np.trace(F @ displacement @ series(Z*ad) @ series(Y*a))
            val = eval_terms(local(params,xi,b),Z,Y)
            errs.append(abs(ref-val))
        print(f"Fock cut {K:2d}, 16 tests, max absolute difference {max(errs):.5g}")
        if K == 72:
            assert max(errs) < 1.e-11
            worst = max(errs)
        cases += len(errs)
    return cases,worst


def central_Q(tilt, A):
    t = 1-tilt
    R = t*np.exp(-t*abs(A)**2)
    M = A/(1-R)
    Y = tilt*M+t*A
    n = (tilt/t)*(1/(1-R)-t*abs(A)**2*R/(1-R)**2)
    s = -tilt*A*A*R/(1-R)**2
    Q = np.array([[s.conjugate(),n],[n,s]])
    centered = (tilt, (M,M), (Y,Y), True)
    terms = local(centered,0,0)
    coeff = [gaussian_coeff(G,b) for _,G,b in terms]
    def at(i,j):
        return sum(terms[k][0]*f((i,j)) for k,f in enumerate(coeff))
    assert abs(at(0,0)-1) < 1.e-12
    assert max(abs(at(1,0)),abs(at(0,1))) < 1.e-12
    assert max(abs(2*at(2,0)-s.conjugate()),abs(2*at(0,2)-s),abs(at(1,1)-n)) < 1.e-12
    cubic = (math.sqrt(tilt)*A)**3*R*(1+R)/(1-R)**3
    assert abs(6*at(0,3)-cubic) < 1.e-12
    return Q


def global_product(choices, B):
    G = np.zeros((2*B,2*B),complex)
    b = np.zeros(2*B,complex)
    scalar = 1.+0j
    for i,(s,Q,l) in enumerate(choices):
        scalar *= s
        G[np.ix_([i,B+i],[i,B+i])] = Q
        b[[i,B+i]] = l
    return scalar,G,b


def direct_fock(params, S, r, s):
    # Keep the actual counts, and truncate the outgoing photon tails.
    B = len(params)
    c = gaussian_coeff(S,np.zeros(B))
    mats = []
    for a,h,z,click in params:
        A,Bmat = [W(a,h[i],z[i],click,64) for i in range(2)]
        mats.append(Bmat.conj().T@A)
    total = 0j
    for x in comps(B,r):
        for y in comps(B,s):
            entry = math.prod(mats[i][y[i],x[i]] for i in range(B))
            total += c(x)*c(y).conjugate()*math.sqrt(fact(x)*fact(y))*entry
    return total


def analytic(params, S, r, s, frequencies):
    # Full subset sum. For two sites take k0=2. Keep every bidegree.
    # The chosen central quadratics can be arbitrary here since all
    # corrections are retained. This exercises signed cancellation.
    B = len(params)
    Qs = [central_Q(.2, .74-.29j),central_Q(.2, -.55+.4j)]
    out = 0j
    count = 0
    for u in range(frequencies):
        xi = 2*math.pi*u/frequencies
        factors = []
        for pars,Q in zip(params,Qs):
            L = local(pars,xi,0j)
            base = (sum(scalar for scalar,_,_ in L),Q,np.zeros(2))
            factors.append(([base], L+[(-base[0],base[1],base[2])]))
        z = 0j
        for subset in itertools.product((0,1), repeat=B):
            lists = [factors[i][flag] for i,flag in enumerate(subset)]
            for choice in itertools.product(*lists):
                scalar,G,b = global_product(choice,B)
                vals,_ = marker_value(np.eye(B),S,G,b,r,s,B)
                for (i,j),v in vals.items():
                    l = r-i
                    assert l == s-j
                    z += scalar*v/math.comb(B+i+j+l-1,l)
                count += 1
        out += z*np.exp(-1j*r*xi)/frequencies
    return out,count


def main():
    tic = time.perf_counter()
    test_local()
    print("Centered coefficients through cubic checked in the following tests")
    S = np.array([[.76-.2j,.25+.22j],[.25+.22j,.87+.12j]])
    params = [(.2,[.25+.3j,.11-.24j],[.67+.2j,.5-.31j],True),
              (.2,[.12+.2j,.3+.08j],[.02+.11j,.22-.05j],True)]
    for r,s in [(2,0),(0,2),(2,2),(4,2)]:
        numer = direct_fock(params,S,r,s)
        other,count = analytic(params,S,r,s,24)
        err = abs(numer-other)
        print(f"r={r}, s={s}, terms={count}, direct={numer:.7g}, abs error={err:.4g}, cumulative s={time.perf_counter()-tic:.3f}", flush=True)
        assert err < 3.e-11, (numer,other)
    print(f"Passed in {time.perf_counter()-tic:.3f} s",flush=True)


if __name__ == "__main__":
    main()
