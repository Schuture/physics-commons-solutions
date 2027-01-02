#!/usr/bin/env python3
"""Matched vacuum projection in an end-to-end numerical W11 check.

The packet parameters are synthetic. Only the projection identities,
rather than alignment, asymptotic cutoffs or weight guarantees, are tested.
The reference sums occupation amplitudes of the actual displaced output.
The eight-marker calculation integrates the matched displacements exactly
within each signed term, then uses a trapezoidal count projector.
"""
from markers import marker_value, comps, gaussian_coeff, fact
from site_check import local, eval_terms, norm
import itertools
import math
import time
import numpy as np


def adj(A):
    return A.T.conj()


def record(m, clicks, active, seed):
    """Match three columns. The common click direction is the sole kernel."""
    assert 3 <= clicks < m-2 and 3 <= active <= m-1
    rng = np.random.default_rng(seed)
    def draw(shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    # First column supported on clicks.
    X = draw((m,m))
    X[clicks:,0] = 0
    X = np.linalg.qr(X)[0]
    M = X[:,0]
    b = np.array([.77,.54j,.31])
    b /= np.linalg.norm(b)
    T = np.column_stack([b,draw((3,2))])
    T = np.linalg.qr(T)[0]
    T[:,0] = b
    F = X[:,:3]@adj(T)
    assert np.linalg.norm(F@b-M) < 1.e-14
    V = X[:,3:]
    Q = np.eye(m)-F@adj(F)
    A = Q[:,:clicks]
    C = Q[:clicks,:clicks] + np.outer(M[:clicks],M[:clicks].conj())
    P = A@np.linalg.solve(C,adj(A))
    E = np.linalg.svd(A,full_matrices=False)[0][:,:clicks-1]
    assert np.linalg.norm(P-E@adj(E)) < 1.e-13
    R = np.column_stack([F[:,:2],V[:,:active-2]])
    S = P@(R@R.T-F[:,:2]@F[:,:2].T)@P.T
    S0 = adj(E)@V[:,:active-2]
    pair = S0@S0.T
    assert np.linalg.norm(adj(E)@S@E.conj()-pair) < 1.e-13
    h = np.outer(M, [.9+.2j,.55-.43j])
    zeta = .72*F[:,:2]@draw((2,2))
    tilt = .19
    normalizer = math.prod(
        norm(tilt,h[i,j],zeta[i,j],i<clicks)
        for i in range(m) for j in range(2))
    return (m,clicks,active,F,V,Q,P,E,S,pair,h,zeta,tilt,normalizer)


def reference(data,r,s):
    """Explicit support-positive output amplitudes in occupation basis.

    For each computed output occupation truncate only the output total.
    Expansions in input occupations of the two compressed kets are exact
    to the required orders.
    """
    m,clicks,k,F,V,Q,P,E,S,pair,h,zeta,a,scale = data
    # The prefactor exp(-sqrt(a) <h,E z>) is identically one.
    assert np.linalg.norm(adj(h)@E) < 1.e-13
    B = E.shape[1]
    c = gaussian_coeff(pair, np.zeros(B))
    # Tabulate powers of each linear-affine coherent factor divided by sqrt(n!).
    max_in = max(r,s)
    zero = (0,)*B
    def extend(poly,site,p,j):
        out = {}
        for key,coeff in poly.items():
            out[key] = out.get(key,0)+coeff*zeta[site,j]/math.sqrt(p)
            if sum(key) < max_in:
                for i in range(B):
                    key2 = list(key)
                    key2[i] += 1
                    key2 = tuple(key2)
                    out[key2] = out.get(key2,0)+coeff*E[site,i]*math.sqrt(a/p)
        return out

    def amplitudes(order,j,cap):
        layer = {():{zero:1.}}
        for site in range(clicks):
            out = {}
            for pre,poly in layer.items():
                for p in range(1,cap-sum(pre)-(clicks-site-1)+1):
                    poly = extend(poly,site,p,j)
                    out[pre+(p,)] = poly
            layer = out
        weights = [(alpha,c(alpha)*fact(alpha)) for alpha in comps(B,order)]
        return {x:sum(w*t.get(alpha,0) for alpha,w in weights)
                for x,t in layer.items()}

    cap = 24
    u,v = amplitudes(r,0,cap),amplitudes(s,1,cap)
    by_total = np.zeros(cap+1,complex)
    for occ in u:
        by_total[sum(occ)] += v[occ].conjugate()*u[occ]/scale
    return by_total.sum(),sum(abs(by_total[-3:]))


def integrated(data,gamma,xi):
    m,nclicks,k,F,V,Q,P,E,S,pair,h,zeta,a,scale = data
    # Integrate D_{F b} with Gaussian weight exp(-||b||^2/2).
    e = np.exp(1j*xi)
    t = 1-a*e*gamma
    D = np.diag(1/t)
    C = adj(F)@D@F
    L = D-D@F@np.linalg.solve(C,adj(F)@D)
    o = math.sqrt(a)*e*(gamma*zeta[:,1].conj()-h[:,0].conj())
    c = math.sqrt(a)*(gamma*zeta[:,0]-h[:,1])
    z = np.vdot(zeta[:,1], gamma*zeta[:,0])
    sign = (-1)**(nclicks-int(sum(gamma)))
    pref = sign*np.exp(z+o@L@c)/(np.prod(t)*np.linalg.det(C)*scale)
    b = np.concatenate([o@L,L@c])
    G = np.zeros((2*m,2*m),complex)
    G[m:,:m] = L-np.eye(m)
    G[:m,m:] = G[m:,:m].T
    return pref,G,b


def projected_trace(data,gamma,xi,Z,Y):
    # Independent direct trace with Gamma(Q) in the operator product.
    m,nclicks,k,F,V,Q,P,E,S,pair,h,zeta,a,scale = data
    e = np.exp(1j*xi)
    C = np.eye(m)-a*e*gamma[:,None]*Q
    f = Y+math.sqrt(a)*e*Q.T@(gamma*zeta[:,1].conj()-h[:,0].conj())
    l = math.sqrt(a)*(gamma*zeta[:,0]-h[:,1])+a*e*gamma*(Q@Z)
    q = np.vdot(zeta[:,1],gamma*zeta[:,0])+np.dot(f-Y,Z)
    sign = (-1)**(nclicks-int(sum(gamma)))
    return sign*np.exp(q+f@np.linalg.solve(C,l))/(np.linalg.det(C)*scale)


def local_check(data,gamma,xi,Z,Y,d):
    # Validate the displacement integrand before integration.
    m,nclicks,k,F,V,Q,P,E,S,pair,h,zeta,a,scale = data
    e = np.exp(1j*xi)
    disp = F@d
    val = np.exp(-np.vdot(d,d)/2)
    for i in range(m):
        terms = local((a,h[i],zeta[i],i<nclicks),xi,disp[i])
        slot = int(i<nclicks and gamma[i]==0)
        val *= eval_terms([terms[slot]],Z[i],Y[i])
    t = 1-a*e*gamma
    D = np.diag(1/t)
    C = adj(F)@D@F
    o = math.sqrt(a)*e*(gamma*zeta[:,1].conj()-h[:,0].conj())
    c = math.sqrt(a)*(gamma*zeta[:,0]-h[:,1])
    sign = (-1)**(nclicks-int(sum(gamma)))
    exponent = (np.vdot(zeta[:,1],gamma*zeta[:,0])+(Y+o)@D@(Z+c)-Y@Z
                +(Y+o)@D@disp-np.vdot(disp,D@(Z+c))-np.vdot(d,C@d))
    return abs(val-sign*np.exp(exponent)/(np.prod(t)*scale))


def measure(data,r,s,L):
    m,clicks,k,F,V,Q,P,E,S,pair,h,zeta,a,scale = data
    B = E.shape[1]
    rng = np.random.default_rng(92)
    def draw(n):
        return .23*(rng.normal(size=n)+1j*rng.normal(size=n))
    total,odd = 0j,0j
    err = 0.
    for j in range(L):
        xi = 2*math.pi*j/L
        Z,Y,d = E@draw(B), E.conj()@draw(B), draw(3)
        for mask in itertools.product((0,1),repeat=clicks):
            gamma = np.array(list(mask)+[0]*(m-clicks))
            factor,G,b = integrated(data,gamma,xi)
            xy = np.concatenate([Z,Y])
            u = factor*np.exp(xy@G@xy/2+b@xy)
            check = projected_trace(data,gamma,xi,Z,Y)
            err = max(err, abs(u-check), local_check(data,gamma,xi,Z,Y,d))
            vals,_ = marker_value(P,S,G,b,r,s,B)
            term = sum(v/math.comb(B+i+jj+r-i-1,r-i)
                       for (i,jj),v in vals.items())
            term *= factor*np.exp(-1j*xi*r)/L
            total += term
            if j%2 == 0:
                odd += 2*term
    return total,abs(odd-total),err


def main():
    start = time.perf_counter()
    print("m,clicks,active,r,s,real,imag,tail_check,phase_check,kernel_check,abs_err,relative_err,elapsed_s")
    for m,h,k,r,s in [(6,3,4,2,0),(6,3,4,0,2),(6,3,4,2,2),
                      (6,3,4,4,2),(7,4,5,2,2),(7,4,5,2,4)]:
        data = record(m,h,k,148+m)
        expected,tail = reference(data,r,s)
        value,phase,err = measure(data,r,s,24)
        diff = abs(value-expected)
        rel = diff/max(1.e-80,abs(expected))
        print(f"{m},{h},{k},{r},{s},{expected.real:.6g},{expected.imag:.6g},{tail:.4g},{phase:.4g},{err:.4g},{diff:.4g},{rel:.4g},{time.perf_counter()-start:.3f}",flush=True)
        assert err < 1.e-12 and diff < 2.e-12 and rel < 1.e-7


if __name__ == "__main__":
    main()

