"""Two independent integrations of a pinned total with both windows.

k=3, so the residual state's sole active column is uniform on a complex
sphere of dimension m-3. Compare direct cubature of the entire projected
amplitude with the dephased HS sum over a normalized residual basis.
All finite arithmetic is numerical. No asymptotic inference is made.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod, sqrt, log, exp
from time import monotonic
import argparse
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_jacobi, poch
from root import planted


def step(x):
    if x <= 0:
        return 1.
    if x >= 1:
        return 0.
    def bump(z):
        return exp(-(1-z*z)**(-2))
    return quad(bump, 2*x-1, 1, epsabs=2e-14)[0]/quad(bump, -1, 1, epsabs=2e-14)[0]


def target(ref):
    """Use actual rounded counts, with freely planted tilts."""
    m, k, v, lam = ref.m, ref.k, 1-ref.t, ref.lam
    t, A, M = ref.t, ref.A, ref.h.M.a[0]
    T = t*abs(A)**2
    R = t*np.exp(-T)
    mx = np.sum(ref.click*v/t*(1/(1-R)-T*R/(1-R)**2))
    m_mu = np.vdot(M, v*M+t*A).real
    r, L = int(round(mx/2)*2), int(round(m_mu/2)*2)
    def ent(a, b):
        return (a+b)*log(a+b)-a*log(a)-b*log(b)
    f0 = 0.5*ent(k, mx) - ent(m, mx) + mx*log(lam)
    W = exp(-k/2*log(1+ref.nu)+f0-mx*log(v)-m_mu+v*np.vdot(M,M).real
            + T.sum()+np.log(np.where(ref.click,1-R,R)/t).sum())
    w0 = np.array([step(2*abs(l-m_mu)/3.6-1) for l in range(r+L+1)])
    w3 = np.array([step(2*l/1.72-1) for l in range(r+L+1)])
    assert w0[L] == 1. and 0 < w3[1] < 1 and w3[2] == 0.
    return r, L, w0, w3, W, mx, m_mu


def sphere_cubature(q, n):
    """Exactly integrates bidegrees <=(n,n) in exact arithmetic."""
    phase = np.exp(2j*np.pi*np.arange(n+1)/(n+1))
    phases = np.array(list(product(phase, repeat=q)))
    # Uniform Dirichlet squared moduli by independent Beta(1,i) sticks.
    rules = []
    for i in range(q-1, 0, -1):
        beta, weights = roots_jacobi(n//2+1, i-1, 0)
        rules.append(list(zip((1+beta)/2, weights/weights.sum())))
    for sticks in product(*rules):
        a, w = zip(*sticks)
        rem = np.cumprod(np.r_[1.,1-np.array(a)])
        yield phases*np.sqrt(rem*np.r_[a,1.]), prod(w)/len(phases)


def direct(ref, n, w0, w3, block):
    """Full ket on each direction by pairing recursion. Interfere all
    splits first. Apply spectral windows by two discrete Fourier sums."""
    q = ref.m-3
    clicks = np.flatnonzero(ref.click)
    h = len(clicks)
    # With k=3 our input active columns have indices 0,1,2. The matched
    # directions are 0,1,3. Active column 2 is the Haar residual direction.
    F = ref.U[:, :2]
    C = ref.U[:, [2]+list(range(4,ref.m))]
    assert np.linalg.norm(C@C.conj().T + ref.P0-np.eye(ref.m)) < 2e-12
    z = np.exp(2j*np.pi*np.arange(n+1)/(n+1))
    p = ref.P3 @ F
    # Rotate the two matched columns in the e3 line, then in P0.
    matrices = []
    for x, y in product(z, repeat=2):
        M = x*(F+(y-1)*p)[clicks]
        matrices.append(M @ M.T)
    matrices = np.stack(matrices)
    filter_coeff = np.outer(np.fft.fft(w0), np.fft.fft(w3)).ravel()/(n+1)**2
    occupations = [w for w in product(range(1,n+1),repeat=h) if sum(w)==n]

    def values(vs):
        mats = {}
        for i,j in product(range(h),repeat=2):
            mats[i,j] = ref.lam*(matrices[None,:,i,j]+(vs[:,i]*vs[:,j])[:,None])

        @lru_cache(None)
        def hermite(a):
            if not any(a):
                return 1.
            i = next(i for i, t in enumerate(a) if t)
            b = list(a)
            b[i] -= 1
            total = 0.
            for j, count in enumerate(b):
                if count:
                    b[j] -= 1
                    total = total+count*mats[i,j]*hermite(tuple(b))
                    b[j] += 1
            return total
        intensity = np.zeros(len(vs))
        for a in occupations:
            intensity += abs(hermite(a) @ filter_coeff)**2/prod(factorial(s) for s in a)
        hermite.cache_clear()
        return intensity*(1+ref.nu)**(-ref.k/2)

    average = second = mass = 0.
    seen = 0
    for columns, weight in sphere_cubature(q,n):
        for i in range(0, len(columns), block):
            vs = columns[i:i+block] @ C[clicks].T
            val = values(vs)
            average += weight*val.sum()
            second += weight*(val@val)
            seen += len(val)
            mass += weight*len(val)
    assert abs(mass-1)<1e-10
    # Only the first moment is integrated to sufficient degree for exactness.
    return average, seen, sqrt(max(0., second-average**2))


def add(a, b, scale=1):
    for powers, coef in b.items():
        a[powers] = a.get(powers,0.) + scale*coef
    return a


def mul_linear(a, column, marker=0):
    # Ordinary monomial powers on clicks followed by degree in the
    # marker tagging the e3 component of a pre-projection creation.
    out = {}
    for u,c in a.items():
        for i,x in enumerate(column.ravel()):
            v = list(u)
            v[i] += 1
            v[-1] += marker
            v = tuple(v)
            out[v] = out.get(v,0.)+c*x
    return out


def matched(ref,L):
    h = ref.click[:,0]
    poly = {tuple([0]*(sum(h)+1)):1.}
    parts = []
    for f in ref.U[:, :2].T:
        p = ref.P3 @ f
        parts.append(((f-p)[h],p[h]))
    for k in range(1,L//2+1):
        out = {}
        for f,p in parts:
            sub = poly
            for _ in range(2):
                sub = add(mul_linear(sub,f),mul_linear(sub,p,1))
            add(out,sub,ref.lam/(2*k))
        poly = out
    return poly


def matched_packet(ref,L,m_mu):
    """The real two-angle formula without third window.
    The global phase extraction keeps just degree L.
    """
    h = ref.click[:,0]
    f, g = ref.U[:,0], ref.U[:,1]
    M = ref.h.M.a[0,:,0]
    b1,b2 = np.vdot(f,M).real, np.vdot(g,M).imag
    Z1 = ref.lam/sqrt(m_mu)*(b1*f-1j*b2*g)
    Z2 = ref.lam/sqrt(m_mu)*(1j*b2*f+b1*g)
    Y = (1-ref.t)*M+ref.t*ref.A[:,0]
    assert np.linalg.norm(sqrt(m_mu)*Z1-Y)<1e-12 and abs(np.vdot(M,Z2))<1e-12
    poly = {}
    count = 2*L+1
    for angle in 2*np.pi*np.arange(count)/count:
        y = sqrt(L)*(Z1*np.cos(angle)+Z2*np.sin(angle))
        sub = {tuple([0]*(sum(h)+1)):1.}
        for _ in range(L):
            sub = mul_linear(sub,y[h])
        scale = (2**(L//2)*factorial(L//2)*L**(-L/2) if L else 1.)/factorial(L)
        add(poly,sub,scale/count)
    return poly


def apply_filter(poly,w):
    out = {}
    for key,coef in poly.items():
        add(out,{key[:-1]+(0,):coef*w[key[-1]]})
    return out


def hs_mean(ref,n,w0,w3,m_mu):
    """Fischer-norm calculation on a residual orthonormal basis.
    Use distinct monomial operations, no Fourier shift for either window.
    """
    C = ref.U[ref.click[:,0]][:, [2]+list(range(4,ref.m))]
    q = ref.m-3
    terms = {}
    worst = 0.
    for r in range(0,n+1,2):
        L = n-r
        M = matched(ref,L)
        a = apply_filter(M,np.ones(n+1))
        b = matched_packet(ref,L,m_mu)
        worst = max(worst,max(abs(v) for v in add(a,b,-1.).values()))
        M = apply_filter(M,w3)
        squared = 0.
        for indices in combinations_with_replacement(range(q),r):
            s = M
            for i in indices:
                s = mul_linear(s,C[:,i])
            fn = prod(factorial(indices.count(i)) for i in range(q))
            for powers,z in s.items():
                if all(powers[:-1]):
                    squared += abs(z)**2*prod(factorial(d) for d in powers[:-1])/fn
        dim = comb(q-1+r,r)
        g = ref.lam**r*poch((ref.k-2)/2,r//2)/factorial(r//2)
        terms[r] = (1+ref.nu)**(-ref.k/2)*w0[L]**2*g*squared/dim
    assert worst < 1e-10
    return terms, worst


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m",type=int,default=6)
    p.add_argument("--seed",type=int,default=8955)
    p.add_argument("--block",type=int,default=256)
    a = p.parse_args()
    start = monotonic()
    ref = planted(a.m,a.seed,k=3)
    r,L,w0,w3,W,mx,m_mu = target(ref)
    n = r+L
    print("m",ref.m, "seed",a.seed,"mx, m_mu",mx,m_mu,"rounded",r,L,"W*",W,flush=True)
    terms, packet_err = hs_mean(ref,n,w0,w3,m_mu)
    print("dephased terms",[(i,float(x)) for i,x in terms.items()],
          "max matched packet coefficient error",packet_err,flush=True)
    print("integrating", (n+1)**(ref.m-3)*(n//2+1)**(ref.m-4),
          "sphere directions, each with",(n+1)**2,"phase pairs",flush=True)
    avg, count, approx_sd = direct(ref,n,w0,w3,a.block)
    rel = abs(avg - sum(terms.values()))/avg
    print("direct",avg,"approx sd",approx_sd,"count",count, "relative error",rel)
    print("pinned split/W*",terms[r]/W,"all splits/W*",avg/W)
    assert rel<1e-9 and 0 < terms[r] <= avg*(1+1e-9)
    print("elapsed %.2fs"%(monotonic()-start))
