"""Exact finite radial expansions for the N6 verifier. Python standard library only.

D is the primary dimension. z in this module means (Delta_e - Delta_s)^2.
Lists of polynomial coefficients run from low degree to high degree.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, gcd, lcm

cache = lru_cache(maxsize=None)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def shifted(p, a):
    """Coefficients of p(x+a)."""
    return [sum(comb(i, k) * p[i] * a**(i-k) for i in range(k, len(p)))
            for k in range(len(p))]


def product(p, q):
    r = [0] * (len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i+j] += a*b
    return r


def times_linear(p, b, a):
    return [a*u+b*v for u,v in zip([0]+p, p+[0])]


def divide_primitive(w, a, b):
    """Divide w by a*x+b with a > 0. Reject any inexact division."""
    q = [0]*(len(w)-1)
    x = 0
    for i in range(len(w)-1,0,-1):
        x, r = divmod(w[i] - b*x, a)
        if r:
            raise ArithmeticError('nonintegral polynomial quotient')
        q[i-1] = x
    require(w[0] == b*x, 'uncancelled radial denominator')
    return q


def scale_add(d, c, p):
    for k,v in p.items():
        d[k] = d.get(k,0) + c*v


def times_eta(p):
    """Legendre series of eta*p(eta)."""
    out = {}
    for j,u in p.items():
        if j:
            out[j-1] = out.get(j-1,0)+u*F(j, 2*j+1)
        out[j+1] = out.get(j+1,0)+u*F(j+1, 2*j+1)
    return out


@cache
def cheb(j, k):
    """T_k P_j and U_(k-1) (1-eta^2) P'_j in Legendre series."""
    if k == 0:
        return {j:F(1)}, {}
    if k == 1:
        t = times_eta({j:1})
        u = {j-1:F(j)} if j else {}
        scale_add(u, -j, t)
        return t,u
    pair = []
    for p1, p2 in zip(cheb(j,k-1), cheb(j,k-2)):
        v = {}
        scale_add(v, 2, times_eta(p1))
        scale_add(v, -1, p2)
        pair.append(v)
    return tuple(pair)


@cache
def kernel(j,k,mix):
    """Transitions from j by k levels, as (spin, coeff of E, constant, coeff of z)."""
    t,u = cheb(j,k)
    out = []
    for h in t:
        a = 4*t[h]+2*(h==j) if k%2==0 else F(0)
        b = -4*u.get(h,F(0)) if k%2==0 else F(0)
        c = 4*k*t[h] if mix else F(0)
        if a or b or c:
            out.append((h,a,b,c))
    require(all(h in t or not v for h,v in u.items()), 'support in kernel')
    return out


def factors(ell,n,mix):
    """New guessed factors 2D+c at level n. All cancellations are checked."""
    a = []
    if mix or n%2==0:
        a.append(2*(ell+n-1))
        if n<=ell:
            a.append(2*(n-ell-2))
    if n%2==0:
        a.append(n-3)
    return a


def spins(ell,n):
    return range(max((ell+n)%2,ell-n),ell+n+1,2)


@lru_cache(maxsize=3)
def levels(ell,K,mix):
    # The short proof uses the original recurrence throughout.
    if K>=21:
        from fewlevels import shorter
        return shorter(ell,K,mix)
    return direct_levels(ell,K,mix)


def direct_levels(ell,K,mix):
    """Return one common denominator and all B_(n,j).

    The output (C,fac,table) means
    C prod_{c in fac} (2D+c) B_(n,j) = sum_q z^q table[n][j][q](D).
    With mix=False both differences are zero and odd levels are omitted.
    """
    fac = []
    tab = {0: {ell: [[1]]}}
    scale = {0: 1}
    for n in range(1 if mix else 2,K+1,1 if mix else 2):
        for c in factors(ell,n,mix):
            fac.append(c)
            for row in tab.values():
                for v in row.values():
                    for q,p in enumerate(v):
                        v[q] = times_linear(p,c,2)
        d = len(fac)
        Q = n+1 if mix else 1
        mat = {j: [[0]*(d+2) for _ in range(Q)] for j in spins(ell,n)}
        # Scale all terms to a common integer denominator before summing.
        entries = []
        S = 1
        for m,row in tab.items():
            for j,prev in row.items():
                for h,a,b,c in kernel(j,n-m,mix):
                    if h not in mat:
                        # The support of a conformal family is known a priori.
                        continue
                    div = scale[m]*lcm(a.denominator,b.denominator,c.denominator)
                    S = lcm(S, div)
                    entries.append((m,prev,h,a,b+m*a,c))
        for m,prev,h,a,b,c in entries:
            f = S//scale[m]
            require(all(f%u.denominator==0 for u in (a,b,c)), 'kernel rounding')
            A,B,Z = int(a*f),int(b*f),int(c*f)
            for q,p in enumerate(prev):
                w = mat[h][q]
                if A:
                    for i,v in enumerate(p):
                        w[i+1] += v*A
                if B:
                    for i,v in enumerate(p):
                        w[i] += v*B
                if Z:
                    w = mat[h][q+1]
                    for i,v in enumerate(p):
                        w[i] += v*Z
        # C(D+n,h)-C(D,ell) = 2nD + n(n-3) + h(h+1)-ell(ell+1).
        # Divide by the primitive factor, absorbing the content into the scale.
        for h,rows in mat.items():
            a,b = 2*n, n*(n-3)+(h-ell)*(h+ell+1)
            g = gcd(a,b)
            for q,w in enumerate(rows):
                v = divide_primitive(w,a//g,b//g)
                rows[q] = [x*(2*n//g) for x in v]
        S *= 2*n
        G = gcd(S, *(x for w in mat.values() for v in w for x in v))
        if G>1:
            for w in mat.values():
                for q,v in enumerate(w):
                    w[q] = [x//G for x in v]
        tab[n] = mat
        scale[n] = S//G
    C = lcm(*scale.values())
    for m,row in tab.items():
        f = C//scale[m]
        for w in row.values():
            for q,p in enumerate(w):
                w[q] = [x*f for x in p]
    return C,fac,tab


@cache
def indices(L):
    """(i,j), i>=j, i+j<=L in increasing total order."""
    return tuple((d-k,k) for d in range(L+1) for k in range(d//2+1))


@cache
def moment(m):
    """The m-th angular moment as a polynomial in J (m even).
    Extract it at m+1 integer spins, then use Newton interpolation.
    """
    v = []
    for j in range(m+1):
        v.append(F(sum(comb(2*t,t)*comb(2*(j-t),j-t)*(j-2*t)**m
                       for t in range(j+1)),4**j))
    u = [F(0)]*(m+1)
    g = [1]
    for i in range(m+1):
        for j,b in enumerate(g):
            u[j] += b*v[0]/factorial(i)
        v = [b-a for a,b in zip(v,v[1:])]
        g = times_linear(g,-i,1)
    return tuple(u)


@cache
def angular(L):
    if L>=17:
        from angfast import fastangular
        return fastangular(L)
    return slow_angular(L)


@cache
def slow_angular(L):
    """Unprefactored state Taylor jets in t=2z-1, u=2zbar-1.

    G_(m,n)(E,J) = sum_{a,b} G[m,n;a,b] E^a J^b sqrt(2)^(a mod 2) / scale.
    """
    # g[m][p] is the coefficient of t^m in
    # (log(rho((1+t)/2)/r*)/sqrt(2))^p / p!
    f = [F(0)]
    g = [[F(1)]]
    for m in range(1,L+1):
        f.append(F(comb(2*m-2,m-1),4**(m-1))-f[-1])
        g.append([F(0)]+[sum(f[k]*g[m-k][p-1]
                              for k in range(1,m-p+2))/m
                         for p in range(1,m+1)])
    tables = []
    for m,n in indices(L):
        h = {}
        for i,u in enumerate(g[m]):
            for j,v in enumerate(g[n]):
                if not u or not v:
                    continue
                # (sqrt(2)/2)^(i+j) with a residual sqrt(2) at odd degree.
                w = u*v/2**((i+j+1)//2)
                for k in range(0,i+j+1,2):
                    a = i+j-k
                    c = sum(comb(i,k-t)*comb(j,t)*(-1)**t
                            for t in range(max(0,k-i),min(k,j)+1))
                    if c:
                        for b,y in enumerate(moment(k)):
                            if y:
                                h[a,b] = h.get((a,b),0) + c*w*y
        tables.append(h)
    scale = lcm(*(x.denominator for h in tables for x in h.values()))
    return scale, [{k:int(v*scale) for k,v in h.items() if v} for h in tables]


def zero_matrix(n,m):
    return [[0]*m for i in range(n)]


def transpose(A):
    return list(map(list,zip(*A)))


def mul(A, B):
    """Integer matrix multiplication. Also used with exact rationals in tests."""
    require(len(A[0])==len(B), 'incompatible matrix shapes')
    C = zero_matrix(len(A),len(B[0]))
    for a,c in zip(A,C):
        for u,b in zip(a,B):
            if u:
                for j,v in enumerate(b):
                    c[j] += u*v
    return C


def rpow(n):
    a,b = 1,0
    for _ in range(n):
        a,b = 3*a-4*b, 3*b-2*a
    return a,b


@cache
def state_jets(L):
    """Columns ordered by J-power, then E-power."""
    scale, jets = angular(L)
    R = [zero_matrix(len(jets),(L+1)**2) for _ in range(2)]
    for i,h in enumerate(jets):
        for (a,b),u in h.items():
            R[a%2][i][b*(L+1)+a]=u
    return scale,[],R


@cache
def block_jets(L,ell,K,mix,alternating=False):
    if (mix and L>=11) or L>=17:
        from separable import both
        S,fac,R=both(L,ell,K,mix)
        return S,fac,R[int(alternating)]
    return direct_jets(L,ell,K,mix,alternating)


def direct_jets(L,ell,K,mix,alternating=False):
    """Cleared radial sums without legs or (4r*)^D.

    Output (scale,fac,(A,B)), one row per Taylor coefficient in indices(L).
    Columns run by increasing z-power q, then D-power i in [0,L+len(fac)].
    Polynomial values from A+B sqrt(2) divided by scale*prod(2D+c) are exact.
    """
    S, jets = angular(L)
    C,fac,T = levels(ell,K,mix)
    W = len(fac)+1
    P = W+L
    Q = K+1 if mix else 1
    # First form the stripped moments E^a J^b on all levels.
    keys = sorted(set(k for t in jets for k in t))
    R = [zero_matrix(len(keys),Q*P) for _ in range(2)]
    for m,row in T.items():
        v0,v1 = rpow(m)
        if alternating and (ell+m)%2:
            v0,v1 = -v0,-v1
        for b in sorted({b for a,b in keys}):
            H = zero_matrix(len(next(iter(row.values()))),W)
            for j,t in row.items():
                f = j**b
                if f:
                    for l,p in zip(H,t):
                        for i,u in enumerate(p):
                            l[i] += f*u
            for a in range(L-b+1):
                if (a,b) in keys:
                    pos = keys.index((a,b))
                    x,y = R[0][pos],R[1][pos]
                    u0,u1 = (2*v1,v0) if a%2 else (v0,v1)
                    for q,p in enumerate(H):
                        k = q*P
                        for i,w in enumerate(p):
                            if w:
                                x[k+i] += u0*w
                                y[k+i] += u1*w
                if a<L-b:
                    H = [times_linear(p,m,1) for p in H]
    g = [[t.get(k,0) for k in keys] for t in jets]
    return S*C,fac,[mul(g,Q) for Q in R]


@cache
def leg_map(L):
    """Return sparse L!-scaled integer leg polynomials for (1-t)^h(1-u)^h."""
    pairs = indices(L)
    fall = [[1]]
    for i in range(L):
        fall.append(times_linear(fall[-1],i,-1))
    rows = []
    for m,n in pairs:
        entries = []
        for i in range(m+1):
            for j in range(n+1):
                r = pairs.index((max(m-i,n-j),min(m-i,n-j)))
                f = factorial(L)//(factorial(i)*factorial(j))
                p = product(fall[i],fall[j])
                entries.append((r,[v*f for v in p]))
        rows.append(entries)
    return rows


def leg(L,alpha):
    """Coefficient matrix from h-powers to unlegged jet indices."""
    G = zero_matrix(L+1,len(indices(L)))
    require(len(alpha)==len(indices(L)), 'incorrect number of components')
    for a,entries in zip(alpha,leg_map(L)):
        if a:
            for r,p in entries:
                for i,v in enumerate(p):
                    G[i][r] += v*a
    return G
