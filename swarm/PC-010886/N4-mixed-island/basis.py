"""Rigorous radial state and crossing-polynomial tables for the checker."""
from functools import lru_cache
from math import comb, factorial
from flint import arb as A, arb_mat as Mat, arb_poly as AP, fmpq as Q, fmpq_poly as P
from radial import require, levels


def radius():
    return 3 - 2*A(2).sqrt()


def basis(degree):
    """Monomials energy^a [j(j+1)]^b."""
    return [(a,b) for b in range(degree//2+1) for a in range(degree-2*b+1)]


def derivatives(degree, parity):
    return [(k-j,j) for k in range(parity,degree+1,2) for j in range(k//2+1)]


def angular_moments(degree):
    """[J^b] <m^(2k)>, where <exp(m y)>=P_j(cosh y), J=j(j+1)."""
    m = degree//2
    h = P([0]+[Q(1, factorial(2*i)) for i in range(1,m+1)])
    # series in y^2
    ans = [[Q(0)]*(m+1) for _ in range(m+1)]
    poly = P([1])
    for n in range(m+1):
        if n:
            poly *= P([-n*(n-1),1]) / (2*n*n)
        t = h**n
        for k in range(n, m+1):
            for b in range(n+1):
                ans[k][b] += t[k]*factorial(2*k)*poly[b]
    return ans


@lru_cache(None)
def kernels(L):
    """Each row (monomial, external power) gives the coefficients of
    that term for all Taylor derivatives. Two matrices indexed by
    parity, so the usable derivatives are derivatives(L,parity)."""
    sqrt2 = A(2).sqrt()
    # Taylor coefficients of log(rho((1+x)/2)/rho(1/2))
    h = [A(0)]
    last = A(0)
    for k in range(1,L+1):
        last = sqrt2*Q(comb(2*k-2,k-1),4**(k-1))-last
        h.append(last/k)
    # First expand exp(X h)
    exp = [AP([1])]
    for k in range(1,L+1):
        exp.append((exp[-1]*AP(h)).truncate(L+1)*A(Q(1,k)))
    # Coefficient of x^r X^n in exp(X h) (1-x)^p, polynomial in p
    binom = [AP([1])]
    for k in range(1,L+1):
        binom.append(binom[-1]*AP([k-1,-1])*A(Q(1,k)))
    f = [[sum((binom[r-i]*exp[n][i] for i in range(n,r+1)), AP())
          for n in range(r+1)] for r in range(L+1)]
    # Average over the angular distribution
    M = basis(L)
    ind = {key: idx for idx,key in enumerate(M)}
    moments = angular_moments(L)
    one, cum = P([1,1]), P([1,-1])
    maps = {}
    for i in range(L+1):
        for j in range(L+1-i):
            pol = (one**i)*(cum**j)/2**(i+j)
            sums = []
            for k in range((i+j)//2+1):
                for b in range(k+1):
                    v = pol[2*k]*moments[k][b]
                    if v:
                        sums.append((ind[i+j-2*k,b], A(v)))
            maps[i,j] = sums
    mats=[]
    for parity in [0,1]:
        rows=[]
        for r,s in derivatives(L,parity):
            polys = [AP() for _ in M]
            for i in range(r+1):
                for j in range(s+1):
                    t = f[r][i]*f[s][j]
                    for idx, v in maps[i,j]:
                        polys[idx] += t*v
            require(max(p.degree() for p in polys)<=L, 'degree')
            rows.append([p[i] for p in polys for i in range(L+1)])
        mats.append(Mat(rows).transpose())
    return mats


def state_tail(L,K):
    """u^L times each state monomial at E=K/u, J=t E^2.
    Return Bernstein coefficients on (u,t) in [0,1]^2.
    """
    h = L//2
    rows=[]
    for a,b in basis(L):
        poly=P([K**(a+2*b)])
        poly=poly.left_shift(L-a-2*b)
        require(poly.degree()<=L, 'tail degree')
        col=[]
        for i in range(L+1):
            u=sum(poly[k]*comb(i,k)/comb(L,k) for k in range(i+1))
            for j in range(h+1):
                col.append(A(u*comb(j,b)/comb(h,b)))
        rows.append(col)
    return Mat(rows).transpose()


def moments(L, ell, base, N):
    """D(x) times the moments of the first N+1 radial levels.
    Rows in the two tables are in order q^p x^i. Powers of x run to
    degree den.degree()+L. Table 0 is the plain sum, table 1 signed.
    x = Delta-base. All continuations checked by exact division.
    """
    den, data = levels(ell,base,N)
    r = radius()
    cols = [[],[]]
    M = den.degree()+L
    for b in range(L//2+1):
        moments_n = []
        for n,level in enumerate(data):
            V = [P() for _ in range(n+1)]
            for j,row in level.items():
                w = (j*(j+1))**b
                if w:
                    for p,t in enumerate(row):
                        if t:
                            V[p] += t*w
            if n%2:
                require(not V[0], 'equal dimensions at odd level',ell,n,b)
            if ell>0 and N>=1:
                require(not V[0][0], 'spinning cancellation',ell,n,b)
            moments_n.append([AP(v)*r**n for v in V])
        for a in range(L-2*b+1):
            pos = [AP() for _ in range(N+1)]
            neg = [AP() for _ in range(N+1)]
            for n,V in enumerate(moments_n):
                Z = pos if n%2==0 else neg
                for p,t in enumerate(V):
                    Z[p] += t
                    V[p] = t*AP([base+n,1])
            for sign in range(2):
                sums = [(x-y if sign else x+y) for x,y in zip(pos,neg)]
                require(max(poly.degree() for poly in sums)<=M,'moment degree')
                cols[sign].append([poly[i] for poly in sums for i in range(M+1)])
    return den, [Mat(q).transpose() for q in cols]


def powershift(d,t):
    """Map a vector c of coefficients of f(x) to f(x+t)."""
    return Mat([[A(comb(j,i)*t**(j-i)) if j>=i else A(0)
                 for j in range(d+1)] for i in range(d+1)])


def sector(L, K, ell):
    """Regular even and odd tables, plus the light scalar tables."""
    base = ell+1 if ell else Q(1,2)
    N = max(1,K-2-ell) if ell else K-1
    den, data = moments(L,ell,base,N)
    M = den.degree()+L
    light=None
    if not ell:
        light=(den,data,N,M)
        shift=powershift(M,Q(5,2))
        data=[Mat([[v for v in row] for p in range(N+1)
                   for row in (shift*Mat(d[p*(M+1):(p+1)*(M+1)])).tolist()]) for d in (X.tolist() for X in data)]
    even=None
    if ell%2==0:
        # At the spinning threshold divide both numerator and denominator
        # of the q=0 block by x, including the threshold by continuity.
        even=Mat([[data[0][i,j] for j in range(data[0].ncols())] for i in range(int(ell>0),M+1)])
    return even, (data,N,M), light


if __name__=='__main__':
    import time
    from flint import ctx
    ctx.prec=144
    for L,K in [(11,22),(15,29)]:
        t=time.perf_counter()
        ker=kernels(L)
        tail=state_tail(L,K)
        print('kernels',L,ker[0].nrows(),ker[1].ncols(),'tail',tail.nrows(),'time',time.perf_counter()-t,flush=True)
        for ell in [0,1,4,8,18,K-2]:
            t=time.perf_counter()
            sec=sector(L,K,ell)
            print('L,K,ell',L,K,ell,'rows',sec[1][0][0].nrows(),'elapsed',time.perf_counter()-t, flush=True)
