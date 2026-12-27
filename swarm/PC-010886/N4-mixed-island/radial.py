"""Exact level data for 3D partial waves in the symmetric radial frame.

All coefficient arithmetic is rational. P denotes a univariate polynomial
in x = Delta - base. The q=(e-s)^2 direction is represented by lists.
"""
from functools import lru_cache
from flint import fmpq_poly as P, fmpq as Q


def require(test, *details):
    if not test:
        raise ValueError(details)


def product(*terms):
    """Multiply small integral polynomials in (radius, eta)."""
    acc = {(0, 0): 1}
    for terms_i in terms:
        tmp = {}
        for (r, t), a in acc.items():
            for (i, j), b in terms_i.items():
                key = (r+i, t+j)
                tmp[key] = tmp.get(key, 0) + a*b
        acc = {k: v for k, v in tmp.items() if v}
    return acc


def recurrence_data():
    # The coefficient of b on the right has the form
    # A*(C(E,i)-C(D,l)) + B*E + C*(1-t^2)d_t + F*q.
    w = {(0, 0): 1, (1, 1): -2, (2, 0): 1}
    v = {(0, 0): 1, (1, 1): 2, (2, 0): 1}
    u = {(0, 0): 1, (2, 0): -1}
    a = product(u, w, w, v, {(0, 0): -1})
    require(a.pop((0, 0)) == -1)
    b1 = product(u, w, {(2, 0): -4, (2, 2): 8, (4, 0): -4})
    b2 = product(w, w, v, {(2, 0): 2})
    c = product(u, w, {(2, 1): -8})
    f = product(u, v, {(1, 1): 4, (2, 0): -8, (3, 1): 4})
    return a, b1, b2, c, f


@lru_cache(None)
def project(spin):
    """Legendre projection of all terms sourced by this spin."""
    out = {}
    for k, coeff in enumerate(recurrence_data()):
        for (order, m), value in coeff.items():
            # (1-t^2)P_i'=i(P_{i-1}-tP_i)
            if k == 3:
                starts = [(spin-1, m, spin*value), (spin, m+1, -spin*value)]
            else:
                starts = [(spin, m, value)]
            for j, p, v in starts:
                if v == 0:
                    continue
                row = {j: Q(v)}
                for _ in range(p):
                    nex = {}
                    for i, x in row.items():
                        f = x/(2*i+1)
                        nex[i+1] = nex.get(i+1, 0)+(i+1)*f
                        if i:
                            nex[i-1] = nex.get(i-1, 0)+i*f
                    row = nex
                for target, x in row.items():
                    y = out.setdefault((order, target), [Q(0)]*4)
                    y[[0, 1, 1, 2, 3][k]] += x
    return {key: val for key, val in out.items() if any(val)}


def numerators(ell, base, N):
    """Return the denominator factors and the levels at their own D_n.

    D_N is guessed using Table 1 of arXiv:1406.4858. Each division
    needed for that guess is checked with exact remainder.
    """
    D = P([base, 1])
    def diff(n, j):
        return 2*n*D + n*(n-3) + j*(j+1) - ell*(ell+1)
    factors = [P([1])]
    for k in range(1, N+1):
        f = D - (1-ell-k)
        if k % 2 == 0:
            f *= 2*D - 3 + k
        if k <= ell:
            f *= D - (ell+2-k)
        factors.append(f)
    ans = [{ell: [P([1])]}]
    for n in range(1, N+1):
        raw = {}
        ratio = P([1])
        for shift in range(1, min(n, 8)+1):
            m = n-shift
            ratio *= factors[m+1]
            for i, poly in ans[m].items():
                for (k, j), (a, b, c, f) in project(i).items():
                    if k != shift:
                        continue
                    y = raw.setdefault(j, [P() for _ in range(n+1)])
                    u = (diff(m, i)*a + (D+m)*b + c)*ratio
                    v = ratio*f
                    for power, term in enumerate(poly):
                        if term:
                            if u:
                                y[power] += term*u
                            if v:
                                y[power+1] += term*v
        for j, y in raw.items():
            z = diff(n, j)
            for power, term in enumerate(y):
                if term:
                    y[power], rem = divmod(term, z)
                    require(not rem, 'Casimir division', ell, n, j, power)
                    require(abs(j-ell) <= n and (j-ell-n) % 2 == 0,
                            'spin support', ell, n, j)
        ans.append(raw)
    return factors, ans


def levels(ell, base, N):
    """Return (D_N, list of dictionaries spin -> [D_N b_{n,j,p}])."""
    factors,ans = numerators(ell,base,N)
    den = P([1])
    for n in range(N, -1, -1):
        for j, row in ans[n].items():
            for p, coeff in enumerate(row):
                if coeff:
                    row[p] = coeff * den
        den *= factors[n]
    if ell==0 and base==Q(1,2) and N>=2:
        # Cleared residue vanishes to second order in q-1/4.
        pole = P([-1,4])**2
        require(den[0]==0 and den[1]>0, 'free scalar denominator')
        for layer in ans:
            for row in layer.values():
                poly=P([v[0] for v in row])
                require(not (poly % pole), 'free scalar residue')
    return den, ans


def test(ell,N,base=0):
    import time
    if base == 0:
        base = ell+1 if ell else Q(1,2)
    t0=time.perf_counter()
    den, ans = levels(ell,base,N)
    t1=time.perf_counter()
    terms = sum(bool(c) for level in ans for row in level.values() for c in row)
    print('ell',ell,'N',N,'terms',terms,'degree',den.degree(),'elapsed',round(t1-t0,3),flush=True)
    return den, ans


if __name__=='__main__':
    for l,n in [(0,5),(1,8),(4,8),(0,21),(3,19),(11,14),(0,32),(4,28),(12,20)]:
        d,y=test(l,n)
        if n==5: print(d,y[1],y[2])
