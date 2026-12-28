"""Independent small-sector rational tests for twocopy.md, Python 3.9+.

This is a diagnostic, not the large-m proof. Compute spin laws twice,
from the generating functions and by tracing distinguishable particles.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod


def rise(x, j):
    return prod((x+i for i in range(j)), start=Q(1))


def dim(k, n):
    return comb(k+n-1, n) if n >= 0 else 0


@lru_cache(None)
def compositions(n, k):
    if k == 1:
        return [(n,)]
    return [(l,)+x for l in range(n+1) for x in compositions(n-l, k-1)]


def multiplicity(x):
    return factorial(sum(x)) // prod(map(factorial, x))


def solve_triangular(n, rhs, columns, order):
    z = list(rhs)
    ans = [Q(0)]*(n+1)
    for j in order:
        ans[j] = Q(z[j], columns[j][j])
        for i in range(n+1):
            z[i] -= ans[j]*columns[j][i]
    assert not any(z) and sum(ans) == 1 and min(ans) >= 0
    return ans


def spin_from_d2(coeff):
    # P_J(1+2*d^2) from the zero magnetic weight.
    n = len(coeff)-1
    col = [[comb(j, l)*comb(j+l, l) for l in range(n+1)] for j in range(n+1)]
    return solve_triangular(n, coeff, col, range(n, -1, -1))


def spin_from_purities(purities):
    # f/c^(2n) in u=d^2/c^2. To invert, first convert to d^2.
    n = len(purities)-1
    g = [comb(n, l)**2*p for l, p in enumerate(purities)]
    return spin_from_d2([sum(g[l]*comb(n-l, i-l) for l in range(i+1))
                         for i in range(n+1)])


def input_spin(k, n):
    # Formula (4). Integrate the phase by Vandermonde.
    b = Q(k, 2)
    s = n//2
    norm = (rise(b, s)/factorial(s))**2
    def term(l, a):
        return rise(b+l, s-a)/factorial(s-a) if 0 <= a <= s else 0
    return spin_from_d2([rise(b, l)/factorial(l)/norm *
                         sum(comb(l, a)**2*term(l, a)*term(l, l-a)
                             for a in range(l+1)) for l in range(n+1)])


def closed_input(k, n):
    # Projection onto the O(k)-invariant spin lines.
    b = Q(k, 2)
    s = n // 2
    def weight(j):
        if j % 2:
            return Q(0)
        t, l = (n-j)//2, j//2
        return (Q(factorial(s)**2 * comb(j, l)**2,
                  factorial(j)*factorial(t)*comb(2*j, j)) *
                rise(b-Q(1,2),t)*rise(b+s,l) /
                (rise(j+Q(3,2),t)*rise(b,s)))
    return [weight(j) for j in range(n+1)]


def input_purities(k, n):
    # In a string of n ordered particle labels the real amplitude is
    # proportional to the number of compatible equal-mode pairings.
    def amp(z):
        if any(i % 2 for i in z):
            return 0
        return prod(prod(range(1, i, 2)) for i in z)
    norm = sum(multiplicity(x)*amp(x)**2 for x in compositions(n, k))
    def purity(l):
        rows = []
        for x in compositions(l, k):
            row = {}
            for y in compositions(n-l, k):
                a = amp(tuple(i+j for i, j in zip(x, y)))
                if a:
                    row[y] = a
            rows.append((multiplicity(x), row))
        ans = 0
        for m, row in rows:
            for r, col in rows:
                a = sum(t*col.get(y, 0)*multiplicity(y) for y, t in row.items())
                ans += m*r*a*a
        return Q(ans, norm**2)
    vals = [purity(l) for l in range(n//2+1)]
    return vals + vals[-2::-1]


def mask_purities(h, n):
    # Separately reduce a diagonal state on positive compositions.
    xs = [tuple(i+1 for i in z) for z in compositions(n-h, h)]
    vals = []
    for l in range(n+1):
        total = 0
        for y in compositions(l, h):
            count = sum(prod(comb(i,j) for i,j in zip(x,y)) for x in xs)
            total += count**2
        vals.append(Q(total, (len(xs)*comb(n, l))**2))
    return vals


def mask_spin(h, n):
    # Multiply the single-site traces (7), tracking the sum of color
    # exchanges and only at the end expanding c^2 = 1+d^2.
    tab = {(0,0,0): 1}
    for i in range(h):
        nxt = {}
        cap = n-(h-1-i)
        for (a,b,j), w in tab.items():
            for x,y in product(range(1,cap-a+1),range(1,cap-b+1)):
                for r in range(min(x,y)+1):
                    key = (a+x,b+y,j+r)
                    nxt[key] = nxt.get(key,0)+w*comb(x,r)*comb(y,r)
        tab = nxt
    return spin_from_d2([Q(sum(tab.get((n,n,j),0)*comb(n-j,l-j)
                               for j in range(l+1)),comb(n-1,h-1)**2)
                         for l in range(n+1)])


def flat_spin(m, n):
    ds = [dim(m,n+j)*dim(m,n-j) for j in range(n+2)]
    return [Q(x-y, ds[0]) for x,y in zip(ds,ds[1:])]


def sphere_moment(m, k, l):
    # One clicked mode, Haar row, normalized complex Gaussian integral.
    return Q(4**l*factorial(l)*rise(Q(k,2),l),rise(m,2*l))


def main():
    ni = nm = nf = ns = 0
    for n in [2,4,6,8]:
        inputs = {}
        masks = {}
        for k in range(1,7):
            p = input_spin(k,n)
            assert p == spin_from_purities(input_purities(k,n))
            if k >= 2:
                assert p == closed_input(k, n)
            assert not any(p[1::2])
            inputs[k] = p
            ni += 1
        for h in range(1,min(n,6)+1):
            p = mask_spin(h,n)
            assert p == spin_from_purities(mask_purities(h,n))
            masks[h] = p
            nm += 1
        for m in range(2,7):
            f = flat_spin(m,n)
            assert f == spin_from_purities([Q(1,dim(m,l)) for l in range(n+1)])
            nf += 1
            for k in range(1,m+1):
                moment = sum(x*y/z for x,y,z in zip(inputs[k],masks[1],f))
                assert moment == sphere_moment(m,k,n)/sphere_moment(m,k,n//2)**2
                ns += 1
    print("Exact sector tests passed")
    print("Input spin distributions",ni)
    print("Mask spin distributions",nm)
    print("Flat spin distributions",nf)
    print("One-click normalized second moments",ns)
    sectors = [(k, n) for k in [2,3,4,7,10,51,152,1001]
               for n in [2,4,6,8,10,12,16,24,40,64]]
    for k,n in sectors:
        assert input_spin(k, n) == closed_input(k, n)
    print("Additional closed input weight checks",len(sectors))


if __name__ == "__main__":
    main()
