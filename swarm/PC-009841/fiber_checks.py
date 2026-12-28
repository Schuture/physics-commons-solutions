"""Exact posterior Haar projection at bounded photon total, as in fiber.md.

Input Y columns are orthonormal output directions, active first. Its entries
are pairs of Fractions. The mask is a tuple of 0 (vacuum), 1 (click), or
None (unobserved). Only Python's standard library is used.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod

from spin_checks import compositions, dim, rise
from split_checks import ZERO, ONE, add, mul, scale, total, circuit


def sector_probabilities(Y, active, k, mask, nmax):
    m = len(Y)
    l = len(Y[0])
    d = m-l
    assert len(mask) == m and 0 <= active <= min(l,k) and 0 <= k-active <= d
    # Variables are (y,t,G_1,...,G_{2l}) with y,t of weight 2, G_i of weight 1.
    r = 2+2*l
    base = (0,)*r

    def const(v):
        return {base:Q(v)} if v else {}

    def mon(j,a=1):
        e = list(base)
        e[j] = a
        return {tuple(e):Q(1)}

    def plus(*args):
        z = defaultdict(Q)
        for a in args:
            for e,x in a.items():
                z[e] += x
        return {e:x for e,x in z.items() if x}

    def times(a, b):
        z = defaultdict(Q)
        table = defaultdict(list)
        for j,y in b.items():
            table[sum(j)+j[0]+j[1]].append((j,y))
        for i,x in a.items():
            for w in range(2*nmax+1-sum(i)-i[0]-i[1]):
                for j,y in table[w]:
                    e = tuple(u+v for u,v in zip(i,j))
                    z[e] += x*y
        return {e:x for e,x in z.items() if x}

    def mult(a, x):
        return {e:v*x for e,v in a.items() if x}

    def power(a,n):
        z = const(1)
        for _ in range(n):
            z = times(z,a)
        return z

    unit = const(1)
    no_t = plus(unit,mult(mon(1),-1))
    # Diagonal Wick contractions. The two active components have opposite signs.
    @lru_cache(None)
    def wick(kind,j):
        if j % 2:
            return {}
        if not j:
            return unit
        v = plus(times(no_t,plus(*(mult(mon(0,i),kind**i)
                                       for i in range(nmax+1)))),const(-1))
        return mult(power(v,j//2),prod(range(1,j,2)))

    poly = unit
    for row,bit in zip(Y,mask):
        if bit is None:
            continue
        real = plus(*(plus(mult(mon(2+2*j),a),mult(mon(3+2*j),-b))
                      for j,(a,b) in enumerate(row)))
        imag = plus(*(plus(mult(mon(2+2*j),b),mult(mon(3+2*j),a))
                      for j,(a,b) in enumerate(row)))
        v = mult(plus(times(real,real),times(imag,imag)),Q(-1,2))
        term = vac = unit
        for i in range(1,nmax+1):
            term = times(term,mult(v,Q(1,i)))
            vac = plus(vac,term)
        vac = times(no_t,vac)
        poly = times(poly,vac if bit == 0 else plus(unit,mult(vac,-1)))

    @lru_cache(None)
    def integrate(e):
        if not e:
            return unit
        kind = 0 if len(e)<=2*(l-active) else (1 if len(e)%2==0 else -1)
        return times(wick(kind,e[0]),integrate(e[1:]))

    ev = defaultdict(Q)
    for e,x in poly.items():
        if any(j%2 for j in e[2:]):
            continue
        for a,y in integrate(e[2:]).items():
            if a[0]+e[0]+a[1]+e[1]<=nmax:
                ev[a[0]+e[0],a[1]+e[1]] += x*y
    h = defaultdict(Q)
    for (a,b),x in ev.items():
        for u in range((nmax-a-b)//2+1):
            for j in range(nmax-a-b-2*u+1):
                h[a+2*u,b+j] += (x*rise(Q(active,2),u)/factorial(u)
                                  *rise(Q(d),j)/factorial(j))
    ans = {}
    for s in range(nmax//2+1):
        g = sum(h[2*(s-j),2*j]*rise(Q(k-active,2),j)
                / (factorial(j)*(dim(d,2*j) if d else 1))
                for j in range(s+1))
        ans[2*s] = g*factorial(s)/rise(Q(k,2),s)
    return ans


def direct(u, den, l, active, k, mask, n):
    """Propagate each residual Fock input and the known pair polynomial directly."""
    m = len(u)
    d = m-l
    zero = (0,)*m

    def multiply(state,terms):
        output = defaultdict(lambda: ZERO)
        for a,x in state.items():
            for coords,y in terms:
                b = list(a)
                for j in coords:
                    b[j] += 1
                i = tuple(b)
                output[i] = add(output[i],mul(x,y))
        return output

    pair = [((i,j),total(mul(u[i][b],u[j][b]) for b in range(active)))
            for i in range(m) for j in range(m)]
    prob = Q(0)
    for j in range(n//2+1):
        p = n//2-j
        weight = rise(Q(k-active,2),j)/factorial(j)
        if not weight or (p and not active):
            continue
        state = {zero:ONE}
        for _ in range(p):
            state = multiply(state,pair)
        for comp in (compositions(2*j,d) if d else [()]):
            out = state
            for index,number in enumerate(comp):
                for _ in range(number):
                    out = multiply(out,[((i,),u[i][l+index]) for i in range(m)])
            val = sum((a*a+b*b)*prod(map(factorial,x)) for x,(a,b) in out.items()
                      if all(bit is None or (t>0) == bit for t,bit in zip(x,mask)))
            norm = ((2**p*factorial(p))**2*den**(2*n)*prod(map(factorial,comp))
                    *(dim(d,2*j) if d else 1))
            prob += weight*Q(val,norm)
    return prob*factorial(n//2)/rise(Q(k,2),n//2)


def main():
    tests = 0
    for m,l,a,k,nmax in [(3,0,0,2,6),(3,1,1,2,6),(4,2,1,2,4),
                         (4,2,2,3,4),(3,3,2,2,4),(4,1,0,2,4)]:
        u,den = circuit(m)
        Y = [[(Q(x,den),Q(y,den)) for x,y in row[:l]] for row in u]
        masks = list(product((0,1),repeat=m))
        masks.extend([(None,1,0)+(None,)*(m-3),(0,None,0)+(None,)*(m-3)])
        for mask in masks:
            out = sector_probabilities(Y,a,k,mask,nmax)
            for n,prob in out.items():
                other = direct(u,den,l,a,k,mask,n)
                if prob != other:
                    raise ArithmeticError((m,l,a,k,n,mask,prob,other))
                tests += 1
    print("Conditional Haar averages verified against occupation propagation")
    print("Exact probability comparisons", tests)


if __name__ == "__main__":
    main()

