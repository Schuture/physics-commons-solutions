"""Checks for the discrete ring term, angular profiles and pure angular asymptotic.

The proxy uses ||P||_2^2 instead of the H^(3/2) bulk, and unnormalized
leading radial polynomial. Only the proxy is evaluated by this program.
"""
import argparse
from math import comb, factorial as fac
from fractions import Fraction as Q
from functools import lru_cache
import mpmath as mp
import numpy as np
from scipy.special import jn_zeros, jv

def minus(a,b):
    out = list(a)
    for i,x in enumerate(b):
        out[i] -= x
    return out

@lru_cache(None)
def lommel(k):
    if not k:
        return [1]
    if k == 1:
        return [0,4]
    return minus([0]+[2*(k+1)*x for x in lommel(k-1)],lommel(k-2))


# Two independent evaluations of G_j. A_k is the normalized kth radial
# derivative for the unsquared amplitude. Its ODE costs one fewer step.
@lru_cache(None)
def deriv(k):
    if k == 0:
        return [Q(0)]
    if k == 1:
        return [Q(1,2)]
    return minus([-k*x for x in deriv(k-1)]+[Q(0)],
                 [Q(0)]+[x/4 for x in deriv(k-2)])


@lru_cache(None)
def jet(j):
    if j < 2:
        return [Q(0)]
    if j == 2:
        return [Q(1,2)]
    n = j-3
    out = [-(2*n+6)*x for x in jet(j-1)]+[Q(0)]
    out = minus(out,[(n+2)*(n+3)*x for x in jet(j-2)])
    out = minus(out,[0]+jet(j-2))
    out = minus(out,[0]+[Q(2*n+3,2)*x for x in jet(j-3)])
    while len(out)>1 and out[-1] == 0:
        out.pop()
    return out


def verify_jets(n):
    for j in range(n+1):
        v = [Q(0)]*(j+3)
        for k in range(j+1):
            for a,r in enumerate(deriv(k)):
                for b,s in enumerate(deriv(j-k)):
                    if r and s:
                        v[a+b] += comb(j,k)*r*s
        assert not any(minus(v,jet(j)))


@lru_cache(None)
def T(j,h):
    if j < 2:
        return []
    p,n = (j+h)//2,(j-h)//2
    poly = [Q(0)]*(j-1)
    for a in range(n+1):
        factor = (-1)**n*comb(p,a)*comb(n,a)*fac(a)
        for b,x in enumerate(jet(j-a)):
            assert j-2-2*b>=0 or x == 0
            poly[j-2-2*b] += factor*x
    out = [Q(0)]*(j-1)
    for i in range(j-2,-1,-2):
        basis = lommel(i)
        c = poly[i]/basis[i]
        out[i] = c
        poly = minus(poly,[c*x for x in basis])
    assert not any(poly)
    assert out[-1]*comb(j,n)==Q((-1)**(j+n)*j*((p+1)*(n+1)-2),2**j)
    return out


def dot(a,b):
    return sum((u*v/(j+2) for j,(u,v) in enumerate(zip(a,b))),Q(0))


def matrices(m,h):
    idx = list(range(h or 2,m+1,2))
    A = [[Q(2,i+j+2) for i in idx] for j in idx]
    B = [[dot(T(i,h),T(j,h)) for i in idx] for j in idx]
    return A,B


def last_pivot(A):
    A = [row[:] for row in A]
    for i in range(len(A)-1):
        assert A[i][i] > 0
        for j in range(i+1,len(A)):
            a = A[j][i]/A[i][i]
            for k in range(i+1,len(A)):
                A[j][k] -= a*A[i][k]
    return A[-1][-1]


def check(n):
    verify_jets(35)
    count = extreme = 0
    for j in range(2,n+1):
        for h in range(j % 2,j+1,2):
            A,B = matrices(j,h)
            q = (j-h)//2
            scale = comb(j,q)**2
            z = [[a+(2**j)*b for a,b in zip(ra,rb)] for ra,rb in zip(A,B)]
            assert last_pivot(z)*scale >= Q(1,j+1)+2**j*scale*T(j,h)[-1]**2/j
            if h <=3:
                off = int(h==1)
                exact = last_pivot([row[off:] for row in B[off:]])
                assert exact==T(j,h)[-1]**2/j
                extreme += 1
            count += 1
    print(f"exact jet checks through 35, {count} rational Gram tests, "
          f"{extreme} sharp last ring pivots")


def sample(n):
    # For j=m,h=m the normalized discrete energy is (m+1) sum t_l²/(l+2).
    print(" m     normalized pure ring energy   portion from m <= R <= 1.1m")
    # Derive T_m directly at Bessel zeros via derivatives of J_1(r)/r
    # in r². Each derivative raises the Bessel order by one.
    for m in [8,16,32,64,128,256,512]:
        if m>n:
            break
        t=T(m,m)
        E=float((m+1)*dot(t,t))
        rs=jn_zeros(1,m)
        rs=rs[(rs>=m)&(rs<=1.1*m)]
        v=np.zeros(len(rs))
        for k in range(1,m):
            v+=float(Q(comb(m,k),2**m))*jv(k+1,rs)*jv(m-k+1,rs)
        part=4*(m+1)*np.sum((v/jv(2,rs)**2/rs)**2)
        assert part <= E+1e-9
        print(f"{m:3}      {E:13.7f}                 {part:13.7f}")


def profiles(m):
    # Exploratory calculation, not used as evidence for monotonicity.
    mp.mp.dps=int(2*m*mp.log10(m))+90
    def convert(x):
        return mp.mpf(x.numerator)/x.denominator
    def mat(M):
        return mp.matrix([[convert(x) for x in row] for row in M])
    widths=[mp.mpf(2)**(-k) for k in [2,10,20,50,m,2*m,4*m,m*mp.log(m,2),4*m*mp.log(m,2)]]
    print("m",m,"log2 camera W²/I relative to minimal h; proxy bulk only")
    for h in range(m%2,min(m+1,4*int(m**.5)+6),2):
        A,B=map(mat,matrices(m,h))
        row=[]
        for width in widths:
            e=mp.matrix([0]*(A.rows-1)+[1])
            sol=mp.lu_solve(A+B/width,e)
            row.append(float(mp.log(sol[A.rows-1],2)))
        if h==m%2:
            base=row
        print(h, " ".join("%7.2f"%(v-y) for v,y in zip(row,base)),flush=True)


def shifts():
    # Explore changes in the lower monomial coefficients when the angular
    # order decreases by two. The printed remainder need not vanish.
    for h in (2,4,6):
        for j in range(h,21,2):
            v=T(j,h)[::2]
            coeff=[]
            for t in range(j,max(2,h-2)-1,-2):
                c=T(t,h-2)[::2]
                coeff.append(v[-1]/c[-1])
                v=minus(v,[coeff[-1]*x for x in c])
                assert v.pop()==0
            print(j,h,'->',h-2,' '.join('%10.4g'%r for r in coeff),v[:1])


if __name__ == "__main__":
    flags=argparse.ArgumentParser()
    flags.add_argument("--profiles", nargs="+", type=int)
    flags.add_argument("--shifts",action="store_true")
    flags.add_argument("--sample",type=int,default=128)
    a=flags.parse_args()
    check(18)
    sample(a.sample)
    if a.profiles:
        for m in a.profiles:
            profiles(m)
    if a.shifts:
        shifts()

