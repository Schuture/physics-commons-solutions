"""Finite exact consistency checks for A12, C6, C7, C8 and C9, offline.

Numbers are rational. These tests exercise identities used in proofs.
They do not substitute numerical agreement for uniform estimates.
"""
from fractions import Fraction as Q
from math import factorial, comb, prod
from functools import lru_cache
from itertools import product


def multiply(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def rise(x,k):
    return prod(x+i for i in range(k))


def radial():
    # Independently compute the even moments by integration.  Ignoring
    # a common normalization, int t^(2k) (1-t^2)^(i+(d-1)/2) dt splits
    # into powers (d=1) or semicircle moments (d=2).
    @lru_cache(None)
    def raw(i,d,k):
        def halfmoment(j):
            if d==1:
                return Q(1,2*j+1)
            return Q(comb(2*j,j),4**j*(j+1))
        return sum((-1)**n*comb(i,n)*halfmoment(n+k) for n in range(i+1))
    K=12
    @lru_cache(None)
    def f(i,d):
        v=[]
        for k in range(K+1):
            v.append((-1)**k*raw(i,d,k)/raw(i,d,0)/factorial(2*k))
            assert v[-1]==Q(-1,4)**k/(factorial(k)*rise(i+1+Q(d,2),k))
        return v

    for d in (1,2):
        for j in range(1,21):
            acc=[0]*(K+1)
            for i in range(K+1):
                n=j+2*i
                p=(n-1)//2
                k=multiply(f(p,d),f(n-p,d))
                assert k[0]==1
                x=1 if i==0 else -acc[i]
                assert abs(x)*rise(j+1,i)<=6**i
                for t in range(K-i+1):
                    acc[t+i]+=k[t]*x
            assert acc==[1]+[0]*K


def mixed_moments():
    # Substitute X=1,Y=z in the homogeneous identity (I17).
    for j in range(3,39):
        for h in range(1,(j-1)//2+1):
            for b in range(1,j-2*h+1):
                lhs=multiply([(-1)**i*comb(b,i) for i in range(b+1)],
                             [comb(b+i-1,i) for i in range(h)])
                assert len(lhs)==b+h
                assert lhs[:h]==[1]+[0]*(h-1)
                assert all(max(i,j-i)<=j-h for i in range(h,len(lhs)))


def rank_squares():
    # Coefficients in p2 at p1=1. Count rank by the number of
    # monomials in the homogeneous amplitude before squaring.
    def difference(u):
        return [(-1)**i*comb(u,i) for i in range(u+1)]
    for h in range(1,25):
        for u in range(1,h+1):
            n=h-u
            total=[Q(0)]*(2*h+1)
            def add(scale,shift,base):
                b=multiply(difference(u),[0]*shift+base)
                assert len(b)<=h+1 and sum(bool(x) for x in b)<=u+1
                for i,x in enumerate(multiply(b,b)):
                    total[i]+=scale*x
            for i,t in enumerate(difference(2*n)):
                if i%2:
                    j=i//2
                    add(Q(t,2*u),j,[1,u])
                    add(-Q(t,2*u),j,[1])
                    add(-Q(t*u,2),j+1,[1])
                else:
                    add(t,i//2,[1])
            assert total==difference(2*h)


def permanent(a):
    # Occupancy recursion over all assignments of different output slots.
    n=len(a)
    t={0:1}
    for row in a:
        nxt={}
        for mask,y in t.items():
            for i,x in enumerate(row):
                if x and not mask>>i&1:
                    m=mask|(1<<i)
                    nxt[m]=nxt.get(m,0)+x*y
        t=nxt
    return t.get((1<<n)-1,0)


def slot_amplitudes():
    # Strip the common real field gains.  Test the full corrected
    # functional on every basis input for unequal rational diagonal weights.
    for r in range(2,10):
        j=r-2
        s=[Q(i+1,r) for i in range(r)]
        gainsq=Q(1,3**r*(j*r)**j)
        for a,b in product(range(r),repeat=2):
            ra=[int(i==a) for i in range(r)]
            rb=[s[b]*(Q(1,r-1)-int(i==b)) for i in range(r)]
            amp=permanent([ra]+[[1]*r]*j+[rb])
            assert amp==factorial(j)*s[a]*int(a==b)
            assert gainsq*amp**2==Q(factorial(j)**2,3**r*(j*r)**j)*s[a]**2*int(a==b)


def dark_registers():
    # Remove a common Poisson exponential exp(-(r+1)d) before summing.
    # Counts above 1 in any selected slot have zero weight.
    for r in range(2,7):
        for d in [Q(0),Q(1,1537),Q(2,5),Q(1)]:
            for n in product((0,1),repeat=r):
                for dump in range(2):
                    m1=m2=0
                    for y in product((0,1),repeat=r):
                        if dump or any(a<b for a,b in zip(y,n)):
                            continue
                        mass=d**(sum(y)-sum(n))
                        wt=(-d)**(r-sum(y))
                        m1+=mass*wt
                        m2+=mass*wt**2
                    assert m1==int(not dump and all(n))
                    assert m2==int(not dump)*(d+d*d)**(r-sum(n))
            for e,z in [(Q(1),Q(1)),(Q(1,3),Q(4,5)),(Q(3,10),Q(3,10))]:
                bound=(1+2*d*(1-e)/e)**2*(1+2*d*(1-z)/z)**(r-2)-1
                acc=0
                for ok in product((0,1),repeat=r):
                    law=prod(p if a else 1-p for p,a in zip([e,e]+[z]*(r-2),ok))
                    if not all(ok):
                        acc+=law*(d+d*d)**(r-sum(ok))
                assert acc<=e**2*z**(r-2)*bound


def reference_labels():
    # Build (U15) by multiplying the input columns in a square-free
    # algebra. This is also the permanent of every selection of n-2
    # rows. For each group compare its amplitude with (U16).
    for widths in ((2,), (2,3), (3,4), (2,3,2), (3,3,4), (2,2,3,2)):
        t=len(widths)
        n=sum(widths)
        group=[i for i,k in enumerate(widths) for _ in range(k)]
        big=max(widths)
        columns=[]
        for a,k in enumerate(widths):
            col=[Q(int(i==a),4*k) for i in group]
            columns.extend([col]*(k-2))
        for a in range(t-1):
            for sign in [-1,1]:
                columns.append([Q(int(i==a)+sign*int(i==a+1),4*big) for i in group])
        assert len(columns)==n-2
        c={0:Q(1)}
        for col in columns:
            d={}
            for i,x in enumerate(col):
                if not x:
                    continue
                for occ,y in c.items():
                    if not occ>>i&1:
                        idx=occ+(1<<i)
                        d[idx]=d.get(idx,0)+x*y
            c=d
        for i in range(n):
            for j in range(i):
                x=c.get((1<<n)-1-(1<<i)-(1<<j),0)
                if group[i]!=group[j]:
                    assert not x
                else:
                    k=widths[group[i]]
                    scale=prod(Q(factorial(b),(4*b)**(b-2)) for b in widths)
                    target=scale/(k*(k-1)*(4*big)**(2*(t-1)))
                    assert x==(-1)**(t-1-group[i])*target
        # Check (U17) by summing the label lists as in (U5). Real
        # rational vectors are sufficient for this identity check.
        f=[];g=[]
        for a,k in enumerate(widths):
            x=[a+i+1 for i in range(k-1)]
            y=[(-1)**i*(2*a+3*i+1) for i in range(k-1)]
            f+=x+[-sum(x)]
            g+=y+[-sum(y)]
        for A,B in [((3,4,0),(3,-4,0)),((4,3,0),(1,0,0)),
                    ((1,2,2),(2,-1,2)),((0,1,0),(0,0,1))]:
            amplitudes={}
            two=0
            diag=sum(x*y for x,y in zip(f,g))
            local=sum((x*y)**2 for x,y in zip(f,g))
            t2=sum(x*x for x in A[1:])*sum(y*y for y in B[1:])
            v2=sum(x*y for x,y in zip(A[1:],B[1:]))**2
            for i,j in product(range(n),repeat=2):
                if i==j or group[i]!=group[j]:
                    continue
                x=f[i]*g[j]
                two+=t2*x*x+v2*x*f[j]*g[i]
                for k,l in product(range(3),repeat=2):
                    key=[0]*n
                    key[i]=k
                    key[j]=l
                    key=tuple(key)
                    amplitudes[key]=amplitudes.get(key,0)+x*A[k]*B[l]
            one=sum((A[i]*B[0]+B[i]*A[0])**2 for i in [1,2])
            assert sum(x*x for x in amplitudes.values())==(A[0]*B[0]*diag)**2+one*local+two
            norm=sum(x*x for x in A)*sum(y*y for y in B)
            swap=sum(x*y for x,y in zip(A,B))**2
            z=Q(norm+swap,2)-(A[0]*B[0])**2
            assert 2*z==one+t2+v2
            assert 0<=t2<=2*z


def check():
    radial()
    mixed_moments()
    rank_squares()
    slot_amplitudes()
    dark_registers()
    reference_labels()
    print('overlap and grouped single-photon identities passed')
    print("radial moments, block recovery, rank squares and passive readout identities passed")
    print("enumerated corrected slot amplitudes through rank 9, dark patterns through rank 6")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()

