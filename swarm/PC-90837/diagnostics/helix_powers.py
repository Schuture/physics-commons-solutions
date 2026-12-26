"""Exact integer propagator coefficients at a helical Néel boundary.
Numerical tests of real-rootedness can fail due to ill-conditioning."""
from collections import defaultdict
from math import comb

def generate(b,n,steps,source=None):
    a=tuple(b*(i%2) for i in range(n)) if source is None else source
    z=a[1:]+a[:1]
    assert n%2==0 and b%2==0
    curr={(a,0):1}
    transitions={}
    for k in range(steps+1):
        def coeffs(r,offset):
            d={w-offset:f for (t,w),f in curr.items() if t==r}
            if source is not None: return d
            assert all(d.get(-w,0)==f for w,f in d.items())
            return [d.get(w,0) for w in range(max(d,default=-1)+1)]
        yield k,coeffs(a,0),coeffs(z,b//2-a[0])
        nex=defaultdict(int)
        for (r,w),v in curr.items():
            if r not in transitions:
                out=[]
                diag=0
                for i in range(n):
                    j=(i+1)%n
                    diag+=b*(r[i]+r[j])-2*r[i]*r[j]
                    for u,t,d in [(i,j,1),(j,i,-1)]:
                        if r[u] and r[t]<b:
                            p=list(r);p[u]-=1;p[t]+=1
                            out.append((tuple(p),d*int(i==n-1),r[u]*(b-r[t])))
                transitions[r]=out+[(r,0,diag)]
            for p,h,f in transitions[r]:
                nex[(p,w+h)]+=v*f
        curr=nex

def atpi(c):
    if c:return c[0]+2*sum((-1)**i*a for i,a in enumerate(c) if i)
    return 0

def test(b,n,k):
    import numpy as np
    print("b,n,k",b,n,k)
    N=b*n//2
    failed=[False,False]
    for j,A,B in generate(b,n,k):
        for label,c in enumerate([A,B]):
            if j==N and label==1:
                assert all(c[i]*comb(b,b//2)**(n//2)==c[0]*comb(b,b//2+i)**(n//2) for i in range(len(c)))
            if atpi(c)<0: print("NEGATIVE",j,label,c); return
            if not c: continue
            if j>0 and j in (N,2*N,k):
                print(j,"AB"[label],"C(pi)/C(0)",atpi(c)/(2*sum(c)-c[0]))
            if len(c)<3 or failed[label]: continue
            # For L=(z+z^-1)/2, z^j+z^-j=2T_j(L).
            y=np.array([1.]+[2*x/c[0] for x in c[1:]])
            h=np.polynomial.chebyshev.chebroots(y)
            if abs(h.imag).max()>1.e-6 or h.real.max()>-1+1.e-6:
                failed[label]=True
                print(j,"AB"[label],"root issue",np.round(h,4))
                if len(c)<=8:print(c)
    print("negative signs absent in tested range")
if __name__=='__main__':
    for b,n,k in [(2,4,60),(2,6,64),(2,8,35),(4,4,40),(4,6,28),(6,4,40),(8,4,35)]:
        test(b,n,k)

