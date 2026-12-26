"""Check the projected spin-half powers, their heat evolutions and poles."""
from math import comb
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from triplet_checks import low
from winding_checks import states,poly

def dense_sector(b,n,t):
    a=np.arange(n)
    w=(b+1)**(n-1-a)
    r=states(b,n,b*n//2+t)
    codes=r@w
    mult=np.prod(np.array([comb(b,i) for i in range(b+1)])[r],axis=1)
    rows=[a1:=np.arange(len(r))]
    cols=[a1];z=b*.5-r
    vals=[(z*np.roll(z,1,axis=1)).sum(1)]
    for i in range(n):
        j=(i+1)%n
        ok=np.where((r[:,i]>0)&(r[:,j]<b))[0]
        c=r[ok,i].astype(float); d=r[ok,j].astype(float)
        x=-.5*np.sqrt(c*(b-c+1)*(d+1)*(b-d))
        to=np.searchsorted(codes,codes[ok]-w[i]+w[j])
        rows.extend([ok,to]);cols.extend([to,ok]); vals.extend([x,x])
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),)*2).tocsr()
    return w,r,codes,mult,H

def projected(b,n,t):
    w,r,codes,mult,H=dense_sector(b,n,t)
    E0,F,r0,*_=low(1,n,0)
    E1,G,r1,*_=low(1,n,1)
    p=np.zeros((b+1)**n)
    p[(r0 if t==0 else r1)@w]=F if t==0 else b*G
    for _ in range(1,b):
        q=np.zeros_like(p)
        I=np.where(p!=0)[0]
        for k,c in zip(r0@w,F): q[I+k]+=p[I]*c
        p=q
    p=p[codes]/np.sqrt(mult)
    neel=b*(np.arange(n)%2)
    idx=np.searchsorted(codes,neel@w+t*w[0])
    def apply(time):
        y=expm_multiply(-time*H,p)/np.sqrt(mult)
        return y/y[idx]
    return r,codes,mult,apply,E1-E0,w

def test(b,n):
    N=b*n//2
    r,i,m,f,gap,w=projected(b,n,0)
    v,j,a,g,_,_=projected(b,n,1)
    _,F0,r0,*_=low(1,n,0)
    neel=b*(np.arange(n)%2)@w
    nn=np.searchsorted(i,neel+w[0]-w[1])
    for time in (0.,.005,.1,.5):
        F=f(time);G=g(time)
        H=np.zeros(len(F))
        for x in range(n):
            I=r[:,x]<b
            H[I]+=(-1.)**x*(b-r[I,x])*G[np.searchsorted(j,i[I]+w[x])]
        proxy=b*(N*F[nn]-H[nn])
        prod=poly(b,n,r,m*F)
        triplet=np.bincount(r[:,::2].sum(1),weights=m*H*np.cos(2*np.pi/n*((r-b*(np.arange(n)%2))@np.arange(n))),minlength=N+1)
        amp=prod.sum()/2**N
        twist=poly(b,n,r,m*F**2).sum()/(m@F**2)
        if time==0:
            expected=np.polynomial.polynomial.polypow(poly(1,n,r0,F0),b)
            assert abs(amp)<1.e-11 and max(abs(prod-expected))<2.e-10
            assert abs(proxy-gap)<1.e-10
            assert b*F[nn]>=.25-1.e-11
        else:
            assert twist>0 and amp>0
        if time==.005:
            assert 1./n<proxy<(np.pi**2+1)/n
        z=.4+.33j
        assert np.real(np.polynomial.polynomial.polyval(z,triplet)/np.polynomial.polynomial.polyval(z,prod))>0
        print(b,n,time,'gamma-half,proxy',round(gap,9),round(proxy,9),'nnF',round(F[nn],9),'signed twist',round(twist,10),'amplitude %.9g'%amp)
if __name__=='__main__':
    for b,n in [(2,4),(2,6),(2,8),(4,4),(4,6),(4,8)]:
        test(b,n)
