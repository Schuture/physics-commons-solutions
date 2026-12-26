"""Numerical tests of the neutral triplet rational response on a disk."""
import numpy as np
from math import comb
from triplet_checks import low

def ratio_data(cap,n):
    S=cap/2;N=cap*n//2
    E0,p,r,i,w=low(cap,n,0)
    E1,v,rv,iv,w=low(cap,n,1)
    a=np.arange(n)
    X=np.zeros(len(r))
    for j in range(n):
        idx=r[:,j]<cap
        X[idx]+=(-1.)**j*(cap-r[idx,j])*v[np.searchsorted(iv,i[idx]+w[j])]
    mult=np.prod(np.array([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    v1=v*np.prod(np.array([comb(cap,j) for j in range(cap+1)])[rv],axis=1)
    v2=v1
    tt=lambda rr:np.where((a%2)==0,rr,cap-rr)
    return E1-E0,p*mult,r,X*mult,v1,tt(rv),tt(cap-rv)

def test(cap,n):
    S=cap/2; N=cap*n//2
    gap,p,r,X,v,rv,ru=ratio_data(cap,n)
    a=np.arange(n)
    phase=(r-cap*(a%2))@a
    deg=r[:,::2].sum(1)
    qgrid=2*np.pi*a/n
    taus=-np.cos(np.outer(qgrid,phase[deg==1]))@(X-N*p)[deg==1]/(2*N)
    agg=2*np.dot(np.cos(qgrid),taus)/n
    print("gap, first moments sum",gap,agg)
    assert abs(gap-agg)<1.e-9 and abs(taus[0]-1)<1.e-9
    assert max(abs(taus+np.roll(taus,n//2)))<1.e-10
    def eval1(k):
        q=2*np.pi*k/n
        mult=np.cos(q*phase)
        F=np.bincount(deg,weights=p*mult,minlength=N+1)
        H=np.bincount(deg,weights=X*mult,minlength=N+1)
        z=np.roots(F[::-1])
        weights=-.5*np.polyval(H[::-1],z)/z/np.polyval(np.polyder(F[::-1]),z)
        a=weights.real/N
        tau=-(H[1]-N*F[1])/(2*N)
        assert abs(tau)<=1+1.e-10 and abs(tau-taus[k])<1.e-9
        assert np.max(abs(weights.imag))<1.e-3 or N>10
        if max(abs(abs(z)-1))<1.e-6 and max(abs(weights.imag))<1.e-6:
            assert min(a)>-1.e-5 and abs(a.sum()-1)<1.e-5
            assert abs(-np.sum(a*z.real)-tau)<1.e-5
        pos=np.argsort(z.real)[::-1][:min(6,N)]
        print("cap,n,k",cap,n,k,"tau,first defect",round(tau,8),round(N-F[1],8),"first weights",np.round(a[pos],6),"cos",np.round(z.real[pos],6))
    for k in range(1,min(3,n//2)):eval1(k)
    rng=np.random.default_rng(482)
    t=np.where(a%2==0,r,cap-r)
    slack=1.e4
    for trial in range(5):
        z=rng.random(n)**.2*np.exp(2j*np.pi*rng.random(n))
        eval2=lambda occ:np.prod(z**occ,axis=1)
        row=eval2(t);f=p@row
        h=X@row/f
        g=v@eval2(rv)/f
        d=v@eval2(ru)/f
        slack=min(slack,h.real-abs(g-np.conj(d)))
        if trial==1:
            # Projective covariance in signed occupancy variables
            Z=np.where(a%2==0,z,1/z)
            signs=(-1.)**a
            def fgh(Z):
                z=np.where(a%2==0,Z,1/Z)
                eval2=lambda occ:np.prod(z**occ,axis=1)
                row=eval2(t);f=p@row
                return np.array([v@eval2(rv)/f,X@row/f,v@eval2(ru)/f])
            A,B,C,D=1.1,.22j,-.1,.7
            other=fgh((A*Z+signs*B)/(signs*C*Z+D))
            pred=np.array([A*A*g+A*B*h-B*B*d,2*A*C*g+(A*D+B*C)*h-2*B*D*d,-C*C*g-C*D*h+D*D*d])/(A*D-B*C)
            assert max(abs(other-pred))<1.e-9
    print("minimum disk bound slack",slack)
    assert slack>=-1.e-8
if __name__=='__main__':
    for cap,n in [(1,6),(1,8),(1,12),(1,18),(2,6),(2,8),(2,10),(2,12),(3,6),(4,6),(6,6)]:
        test(cap,n)
