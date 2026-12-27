"""Tests for the disjoint intervals, recovery by diagonal projection, and tails."""
import numpy as np
from math import ceil, floor, log, exp, pi, factorial
from itertools import product, combinations
from scipy.linalg import eigh, expm
from scipy.integrate import quad
from test_chain import hamiltonian, spins, dimer, norm, in_sector, hs, g, sector_loss, detuning, solve

def construct(flags,n,beta,kmin):
    L=lambda k:(1+beta)**k
    h0=int(L(kmin))+1
    assert h0<n
    def one(l,r,leaves):
        k=kmin
        while r-l>L(k+1): k+=1
        assert L(k)<r-l<=L(k+1)
        d=4*ceil(L(k+1))
        assert d<=12*(r-l)
        return (l,r,k,leaves,max(0,l-d),min(n,r+d))
    blocks=[]
    for j in flags:
        l=max(0,min(j-h0//2,n-h0))
        blocks.append(one(l,l+h0,1))
    while True:
        choice=next(((i,j) for i,j in combinations(range(len(blocks)),2)
                if max(blocks[i][4],blocks[j][4])<min(blocks[i][5],blocks[j][5])),None)
        if choice is None: break
        i,j=choice
        A=blocks.pop(j); B=blocks.pop(i)
        C=one(min(A[0],B[0]),max(A[1],B[1]),A[3]+B[3])
        assert C[1]-C[0]<=25*(A[1]-A[0]+B[1]-B[0])
        assert C[1]-C[0]<=h0*50**(C[3]-1)
        blocks.append(C)
    assert all(any(a<=j<b for a,b,*rest in blocks) for j in flags)
    for a,b,k,c,l,r in blocks:
        assert r-l<=100*L(k)
        assert all(b-a>L(t+1) for t in range(k))
        for p in range(k+1):
            assert max(0,a-4*ceil(L(p+1)))>=l
            assert min(n,b+4*ceil(L(p+1)))<=r
    return len(blocks),max(C[3] for C in blocks)

def geometry():
    g=np.random.default_rng(729)
    seen=[]
    for beta in [.9,.99,.9999]:
        for kmin in [2,5,10]:
            for j in range(30):
                n=20000000
                flags=[0,n-1]
                for _ in range(4):
                    origin=g.integers(n-50000)
                    flags.extend(origin+g.integers(0,50000,size=g.integers(2,8)))
                seen.append(construct(sorted(set(map(int,flags))),n,beta,kmin))
    print("collar tests",len(seen),"max leaves",max(x[1] for x in seen))
    # The chosen powers are independent of unknown fixed thresholds in DHH.
    assert (log(1024)+2*log(50))/1000<.05
    assert .25+5*log(2)/1000<1
    assert np.exp(-1.5)*4<1
    K=100; alpha=1/19; a=1e-8
    assert 2*K*a*3 < alpha/4
    print("fractional moment margin",round(alpha/2-2*K*a*3,9))
    for L in [1.,3.,20.,80.]:
        s=(1.01)**(-L)
        # Numerical check of Hölder's single-variable power 18/19 integral.
        integ=quad(lambda t: t**(-18/19),0.,1.)[0]*s**(-18/19)
        assert integ<20./s
    print("fractional inverse moment estimate passed")

def local(h,j,label):
    n=len(h); s=spins(n); W=10.*max(abs(h))+7.
    # Add the uniform field before taking all spectral directions.
    shifted=h+2*W
    vs=np.array([v for v in product([-1,0,1],repeat=n) if any(v)
                 and v[np.flatnonzero(v)[0]]==1])
    gaps=abs(vs@shifted)
    i1,i2=np.argsort(gaps)[:2]
    v=vs[i1]; m=gaps[i2]
    assert m>12
    nz=np.flatnonzero(v)
    marked=(len(nz)==2 and nz[1]-nz[0]==1 and v[nz[1]]==-1)
    mark=int(nz[0]) if marked else None
    gap=1. if marked else min(1.,min(abs(gaps[i1]-.5*l) for l in range(-n,n+1)))
    H,d,E=hamiltonian(shifted)
    U=dimer(shifted,mark)
    D0=U.T@(np.diag(d)+(E[mark] if marked else 0.))@U
    D=np.diag(D0)
    V=U.T@sum((B for i,B in enumerate(E) if i!=mark),start=np.zeros_like(H))@U
    assert np.min(np.diff(np.sort(D)))>=gap-1.e-8
    A=solve(D,V)
    assert norm(A)<=2*n/m
    G=expm(A)
    r=norm(G@U.T@H@U@G.T-np.diag(D))
    assert r<=4*n*n/m
    S=U@G.T
    Z=np.diag(s[:,j])
    Qd=np.diag(np.diag(U.T@Z@U))
    Q0=U@Qd@U.T
    P=S@Qd@S.T
    assert norm(P-Q0)<=2*norm(A)+1.e-10
    comm=norm(H@P-P@H)
    assert comm<=2*r+1.e-8
    ev,Y=eigh(H)
    actual=min(np.diff(ev))
    assert actual>=gap-2*r-1.e-8
    Q=Y@np.diag(np.diag(Y.T@P@Y))@Y.T
    loss=norm(P-Q)
    assert loss<=min(2,2**n*comm/actual)+1.e-8
    if marked and j in [mark,mark+1]:
        assert norm(Z-Q0)<=3./(1+gaps[i1])
    else:
        assert norm(Z-Q0)<1.e-11
    M=(s.sum(axis=1)==0)
    max_dimer_error=0.
    for T in [.007,.12,1.,22.,500.,1.e4]:
        direct=sector_loss(in_sector(H,M),in_sector(Z,M),T)
        approx=sum(np.mean(((s[:,a]!=s[:,a+1])*g(T,detuning(h,s,a)))[M])
                   for a in [j-1,j] if 0<=a<n-1)
        val=abs(direct-approx)
        max_dimer_error=max(val,max_dimer_error)
        # Coarse pointwise envelope tested here at fixed n.
        assert val<=256*n**4*(min(1.,1./(m*gap)**2)+
                (1./(m*(1+gaps[i1])) if marked else 0.))
    print(label, "mark",mark,"x m gap residual pinch_error dimer_error",
          " ".join("%.5g"%w for w in [gaps[i1],m,gap,r,loss,max_dimer_error]))

def regularize():
    # Piecewise-linear interpolation and integration of the comparison envelope.
    for n in [1,4,7]:
        for m in [1.1,3.,12.,45.,240.,1625.]:
            weight=lambda u:min(1.,min(abs(u+.5*k) for k in range(-n,n+1)))
            def f(u): return (1./(m*max(weight(u),1./m)))**2
            xs=sorted(set(x for k in range(-n,n+1)
                    for x in [k*.5,k*.5+.25,k*.5-1/m,k*.5+1/m,
                              k*.5-1,k*.5+1] if -m<x<m))
            I=quad(f,-m,m,points=xs,limit=1000)[0]
            assert I<=2/m+(2*n+1)*4/m+1.e-8
    print("inverse-square envelope against second smallest direction passed")

def tails():
    # Two sites inside and two outside, in the rotated product labels.
    rng=np.random.default_rng(4321)
    n=4; d=2**n; m=2
    z=spins(n)
    Di=np.arange(2**m)*1.7
    D=np.repeat(Di,4)+np.tile(rng.normal(size=4),4)
    small=rng.uniform(-.03,.03,d)
    D+=small
    gap=np.min(np.diff(D.reshape(4,4),axis=0))
    assert gap>=1.7-2*np.max(abs(small))
    for _ in range(30):
        a=rng.normal(size=(4,4)); A=np.kron(a+a.T,np.eye(4))
        b=rng.normal(size=(d,d)); B=(b+b.T)*1.e-5
        T=A+B; x=D[:,None]-D[None,:]
        off=lambda F:F-np.diag(np.diag(F))
        assert norm(off(T))<=4*norm(x*T)/gap+8*norm(B)+1.e-10
    print("restricted diagonal differences with a nonlocal tail passed")

def main():
    geometry()
    # The first two test a competing exchange on the other side.
    local(np.array([71.,71.12,-2540.,-2477.]),0,"two bonds")
    local(np.array([71.,71.12,-2540.,-2477.]),3,"remote")
    local(np.array([-4500.,225.,-4500.06,1250.]),2,"nonneighbor")
    local(np.array([-4500.,225.,1000.,-3724.991]),3,"four flips")
    local(np.array([9713.,-4400.,-4400.25,2600.,7700.,850.]),2,"interior")
    regularize()
    tails()

if __name__=="__main__":
    main()

