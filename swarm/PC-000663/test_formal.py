"""Low-order finite normal forms, local restriction and spectral stability.
All matrix calculations use double precision. Parameters check the identities
and scaling, not the large sufficient cutoff M in Theorem 11.
"""
from itertools import product
from math import factorial
import numpy as np
from scipy.linalg import expm,eigh
from test_chain import spins,hamiltonian,norm,sector_loss

def conjugate(A,C,m):
    # A_d d=0..m, polynomial commutators. Coefficient of z^0 in A is zero.
    F=list(C)
    G=list(C)
    for j in range(1,m+1):
        B=[np.zeros_like(C[0]) for _ in range(m+1)]
        for d in range(j,m+1):
            for r in range(1,d-j+2):
                B[d]+=(A[r]@F[d-r]-F[d-r]@A[r])/j
            G[d]=G[d]+B[d]
        F=B
    return G

def project(h,g):
    n=len(h)
    v=np.array(list(product([-1,0,1],repeat=n)))
    v=v[abs(v@h)<=g]
    return np.linalg.pinv(v)@v

def build(h,g,m,P=None,j=0):
    n=len(h)
    H=hamiltonian(h)[0]
    s=spins(n)
    x=s@h/2
    D=np.diag(x)
    V=H-D
    Z=np.diag(s[:,j].astype(float))
    z=np.zeros_like(H)
    if P is None: P=project(h,g)
    label=s@(np.eye(n)-P)
    outside=np.max(abs(label[:,None,:]-label[None,:,:]),axis=2)>1.e-9
    den=x[:,None]-x[None,:]
    assert (abs(den[outside])>g-1.e-10).all()
    A=[z]*(m+1)
    C=[D,V]+[z]*(m-1)
    Q=[Z]+[z]*m
    for k in range(1,m+1):
        R=conjugate(A,C,k)[k]
        A[k]=np.zeros_like(D)
        A[k][outside]=R[outside]/den[outside]
        assert norm(A[k].T+A[k])<1.e-12
        assert norm(A[k]*g**k)<(4*n)**k
        assert norm((D@A[k]-A[k]@D)-R*outside)<1.e-10
    B=conjugate(A,C,m)
    T=conjugate(A,Q,m)
    Bm=sum(B); Tm=sum(T)
    assert np.max(abs(Bm[outside]),initial=0)<1.e-10
    assert norm(Bm-Bm.T)+norm(Tm-Tm.T)<1.e-10
    M=np.diag(s.sum(axis=1))
    assert norm(M@Bm-Bm@M)+norm(M@Tm-Tm@M)<1.e-10
    # Sample the circumference used for the Cauchy estimate.
    maxb=maxt=0.
    for theta in np.linspace(0,2*np.pi,12,endpoint=False):
        r=np.sqrt(g)*np.exp(1j*theta)
        Ar=sum(a*r**d for d,a in enumerate(A))
        U=expm(Ar)
        maxb=max(maxb,norm(U@(D+r*V)@U.T-D))
        maxt=max(maxt,norm(U@Z@U.T))
    assert maxb<10*n*np.sqrt(g) and maxt<10
    U=expm(sum(A))
    db=norm(U@H@U.T-Bm); dt=norm(U@Z@U.T-Tm)
    assert db<=maxb*g**(-.5*m)/(np.sqrt(g)-1)+1.e-10
    assert dt<=maxt*g**(-.5*m)/(np.sqrt(g)-1)+1.e-10
    return Bm,Tm,H,Z,db,dt,B,T

def main():
    print("m  threshold  H tail   Z tail    min gap   sup sampled Cesaro difference")
    for m in range(1,5):
        for g in [8.,32.,128.]:
            h=g*np.array([3.,3.,9.,22.])+np.array([.1,-.2,.3,0.])
            B,T,H,Z,db,dt,_,_=build(h,g,m)
            gap=np.min(np.diff(eigh(H,eigvals_only=True)))
            assert gap>.04
            diff=max(abs(sector_loss(H,Z,t)-sector_loss(B,T,t))
                     for t in [1.e-5,.04,1.,10.,1.e2,1.e6])
            assert diff<=32*db/gap+4*dt+1.e-9
            print("%d %g %.7g %.7g %.7g %.7g"%(m,g,db,dt,gap,diff))
    # Resonant pairs on either side, only the left is reached at degree 2.
    # All full-interval tests re-use the same equivalence relation on restriction.
    h=np.array([21.,21.5,61.,160.,420.,1190.,3100.,3100.2])
    P=project(h,9.)
    assert abs(np.trace(P)-2.)<1.e-10
    B,T,H,Z,_,_,Bs,Ts=build(h,9.,2,P)
    b,t,_,_,_,_,bs,ts=build(h[:5],9.,2,P[:5,:5])
    assert norm(T-np.kron(t,np.eye(8)))<1.e-11
    assert norm(Ts[1]-np.kron(ts[1],np.eye(8)))<1.e-11
    E=B-np.kron(b,np.eye(8))
    assert norm(E@T-T@E)<1.e-9
    assert norm(E@B-B@E)<1.e-7
    for z in [.001,.1,1.,1.e2,1.e6]:
        assert abs(sector_loss(B,T,z)-sector_loss(b,t,z))<1.e-8
    print("8 to 5 sites at degree 2, interacting support and discarded commuting terms passed")

if __name__=='__main__':
    main()
