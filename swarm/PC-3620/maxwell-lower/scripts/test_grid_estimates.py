"""Check the analytic and probability estimates used to find small finite-gap profiles.
The tested grids are tiny compared with the theorem. No proof relies on floating point.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.linalg import inv,norm,det
from itertools import product
from test_finite_grid import Family,grid

def setup(N,n=120):
    # unconditioned monomial coordinates become unstable. Iterate the
    # root equations using positive arcsine quadrature (test only).
    q=2./N
    F=Family.__new__(Family)
    F.N=N; F.q=q
    F.E=grid(N,.00096)
    a,b=F.a,F.b=F.E.T
    r=F.r=(b-a)/2
    m=F.m=(b+a)/2
    F.t=(np.arange(n)+.5)*np.pi/n
    x=F.x=m[:,None]+r[:,None]*np.cos(F.t[None,:])
    c=m.copy()
    J=np.arange(N)
    sign=np.eye(N)
    # each row b is the diagonal density of P/(x-c_i)
    for k in range(60):
        B=np.ones_like(x)/np.sqrt(x)*np.pi/n
        for j in J:
            I=J!=j
            xx=x[I,:]
            B[I,:]*=abs(xx-c[j])/np.sqrt((xx-a[j])*(xx-b[j]))
        c1=np.sum(x*B,axis=1)/np.sum(B,axis=1)
        if max(abs(c1-c))<5e-15:break
        c=c1
    assert k<59
    G=x[:,None,:]-c[None,:,None]
    pol=B[:,None,:]*(x-c[:,None])[:,None,:]/G
    den=pol.sum(axis=-1)
    F.c=c
    F.base=B
    F.col=pol
    F.D=den.diagonal()
    F.B=den/F.D
    F.den=den
    return F

def profile(F):
    N=F.N
    c,q=F.c,F.q
    i=np.arange(1,N+1)
    ell=np.sqrt(q/i)
    v=np.array([F.v(k) for k in range(N)])
    err=abs(v-np.sum(abs(F.x-c[:,None])*F.base,axis=-1)/4)
    assert max(err)<1.e-4
    print("N",N,"v/ell range",min(v/ell),max(v/ell),
          "qD/v max",max(q*F.D/v),
          "peak identity quadrature error",max(err))
    # integrate the heights, and the Cauchy formula
    t,w=leggauss(160)
    theta=(1+t)*np.pi/2
    z=F.m[:,None]+F.r[:,None]*np.cos(theta)
    k=np.sqrt(z)
    dk=np.pi/2*F.r[:,None]*np.sin(theta)*w/(2*k)
    V=np.array([F.v(j,theta) for j in range(N)])
    assert min(V.ravel())>-1e-11
    assert max(v/ell)<2 and max(q*F.D/v)<20 and 2*np.sum(V*dk)<4*q*np.log(2*N)
    worst=0;bound=0
    for s in np.geomspace(.01,10,15):
        check=1+(2/np.pi)*np.real(np.sum(V*dk/(k-1j*s)**2))
        worst=max(worst,abs(check-F.pprime(s)))
        bound=max(bound,abs(check-1)*(1+s*s/q)/np.log(2+s*s/q))
    print("  error p' on imaginary momentum axis",worst,"deviation / log bound",bound)
    assert worst<5.e-10 and bound<5
    # maximum derivative identity, integrated by parts to avoid cancellation
    # v'(k) dk = -0.5*(z-c) * b(z) dz
    worst=0
    for j in range(N):
        y=np.sqrt(c[j])
        x=F.x
        I=-.5*np.sum((x-c[:,None])*F.base*(1/(np.sqrt(x)-y)+1/(np.sqrt(x)+y)))
        worst=max(worst,abs(1+I/np.pi))
    print("  peak derivative identity error",worst)
    assert worst<1.e-9
    # distance estimate and the one-sided negative contribution
    aa=np.sqrt(F.a);bb=np.sqrt(F.b)
    left=aa-np.r_[0.,bb[:-1]]
    assert min(left/ell)>.03 and max((bb-aa)/ell)<2
    b1=b2=0
    for j in range(1,N):
        h=aa[j]-bb[:j]
        assert min(h/ell[j]/np.arange(j,0,-1))>.04
        L=np.sum(ell[:j]*(ell[:j]-ell[j])/h**2)
        b1=max(b1,L*i[j]/np.log(2*i[j]))
        R=np.sum(np.maximum(V[:j]-v[j],0)*dk[:j]/(k[:j]-np.sqrt(c[j]))**2)
        b2=max(b2,R*i[j]/np.log(2*i[j]))
    print("  negative contribution vs log(2i)/i, geometric and actual",b1,b2)
    assert b1<200 and b2<100

def columns(F):
    N=F.N; q=F.q
    y,w=leggauss(300)
    t=(y+1)*np.pi/4
    p=np.tan(t)
    # integral on negative axis, z = -p^2
    result=np.sum((np.pi/2*w*(1+p*p)*F.pprime(p))[None,:]/(p[None,:]**2+F.c[:,None]),axis=1)
    err=abs(F.den.sum(axis=0)-result).max()
    assert err<1.e-8
    off=F.B-np.eye(N)
    assert np.max(off)<5e-15 and np.max(abs(off).sum(axis=0))<1
    print("  column sum contour error",err,"B inverse 1-norm",norm(inv(F.B),1))
    i=np.arange(1,N+1)
    K=np.sqrt(i[None,:]/i[:,None])/(1+abs(i[None,:]-i[:,None]))
    u=i**-.5
    size=abs(F.col).sum(axis=-1)/F.D
    print("  D_i sqrt(iq) range",min(F.D*np.sqrt(q*i)),max(F.D*np.sqrt(q*i)),
          "max/kernel",np.max(size/K),"kernel norm",norm(K,2))
    assert np.max(size/K)<10 and np.max(F.D*np.sqrt(q*i))<10
    assert norm(inv(F.B),1)<10 and np.min(inv(F.B))>=-1e-13
    assert max(max(K@u/u),max(K.T@u/u))<6*np.log(2*N)

def moments(F):
    N=F.N
    rng=np.random.default_rng(N)
    worst0=worst1=worst2=worst3=0.
    for s in (np.sqrt(F.q),.5,1.,2.,3j,1-3j):
        for scale in (.1,-.1,.03j):
            X=np.log((s*s+F.x)/(s*s+F.c[:,None]))
            D=norm(abs(X).max(axis=1))
            assert D<10*np.sqrt(F.q)/abs(s)
            lam=scale/D/np.log(2*N)
            def calc(H):
                return inv(F.B)@(np.einsum('ijq,iq->ij',F.col,H)/F.D)
            L=calc(X)
            Y=calc(np.expm1(lam*X))
            sums=abs(Y).sum(axis=0)
            worst0=max(worst0,norm(sums)/abs(scale))
            err1=abs((Y-lam*L).trace())*np.log(2*N)**2/abs(scale)**2
            worst1=max(worst1,err1)
            for k in (2,3,4,8):
                ratio=abs(np.linalg.matrix_power(Y,k).trace())/sum(sums**k)
                worst2=max(worst2,ratio)
            err=abs(np.log(det(np.eye(N)+Y))-lam*L.trace())/abs(scale)**2
            worst3=max(worst3,err)
            if N==3:
                # brute product quadrature of the invariant density
                n=F.x.shape[1]
                idx=np.indices((n,n,n))
                wt=np.ones((n,n,n))
                for j in range(3):
                    x=F.x[j,idx[j]]
                    wt*=F.base[j,idx[j]]/np.prod(abs(x[...,None]-np.delete(F.c,j)),axis=-1)
                    for k in range(j):
                        wt*=x-F.x[k,idx[k]]
                wt/=wt.sum()
                val=sum(X[j,idx[j]] for j in range(3))
                gap=abs(np.sum(np.exp(lam*val)*wt)-det(np.eye(N)+Y))
                assert gap<1e-11
    print("  max normalized column l2, trace remainder, closed walk ratio, log MGF remainder",
             worst0,worst1,worst2,worst3)
    assert worst0<2 and worst1<5 and worst2<1+1e-12 and worst3<2
    # nonnormal, non-symmetric matrices and zero columns
    for k in range(2,10):
        A=rng.uniform(-1,1,(N,N))+1j*rng.uniform(-1,1,(N,N))
        A[:,-1]=0.
        assert abs(np.linalg.matrix_power(A,k).trace())<=sum(abs(A).sum(axis=0)**k)

def both_endpoints(F):
    q=F.q
    N=F.N
    a,b,c=F.a,F.b,F.c
    d=np.arange(1,N+1)
    J=10.**12
    w=1/np.sqrt(d+J)
    T=1/(b[:,None]-c)-1/(a[:,None]-c)
    margin=(2*T.diagonal()-abs(T).T@w/w)*q
    assert np.all(margin>.03)
    powers=[]
    for e in (a,b):
        h=1/np.sqrt(e)
        for j in range(N):
            I=d!=j+1
            h[I]*=abs(e[I]-c[j])/np.sqrt((e[I]-a[j])*(e[I]-b[j]))
        powers.append(h**2*(e-c)**2/(2*(b-a)))
        assert min(abs(e-c)/q)>.001 and min(h/F.D)>.001
    x=inv(T.T)@F.den.T
    sol=np.stack([x/u[:,None] for u in powers],axis=1).reshape(2*N,N)
    print("  endpoint difference margin times q",min(margin),
          "two-endpoint right inverse inf norm",norm(sol,np.inf))
    assert norm(sol,np.inf)<100
    if N<=5:
        deriv=Family(F.E).jac()
        err=norm(deriv@sol-np.eye(N))
        print("  two-endpoint inverse residual",err)
        assert err<1e-8
    # worst-case estimate for the enhanced weights on the heights
    for i in range(2,2*N+1):
        j=np.arange(1,i)
        assert sum(np.sqrt(i/j)/(i-j)**1.5)<10
    h=F.base*len(F.t)/np.pi
    assert max(np.max(h,axis=1)/np.min(h,axis=1))<60


if __name__=="__main__":
    for N in (3,8,24,64):
        F=setup(N,64 if N==3 else 160)
        profile(F)
        columns(F)
        moments(F)
        both_endpoints(F)
