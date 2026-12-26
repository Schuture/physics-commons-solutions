"""Test smooth dyadic factors and two-scale projection charges in noncommuting cells."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(127765)
def h2(A):return np.sum(abs(A)**2)
def star(A):return A.swapaxes(-1,-2).conj()
def herm(n):
    H=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    H=H+star(H)
    return H/norm(H,2)
def dyad(e,r):
    s=r
    L=[]
    while 1:
        L.append(s)
        if s>=1.:break
        s*=2
    L=np.asarray(L)[:,None]
    b=L/(e+1j*L)
    c=abs(b)**2
    P=c-np.roll(c,1,axis=0);P[0]=c[0]
    P[-1]+=(1-c[-1])
    S=L*e/(e**2+L**2)
    return L,b,c,P,S
def point():
    x=np.r_[0.,np.linspace(-1,1,2001),10**np.linspace(-14,0,501)]
    for rho in [.5,1.e-4,1.e-7,1.e-12]:
        L,b,c,P,S=dyad(x,rho)
        assert abs(P.sum(axis=0)-1).max()<3.e-15
        assert abs(S.sum(axis=0)).max()<=6
        assert (x*S.sum(axis=0)+rho>=.35*abs(x)).all()
        A=P/b;C=S/b
        ratio=np.sum(L*(abs(A)**2+abs(C)**2),axis=0)/(abs(x)+rho)
        assert ratio.max()<80
        # Smaller-radius shell and high-pass splitting of an arbitrary interaction
        X,Y=np.meshgrid(np.arange(0,len(x),17),np.arange(0,len(x),17))
        test=0.
        for j in range(len(L)):test+=P[j,X]*(1-(c[j-1,Y] if j else 0))+(1-(c[j,X] if j+1<len(L) else 1))*P[j,Y]
        assert abs(test-1).max()<5.e-15
        print('rho',rho,'moment envelope',round(ratio.max(),6),'max sign',round(abs(S.sum(axis=0)).max(),6))
def trial(n,u,k):
    scale=k*u
    delta=.023
    vals=np.linspace(-.13,.13,n)
    v=np.diag(1.9+.08*rng.random(n))
    U,T,W,V=[herm(n) for _ in range(4)]
    H=np.diag(vals)-delta*U
    F=H+delta*T
    eps=.5*scale
    centers=np.arange(-.05,.05,eps)
    dx=eps/24
    cost=np.zeros(7)
    ratios=[]
    for c in centers:
        Fc=F+v*c+.1*c*c*V
        f0,R=np.linalg.eigh(Fc)
        w=(abs(f0)+scale)**.5
        X=star(R)@W@R/(w[:,None]*w[None,:])
        for x in c+np.arange(24)*dx:
            hx=H+x*v+.1*x*x*V
            lam,Q=np.linalg.eigh(hx)
            Rj=Q[:,abs(lam)<=u]
            if Rj.shape[1]==0:continue
            fx=F+x*v+.1*x*x*V
            f,B=np.linalg.eigh(fx)
            Rj=star(B)@Rj
            T1=star(B)@T@B
            det=star(Rj)@(abs(f[:,None])*Rj)
            ell,P=np.linalg.eigh(det)
            good=Rj@P[:,ell<8*scale]
            bad=Rj@P[:,ell>=8*scale]
            L,b,chi,group,S=dyad(f,scale)
            D=S.sum(axis=0)
            y=(abs(bad)**2).sum(axis=1)
            A=abs(f)@y
            rank=bad.shape[1]
            count=0.
            charge=0.
            rawterms=0.
            for j,s in enumerate(L[:,0]):
                P0=b[j][:,None]
                for m,r in enumerate(L[:j+1,0]):
                    for outer,inner in ((group[j],S[m]),(S[j],group[m])):
                        left=star(bad)*(outer/b[j])[None,:]
                        right=P0*(T1@(inner[:,None]*Rj))
                        term=left@right
                        rawterms+=norm(term)
                        count+=h2(right)/s
                        charge+=h2(left)*s
            assert charge<=200*len(L)*(A+rank*scale)
            assert A*.35<=rank*(scale+6*u)+delta*np.sqrt(charge*count)+1.e-13
            # Analytic factors on a displaced window and the good tail
            rhos=np.sqrt(abs(f0)+scale)
            C=star(R)@B
            for j,s in enumerate(L[:,0]):
                c1=norm((rhos[:,None]*C)*b[j][None,:],2)**2/s
                c2=norm((rhos[:,None]*C)*group[j][None,:],2)**2/s
                gp=(1-chi[j])[:,None]*good
                c3=h2(rhos[:,None]*(C@gp))/(scale*max(1,good.shape[1]))
                ratios.append([c1,c2,c3])
            cost+=dx*np.array([Rj.shape[1],rank,A,rank*scale,delta**2*count,h2(X),h2(star(Rj)@star(B)@W@B@Rj)])
    print('n',n,'u',u,'K',k,'max frozen left, shell and high-pass',np.round(np.max(ratios,axis=0),5))
    print('   low rank, bad, moment, bad*scale and costs',np.array2string(cost,precision=4))
    assert np.max(ratios)<30.
def frozen(n,ratio):
    r=.021
    V=np.diag(rng.uniform(1.1,2.9,n))
    B=herm(n)
    F=np.diag(np.linspace(-.12,.12,n))+.013*herm(n)
    T=herm(n)
    H=F+.021*T
    shift=np.linalg.eigvalsh(H)[n//2]
    H=H-np.eye(n)*shift;F=F-np.eye(n)*shift
    f,Q=np.linalg.eigh(F)
    R=np.sqrt(abs(f)+r)
    A=(Q*R)@star(Q)
    u=r*ratio
    X=np.linspace(-r/40,r/40,2001)
    h=H+X[:,None,None]*V
    e,Z=np.linalg.eigh(h)
    E=Z*(abs(e[:,None,:])<=u)
    W=np.linalg.inv(F+X[:,None,None]*V+1j*r*np.eye(n))*r
    ans=(A@W@E)
    cov=(ans@star(ans)).sum(axis=0)*(X[1]-X[0])
    test=norm(cov,2)/(r*u)
    print('    localized average with rational factor / (ru)',round(test,6))
    assert 0.<test<50.
def optimize():
    for e in np.arange(3.,80.,.5):
        d=10**-e
        a=d**.75;rho=d**1.25
        for Z in [d**.7,d**.375,d**.15,1.]:
            t=d*d+d**1.625*Z
            K=max(1.,rho/t,1/(np.sqrt(a)*Z))
            if K>1/d:K=1/d
            if e<10 or Z>d:
                assert d*d*(1+1/(K*a)+K*Z**2)<10*t
if __name__=='__main__':
    point()
    for k in [1,5,50]:
        trial(8,.0002,k);frozen(12,.004/k)
    optimize()
    print('PASS')
