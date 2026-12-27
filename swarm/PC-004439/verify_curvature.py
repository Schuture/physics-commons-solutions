#!/usr/bin/env python3
"""Numerical checks of the spectral-velocity sum rule and its use at joins.
All results are approximate and use dimension small enough for dense spectra.
"""
from verify_hierarchy import np,pi,rng as old_rng,norm,Id,X,Z,tensor,unitary,kick,eigen,configs
from scipy.linalg import expm
from scipy.integrate import quad
seed=443913
rng=np.random.default_rng(seed)

def random_unitary(D):
    q,r=np.linalg.qr(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)))
    return q*(np.diag(r)/abs(np.diag(r)))
def potential(phi):
    i,j=np.triu_indices(len(phi),1)
    y=np.abs(phi[i]-phi[j])%(2*pi)
    return np.sum(y*(2*pi-y)/2)
def core(U,A):
    D=len(A)
    z,V=eigen(U)
    o=np.argsort(-np.angle(z))
    z=z[o]
    p=-np.angle(z)
    V=V[:,o]
    q=V.conj().T@A@V
    vel=np.diag(q).real
    cot=1/np.tan((p[:,None]-p[None,:]+pi*np.eye(D))/2)
    hess=np.sum(cot*abs(q)**2,axis=1)
    grad=(2*np.arange(1,D+1)-D-1)*pi-D*p+sum(p)
    fpp=grad@hess-D*sum(vel**2)+sum(vel)**2
    mass=np.triu(abs(cot)*abs(q)**2,1).sum()
    assert fpp>=2*pi*mass-D**2-1e-9
    ii,jj=np.triu_indices(D,1)
    delta=p[jj]-p[ii]
    assert min((grad[jj]-grad[ii])*cot[jj,ii]-2*pi*abs(cot[jj,ii])+2*D)>=-1e-8
    B=4*np.sum(abs(q[ii,jj])**2/abs(z[ii]-z[jj]))
    assert B<=sum(abs(q).ravel()**2)+2*mass+1e-10
    return p,vel,hess,grad@vel,fpp,mass,B
def checks():
    err=np.zeros(4)
    for D in [2,4,6,8]:
        for it in range(15):
            V=random_unitary(D)
            Q=random_unitary(D)
            A=Q@np.diag(np.linspace(-1,1,D))@Q.conj().T
            p,vel,hess,fp,fpp,mass,B=core(V,A)
            dl=1e-5
            pp,ap,*_=core(V@expm(-1j*dl*A),A)
            pm,am,*_=core(V@expm(1j*dl*A),A)
            assert max(abs(pp-p))<.001 and max(abs(pm-p))<.001
            def maxerr(a,b):
                return max(np.atleast_1d(abs(a-b)/(1+abs(a))))
            err=np.maximum(err,[maxerr(vel,(pp-pm)/(2*dl)),maxerr(hess,(ap-am)/(2*dl)),
                                maxerr(fp,(potential(pp)-potential(pm))/(2*dl)),
                                maxerr(fpp,(potential(pp)+potential(pm)-2*potential(p))/dl**2)])
    print("first/second velocities and potential derivative errors",np.array2string(err,precision=4))
    assert max(err)<.0006
    ratios=[]
    for D in [2,4,6]:
        A=np.diag([1.,-1.]*(D//2))
        V=random_unitary(D)
        H=1.9
        f=lambda t:core(V*np.exp(-1j*t*np.diag(A)),A)
        mass=quad(lambda t:f(t)[5],-H,H,epsabs=1e-6,limit=400)[0]
        B=quad(lambda t:f(t)[6],-H,H,epsabs=1e-6,limit=400)[0]
        ratios.append((mass/(D**2*(1+H/pi)),B/(2*H*D+2*D**2*(1+H/pi))))
        assert max(ratios[-1])<1
    print("integral ratios",np.array2string(np.array(ratios),precision=5))
    # Exact multiple eigenvalue at t=0 with noncommuting A.
    for D,m in [(2,2),(5,3),(8,4)]:
        z=np.exp(-1j*np.r_[np.zeros(m),np.arange(1,D+1-m)*.6])
        q=random_unitary(D)
        A=q@np.diag(np.linspace(-1,1,D))@q.conj().T
        lam=np.linalg.eigvalsh(A[:m,:m])
        expected=pi*abs(lam[:,None]-lam).sum()
        def f(t):
            return potential(np.angle(np.linalg.eigvals(np.diag(z)@expm(-1j*t*A))))
        dl=1e-6
        v=(f(dl)+f(-dl)-2*f(0))/dl
        print("cusp",D,"predicted %.6f sampled %.6f"%(expected,v))
        assert abs(v-expected)<1e-4
    for g in [.2,.025,.001]:
        # Narrow avoided crossings. Split the integral at their centers.
        H=pi/2
        val=2*quad(lambda x:core(kick(g)@np.diag(np.exp(-1j*x*np.diag(Z))),Z)[6],
                   0,H,points=[g,3*g,8*g],epsabs=1e-8)[0]
        assert val<=2*H*2+2*4*(1+H/pi)
        print("avoided crossing weighted integral %.6f kick %.4g"%(val,g))

def average(U,A,N):
    z,V=eigen(U)
    q=V.conj().T@A@V
    if N==0: return (V*np.diag(q))@V.conj().T
    d=np.angle(z.conj()[:,None]*z)
    m=np.exp(1j*(N-1)*d/2)*np.sinc(N*d/(2*pi))/np.sinc(d/(2*pi))
    return V@(m*q)@V.conj().T

def joins():
    frac=np.zeros(4)
    for D in (2,4,8,16):
        A=np.diag([1.,-1.]*(D//2))
        for i in range(7):
            U=random_unitary(D)
            V=expm(1j*1e-6*random_unitary(D)@A@random_unitary(D).conj().T)
            P=random_unitary(D)
            V=U@(P*np.exp(1j*1e-6*np.diag(A)))@P.conj().T
            d=norm(U-V,2)
            N0=100
            B0=core(U,A)[6]
            B1=core(V,A)[6]
            for N in (1,9,113,150996):
                au,av=average(U,A,N),average(V,A,N)
                u=norm(au-average(U,A,0),'fro')
                v=norm(av-average(V,A,0),'fro')
                x=norm(au-av,2)
                f=[u*u*N/B0,v*v*N/B1,x/(N*d),
                   x/(N0*d+2*(np.sqrt(B0/N0)+np.sqrt(B1/N0)))]
                frac=np.maximum(frac,f)
                assert max(f)<=1+1e-7
    print("average and join ratio maxima",np.array2string(frac,precision=6))
    # One-variable negative moments with the coefficient normalized to one.
    q=lambda t:quad(lambda x:abs(np.exp(2j*x)+t)**(-.5),0,pi/2,epsabs=1e-8)[0]*2/pi
    worst=max(q(t) for t in [0,.1,.75,.995,1.,1.01,1.35,2.,3.])
    assert worst<4
    print("one-variable negative-moment test max %.6f"%worst)

def rank():
    for n in (2,3,4):
        D=2**n
        F=configs(n).T
        P=[np.diag(f) for f in F]
        q=random_unitary(D)
        T=(q*np.exp(1j*.001*np.linspace(-1,1,D)))@q.conj().T
        Q=[T@p@T.conj().T for p in P]
        E=sum(norm(p-q,2) for p,q in zip(P,Q))
        a=np.eye(D,dtype=complex)
        for p,q in zip(P,Q):
            a=(a+q@a@p)/2
        u,_,vh=np.linalg.svd(a)
        S=u@vh
        assert norm(a-np.eye(D),2)<=E/2+1e-12
        assert norm(S-np.eye(D),2)<=E+1e-12
        assert max(norm(S@p@S.conj().T-q,2) for p,q in zip(P,Q))<1e-11
    print("simultaneous polar alignment passes")

if __name__=="__main__":
    print("seed",seed)
    checks()
    joins()
    rank()
