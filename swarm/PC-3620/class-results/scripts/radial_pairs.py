"""Tests for near-diameter transfers between fine cells with variable radial labels."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm, eigh, eigvalsh
from scipy.linalg import eig,block_diag
from sector_curved import rotation,frame
rng=np.random.default_rng(120854)
def herm(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    H=A+A.conj().T
    return H/norm(H,2)
def poles(d,pol):
    # Larger shift and much smaller d than a coarse angular side in the hard test.
    n=5
    s=np.array([.0008,.042,0.])
    r=np.sqrt(1-(1-d*d/2)**2)
    delta=.0002*d*d
    q=np.array([2-d*d,0,0])
    a=np.array([q[0]/2,r,0])
    b=a-q
    def side(c):
        p0=c-s
        v=p0/norm(p0)
        p0s=p0+rng.normal(size=(n,3))*(delta/6)
        p0s[0]=p0
        p0s[-1]=p0+.024*v
        p0s[-2]=p0-.019*v
        kin=((p0s+s)**2).sum(axis=1)-1
        if pol==2:
            J=block_diag(*[rotation(p,s)@frame(p) for p in p0s])
            V=.96*J.conj().T@np.kron(herm(n),np.eye(3))@J+.04*herm(n*pol)
        else:V=herm(n)
        T=np.diag(np.repeat(kin,pol))-delta*V
        return np.repeat(p0s,pol,axis=0),T,V
    P,X,V=side(a);Q,Y,W=side(b)
    A,B=2*(P+s)[:,:2].T;C,D=2*(Q+s)[:,:2].T
    h=A[:,None]*D-B[:,None]*C
    # Choose the two target energies on a common preimage so that
    # the tiny disk includes a crossing even at the smallest angle.
    ex=eigvalsh(X);ey=eigvalsh(Y)
    ex=ex[np.argmin(abs(ex))];ey=ey[np.argmin(abs(ey))]
    J=np.diag(h.ravel())
    X0=X-ex*np.eye(len(X));Y0=Y-ey*np.eye(len(Y))
    L=-np.kron(X0,np.diag(D))+np.kron(np.diag(B),Y0.T)
    R=-np.kron(np.diag(A),Y0.T)+np.kron(X0,np.diag(C))
    roots,S=eig(L,J)
    err=[];U=[];jac=[]
    def check(p,c,H,v,sh,target):
        f=np.diag(2*(p+s)@sh)
        e,Z=eigh(H+f)
        u=Z[:,np.argmin(abs(e-target))]
        lam=e[np.argmin(abs(e-target))]
        l=norm(p,axis=1)
        e0=p[0]/l[0]
        vec=p-l[:,None]*e0
        diag=1/(l+l[0]+2*s@e0)
        S=diag[:,None]*((lam-(sum(c**2)-1))*np.eye(len(p))+delta*v-f-np.diag(2*vec@s))
        assert norm((l-l[0])*u-S@u)<2.e-12
        assert norm(S,2)<.02*d
        return u
    for i,x in enumerate(roots):
        if abs(x.imag)>1.e-10 or abs(x.real)>10*delta:continue
        z=S[:,i]
        y=(np.vdot(z,R@z)/np.vdot(z,J@z)).real
        if np.hypot(x.real,y)>10*delta:continue
        sh=np.array([x.real,y,0.])
        u=check(P,a,X,V,sh,ex);v=check(Q,b,Y,W,sh,ey)
        err.append(norm((X0+np.diag(2*(P+s)@sh))@u)+norm((Y0+np.diag(2*(Q+s)@sh))@v))
        j=abs(u)**2@h@(abs(v)**2)
        jac.append(j)
        U.append(np.kron(u,v.conj())/np.sqrt(j))
    assert len(U) and min(jac)>2*d
    Z=np.array(U).T
    gram=norm(Z.conj().T@J@Z-np.eye(len(U)),2)
    assert gram<2.e-5 and max(err)<1.e-7
    assert norm(Z,2)**2*d<1
    # Test the distant radial labels at a weight larger than the trial width.
    t=20*delta**2
    rho=t/d
    E=np.eye(len(X))[:,-pol:]
    Atest=[]
    for _ in range(100):
        y=rng.uniform(-4*delta,4*delta,3)
        eps,U=eigh(X+np.diag(2*(P+s)@y))
        F=U[:,abs(eps)<=delta]
        G=F/np.sqrt(rho+abs(eps[abs(eps)<=delta]))
        ratio=norm(G.conj().T@E)**2*rho*.048**2/delta**2
        Atest.append(ratio)
    assert max(Atest)<256
    print('d %.7g pol %d full minimum/d %.5g roots %d local minimum/d %.6g Gram defect %.4g Bessel*d %.5g remote %.5g'%(
        d,pol,h.min()/d,len(Z.T),min(jac)/d,gram,norm(Z,2)**2*d,max(Atest)))
def geometry():
    for d in [.5,.19,.01,.0001]:
        u=rng.random(30000)
        q=2-(1+u)*d*d
        r=np.sqrt(1+d*d*1.e-7*rng.uniform(-1,1,len(q)))
        s=np.sqrt(1+d*d*1.e-7*rng.uniform(-1,1,len(q)))
        chord=((q*q-(r-s)**2)/(r*s))**.5
        det=4*r*s*chord*np.sqrt(1-.25*chord*chord)
        assert det.min()>2*d and chord.max()<2
        print('d %.4g smallest determinant/d %.6g'%(d,min(det/d)))
def balance():
    delta=10.**rng.uniform(-40,-8,50000)
    d=np.sqrt(delta)**rng.uniform(0,1,len(delta))*.5
    Z=rng.random(len(d))**5
    K=1/np.maximum(d,Z)
    m=1+Z/d
    t=delta**2*m*2000
    rho=t*K
    assert max(1/(d*K)/m)<=1+1.e-13
    assert max(K*Z**2/d/m)<=1+1.e-13
    assert max(delta**4*K*Z**2/(d*d*rho*t))<1.e-6
    # Include the last group of transfers below the cutoff.
    assert max(delta**3*delta*m*m/t**2)<1.e-6
    print('outer budget/dyadic loss test %.7g'%max((1/(d*K)+K*Z**2/d+K*Z**2*delta**2/(d*d*rho))/m))
if __name__=='__main__':
    for v in (1,2):
        for d in (.09,.008,.00035):
            poles(d,v)
    geometry();balance();print('PASS')
