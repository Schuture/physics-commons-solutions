"""Numerical tests of the pencil reduction and inverse estimates."""
import numpy as np
from scipy.linalg import block_diag,eigvalsh
from numpy.linalg import norm,inv
rng=np.random.default_rng(8574)
def minabs(A):return np.min(abs(eigvalsh(A)))
def sample(n,delta,zero=False):
    e=delta/(2+delta)
    a=1+delta/2
    p=rng.normal(size=(n,2))
    p[0]=(1,0)
    if zero:p[1]=(0,0)
    Jp=np.sum(p*p,axis=1)
    S=np.vstack([np.diag(u) for u in p.T])
    M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    V=np.linalg.qr(M)[0]
    dens=rng.uniform(-1,1,n)
    rho=(V*(1+e*dens))@V.conj().T
    W=(V*(1+e*dens)**(-.5))@V.conj().T
    rho2=block_diag(rho,rho)
    W2=block_diag(W,W)
    T=W2@S
    assert norm(T@T.conj().T-W2@S@S.conj().T@W2)<1e-11
    lam=eigvalsh(T.conj().T@T)
    assert np.max(abs(lam-eigvalsh(T@T.conj().T)[-n:]))<2e-12
    ratios=[]
    h=.02
    for A,r,w in [(np.diag(Jp),rho,W),(S@S.T,rho2,W2)]:
        I=np.eye(len(A))
        H=A-r
        g=minabs(H)
        dist=minabs(w@A@w-I)
        assert g<=e+1e-12 and dist<=e/(1-e)+1e-12
        assert (1-e)*dist-1e-12<=g<=(1+e)*dist+1e-12
        B=I+(A-I)@(A-I)/(2*e)**2
        t,U=np.linalg.eigh(B)
        F=(U*t**(-.5))@U.T
        if g>1e-10:
            assert np.min(np.linalg.svd(F@H,compute_uv=False))>=g/np.sqrt(2)-1e-9
        ratios.append(g/dist)
    unit=p/np.sqrt(np.maximum(1e-18,Jp[:,None]))
    if zero:unit[1]=(0,1)
    L=np.vstack([np.diag(u) for u in unit.T])
    R=np.vstack([-np.diag(unit[:,1]),np.diag(unit[:,0])])
    U=np.hstack((L,R))
    assert norm(U.T@U-np.eye(2*n))<1e-12
    Q=(np.eye(n)-rho)/h**2
    E=U.T@((S@S.T-rho2)/h**2)@U
    d=(Jp-1)/h**2
    C=np.diag(d)+Q*(unit@unit.T)
    assert norm(C-E[:n,:n])<1e-9
    J=1+abs(d)
    M=C/np.sqrt(np.outer(J,J))
    assert minabs(C)>=minabs(M)-1e-10
    W=np.diag(1/np.sqrt(J))
    assert norm(W@(Q*(unit@unit.T))@W,2)<=norm(W@Q@W,2)+1e-12
    B,D=E[:n,n:],E[n:,n:]
    G=inv(D)
    corr=B@G@B.conj().T
    assert norm(corr,2)<=h*h*norm(Q,2)**2/(1-e)+1e-12
    assert norm(B@G,2)<=e/(1-e)+1e-12
    L0=np.eye(2*n,dtype=complex)
    L0[:n,n:]=-B@G
    assert norm(L0@E@L0.conj().T-block_diag(C-corr,D))<1e-9
    assert minabs(E)>=min(minabs(C-corr),minabs(D))/4-1e-12
    return ratios
def constants():
    for ell in [1.,15.,5000.,1e8,1.5e8,2e8,1e10]:
        ln0=max(1e8,2*(np.log(1e8)+ell)/3)
        assert np.log(2e6*np.pi**2)+ell-1.5*ln0<=np.log(.4)
        assert np.log(8e13)-ln0<np.log(1e-8)
        assert np.log(1e-6*np.pi**2/4)-2*ln0>=-3e8-4*ell/3
    for delta in np.geomspace(1e-5,.5,50):
        a=1+delta/2
        e=delta/(2+delta)
        assert abs(e/(1-e)-delta/2)<1e-14
        for w in np.linspace(delta/100,delta,10):
            for y in np.linspace(-w/2,w/2,10):
                mid=(1+y)**-1/a
                assert 1/a**2-1e-14<=mid<=1/(a*(1-delta/2))+1e-14
                lower=mid*(1-w/2)
                upper=mid*(1+w/2)
                z=min(1-a*lower,a*upper-1)
                assert 2*z<=w+1e-14
    print('all parameter and width inequalities passed')
if __name__=='__main__':
    v=np.array([sample(n,d,k) for n in (5,13,22) for d in (.01,.15,.5) for k in (True,False) for _ in range(10)])
    print('pencils',len(v),'x 2. Distance ratio ranges',v.min(axis=0),v.max(axis=0))
    constants()
