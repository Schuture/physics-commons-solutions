"""J W1 diagnostics. Two click sites, arbitrary other dark sites.
Use a weighted number basis for the packet and the pair, so the singular
quadratic coefficient lambda/v is never powered without compensation.
"""
import numpy as np
from math import sqrt,log
from optics import cn,haar
from theory import Point

def packet(A,v,D):
    t=1-v
    T=t*abs(A)**2
    R=t*np.exp(-T)
    M=A/(1-R)
    u=v/t
    eta=A-M
    # rho_{i,j}/v^((i+j)/2) for a displaced thermal.
    rho=np.zeros((D+1,D+1),complex)
    s=np.sqrt(np.arange(1,D+1))
    rho[0,0]=t*np.exp(-t*v*abs(eta)**2)
    rho[0,1:]=rho[0,0]*np.cumprod(t*eta.conjugate()/s)
    for i in range(D):
        rho[i+1]=t*eta*rho[i]
        rho[i+1,1:]+=s*rho[i,:-1]
        rho[i+1]/=s[i]
    z=np.exp(-v*abs(M)**2/2)*np.r_[1.,np.cumprod(-M/s)]
    P=(rho-R*np.outer(z,z.conj()))/(1-R)
    # Undo the weighting only for bounded individual packet moments.
    g=np.power(sqrt(v),np.arange(D+1))
    r=P*np.outer(g,g)
    n=u*(1/(1-R)-T*R/(1-R)**2)
    a2=-v*A**2*R/(1-R)**2
    e=max(abs(np.trace(r)-1),abs(s@r.diagonal(-1)),
          abs(np.arange(D+1)@r.diagonal()-n),
          abs((s[:-1]*s[1:])@r.diagonal(-2)-a2))
    return M,P,R,e,np.linalg.eigvalsh(r).min()

def pair(K,b,D):
    # v^((i+j)/2) times the normalized number coefficients.
    W=np.zeros((D+1,D+1),complex)
    W[0,0]=1
    s=np.sqrt(np.arange(1,D+1))
    for i in range(D):
        W[0,i+1]=(b[1]*W[0,i]+(s[i-1]*K[1,1]*W[0,i-1] if i else 0.))/s[i]
    for i in range(D):
        W[i+1]=b[0]*W[i]
        W[i+1,1:]+=K[0,1]*s*W[i,:-1]
        if i: W[i+1]+=K[0,0]*s[i-1]*W[i-1]
        W[i+1]/=s[i]
    return W

def compare(K,A,v,ds):
    D=max(ds)
    M,Q,R,e,eig=map(np.array,zip(*(packet(x,v,D) for x in A)))
    y=K@M.conj()
    t=1-v
    b=y-v*M-t*A
    # A=0 on all dark sites. Keep their vacuum atoms in the coherent
    # integral. They contribute only one to the prefactor.
    G=(np.vdot(M,y)-v*np.vdot(M,M)-2*t*np.vdot(A,M)+t*np.vdot(A,A)).real
    prefactor=np.exp(G)*np.prod((1-R)/t)
    # Direct double inclusion and exclusion in the support subspaces.
    h=np.linalg.svd(K,compute_uv=False)
    direct=1+np.prod(1-h*h)**(-.5)-np.sum((1-abs(K.diagonal())**2)**(-.5))
    assert 0<direct
    V=pair(K,b,D)
    err=[]
    for d in ds:
        W=V[:d+1,:d+1].copy()
        W[np.add.outer(np.arange(d+1),np.arange(d+1))>d]=0.
        q=Q[:,:d+1,:d+1]
        approx=prefactor*np.vdot(W,q[0]@W@q[1].T)
        err.append(abs(approx/direct-1))
    return np.array([*err,e.max(),eig.min(),np.linalg.norm(b)])

def main():
    rng=np.random.default_rng(173935)
    ds=(4,12,32,80)
    print('Haar tests at nu=1. First two clicks, all other sites dark')
    print('m k trialTilt N meanRelativeError at D=4,12,32,80 maxRelativeError80 maxMomentError80 minEigenvalue80')
    for m in (50,100,200,400):
        for a,v in ((.1,.12),(.5,.4)):
            k=round(a*m)
            n=192
            trials=[]
            for it in range(n):
                # Only two rows of the Haar frame are required.
                Z=haar(rng,m,2)[:k,:].conj().T
                K=(Z@Z.T)/sqrt(2)
                A=.35*cn(rng,2)
                trials.append(compare(K,A,v,ds))
            E=np.array(trials)
            print(m,k,v,n,*('%.6g'%e for e in [*E[:,:4].mean(axis=0),E[:,3].max(),E[:,4].max(),E[:,5].min()]),flush=True)
    a=Point(.5,1.).field()['a']
    lam=1/sqrt(2)
    A0=sqrt(log((1-a)**2/(1-lam))/(1-a))
    # Two real active input clicks for U=I, m=4, k=2.
    E=compare(np.eye(2)*lam,np.array([A0,A0]),a,ds)
    print('Nonzero two-click degenerate frame with U=I at m=4,k=2. v and A_i',a,A0)
    print('Relative errors at 4,12,32,80, moment error, min eigenvalue and b norm')
    print(*('%.7g'%v for v in E))
if __name__=='__main__': main()
