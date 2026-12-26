"""Transverse tangency weights with two projected axial resolvents."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.linalg import norm
rng=np.random.default_rng(52717)
def star(x):return x.swapaxes(-1,-2).conj()
def hs(x):return np.sum(abs(x)**2)
def sample(m,g,q,d,u,K):
    x=d*d*np.linspace(-.8,.09,m)
    h=x[1]-x[0]
    n=len(g)
    E,U=np.linalg.eigh(np.diag(g)+q)
    S=(abs(x[:,None]+E[None,:])<=u)
    cov=(U*S[:,None,:])@star(U)
    D=abs(x[:,None]+g[None,:])
    val,P=np.linalg.eigh(cov@(D[:,:,None]*cov))
    G=cov@((P*(val<=K*u)[:,None,:])@star(P))
    assert np.max(abs(G@G-G))<1.e-10
    layers=[]
    for L in 2.**np.arange(0,9)*u:
        mask=(D<=L)&((D>.5*L)|(L==u))
        B=G*mask[:,None,:]
        Z=star(B)@B
        ratio=np.max(np.linalg.eigvalsh(Z))*L/(K*u)
        assert ratio<2.0001
        assert norm(Z.sum(axis=0)*h,2)<80*u
        layers.append((L,Z))
    return x,h,layers
def test(K,delta,d,m=503):
    # Decompose a transfer at the free double root, with strongly mixed axial vectors.
    n=8
    a=np.linspace(.22,.71,n)*d
    g1=a*a
    g2=(d-a)**2
    def v():
        A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));A+=star(A)
        return delta*(A/norm(A,2)-np.eye(n)*.15)
    u=.007*d*d
    x,h,layers=sample(m,g1,v(),d,u,K)
    y,h2,layers2=sample(m+16,g2,v(),d,u*.75,K)
    Q=np.sqrt(4-d*d)
    M=np.diag(rng.normal(size=n)+1j*rng.normal(size=n))+.09*v()/delta
    def phi(a,b):
        return Q**2*((2+a+b)/2-Q**2/4)-(a-b)**2/4
    W=phi(x[:,None],y[None,:])
    # Potentials singular along Phi=0. For each b cell integrate analytically
    # using Phi linearized there, keeping the exact roots for each a.
    def root(a):
        return a+Q*Q-2*Q*np.sqrt(1+a)
    root0=root(x)[:,None]
    W=(y[None,:]-root0)*(Q*np.sqrt(1+x[:,None])-(y[None,:]-root0)/4)
    assert (abs(W-phi(x[:,None],y[None,:]))<2.e-14).all()
    def weights(H):
        cut=H
        v0=np.maximum(0.,y[None,:]-root0-h2/2)
        v1=np.maximum(0.,y[None,:]-root0+h2/2)
        z=Q*np.sqrt(1+x[:,None])-(y[None,:]-root0)/4
        return (np.sqrt(np.minimum(v1,cut/z))-np.sqrt(np.minimum(v0,cut/z)))*2/(np.sqrt(z)*h2)
    Psi=phi(-g1[:,None],-g2[None,:])
    maxr=np.zeros(5)
    for L,A in layers[:6]:
        C=(star(M)@A@M).reshape(m,n*n)
        for J,B in layers2[:6]:
            if J<L:continue
            value=(C@B.transpose(0,2,1).reshape(len(y),n*n).T).real
            r=hs(M)
            l2=u*u*.75
            part=weights(J/K)
            full=weights(10.)
            case0=part.sum(axis=1).max()*h2/np.sqrt(J/K)
            raw=np.sum(value)*h*h2/l2/r
            small=np.sum(value*part)*h*h2*np.sqrt(J/K)/l2/r
            big=np.sum(value*(full-part))*h*h2*np.sqrt(J/K)/l2/r
            factor=hs(M*(abs(Psi)<=32*J))
            assert hs(M*(abs(Psi)>32*J))<r+1.e-14
            close=abs(Psi)<=32*J
            if np.any(~close):
                far=M*(~close)
                farval=((star(far)@A@far).reshape(m,n*n)@B.transpose(0,2,1).reshape(len(y),n*n).T).real
                assert np.sum(farval*part)*h*h2<1.e-6*l2*r
            total=np.sum(value*full)*h*h2/(l2*np.sum(abs(M)**2/np.sqrt(abs(Psi)+J))*np.sqrt(K))
            maxr=np.maximum(maxr,[case0,raw,small,big,total])
            assert maxr.max()<70.
    print('K',K,'Q %.9f'%Q,'max column density, rectangular count, small, large, total ratios',np.round(maxr,6))
def cross():
    # A slow axial potential assisted by nonresonant lifts. Verify the
    # excluded-energy tail and the two branches of the count optimization.
    mx=0
    for k in range(1000):
        d=10**rng.uniform(-4,-1.4)
        delta=d*d*10**rng.uniform(-9,-4)
        p=rng.uniform(.01,1.)
        r=delta**2*max(p**2/d**2,1.)**(2/3)
        if p>=d:
            rel=(r*d+delta**3*p**2/(d*np.sqrt(r)))/(2*delta**2*p**(4/3)/d**(1/3))
            assert abs(rel-1)<2.e-13
        K=(p*p*d)**(-2/3)
        rel=(1/(d*K)+p**2*np.sqrt(K))/(2*p**(4/3)/d**(1/3))
        mx=max(mx,abs(rel-1))
        assert abs(rel-1)<2.e-13
        D=d*rng.uniform(1,1.001)
        Q=np.sqrt(4-D*D)
        F=d*d*rng.uniform(-.00001,.01)
        E=d*d*rng.uniform(.475,.53)
        z=(rng.choice([-1.,1.])*rng.uniform(.996,1.003)*d)
        assert np.sqrt(max(F,0))+.79*d<abs(z)
        assert (abs(z)-np.sqrt(max(F,0)))**2-E>.15*d*d
    print('threshold optimization max relative error %.5g'%mx)
if __name__=='__main__':
    for K in [1.,4.,14.,120.]:
        test(K,.025*.038**2,.038)
    cross()
    print('PASS')
