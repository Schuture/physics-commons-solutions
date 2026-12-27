"""Tests of conditional moment estimates, transfer of near eigenstates, local controls."""
import numpy as np
from scipy.linalg import eigh
from test_pair import one,pair
from test_chain import norm
from test_transport import forward

def local():
    x=np.array([.3,.5,-.6,.7,.2,-.15,.52,-.3])
    eps=.02; I=[4,1]; K=one(x,eps)
    E,U=eigh(K)
    a=I[0]; q=np.arange(len(x))!=a; B=K[a,q]
    e=np.argmax(abs(U[a])); u=U[:,e]/U[a,e]
    G=np.linalg.inv(E[e]*np.eye(len(B))-K[np.ix_(q,q)])
    assert np.linalg.norm(G@B-u[q])<1.e-12
    D=np.diag(np.isin(np.arange(len(x)),I).astype(float))
    for dt in [.0001,.001,.003]:
        F,V=eigh(K+dt*D)
        i=np.argmax(abs(V[a]))
        assert abs((F[i]-E[e])*(U[:,e]@V[:,i])-dt*(U[:,e]@D@V[:,i]))<1.e-12
        assert abs((F[i]-E[e])/dt-U[:,e]@D@U[:,e])<.1*dt
        v=V[:,i]/V[a,i]
        assert np.linalg.norm((u-v)[q]-G@(((F[i]-E[e])*np.eye(len(B))-dt*D[np.ix_(q,q)])@v[q]))<1.e-10
    # Integrate in center field. Projection weight transforms to unweighted dE.
    z=np.linspace(-1,1,10001)
    H=np.repeat(K[None,:,:],len(z),axis=0); H[:,a,a]+=z-x[a]
    X,V=np.linalg.eigh(H)
    from scipy.integrate import trapezoid
    wt=V[:,a,:]**2
    for beta in [1.,2.,4.]:
        avg=trapezoid(np.sum(wt*np.exp(-beta*X**2),axis=1),z)*.5
        assert avg<=np.sqrt(np.pi/beta)/2.+1.e-8
    # Green moment recursion, including a fixed unintegrated far endpoint.
    r=.3
    for j in [1,2,3]:
        W=np.linalg.inv(.03*np.eye(len(x))-H)
        mg=trapezoid(abs(W[:,a,j])**r,z)*.5
        col=np.linalg.inv(.03*np.eye(len(B))-K[np.ix_(q,q)])@B
        assert mg<=abs(col[j])**r/(1-r)+1.e-8
    print("rank-one density, weighted resolvent identity and secants passed")

def transfer():
    rng=np.random.default_rng(8280)
    n=17; r=3; x=rng.uniform(-1.,1.,n)
    eps=.034
    K=one(x,eps); H,W,b,P=pair(K,eps)
    L=one(x[r:-r],eps); A,U,c,p=pair(L,eps)
    idx=[b.index((i+r,j+r)) for i,j in c]
    proj=np.eye(len(H))[:,idx]
    d=H@proj-proj@A
    y=np.array([i for i,(a,j) in enumerate(c) if a==0 or j==len(L)-1])
    g=np.ones(len(A)); g[y]=0
    assert norm(d*g[None,:])<1.e-10
    s0=c.index((5,8)); s1=idx[s0]
    E,V=eigh(H); e,u=eigh(A)
    ef=np.argmax(abs(u[s0]))
    m=np.min(abs(e[ef]-np.delete(e,ef)))
    eta=m*.1
    fwt=(abs(E-e[ef])<=eta)
    wt=np.sum(V[s1,fwt]**2)
    assert wt>.8
    avg=np.sinc((E-e[ef])*50/np.pi)**2
    assert avg@(V[s1]**2)<=wt+4/(100*eta)**2+1.e-13
    tail=np.zeros(len(H),dtype=bool)
    tail[[j for j,s in enumerate(b) if s[0]<=r or s[1]>=n-1-r]]=True
    exterior=np.sum(np.linalg.norm(V[tail,:],axis=0)*abs(V[s1]))
    def big(t): return V@(np.exp(1j*t*E)*V[s1])
    def little(t): return u@(np.exp(1j*t*e)*u[s0])
    for t in [5.,10.,120.]:
        assert np.linalg.norm(big(t)[idx]-little(t))<=t*norm(d)*exterior+1.e-10
        z=V@(np.exp(1j*t*E)*V[s1]*fwt)
        l=z[idx]
        resid=np.linalg.norm((A-e[ef]*np.eye(len(A)))@l)
        assert resid<=eta+norm(d)*exterior+1.e-10
        assert np.linalg.norm(l-(l@u[:,ef])*u[:,ef])<=resid/m+1.e-10
    # Quasimode in enlarged box, and interlacing from the deleted row.
    K0=H[np.ix_(np.arange(len(H))!=s1,np.arange(len(H))!=s1)]
    gap=np.min(abs(np.linalg.eigvalsh(K0)-e[ef]))
    assert np.sum(abs(E-e[ef])<gap-1.e-10)<=1
    err=np.linalg.norm(H@proj@u[:,ef]-e[ef]*proj@u[:,ef])
    assert min(abs(E-e[ef]))<=err+1.e-10
    print("openization residual, time comparison, band, gap and interlacing passed, band mass %.8f"%wt)

def cyclic():
    r=5
    h=np.array([.3,-.23,.84,-.12,.25])
    H=one(h,.2)
    i=0; e,U=eigh(H)
    assert np.min(abs(U[i]))>1.e-7
    times=np.arange(r)*3.5
    cols=U@(np.exp(1j*e[:,None]*times)*U[i,:,None])
    op=np.array([np.outer(v,v.conj()) for v in cols.T])
    for a in range(r):
        w=op[a].copy()
        for b in range(a+1,r):
            z=np.vdot(cols[:,b-1],cols[:,b])
            assert abs(z)>.4
            w=w@op[b]/z
            assert norm(w-np.outer(cols[:,a],cols[:,b].conj()))<1.e-10
    target=np.zeros((r,r)); target[3,4]=target[4,3]=1.
    inv=np.linalg.inv(cols); coeff=inv@target@inv.conj().T
    assert norm(cols@coeff@cols.conj().T-target)<1.e-6
    print("rank-one translate products and cyclic control passed")

if __name__=='__main__':
    local()
    transfer()
    cyclic()
