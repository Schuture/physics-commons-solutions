"""Resolvent comparison, approximate invariant support, localized spectral count
and two angular derivatives for Maxwell with one orthogonal plane."""
from slabs_frame import np,eigh,op,norm,frame,block_diag
from numpy.linalg import svd
from scipy.integrate import quad
rng=np.random.default_rng(878754)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (a+a.conj().T)/op(a+a.conj().T)
def resolvent():
    ratios=[]
    for _ in range(180):
        n=12
        D=herm(n)
        e,U=eigh(D)
        t=10**rng.uniform(-5,-1)
        V=herm(n)*10**rng.uniform(-5,.1)
        B=herm(n)[:,:2]
        V+=B@B.conj().T*rng.choice([0.,1.])
        R=(U/np.sqrt(abs(e)+t))@U.conj().T
        v=sum(np.minimum(svd(R@V@R,compute_uv=False)**2,1))
        G=t*np.linalg.inv(D-1j*t*np.eye(n))
        F=t*np.linalg.inv(D+V-1j*t*np.eye(n))
        H=D+V
        assert op(H@F@F)<=t*op(F)+1.e-11
        val=norm(G-F)**2/v
        ratios.append(val)
        assert norm(G@G-F@F)<=2*norm(G-F)+1.e-10
    print('n controlled resolvent error max ratio',max(ratios))
    assert max(ratios)<128
def local(delta):
    # physical labels; outside contains both near-shell and far-shell labels.
    u=np.array([[.51,.26],[.79,.15],[-.81,.33],[.67,-.32],[.18,.3],[1.22,-.04]])
    z=np.array([.18,.415,.539,.59,.59+1.e-10,.7,-.628,.89,-1.1])
    n=len(z);m=len(u)
    F=block_diag(*(frame(v,s) for v in u for s in z))
    V=F.T@np.kron(np.kron(herm(m),np.eye(n))+np.kron(np.eye(m),herm(n)),np.eye(3))@F
    d=np.repeat((np.sum(u*u,axis=1)[:,None]+z*z-1).ravel(),2)
    q=np.tile(z,m).repeat(2)
    a=np.repeat(np.linalg.norm(u,axis=1),2*n)
    keep=(abs(q)>.4)&(abs(q)<.8)&(a>=.5)&(a<=1.1)
    I=np.eye(len(d))[:,keep]
    L=np.diag(d)
    H=L-delta*V
    T=I.T@H@I
    fun=lambda x:np.maximum(1-((x-.36)/.09)**2,0.)**4
    w=fun(q*q)
    mask=np.abs(d[:,None]-d)>1.e-14
    J=((w[:,None]-w)/np.where(mask,d[:,None]-d,1.))*V*mask
    X=np.diag(w)-delta*J
    err=op(H@X-X@H)
    B=V@I; B[keep]=0.
    ext=np.diag(delta*w/np.where(abs(d)>.15,d,1.))@B
    assert norm(np.diag(d)@ext-delta*np.diag(w)@B)<1.e-12
    gap=op(H@(X@I+ext)-X@I@T)
    print('delta',delta,'correction %.4g comm/delta^2 %.4g exterior/delta^2 %.4g'%(op(J),err/delta**2,gap/delta**2))
    assert max(err,gap)<200*delta**2
def strips():
    # Check divided differences across a close pair of signs, and the integrated strip cancelation.
    for q in [1.e-10,1.e-4,.01,.05,.55]:
        p=np.linspace(0,q,101)
        b=3.e-7
        a=2*p+b*(p<=b)
        c=2*(q-p)+b*((q-p)<=b)
        assert min(a+c)>=.5*(q+b)
        print('transfer',q,'integrated cost',np.trapezoid(1/(a+c),p))
    for s in [.0001,.003]:
        n=9;z=.6+rng.uniform(-s,s,n)
        A=herm(n)
        def E(v):return eigh(np.diag((z+v)**2)-1.e-4*A)[0]
        step=1.e-7
        dy=(E(s+step)-E(s))/step
        assert min(dy)>1 and max(dy)<2
        # At each effective axial energy the planar matrix has nearly unit slope
        u=np.array([[.8,.001],[.78,.161],[.55,.57],[.23,.755]])
        def H(b):
            R=block_diag(*(frame(v,np.sqrt(b)) for v in u))
            return np.diag((np.sum(u*u,axis=1)+b-1).repeat(2))-s*R.T@np.kron(A[:4,:4],np.eye(3))@R
        e1=eigh(H(.36))[0]
        vv=(eigh(H(.36+step))[0]-e1)/step
        assert min(vv)>.99 and max(vv)<1.01
        print('beta variation %.5g axial %.5g to %.5g planar %.5g to %.5g'%(s,dy.min(),dy.max(),vv.min(),vv.max()))
        a=.01
        lower=sum((eigh(H(.36-a))[0]<-1.e-5)&(eigh(H(.36+a))[0]>1.e-5))
        assert lower>0
        assert lower>=sum(abs(np.sum(u*u,axis=1)-.64)<.004)*2
if __name__=='__main__':
    resolvent()
    for d in [.01,.001,.0001]:local(d)
    strips()
    print('PASS')
