"""Local count from short correction paths, two weight comparisons and projective cap geometry."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm,eigh,svd
from scipy.linalg import null_space
rng=np.random.default_rng(448184)
def herm(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    x=x+x.conj().T
    return x/norm(x,2)
def count_test(d,bad):
    Y=np.log(2/d)
    m=int(np.ceil(4*Y))
    t=2*d*d
    r=10
    n=r*(m+6)
    E=rng.uniform(-.93,.93,size=n)
    E[:r]=rng.uniform(-t/4,t/4,r)
    E[r::r]=.99*t
    T=np.sqrt(abs(E)+t)
    R=1/T
    inside=r*(m+2)
    X=herm(n)
    groups=np.arange(n)//r
    X[abs(groups[:,None]-groups[None,:])>1]=0
    X*=.055/norm(X,2)
    X[inside:,inside:]+=1.e4*herm(n-inside)
    X[inside:,inside:][abs(groups[inside:,None]-groups[None,inside:])>1]=0
    if bad:X[0,0]+=.15
    D=np.diag(E)
    H=D+T[:,None]*X*T[None,:]
    B=X[:inside,:inside]
    w,u=eigh(B)
    P=u[:,abs(w)>1./16].conj().T
    assert len(P)<=256*np.minimum(1,w*w).sum()
    C=np.eye(n,dtype=complex)[:,:r]
    z=np.where(abs(E)>=t,T**2/E,0.)
    f=C
    F=[f.copy()]
    mat=[]
    for j in range(m+1):
        assert norm(f[(j+1)*r:])<1.e-13
        mat.append(P@f[:inside])
        f=-z[:,None]*(X@f)
        F.append(f)
    Q=null_space(np.vstack(mat),rcond=1.e-12)
    if Q.shape[1]==0:
        print('m',m,'rank',len(P),'all starting dimensions constrained')
        return
    v=Q[:,0]
    f=np.stack([A@v for A in F])
    u=R*np.sum(f[:-1],axis=0)
    defect=D@(R*f[0])+T*((abs(E)<t)*(X@np.sum(f[:-2],axis=0))+X@f[-2])
    np.testing.assert_allclose(H@u,defect,atol=1.e-10)
    assert norm(u)>=np.sqrt(.75/t)
    assert norm(H@u)<np.sqrt(t)
    assert min(abs(eigh(H)[0]))<4*t
    print('m',m,'rank',len(P),'unused',Q.shape[1],'residual/sqrt(t) %.5g'%(norm(H@u)/np.sqrt(t)))
def rev(d):
    n=70
    Y=np.log(2/d)
    t=d**2
    f=np.sign(rng.normal(size=n))*np.exp(rng.uniform(np.log(t),-1,n))
    T=abs(f)+t
    S=np.sqrt(T)
    R=1/S
    def g(H):
        e,u=eigh(H)
        G=(u*(abs(e)+t)**-.5)@u.conj().T
        A=(u*np.sqrt(abs(e)+t))@u.conj().T
        W=(u*((abs(e)+t)/(e+1j*t)))@u.conj().T
        return G,A,W
    for r in [0,1,7]:
        v=np.linalg.qr(rng.normal(size=(n,r)))[0]
        M=herm(n)*.10+2.*(v@v.T)
        H=np.diag(f)+S[:,None]*M*S[None,:]
        G,A,W=g(H)
        Z=G*S
        assert norm(W,2)<1.415
        B=W@Z@(np.diag((f+1j*t)/T)+M)
        err=norm(A*R-B)/norm(A*R)
        assert err<1.e-8
        c=np.count_nonzero(svd(Z,compute_uv=False)>16*np.sqrt(Y))
        nbad=np.count_nonzero(svd(M,compute_uv=False)>1./8)
        back=np.count_nonzero(svd(B,compute_uv=False)>40*np.sqrt(Y))
        assert back<=c+nbad
        print('d',d,'r',r,'rev identity %.5g norms %.7g %.7g'%(err,norm(Z,2),norm(B,2)))
def caps():
    def dist(p,q):
        return np.minimum(norm(p-q,axis=-1),norm(p+q,axis=-1))
    def unit(p):return p/norm(p,axis=-1)[:,None]
    n=20000
    e=np.array([1.,0.,0.])
    alpha=.009
    for Y in [10,100,1000]:
        m=int(np.ceil(4*Y))
        beta=alpha/(1.e4*Y)
        assert alpha/2+(m+2)*(beta+beta**3)<alpha
        # Enlarged shell for incidence and angular estimates
        b=beta/5
        p=unit(e+rng.normal(size=(n,3))*alpha*.2)*np.sqrt(1+rng.uniform(-b,b,n))[:,None]
        p1=unit(p+rng.normal(size=(n,3))*beta/6)*np.sqrt(1+rng.uniform(-b,b,n))[:,None]
        for sign in [-1,1]:
            q=p-sign*p1
            Q=norm(q,axis=1)
            if sign==1:
                use=Q<=beta/4
                assert np.max(dist(unit(p)[use],unit(sign*p1)[use]))<beta
            else:
                # q close to 2 implies |p+p'| small
                rad=np.sqrt(np.abs(2-Q)+b)
                assert np.max(norm(p-p1,axis=1)/rad)<4.
                assert np.max(dist(unit(p),unit(q))/rad)<6.
            assert np.all(abs(Q**2-2*abs(q@e))<10*alpha*Q+4*b)
        print('caps m',m,'buffer fraction %.7g'%((m+2)*beta/alpha))
if __name__=='__main__':
    for d in [.025,.002]:
        count_test(d,False);count_test(d,True);rev(d)
    caps()
    print('PASS')
