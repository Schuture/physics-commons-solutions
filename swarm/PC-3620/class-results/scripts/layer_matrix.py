"""Compressed scalar and electromagnetic forms with an exactly treated layered part."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from itertools import product
from scipy.linalg import eigh, eigvalsh, block_diag

def op(A):return np.linalg.norm(A,2)
def invroot(A):
    a,v=eigh(A)
    return (v*a**(-.5))@v.conj().T

def geom(q):
    size=np.linalg.norm(q[:2])
    a=q[:2]/size if size!=0 else np.array([1.,0.])
    i=np.r_[a,0.]
    j=np.array([-a[1],a[0],0.])
    jj=np.column_stack([j,q[2]*i-np.array([0,0,size])])
    return jj,np.eye(3)-np.outer(j,j)

def one(d,base,seed):
    rng=np.random.default_rng(seed)
    v=np.array(list(product(range(-4,5),range(-4,5),range(-7,8))))
    k=rng.uniform(-.3,.3,3)
    xi=v@base+k
    take=(abs(xi[:,2])<=2)&(np.linalg.norm(xi[:,:2],axis=1)<=2)
    ix,p=v[take],xi[take]
    L=len(ix)
    unit=np.eye(L)
    def U(j):
        # 0.4 + 0.1 * (2 indicator_[0,.4] - 1)
        return .3*(j==0)+.08*np.exp(-.4j*np.pi*j)*np.sinc(.4*j)
    freqs=np.array([[1,0,0],[0,1,1],[2,-1,2],[1,1,-1],[2,0,0],[0,1,0]])
    c=.017*np.exp(1j*rng.uniform(0,6.28,len(freqs)))
    def parts(a,b):
        dif=a[:,None,:]-b[None,:,:]
        U0=np.all(dif[:,:,:2]==0,axis=2)*U(dif[:,:,2])
        W0=sum(np.all(dif==j,axis=2)*z+np.all(dif==-j,axis=2)*z.conjugate() for j,z in zip(freqs,c))
        return U0,W0
    u,w=parts(ix,ix)
    V=u+w
    assert np.max(eigvalsh(V))<=1 and np.min(eigvalsh(V))>=0
    U3=np.kron(u,np.eye(3))
    V3=np.kron(V,np.eye(3))
    W3=np.kron(w,np.eye(3))
    s=p[:,2]
    vec=np.diag(s)
    Hs=vec@vec-d*u
    G=invroot(unit-d*u)
    Hm=unit+G@(vec@vec-unit-d*vec@u@vec)@G
    assert op(G-unit)<=d
    dif=max(op(Hs-vec@vec),op(Hm-vec@vec))/d
    assert dif<=16
    J0,pm0=zip(*(geom(q) for q in p))
    J=block_diag(*J0)
    pm=block_diag(*pm0)
    M0=block_diag(*[(q@q-1)*np.eye(3)-np.outer(q,q) for q in p])
    S=np.diag(np.repeat((p**2).sum(axis=1)-1,2))
    M=M0-d*V3
    K=S-d*(J.T@V3@J)
    B=np.kron(unit,np.diag([1.,0]))+np.kron(G,np.diag([0.,1.]))
    A=S+np.kron(Hs-vec@vec,np.diag([1.,0]))+np.kron(Hm-vec@vec,np.diag([0.,1.]))
    K0=A-d*(J.T@W3@J)
    GQ=B@K@B
    assert op(M0@J-J@S)<1.e-12
    assert op(J@J.T-np.eye(3*L)-pm@M0)<1.e-12
    assert op(A-B@(S-d*(J.T@U3@J))@B)<1.e-12
    err=op(K0-GQ)/d**2
    assert err<48
    vals,vecs=eigh(K0)
    iv=np.argmin(abs(vals))
    y=B@vecs[:,iv]
    a=J@y-d*pm@V3@J@y
    trialerr=np.linalg.norm(M@a-J@K@y-d**2*V3@pm@V3@J@y)
    assert trialerr<1.e-12
    t=.03124
    if abs(vals[iv])<t:
        assert np.linalg.norm(K@y)<=2*(t+50*d*d)*np.linalg.norm(y)
        assert np.linalg.norm(a)>=.75*np.linalg.norm(y)
    # Few far modes, to test the eliminated equations exactly in a finite model
    out=v[~take][:20]
    po=out@base+k
    near=np.concatenate((ix,out))
    Uall,Wall=parts(near,near)
    Vall=np.kron(Uall+Wall,np.eye(3))
    Mf=block_diag(*[(q@q-1)*np.eye(3)-np.outer(q,q) for q in po])
    assert op(np.linalg.inv(Mf))<=1+1.e-12
    vb=d*np.linalg.solve(Mf,Vall[3*L:,:3*L]@a)
    z=np.r_[a,vb]
    res=(block_diag(M0,Mf)-d*Vall)@z
    assert np.linalg.norm(vb)<=d*np.linalg.norm(a)
    assert np.linalg.norm(res-np.r_[M@a,np.zeros_like(vb)]+d*Vall[:,3*L:]@vb)<1.e-12
    assert np.linalg.norm(res)<=np.linalg.norm(M@a)+d*d*np.linalg.norm(a)
    for typ,Ai,Wi in [('M',A,-d*J.T@W3@J),('S',np.diag((p**2).sum(axis=1)-1)-d*u,-d*w)]:
        e,F=eigh(Ai)
        r=np.sqrt(1/(abs(e)+t))
        X=(F.conj().T@Wi@F)*r[:,None]*r[None,:]
        nA=sum(abs(e)<t/3)
        nB=sum(abs(eigvalsh(Ai+Wi))<t)
        rank=sum(abs(eigvalsh(X))>.5)
        assert nB>=nA-2*rank and rank<=4*np.linalg.norm(X)**2+1.e-14
        if typ=='M':counts=nA,nB
    return np.array([L,dif,err,trialerr,counts[0],counts[1],abs(vals[iv]),np.linalg.norm(res)/np.linalg.norm(z)])

def proj(delta,Q,rng,size=7):
    x,y=[np.diag(rng.uniform(-2,2,size)**2) for _ in range(2)]
    def perturb(T):
        H=rng.normal(size=T.shape)+1j*rng.normal(size=T.shape)
        return T+delta*12*(H+H.conj().T)/op(H+H.conj().T)
    X,Y=perturb(x),perturb(y)
    def lifted(A,B):
        E=np.kron(A,np.eye(size))
        F=np.kron(np.eye(size),B.T)
        D=E-F
        I=np.eye(len(E))
        Phi=Q**2*(I-(E+F)/2)-Q**4/4*I-D@D/4
        return D,Phi
    D0,P0=map(lambda M:M.diagonal(),lifted(x,y))
    D,P=lifted(X,Y)
    e,F=eigh(P)
    ee=abs(e)
    b=delta*(Q+delta)
    rat=np.zeros(3)
    for s in [b,max(b,ee.min()*1.01),max(b,ee.min()*10),max(b,np.median(ee)),300]:
        f=F[:,ee<=s]
        if f.shape[1]==0: continue
        h=np.sqrt(Q*Q+s)
        WW=h/np.sqrt(h*h+D0**2)
        rat=np.maximum(rat,[op(D@f)/(3*h),op((WW*P0)[:,None]*f)/(129*s),
                            op((np.sqrt((s+abs(P0))/s))[:,None]*f)**2/3.2e5])
    return rat

def inertia():
    rng=np.random.default_rng(8514)
    tight=nontrivial=0
    for j in range(1500):
        n=rng.integers(4,36)
        a=rng.uniform(-1,1,n)**3
        t=rng.uniform(.001,.4)
        B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        B=(B+B.conj().T)*10**rng.uniform(-4,-.75)
        r=(abs(a)+t)**(-.5)
        R=B*r[:,None]*r[None,:]
        nb=sum(abs(eigvalsh(B+np.diag(a)))<t)
        na=sum(abs(a)<t/3)
        rk=sum(abs(eigvalsh(R))>.5)
        assert nb>=na-2*rk and rk<=4*np.linalg.norm(R)**2
        tight+=int(nb==na-2*rk)
        nontrivial+=int(nb<na)
    print('random Hermitian comparisons: 1500, zero slack',tight,'cases with smaller final rank',nontrivial)

def main():
    np.set_printoptions(precision=5)
    inertia()
    d=.00071
    mat=np.array([[1.22,.21,.15],[.31,1.1,.34],[0.,0.,.78]])
    trials=np.stack([one(d,mat,seed) for seed in range(1,25)])
    print('oblique fibres, 24 trials. columns: scalar dimension, ratios to delta or delta^2, lift error,')
    print('compressed shell counts before and after, minimal EM residual, full trial residual')
    print('   max',trials.max(axis=0))
    print('   min',trials.min(axis=0))
    print('   trial with smallest |e|',trials[np.argmin(trials[:,6])])
    rng=np.random.default_rng(498)
    ratios=np.max([proj(delta,Q,rng) for Q in (1.e-6,.01,.5,1,1.99,2,2.01,2.5,4)
                    for delta in (.0009,.00005,1.e-7) for _ in range(4)],axis=0)
    print('two-variable spectral comparison, max ratios to the three projected bounds',ratios)
    assert max(ratios)<1
    print('PASS')
if __name__=='__main__':main()
