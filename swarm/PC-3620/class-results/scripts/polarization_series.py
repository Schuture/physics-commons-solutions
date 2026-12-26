"""Third order approximate conserved observable for a truncated electric fibre.
The outer row of the test grid is not periodic. We only inspect the centre coefficients
that use paths of length <=4 from the middle, unchanged by that artificial boundary.
"""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
import itertools as it
def comm(x,y):
    return x@y-y@x
def adj(x,S,j,A=None):
    y=x.copy()
    if A is None:A=comm(S,x[0])
    y[j]+=A
    for n in range(1,4):
        a=A if n==1 else comm(S,a)/n
        if 0<j*n<=3:
            if n>1:y[j*n]+=a
            for i in range(1,4-j*n):
                # ad_S^n x_i / n!
                b=x[i]
                for k in range(1,n+1):b=comm(S,b)/k
                y[j*n+i]+=b
    return y
def frame(x):
    a=x/norm(x)
    b=np.cross(a,np.eye(3)[2])
    b/=norm(b)
    return np.c_[b,np.cross(a,b),a]
def trial(Q,verbose=False):
    p=np.array([.852,.477,.215])
    p/=norm(p)
    tags=np.array([u for u in it.product(range(-4,5),repeat=2) if np.abs(u).sum()<=4])
    d=tags[:,None,:]-tags[None,:,:]
    s=np.nonzero(abs(tags).sum(axis=1)==0)[0][0]
    n=3*len(tags)
    P=tags@Q+p
    F=np.array([frame(x) for x in P]).transpose(0,2,1).reshape(n,3)
    E=np.repeat(norm(P,axis=1)**2,3)
    E[2::3]=0
    V=.11*((abs(d[:,:,0])==1)&(d[:,:,1]==0))-.09*((abs(d[:,:,1])==1)&(d[:,:,0]==0))
    W=np.repeat(np.repeat(V,3,axis=0),3,axis=1)*(F@F.T)
    X=np.zeros((4,n,n))
    g=np.exp(-norm(P-[.9,.4,.3],axis=1)**2/.45**2)
    g=np.repeat(g,3);g[2::3]=0
    X[0]=np.diag(g)
    H=np.zeros_like(X)
    H[0]=np.diag(E-1)
    H[1]=-W
    T=H.copy()
    cross=(E[:,None]==0)!=(E[None,:]==0)
    dif=E[:,None]-E[None,:]
    steps=[]
    for j in range(1,4):
        A=T[j]*cross
        S=np.divide(A,dif,out=np.zeros_like(A),where=cross)
        T=adj(T,S,j,-A)
        steps.append((S,j))
    mx=0.
    seq=[]
    for j in range(1,4):
        for i,r in it.product(range(-j,j+1),repeat=2):
            if abs(i)+abs(r)>j or (i<=0 and (i<0 or r<=0)):continue
            q=norm(np.array([i,r])@Q)
            seq.append((q/4**(j-1),j,(i,r),q))
    for w,j,v,q in sorted(seq,reverse=True):
        mask=((d==v).all(axis=2)|(d==-np.array(v)).all(axis=2))
        mask=np.repeat(np.repeat(mask,3,axis=0),3,axis=1)
        mask&=np.outer(E!=0,E!=0)
        A=T[j]*mask
        if norm(A)<1.e-17:continue
        S=np.divide(A,dif,out=np.zeros_like(A),where=mask)
        mx=max(mx,norm(S[:,3*s:3*s+3]))
        T=adj(T,S,j,-A)
        steps.append((S,j))
    tpart=(E[:,None]!=0)|(E[None,:]!=0)
    tpart&=~np.kron(np.eye(len(tags),dtype=bool),np.ones((3,3),bool))
    err=max(norm(a[:,3*s:3*s+3]) for a in T*tpart[None,:,:])
    assert err<1.e-6
    for S,j in steps[::-1]:
        X=adj(X,-S,j)
    xnorm=[norm(a[:,3*s:3*s+3]) for a in X]
    err=max(norm((comm(H[0],X[j])+comm(H[1],X[j-1]))[:,3*s:3*s+3]) for j in range(1,4))
    assert err<1.e-6
    last=comm(H[1],X[3])[:,3*s:3*s+3]
    assert max(xnorm)<10 and norm(last)<5
    if verbose:
        for delta in [.1,.03,.01]:
            z=delta**np.arange(4)
            B=comm(H[0]+delta*H[1],(z@X.reshape(4,-1)).reshape(n,n))
            print(' delta %.3g scaled residual %.7g predicted %.7g'%(delta,norm(B[:,3*s:3*s+3])/delta**4,norm(last)))
    print('generator max %.5g X1..X3'%mx,*['%.6g'%x for x in xnorm[1:]],'error %.3g next %.4g'%(err,norm(last)))
def estimates():
    rng=np.random.default_rng(3743)
    peak=0.
    # smooth symbols on R, large scalar singular term, also nonscalar/order1 pairs
    for _ in range(3000):
        h=10**rng.uniform(-14.,0.)
        r=rng.uniform(-16,16)*h
        p=rng.uniform(-1,1)
        B,C=rng.normal(size=(2,2,2))
        B/=norm(B);C/=norm(C)
        I=np.eye(2)
        for mode in [1,2]:
            def s(x):
                return (np.sin(x)*I+h*B*np.cos(2*x)) if mode==1 else np.sin(x)*B
            def a(x):
                return np.sin(2*x)*C if mode==1 else np.sin(2*x)*I+min(1,abs(r))*np.cos(x)*C
            ratio=norm(s(p+r)@a(p)-a(p+h)@s(p))/h
            peak=max(peak,ratio)
    print('max tested cancellation ratio',peak)
    assert peak<100.
if __name__=='__main__':
    estimates()
    u=np.array([.6,.35,.4])
    v=np.array([.5,-.13,-.05])
    for i in [1.,.05,.001,.00003]:
        print('scale',i)
        trial(np.array([u,i*v]),i==1.)
        trial(np.array([u,u+i*v]))
        trial(np.array([i*u,i*v]))
    print('PASS')
