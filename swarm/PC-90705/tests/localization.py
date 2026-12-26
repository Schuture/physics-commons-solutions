"""Recovery, rotation-selection and retraction tests on small systems."""
from spin import *
from scipy.linalg import expm
rng=np.random.default_rng(181891)
def open_chain(n):
    h=np.array([[.25,0,0,0],[0,-.25,.5,0],[0,.5,-.25,0],[0,0,0,.25]])
    return sum(np.kron(np.kron(np.eye(2**j),h),np.eye(2**(n-2-j))) for j in range(n-1))

def kicks(n,t,theta):
    U=expm(1j*open_chain(n)*t)
    V=np.diag(np.exp(1j*(bits(n)-.5)@theta))
    return U@V@U.conj().T@V.conj().T

def gram(v):
    return v.conj().T@v/len(v.T)
def mi(rho,m,k):
    w=rho.reshape(m,k,m,k)
    return ent(w.trace(axis1=1,axis2=3))+ent(w.trace(axis1=0,axis2=2))-ent(rho)
# B sites 2,3, B' sites 1-4, B'' sites 0-5. D sites 7,8.
n=10
B,D=[2,3],[7,8]
state=ground(n)[1]
orig=reduce(state,n,B+D)
f=np.array([1]*6+[.5,0,0,.5])
g=np.array([0,.2,.4,.6,.8,0])*2*np.pi
print('time  original I    largest recovery error   smallest branch I   mixed I   phase cost')
for t in [.06,.03,.015]:
    vv=[]
    rr=[]
    ib=[]
    err=[]
    M=4
    for j in range(M):
        W=kicks(6,t,g*j)
        w=kicks(4,t,g[1:-1]*j)
        for l in range(M):
            r=2j*np.pi*l/M
            v=(np.exp(r*((bits(n)-.5)@f))*state).reshape(64,-1)
            psi=(W@v).ravel()
            vv.append(psi)
            rho=reduce(psi,n,[1,2,3,4]+D)
            rr.append(rho)
            ib.append(mi(rho,16,4))
            undo=np.diag(np.exp(-r*(bits(4)-.5).sum(axis=1)))@w.conj().T
            p=np.einsum('ab,cbd->cad',undo,psi.reshape(2,16,-1)).ravel()
            err.append(trnorm(orig-reduce(p,n,B+D)))
    q=sum(rr)/len(rr)
    info=mi(q,16,4)
    cost=ent(gram(np.array(vv).T))
    assert info+cost>np.mean(ib)-1e-10
    assert max(err)<100*t*t
    print(f'{t:.3f}  {mi(orig,4,4):.8f}    {max(err):.3e}               {min(ib):.8f}         {info:.8f} {cost:.8f}')
u=randmat(rng,32,32)
charges=bits(5).sum(axis=1)
for M in [2,4,6]:
    diff=charges[:,None]-charges[None,:]
    out=sum(u*np.exp(2j*np.pi*l*diff/M) for l in range(M))/M
    assert opnorm(out-u*(diff%M==0))<1.e-12
# Finite picture of a split channel. X and Y act on end factors, middle is a spectator.
# W sends |x m y> to |x 0 0> in copy 1, |0 0 y> in copy 2 and |m> in copy 3.
d=2**3
W=np.zeros((2*d*d,d))
for i,(x,m,y) in enumerate(bits(3)):
    W[2*(4*x*d+y)+m,i]=1
def cond(A):
    return W.T @ np.kron(A,np.eye(d*2)) @ W
X,Y,Z=randmat(rng,2,2),randmat(rng,2,2),randmat(rng,d,d)
X=np.kron(X,np.eye(4)); Y=np.kron(np.eye(4),Y)
assert opnorm(cond(np.eye(d))-np.eye(d))<1.e-12
assert opnorm(cond(X)-X)<1.e-12
assert opnorm(cond(Z)@Y-Y@cond(Z))<1.e-12
print('PASS')
