"""Wang deletion, with positive measures shared by linear and cubic statistics.
Independent spin calculation and positive Gauss-Legendre quadrature for every branch.
Numerical, not an interval certificate. All vectors are in the original coordinates."""
from itertools import product
from functools import cache
import numpy as np

def example(K,order):
    n=len(K)
    I=range(n)
    nodes,weights=np.polynomial.legendre.leggauss(order)
    nodes=(1+nodes)*.5
    weights=weights*.5
    @cache
    def spins(U):
        s=np.zeros((2**len(U),n))
        s[:,list(U)]=np.array(list(product((-1.,1.),repeat=len(U))))
        return s,.5*(s*(s@K)).sum(axis=1)
    s,h=spins(tuple(I))
    Z=np.exp(h).sum()
    w=np.exp(h)/Z
    G=s.T@(s*w[:,None])
    B=(s[:,:,None]*s[:,None,:]).reshape(len(w),-1)
    four=(B.T@(w[:,None]*B)).reshape((n,)*4)
    pair=np.einsum('ij,kl->ijkl',G,G)
    J=.5*(pair+pair.transpose(0,2,1,3)+pair.transpose(0,2,3,1)-four)
    # s_j(i,y) with direction i, linear statistic y.
    S=np.zeros((n,)*3)
    for i in I:
        S[i,i]=G[i]
        for j,k in product(I,repeat=2):
            S[i,j]+=K[j,k]*(G[i,k]*G[j]-J[i,k,j])
    A=np.zeros_like(G)
    D=np.zeros_like(S)
    C=np.zeros_like(J)
    T=np.zeros_like(J)
    def add(i,j,U,X,P,W):
        # X has shape [batch,n], P is list of arrays of same shape.
        assert W.min()>=0 and X.min()>=0 and all(p.min()>=0 for p in P)
        sig,h=spins(U)
        for choice in product((-1.,1.),repeat=len(P)):
            a=X+sum(b*p for b,p in zip(choice,P))
            masses=np.exp(a@sig.T+h)
            z=masses.sum(axis=1)
            m=(masses@sig)/z[:,None]
            q=((masses*sig[:,j])@sig)/z[:,None]-m[:,j,None]*m
            v=1-m[:,j]**2
            assert q.min()>-1.e-13 and np.max(q-v[:,None]*G[j])<1.e-12
            omega=W*z*z/2**len(P)
            A[i,j]+=np.dot(omega,2-v)
            D[i,j]+=omega@q
            T[i]+=np.einsum('l,la,lb,lc->abc',omega/v,q,q,q,optimize=True)
            if i==j:
                C[i]+=np.einsum('l,la,lb,lc->abc',omega/v,q,q,q,optimize=True)
        if len(U)==1:return
        V=tuple(k for k in U if k!=j)
        mask=np.array([float(k in V) for k in I])
        Y=[p for p in [X]+P if np.max(p*mask)>0]
        F=4*W*np.cosh(2*X[:,j])
        for p in P:F*=np.cosh(2*p[:,j])
        for det in product((False,True),repeat=len(Y)):
            Z0=np.broadcast_to(K[j]*mask,X.shape).copy()
            fair=[]
            H=F.copy()
            for t,p in zip(det,Y):
                d=np.tanh(2*p[:,j])
                H*=d if t else 1-d
                if t:Z0+=p*mask
                else:fair.append(p*mask)
            if H.max()==0:continue
            for k in V:
                R=H*Z0[:,k]
                if R.max()==0:continue
                add(i,k,V,(Z0[:,None,:]*nodes[None,:,None]).reshape(-1,n),
                    [np.repeat(p,order,axis=0) for p in fair],
                    (R[:,None]*weights[None,:]).ravel())
    for i in I:add(i,i,tuple(I),np.zeros((1,n)),[],np.array([1/Z**2]))
    direct=G[:,:,None,None]*G[:,None,:,None]*G[:,None,None,:]
    err=[np.abs(x-y).max() for x,y in [(A,G),(D,S),(T,J),(C,direct)]]
    print(n,'sites, quadrature',order,'maximum errors in row, weighted bond, J, root',
          *(format(r,'.1e') for r in err))
    assert max(err)<1.e-10
    # finite examples of the sharper denominator and Horn-type constraints
    count=0
    a=np.diagonal(S,axis1=1,axis2=2)
    assert np.all(a>0)
    for i in I:
        for v in list(product((0.,1.),repeat=n))[1:]:
            s3=(S[i]@v)**3
            val=np.sum(2*s3/(a[i]*(G[i]+a[i])))
            Jv=np.einsum('abc,a,b,c',J[i],v,v,v)
            assert val<=Jv+1.e-12
            count+=1
    print('improved polarized bound',count,'tests passed')
    V=np.random.default_rng(42).uniform(0,1,(5,n))
    count=0
    for i,l in product(I,repeat=2):
        M=V@J[i,l]@V.T
        assert M.sum()>=4*sum(M[j,(j+1)%5] for j in range(5))-1e-12
        count+=1
    print('cycle tests',count,'passed')
    cnt=0
    for i,l in product(I,repeat=2):
        if i>=l:continue
        g=G[i,l]
        keep=[(i,i),(i,l),(l,l)]
        M=np.array([[J[a,b,c,d] for a,b in keep] for c,d in keep])
        determinant=np.linalg.det(M)
        assert determinant<0 and abs(determinant+g*g*(1-g*g)**2)<1.e-12
        cnt+=1
    print('negative pair determinants',cnt,'passed')
if __name__=='__main__':
    example(np.array([[0,.31,.18],[.31,0,.37],[.18,.37,0]]),10)
    example(np.array([[0,.28,.19,0],[.28,0,.24,.33],[.19,.24,0,.13],[0,.33,.13,0]]),10)

