"""Triplet polynomial tests and a matrix whose neighbor entries recover the gap."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import comb
from winding_checks import states
def low(cap,n,t):
    S=cap/2; N=cap*n//2
    r=states(cap,n,N+t)
    w=(1+cap)**np.arange(n-1,-1,-1)
    ix=r@w
    rows=[np.arange(len(r))];cols=[rows[0]]
    z=S-r
    vals=[(z*np.roll(z,1,axis=1)).sum(1)]
    for i in range(n):
        j=(i+1)%n
        ok=np.where((r[:,i]>0)&(r[:,j]<cap))[0]
        a=r[ok,i].astype(float);b=r[ok,j].astype(float)
        x=-.5*np.sqrt(a*(cap-a+1)*(b+1)*(cap-b))
        to=np.searchsorted(ix,ix[ok]-w[i]+w[j])
        rows+=[ok,to];cols+=[to,ok]; vals+=[x,x]
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),len(r))).tocsr()
    E,ps=eigsh(H,k=1,which='SA',v0=np.random.default_rng(492).normal(size=len(r)),tol=1.e-14)
    neel=cap*(np.arange(n)%2); neel[0]+=t
    v=np.searchsorted(ix,neel@w)
    p=ps[:,0]/np.prod(np.sqrt([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    return E[0],p/p[v],r,ix,w
def calc(cap,n,detail=False):
    S=cap/2;N=cap*n//2
    A=np.repeat(np.arange(0,n,2),cap)
    B=A+1
    E0,p,r,i,w=low(cap,n,0)
    E1,v,rv,iv,w=low(cap,n,1)
    i0=(cap*(np.arange(n)%2))@w
    M=[]
    for b in B:
        P=p[np.searchsorted(i,i0+w[A]-w[b])]
        ix=i0+w[A,None]+w[A][None,:]-w[b]
        np.fill_diagonal(ix,i0+w[0])
        T=v[np.searchsorted(iv,ix)]
        np.fill_diagonal(T,0.)
        C=(P[:,None]+P[None,:]-T)*.5
        M.append(C)
    M=np.stack(M)
    C=M[0]
    r=C.sum(1)
    neighbors=(A==0)|(A==2)
    gap=E1-E0
    print("cap,n",cap,n,"gap, near sum",gap,r[neighbors].sum(),"all eigenvalues",np.round(np.linalg.eigvalsh(C),7),"row sums",np.round(r[::cap],7))
    if detail: print("site-averaged matrix",np.round(C.reshape(n//2,cap,n//2,cap).sum((1,3)),7))
    assert abs(r[neighbors].sum()-gap)<1.e-9
    assert np.min(np.linalg.eigvalsh(C))>-1.e-9
    assert np.max(abs(M.sum(0)-np.eye(N)))<1.e-9
    assert abs(C.trace()-1)<1.e-9
    return M
if __name__=='__main__':
    for cap,n in [(1,4),(1,6),(1,8),(1,12),(1,16),(1,18),(2,4),(2,6),(2,8),(2,10),(2,12),(3,6),(3,8),(4,6),(4,8),(5,6),(6,6)]:
        calc(cap,n,n in (6,8,12,18))
