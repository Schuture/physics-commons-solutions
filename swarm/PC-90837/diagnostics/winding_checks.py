"""Diagnostics for stable holonomy polynomials and the nearest-neighbor identity."""
from itertools import product
from math import comb,pi,sqrt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def states(cap,n,occ):
    def walk(n,s):
        if n==0:
            if s==0:yield ()
            return
        for j in range(max(0,s-(n-1)*cap),min(s,cap)+1):
            for x in walk(n-1,s-j):yield (j,)+x
    return np.array(list(walk(n,occ)),dtype=np.int16)
def ground(cap,n):
    S=cap/2
    r=states(cap,n,cap*n//2)
    w=(1+cap)**np.arange(n-1,-1,-1)
    ix=r@w
    rows=[np.arange(len(r))]
    cols=[rows[0]]
    z=S-r
    energy=(z*np.roll(z,1,axis=1)).sum(1)
    vals=[energy]
    for i in range(n):
        j=(i+1)%n
        ok=np.where((r[:,i]>0)&(r[:,j]<cap))[0]
        a=r[ok,i].astype(float);b=r[ok,j].astype(float)
        x=-.5*np.sqrt(a*(cap-a+1)*(b+1)*(cap-b))
        to=np.searchsorted(ix,ix[ok]-w[i]+w[j])
        rows+=[ok,to]; cols+=[to,ok]; vals+=[x,x]
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),len(r))).tocsr()
    E,ps=eigsh(H,k=2,which='SA',v0=np.random.default_rng(492).normal(size=len(r)),tol=1.e-14)
    neel=cap*(np.arange(n)%2)
    v=np.searchsorted(ix,neel@w)
    p=ps[:,0]/ps[v,0]
    assert p.min()>0
    p*=np.prod(np.sqrt([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    return r,p,E[0],E[1]-E[0]
def poly(cap,n,r,p,k=1):
    N=cap*n//2
    q=2*pi*k/n;even=np.arange(n)%2==0
    a=np.arange(n)
    neel=cap*(a%2)
    positions=(r-neel)@a
    m=r[:,even].sum(1)
    P=np.bincount(m,weights=p*np.cos(q*positions),minlength=N+1)
    assert np.max(abs(P-(-1)**(k*cap)*P[::-1]))<1.e-9*P.max()
    assert np.max(abs(np.bincount(m,weights=p*np.sin(q*positions))))<1.e-9*P.max()
    return P
def ratio(cap,n,r,p,q,u):
    N=cap*n//2
    x=q*np.arange(n)*(-1)**np.arange(n)/2+u/2
    even=np.arange(n)%2==0
    j=np.where(even,r,cap-r)
    W=p.copy()*np.where(r[:,even].sum(1)%2==0,1,-1)
    c=np.cos(x);s=np.sin(x)
    def mono(a): return c**(cap-a)*s**a
    def derivative(a):
        return np.where(a>0,a*mono(np.maximum(a-1,0)),0)-np.where(a<cap,(cap-a)*mono(np.minimum(a+1,cap)),0)
    G=mono(j)
    dG=derivative(j)
    f=W@np.prod(G,axis=1)
    D=np.empty((n,n))
    b=np.empty(n)
    for i in range(n):
        z=G.copy()
        z[:,i]=dG[:,i]/cap
        b[i]=(W@np.prod(z,axis=1))/f
        for h in range(n):
            y=z.copy()
            if h!=i:y[:,h]=dG[:,h]/cap
            else:
                a=j[:,i]
                t=-(a*(cap-a+1)+(cap-a)*(a+1))*G[:,i]
                t+=a*(a-1)*mono(np.maximum(j-2,0))[:,i]
                t+=(cap-a)*(cap-a-1)*mono(np.minimum(j+2,cap))[:,i]
                y[:,h]=t/cap**2
            D[i,h]=-(W@np.prod(y,axis=1))/f
    D+=np.outer(b,b)
    assert np.min(D)>-1.e-9
    assert np.ptp(b)<1.e-9
    assert np.max(abs(D@((-1.)**np.arange(n))))<1.e-9
    dif=np.cos(x+np.roll(x,-1))
    val=np.mean(dif**2*(1-b[0]**2+D[np.arange(n),(1+np.arange(n))%n])-2*dif*np.sin(x+np.roll(x,-1))*b[0])
    return f,D,b[0],val
def test(cap,n):
    r,p,E,g=ground(cap,n)
    N=cap*n//2
    q=2*pi/n
    P=poly(cap,n,r,p)
    assert max(abs(poly(cap,n,r,p,0)-[comb(N,j) for j in range(N+1)]))<1.e-9*2**N
    W=P.sum()/2**N
    # root closest to 1 (others can be numerically ill-conditioned near -1)
    roots=np.roots(P)
    j=np.argmin(abs(roots-1))
    print("cap,n",cap,n,"gap",round(g,8),"F signed",round(W,10),"first harmonic loss",round(N-P[1],7),"closest root angle",round(abs(np.angle(roots[j])),9))
    if cap%2==0:assert W>0
    else:assert abs(W)<1.e-10
    if N<=10:assert np.max(abs(abs(roots)-1))<2.e-6
    if len(r)<30000:
        for u in ([0.,.29] if cap%2==0 else [.19,.31]):
            f,D,b,val=ratio(cap,n,r,p,q,u)
            F=(-1j)**cap*np.exp(1j*N*u)/2**N*np.polyval(P[::-1],np.exp(-2j*u))
            assert abs(f-F)<1.e-9,(cap,n,u,f,F)
            check=.5-2*E/(n*cap**2)
            assert abs(val-check)<1.e-8
            print(" u",u,"F",round(f,8),"min curvature",round(D.min(),9),"nearest identity err",abs(val-check))
            if u==0:
                assert abs(b)<1.e-9 and np.max(np.abs(cap*D@np.exp(1j*q*np.arange(n))-2*np.exp(1j*q*np.arange(n))))<1.e-8
                assert abs(D[0,1]-(check/np.cos(.5*q)**2-1))<1.e-9
if __name__=='__main__':
    for cap,n in [(1,4),(1,6),(1,8),(2,4),(2,6),(2,8),(2,10),(3,4),(3,6),(4,4),(4,6),(6,4)]:test(cap,n)

