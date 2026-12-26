"""Test finite-order scalar construction. Vector Fourier polynomials are dictionaries."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from itertools import product
import numpy as np

def squarepair(a,b):
    c={}
    for p,x in a.items():
        for q,y in b.items():
            k=tuple(i+j for i,j in zip(p,q))
            c[k]=c.get(k,0)+x@y
    return c
def weight(a):
    return sum(np.linalg.norm(x) for x in a.values())
def diff(a,b,fac=1):
    h=a.copy()
    for p,x in b.items(): h[p]=h.get(p,0)-fac*x
    return h

def trial(B,m,idx,z,seed):
    rng=np.random.default_rng(seed)
    dim=len(B)
    zero=(0,)*dim
    v={tuple(q):c for q,c in zip(idx,z)}
    v.update({tuple(-q):c.conjugate() for q,c in zip(idx,z)})
    A=weight(v)
    Dset={zero}
    for _ in range(m):
        Dset |= {tuple(j+k for j,k in zip(p,q)) for p in Dset for q in v}
    Dset.remove(zero)
    M=len(Dset)
    assert M<=(2*m+1)**len(z)-1
    w=np.array(sorted(Dset))@B
    l=np.linalg.norm(w,axis=1)
    n=rng.normal(size=(8192,dim))
    n/=np.linalg.norm(n,axis=1)[:,None]
    # use mean zero, r=1
    d=l+2*n@(w/l[:,None]).T
    gap=np.min(abs(d),axis=1)
    D0=2*M if dim==3 else 4*M*M
    reject=np.mean(gap<1/D0)
    i=np.argmax(gap)
    k=n[i]
    actual=max(1.,1/gap[i])
    assert actual<=D0
    D=actual
    # Test using actual best bound, then also the crude all-lattice bound.
    def solve(b):
        out={}
        for p,x in b.items():
            q=p@B
            if p==zero: out[p]=.5*k*x.real
            else: out[p]=q*x/(q@q+2*k@q)
        assert weight(out)<=D*weight(b)*(1+1.e-12)
        return out
    def form(g):
        return {p:(p@B+2*k)@x for p,x in g.items()}
    orders=[]
    h=[None]
    maxdef=0
    for j in range(1,m+1):
        b=v.copy() if j==1 else {}
        for t in range(1,j):
            a1,a2=orders[t-1],orders[j-t-1]
            xy=squarepair(a1,a2)
            assert weight(xy)<=(1+1.e-12)*weight(a1)*weight(a2)
            b=diff(b,xy)
        h.append(b)
        orders.append(solve(b))
        maxdef=max(maxdef,weight(diff(b,form(orders[-1])))/weight(b))
    print('dim=%d m=%d M=%d D from direction %.5g D0 %d sample rejection %.4f max relative order defect %.3g'%
          (dim,m,M,D,D0,reject,maxdef))
    assert maxdef<1.e-10
    for bound in (D,D0):
        radius=1/(8*bound**2*A)
        total=sum(radius**j*weight(a) for j,a in enumerate(orders,1))
        assert total<=2*bound*radius*A
        for theta in (.5,.1):
            delta=theta*radius
            g={}
            for j,a in enumerate(orders,1): g=diff(g,a,-delta**j)
            R=diff(diff(form(g),v,delta),squarepair(g,g),-1)
            tail={}
            for t in range(1,m+1):
                for u in range(m+1-t,m+1):
                    tail=diff(tail,squarepair(orders[t-1],orders[u-1]),-delta**(t+u))
            limit=delta*A*theta**m
            assert weight(tail)<=.5*limit
            assert weight(R)<=limit
            assert weight(diff(R,tail))<=weight(tail)+1.e-13*delta*A
            print('  delta %.3g theta %.1f majorant %.4g |tail|/bound %.4g |R|/bound %.4g'%(
                delta,theta,total/(2*bound*radius*A),weight(tail)/(.5*limit),weight(R)/limit))
    # Stronger cancellation check at a fixed, larger delta, outside the stated sufficient condition.
    vdelta=.008
    seq=[]
    gp={}
    for j,a in enumerate(orders,1):
        gp=diff(gp,a,-vdelta**j)
        rr=weight(diff(diff(form(gp),v,vdelta),squarepair(gp,gp),-1))
        seq.append('%.3g'%rr)
    print('  fixed delta=.008 residual sequence',*seq)

def main():
    ix=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0]])
    z=np.array([.1,.11,.12,.16])*np.exp(1j*np.arange(4)**2)
    trial(np.array([[.85,.1,0],[0,1.,.05],[.07,0,1.1]]),4,ix,z,1)
    trial(np.diag([1.e-8,.15,1.9]),4,ix,z,2)
    trial(np.array([[1.e-7,0,0],[1.e-7,1.e-10,0],[0,0,1.e-12]]),3,ix,z,3)
    trial(np.diag([1.e-7,.61]),5,ix[[0,1,3],:2],z[[0,1,3]],5)
    for N in [1,2,3,8]:
        for j in [1,2,10,50,100]:
            # m explicit as floor((X-1)/2) with X=(1/(64 A delta))^(1/(2N)).
            X=2*j+1.125
            delta=1/(64*np.sqrt(2*N)*X**(2*N))
            m=int(((1/(64*np.sqrt(2*N)*delta))**(1/(2*N))-1)/2)
            assert 32*(2*m+1)**(2*N)*np.sqrt(2*N)*delta<=.5
    print('PASS')
if __name__=='__main__': main()
