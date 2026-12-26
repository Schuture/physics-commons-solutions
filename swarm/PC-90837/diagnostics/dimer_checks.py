"""Perturbative obstruction to comparing different spins with inhomogeneous couplings."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from itertools import permutations
from fractions import Fraction
import math

def restricted(m,S,M):
    cap=int(2*S); n=2*m+2
    def words(n,k):
        if n==0:
            if k==0:yield ()
            return
        for a in range(max(0,k-cap*(n-1)),min(cap,k)+1):
            for rest in words(n-1,k-a):yield (a,)+rest
    configs=list(words(n,cap*(m+1)+M))
    index={s:i for i,s in enumerate(configs)}
    matrices=[]
    shape=len(configs),len(configs)
    for kind in ('strong','weak','close'):
        row=[];col=[];val=[]
        if kind=='strong':bonds=range(1,n-1,2)
        elif kind=='weak':bonds=range(0,n-1,2)
        else:bonds=[n-1]
        for i,t in enumerate(configs):
            e=0.
            for x in bonds:
                y=(x+1)%n
                a=t[x];b=t[y]
                e+=(a-S)*(b-S)
                if a>0 and b<cap:
                    s=list(t); s[x]-=1;s[y]+=1
                    j=index[tuple(s)]
                    w=.5*math.sqrt(a*(cap-a+1)*(b+1)*(cap-b))
                    row.extend((i,j));col.extend((j,i));val.extend((w,w))
            row.append(i);col.append(i);val.append(e)
        matrices.append(coo_matrix((val,(row,col)),shape).tocsr())
    rng=np.random.default_rng(683)
    v0=rng.normal(size=len(configs))
    def low(e):
        H=matrices[0]+e*matrices[1]+e**(m+2)*matrices[2]
        return eigsh(H,k=1,which="SA",return_eigenvectors=False,v0=v0,tol=1.e-15)[0]
    return low

def pathsum(m):
    u=Fraction()
    for w in permutations(range(m+1)):
        v=Fraction(1)
        marked=set()
        for j in w[:-1]:
            marked.add(j)
            count=sum((i in marked)!=((i+1) in marked) for i in range(m))
            assert count>0
            v/=count
        u+=v
    print("m",m,"sum over orders",u)
    assert u==2**m
def gaps(m,S):
    low0,low1=restricted(m,S,0),restricted(m,S,1)
    c=(2*S*(S+1)/3)**m
    errs=[]
    print("m, spin, coefficient",m,S,c)
    vals=[]
    for x in (.02,.01,.005,.0025):
        g=low1(x)-low0(x)
        y=g/x**(m+1)
        print("   eps",x,"gap",g,"scaled",y,"scaled minus limit",y-c)
        vals.append(g)
        errs.append(abs(y-c))
        assert g>0
    assert errs[-1]<errs[1] and errs[-1]<.04*(1+c)
    return np.array(vals)
if __name__=='__main__':
    for m in range(1,8):pathsum(m)
    for m in (1,2,3):
        g=gaps(m,1)
        f=gaps(m,2)
        print("m",m,"spin 2/1 gap ratio",f/g,"predicted limit",3**m)
        assert abs(f[-1]/g[-1]/3**m-1)<.06

