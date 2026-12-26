"""Exploratory positivity checks for a trace with a one-site shift."""
from flux_checks import sector
from itertools import product
import numpy as np
from winding_checks import states
from scipy.sparse import coo_matrix
def matrix(b,n):
 S=b/2; N=b*n//2
 r=states(b,n,N)
 w=(1+b)**np.arange(n-1,-1,-1)
 ix=r@w
 z=S-r
 T=np.searchsorted(ix,np.roll(r,-1,axis=1)@w)
 assert np.max(abs(z.sum(axis=1)))==0
 g=[]
 for i in range(n):
    j=(i+1)%n
    ok=np.where((r[:,i]>0)&(r[:,j]<b))[0]
    a=r[ok,i];c=r[ok,j]
    x=.5*np.sqrt(a*(b-a+1)*(c+1)*(b-c))*np.exp(1j*np.pi/n)
    to=np.searchsorted(ix,ix[ok]-w[i]+w[j])
    rows=np.r_[np.arange(len(r)),ok,to]; cols=np.r_[np.arange(len(r)),to,ok]
    vals=np.r_[S**2-z[:,i]*z[:,j],x,x.conj()]
    g.append(coo_matrix((vals,(rows,cols)),shape=(len(r),len(r))).tocsr())
 return g,T
def explore(b,n):
 E,Z=sector(b,n,0,np.pi)
 e=(n*b*b/4-E)/(n*b*b/4-E.min())
 p=np.arange(0,200,1)
 p=np.r_[p,np.geomspace(200,1.e6,200).astype(int)]
 for h in (0,.1,1):
    y=Z@(((e+h)/(1+h))[:,None]**p)
    i=np.argmin(y.real)
    print("b,n,shift,min normalized Taylor coefficient t^k k!, k",b,n,h,y[i].real,p[i])
def words(b,n):
 g,T=matrix(b,n)
 rng=np.random.default_rng(152)
 least=1; bad=None
 for l in range(1,121):
    for _ in range(12):
        index=rng.integers(n,size=l)
        M=np.eye(len(T),dtype=complex)
        for j in index:
            M=g[j]@M
        z=np.trace(M[T,:])/np.sum(abs(M[T,np.arange(len(T))]))
        if z.real<least:
            least=z.real
            bad=index.tolist()
        if least<-1.e-6:break
    if least<-1.e-6:break
 print("b,n,min Re/sum abs for single history",b,n,least,"indices",bad)
if __name__=='__main__':
 for b,n in ((2,4),(2,6),(2,8),(4,4),(4,6),(6,4),(8,4),(10,4)):
    explore(b,n)
 for b,n in ((2,4),(2,6),(4,4),(6,4)):
    words(b,n)

