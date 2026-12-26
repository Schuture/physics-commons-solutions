"""Opposite Neel transition, row ratios, and uniform boundary-field bounds."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import comb
from winding_checks import states
from scipy.sparse import coo_matrix

def h(b,n,weights=None):
    r=states(b,n,b*n//2)
    its=(b+1)**np.arange(n-1,-1,-1)
    i=r@its
    z=b/2-r
    weights=np.ones(n) if weights is None else np.array(weights)
    H=np.diag((z*np.roll(z,1,axis=1))@weights)
    for j in range(n):
        m=(j+1)%n
        x=np.where((r[:,j]>0)&(r[:,m]<b))[0]
        y=np.searchsorted(i,i[x]-its[j]+its[m])
        a=r[x,j].astype(float);c=r[x,m].astype(float)
        H[x,y]=H[y,x]=-.5*weights[j]*np.sqrt(a*(b+1-a)*(b-c)*(c+1))
    return r,H

def opposite(b,n,weights=None,verbose=True):
    r,H=h(b,n,weights)
    E,Y=eigh(H)
    i=np.where((r[:,::2]==0).all(1))[0][0]
    j=len(r)-1-i
    v=Y[:,0]
    W=E-E[0]
    assert np.abs(v[i]-v[j])<1.e-9
    ratios=[]
    for t in [.1,.25,.5,1.,2.,3.,4.,7.,9.,13.,20.]:
        p=np.exp(-t*W)
        a=(Y@(p*Y[i]))/(v[i]*v)
        loss=max(0,a[j]-a.min())
        df=-(Y[i]*Y[j])@(p*W)/(v[i]*v[j])
        ratios.append([t,a[j],a[i],df,loss])
    ratios=np.array(ratios)
    if verbose:
        print("b,n",b,n,"max overshoot, -deriv, relative order failure",max(ratios[:,1]-1),max(-ratios[:,3]),max(ratios[:,4]))
        print(np.round(ratios[[3,4,5,6,7]],8))
    return np.max(ratios[:,1]-1),max(-ratios[:,3]),np.max(ratios[:,4])

if __name__=="__main__":
    for b,n in [(1,6),(1,8),(1,10),(1,12),(2,4),(2,6),(2,8),(3,4),(3,6),(4,4),(5,4)]:opposite(b,n)
    rng=np.random.default_rng(300)
    for b,n in [(1,6),(1,8),(1,10),(2,4),(2,6),(3,4)]:
        wi=np.exp(rng.uniform(-2,2,size=(36,n)))
        a=np.array([opposite(b,n,w,False) for w in wi])
        print("unequal bonds",b,n,"largest diagnostics",a.max(axis=0))

