"""Exploratory tests for inequalities between opposite and parallel products."""
import numpy as np
from opposite_checks import h
from scipy.linalg import eigh
from scipy.special import comb

def scan(b,n,weights=None):
    r,H=h(b,n,weights)
    E,V=eigh(H)
    z=np.where((r[:,::2]==0).all(1))[0][0]
    v=V[:,0]
    for t in [.4,.73,1.2,2.5,5,9]:
        D=(V*np.exp(-t*(E-E[0])))@V.T
        p=D[z,::-1]
        if p[z]<1.e-10:continue
        M=D[:,::-1]*p[z]-np.outer(p,p)
        N=V[z]**2
        W=E-E[0]
        def curv(t,M):
            X=M*np.exp(-t*W)
            return (X@W**2)/X.sum()-((X@W)/X.sum())**2
        R=V[z]*V[len(r)-1-z]
        val=curv(t,R)
        err=curv(t*2,N)
        print("b,n,t",b,n,t,"coordinate, mixed sums, full sums, opp. curvature, par. 2t",M.max(),(M@v*np.sign(v[0])).max(),v@M@v,val,err,"ratio",val/err)
if __name__=="__main__":
    for b,n in [(1,6),(1,8),(1,10),(1,12),(2,4),(2,6),(2,8),(3,4),(3,6),(4,4)]:
        scan(b,n)

