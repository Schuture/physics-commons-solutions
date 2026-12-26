"""Test ordering of signed neutral triplet as a kernel on a reflected half-ring."""
import numpy as np
from scipy.linalg import eigvalsh
from triplet_checks import low
from math import comb

def calc(cap,n):
    S=cap/2;N=cap*n//2
    E0,p,r,i,w=low(cap,n,0)
    E1,v,rv,iv,w=low(cap,n,1)
    a=np.arange(n)
    X=np.zeros(len(r))
    for j in range(n):
        idx=r[:,j]<cap
        X[idx]+=(-1.)**j*(cap-r[idx,j])*v[np.searchsorted(iv,i[idx]+w[j])]
    h=X/p
    m=n//2
    Wtot=(cap+1)**m
    W=np.zeros((Wtot,Wtot))
    V=np.zeros((Wtot,Wtot))
    mult=np.prod(np.sqrt([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    w=w[m:]
    f=r[:,:m]@w
    g=(cap-r[:,m:][:,::-1])@w
    W[f,g]=p*mult
    V[f,g]=X*mult
    assert abs(W-W.T).max()<1.e-9 and abs(V-V.T).max()<1.e-8
    a=eigvalsh(W)
    lo=eigvalsh(N*W+V)
    hi=eigvalsh(N*W-V)
    print("cap,n",cap,n,"gap",E1-E0,"N",N,"max h/N",h.max()/N,"min h/N",h.min()/N,"min W,W+,W-",min(a),min(lo),min(hi))
    mask=(r[:,0::2].sum(1)==1)
    single=np.unique(f[mask & (f==g)])
    C=(N*W-V)[np.ix_(single,single)]
    print("tau Hankel",eigvalsh(C))
if __name__=='__main__':
    for cap,n in [(1,6),(1,8),(1,12),(1,16),(2,6),(2,8),(2,10),(2,12),(3,6),(3,8),(4,6),(4,8),(5,6)]:
        calc(cap,n)
