"""Test the sign of current insertions at one product boundary."""
from opposite_checks import h
from scipy.special import comb
from scipy.linalg import eigh
import numpy as np

def probe(b,n,output=False):
    r,H=h(b,n)
    E,V=eigh(H)
    a=np.sqrt(np.prod(comb(b,r),axis=1));a/=a@V[:,0]
    k=np.where(np.triu(abs(H),1)>1.e-11)
    # the summed current, sign according to the change of the linear dipole modulo n
    J=np.zeros_like(H)
    x=r@np.arange(n)
    sign=(x[k[0]]-x[k[1]])%n
    assert set(sign)<=set([1,n-1])
    J[k]=-H[k]*np.where(sign==1,1.,-1.)
    J-=J.T.copy()
    assert abs(J@a).max()<1.e-9
    J=V.T@J@V
    E=E-E[0]
    t=np.geomspace(.001,80,180)
    q=np.exp(-t[:,None]*E)
    L=(a@V)*q
    R=J[:,0]*q
    c=L@J@R.T
    print("b,n",b,n,"min,max,origin,lim",c.min(),c.max(),c[0,0],c[-1,0])
    if output:print(c[::20,::20])
if __name__=="__main__":
    for b,n in [(1,6),(1,8),(1,10),(1,12),(2,4),(2,6),(2,8),(3,4),(3,6),(4,4)]:
        probe(b,n,(b,n)==(2,6))

