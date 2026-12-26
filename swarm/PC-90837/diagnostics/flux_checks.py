from math import comb
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from winding_checks import states
def sector(b,n,t,phi):
 S=b/2; N=b*n//2
 r=states(b,n,N-t)
 w=(1+b)**np.arange(n-1,-1,-1)
 ix=r@w
 rows=[np.arange(len(r))];cols=[rows[0]]
 z=S-r
 vals=[(z*np.roll(z,1,axis=1)).sum(1)]
 for i in range(n):
    j=(i+1)%n
    ok=np.where((r[:,i]>0)&(r[:,j]<b))[0]
    a=r[ok,i].astype(float);c=r[ok,j].astype(float)
    x=-.5*np.sqrt(a*(b-a+1)*(c+1)*(b-c))*np.exp(1j*phi/n)
    to=np.searchsorted(ix,ix[ok]-w[i]+w[j])
    rows+=[ok,to];cols+=[to,ok]; vals+=[x,x.conj()]
 H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(r),len(r))).toarray()
 T=np.searchsorted(ix,np.roll(r,-1,axis=1)@w)
 E,V=eigh(H)
 Z=(V[T,:]*V.conj()).sum(axis=0)*(-1)**(N-t)
 return E,Z
def test(b,n,phi):
 t=np.geomspace(.001,1.e5,1000)
 E,Z=sector(b,n,0,phi)
 X=Z@np.exp(-np.outer(E-E.min(),t))
 Y=X.copy()
 for a in range(1,b*n//2+1):
    h,y=sector(b,n,a,phi)
    Y+=2*np.real(y@np.exp(-np.outer(h-E.min(),t)))
 print(b,n,'m0 min,max',X.real.min(),X.real.max(),'Y',Y.real.min(),Y.real.max(),'at',t[Y.real.argmin()])
 return X,Y
if __name__=='__main__':
 for b,n in [(2,4),(2,6),(2,8),(4,4),(4,6),(6,4),(8,4),(10,4)]:
    test(b,n,np.pi)

