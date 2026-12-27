"""Numerical tests of plane loss with free cut and tube geometry."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from itertools import product
import numpy as np
from math import sqrt

def cylinder(w,b):
    S=np.array(list(product((-1.,1.),repeat=w*w)))
    E={(min(i,j),max(i,j)) for i in range(w*w) for j in
          ((i+w)%(w*w),i//w*w+(i+1)%w) if i!=j}
    f=np.exp(b*.5*sum(S[:,i]*S[:,j] for i,j in E))
    T=np.exp(b*(S@S.T))*np.outer(f,f)
    vals,P=np.linalg.eigh(T)
    v=P[:,-1]
    if v.min()<0:v=-v
    assert v.min()>0
    T/=vals[-1]
    M=S.sum(axis=1)
    q=(M*v)@P
    a=(q/w)**2
    r=vals/vals[-1]
    H=lambda k: a@(r**k)
    wall=f/(f@v)
    gaps=[]
    for n in range(1,10):
        loss=H(0)-wall@(M*M*v)/(w*w)
        room=2*H(n)**2/H(0)-H(2*n)
        assert loss>=-1.e-11 and room>=loss-1.e-11
        gaps.append((loss,room))
        wall=wall@T
    assert gaps[0][0]>0
    print('width',w,'beta',b,'first loss and room',*[format(t,'.9g') for t in gaps[0]])
for w in [2,3]:
    for b in [.12,.20,.25,.3]:cylinder(w,b)
cnt=0
for a in (.05,.1,.2,.5):
    norm=sqrt(1+a*a)
    c=2*a*a/(1+a*a)
    for n,l,r in product([2,10,100,1000],range(1,501,3),[0,1,5]):
        u=np.array([n,a*n,0.])
        y=np.array([l,-l*a,0.])/norm
        z=y+np.array([0.,r,0.])
        t=np.linalg.norm
        assert t(z)+t(z-u)-t(u) >= c*l-2*r-1e-10
        assert 2*norm <= 2+a*a
        cnt+=1
print('angular separation checks',cnt)

