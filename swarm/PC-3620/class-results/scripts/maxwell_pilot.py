"""Small plane-wave pilots for an anisotropic Maxwell emulation of a scalar sum.
Unweighted operators at a fixed design energy. These sampled levels do not certify a gap.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.linalg import norm,eigvalsh
from itertools import product
eye=np.eye(3)
U=np.eye(3,dtype=int)
Z=np.zeros(3,dtype=int)
def add(A,q,c):
    key=tuple(q)
    if key not in A:A[key]=c.copy() if isinstance(c,np.ndarray) else c
    else:A[key]+=c
def data(b,K):
    a=[]
    for i in range(3):
        u={tuple(U[i]):b*(1+.2*i)*(.3+.14j*i),tuple(2*U[i]):b*(.02+.035j*(i+1))}
        u.update({tuple(-np.array(q)):v.conjugate() for q,v in u.items()})
        a.append(u)
    E=[np.outer(w,w) for w in eye]
    Q={}
    W={}
    loc={}
    fast={}
    for i in range(3):
        for q,c in a[i].items():
            d=1j*q[i]*c
            add(Q,q,-d)
            add(W,q,d*(2*E[i]-eye))
            for p,t in a[i].items():
                add(Q,np.add(p,q),c*t)
                add(W,np.add(p,q),c*t*eye)
                add(loc,np.add(p,q),q[i]*p[i]*c*t*E[i])
    if K:
        for i in range(3):
            for j in range(3):
                if i==j:continue
                k=K*(1+(j-i)%3)
                e=eye[i,:,None]*eye[j]
                for q,c in a[i].items():
                    for p,t in a[i].items():
                        add(loc,np.add(p,q),-k*c*t*E[i])
                    for p,t in a[j].items():
                        add(loc,np.add(p,q),.5*(q[i]**2+p[j]**2)*c*t*e)
                    for s in (-1,1):
                        add(fast,np.add(q,s*k*U[i]),np.sqrt(k/2)*c*E[i])
                for q,c in a[j].items():
                    for s in (-1,1):
                        add(fast,np.add(q,s*k*U[i]),-s*np.sqrt(k/2)*q[j]*c*E[j])
    return a,Q,W,loc,fast

def modes(p0,op):
    S=[np.array(q) for q in product(range(-2,3),repeat=3) if abs(norm(p0+q)-1)<1.e-11]
    Q=sorted({tuple(p+q) for p in S for q in [*op.keys(),Z]})
    return S,Q
def mat(p0,op,m):
    S,labels=modes(p0,op)
    H=np.zeros((len(labels)*m,len(labels)*m),complex)
    ix={q:i for i,q in enumerate(labels)}
    for j,p in enumerate(labels):
        v=p0+p
        t=np.s_[j*m:(j+1)*m]
        H[t,t]=v@v-1 if m==1 else (v@v-1)*eye-np.outer(v,v)
        for q,a in op.items():
            i=ix.get(tuple(np.add(p,q)))
            if i is not None:H[i*m:(i+1)*m,t]+=a
    assert norm(H-H.conj().T)<1.e-12
    return H,len(S)
def low(p0,op,m):
    H,n=mat(p0,op,m)
    E=eigvalsh(H,subset_by_value=[-.09,.09],driver='evr')
    assert len(E)==(1 if m==1 else 2)*n
    return E,len(H)
def join(*ops):
    r={}
    for x in ops:
        for q,c in x.items():add(r,q,c)
    return r
def compare(p0,b,K):
    a,Q,W,T,F=data(b,K)
    d0,_=low(p0,Q,1)
    da,_=low(p0,W,3)
    db,n=low(p0,join(W,T,F),3)
    target=np.repeat(d0,2)
    print('p',np.round(p0,5),'b %.2g K %d waves %d shell %d scalar extrema %.5g %.5g'%(b,K,n//3,len(d0),min(d0),max(d0)))
    print('  max paired error / b^2    raw %.6g  corrected %.6g'%(
        max(abs(da-target))/b**2,max(abs(db-target))/b**2))
    return max(abs(da-target))/b**2,max(abs(db-target))/b**2
if __name__=='__main__':
    for p0 in [np.array([1.,1.,1.])/np.sqrt(3),np.array([.5,.5,np.sqrt(.5)]),np.array([1.,0.,0.])]:
        for b,K in [(1.e-3,6),(2.e-4,12),(1.e-4,24)]:
            compare(p0,b,K)
    print('Finished finite plane-wave comparisons.')
