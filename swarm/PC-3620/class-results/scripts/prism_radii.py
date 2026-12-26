"""Off-resonant core and spherical covering tests for the radial enlargement."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(199217)
def off():
    for r in [.09,.003,1.e-5,1.e-8]:
        n=30000
        Q=2.+r*rng.uniform(1.,2.,n)*rng.choice([-1.,1.],n)
        q=rng.uniform(-1.,1.,(n,2))*np.sqrt(r)*1.e-6
        q=np.c_[q, np.sqrt(Q*Q-norm(q,axis=1)**2)]
        z=rng.uniform(-1.,1.,(n,2))*np.sqrt(r)*.001
        P=np.c_[z,q[:,2]/2+r*rng.normal(size=n)]
        A=abs(norm(P,axis=1)**2-1)
        C=abs(norm(P-q,axis=1)**2-1)
        v=np.maximum(A,C)/r
        assert min(v)>.01
        w=r*1.e-4
        L=w*2.**np.ceil(np.log2(np.maximum(1,A/w)))
        J=w*2.**np.ceil(np.log2(np.maximum(1,C/w)))
        ratio=r*np.minimum(L,J)/(L*J)
        print('rho %.4g min detuning/rho %.7g max core weight %.5g'%(r,min(v),max(ratio)))
        assert max(ratio)<100
def cover():
    for n in [2,6,100,5000]:
        u=rng.normal(size=(n,3));u=u/norm(u,axis=1)[:,None]
        c=.02
        R=.27
        u=u[norm(u-[0,0,1],axis=1)<=R]
        chosen=[]
        for x in u:
            if all(norm(x-y)>c for y in chosen):
                chosen.append(x)
        assert len(chosen)<(R+c/2)**2/(c/2)**2
        for x in u:
            assert min(norm(x-y) for y in chosen)<=c
    print('cap packing PASS')
def rank():
    D=13
    for M in range(150):
        U=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
        L,J=rng.random(2)
        s1=np.sort(rng.random(D))<L
        s2=np.sort(rng.random(D))<J
        V=U*s1[:,None]*s2[None,:]
        P=norm(V,'fro')*np.sqrt(min(sum(s1),sum(s2)))
        assert norm(V,'nuc')<P+1.e-9
    print('core trace inequality PASS')
if __name__=='__main__':
    off();cover();rank();print('PASS')
