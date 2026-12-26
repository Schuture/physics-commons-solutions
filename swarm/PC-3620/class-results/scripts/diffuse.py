"""Poisson counting, flat sign arrays and simultaneous shell control on skew tori."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm,det,inv
from itertools import product
rng=np.random.default_rng(120935)
def cube(n):
    return np.stack(np.meshgrid(*[np.arange(-n,n+1)]*3,indexing='ij'),axis=-1).reshape(-1,3)
def ball(x):
    return np.where(x<.01,1-x*x/10+x**4/280,3*(np.sin(x)-x*np.cos(x))/np.maximum(1.e-20,x**3))
def lattice(B):
    vol=abs(det(B))
    idx=cube(25)
    kk=norm(idx@inv(B),axis=1)
    a=2.25
    r=.31
    n=np.count_nonzero(abs(kk-a)<=r)
    v=2*np.pi*norm(idx@B.T,axis=1)
    ell=min(v[v>0])/(2*np.pi)
    def tr(b):return 4*np.pi/3*b**3*ball(v*b)
    A=tr(a+2*r)-tr(max(a-2*r,0))
    assert max(abs(A)*(1+v)/r)<1.e4
    avg=ball(v*r/4)**4
    assert max(avg*(1+r*v)**8)<30.**8
    hat=A*avg
    f=hat.sum()
    off=sum(abs(hat[v>0]))
    assert n<=vol*(f+.001)
    assert off*r*ell**3<1.e6
    for R in [2*np.pi*ell*2**j for j in range(4)]:
        assert np.count_nonzero(v<2*R)<=(1+2*R/(np.pi*ell))**3
    # approximate the convolution independently by a random displacement
    x=rng.normal(size=(5000,4,3))
    z=np.sum(x/norm(x,axis=2)[:,:,None]*rng.random((5000,4,1))**(1/3),axis=1)*r/4
    ix=idx[abs(kk-a)<3*r]
    D=ix@inv(B)
    vals=[]
    for zz in z.reshape(-1,50,3):
        vals.extend((abs(norm(D[:,None,:]+zz[None,:,:],axis=2)-a)<2*r).sum(axis=0))
    conv=np.mean(vals)/vol
    assert abs(f-conv)<.2
    print('vol %.5g min length %.5g shell/vol %.6g Poisson %.6g convolution %.6g normalized tail %.6g'%(
        vol,ell,n/vol,f,conv,off*r*ell**3))
def poly(n):
    p=q=np.ones(1)
    for _ in range(n):p,q=np.r_[p,q],np.r_[p,-q]
    m=len(p)
    z=np.exp(2j*np.pi*rng.uniform(-1,1,500))
    assert max(abs(abs(np.polyval(p,z))**2+abs(np.polyval(q,z))**2-2*m))<2.e-10
    r=np.arange(-m//2,m//2)
    F=np.stack([abs(np.fft.fft(f)[r])**2/m for f in [p,q]])*np.sinc(r/m)**2
    freq=(2*np.pi*r/m)**2
    ok=abs(np.sqrt(freq[:,None,None]+freq[None,:,None]+freq[None,None,:])-2)<.25
    ac=np.einsum('ijk,ai,bj,ck->abc',ok,F,F,F,optimize=True)/m**3
    print('binary side %d vol-normalized max %.5g power within .25 of 2 mean %.6g max %.6g'%(
        m,F.max()**3,ac.mean(),ac.max()))
    assert F.max()**3<=8+1.e-8 and ac.mean()>1.e-4
def signs():
    # independent random signs on a skew physical cell, over 18 spatial subpieces
    B=np.array([[1.2,.3,-.2],[0.,.93,.45],[0,0,1.3]])
    J=cube(8)
    Q=norm(J@inv(B),axis=1)
    J=J[Q<6];Q=Q[Q<6]
    mesh=np.array([3,3,2])
    ix=np.array(list(product(*map(range,mesh))))
    F=np.exp(-2j*np.pi*((ix+.5)/mesh)@J.T)*np.prod(np.sinc(J/mesh),axis=1)/len(ix)
    assert abs(F).max()**2*len(ix)**2<=1+1.e-12
    r=.19
    samples=rng.choice([-1.,1.],(300,len(ix)))
    coeff=abs(samples@F)**2
    top=np.zeros(len(samples))
    for center in np.linspace(2.,3.,12):
        for width in [r,2*r,4*r]:
            ind=abs(Q-center)<=width
            mean=norm(F[:,ind])**2
            assert mean<=ind.sum()/len(ix)+1.e-11
            a=coeff[:,ind].sum(axis=1)
            assert np.mean(a**5)<=(10*mean)**5
            top=np.maximum(top,a/mean)
    print('skew sign array max shell/expectation %.7g'%top.max())
    for delta in [.5,.15,.01,1.e-6,1.e-30]:
        Y=np.log(2/delta)
        assert (np.ceil(1/delta)+1)*(np.ceil(np.log2(1/delta))+1)*4.**(-np.ceil(20*Y))<=delta**10
        x=rng.uniform(2,np.sqrt(8),1000)
        y=rng.uniform(delta,1,1000)
        c=2+np.rint((x-2)*np.ceil(1/delta))/np.ceil(1/delta)
        a=delta*2**np.ceil(np.log2(y/delta))
        assert np.all(abs(x-c)+np.sqrt(2)*y<=3*a)
    assert np.log10(2)/4+270*np.log10(1080/np.e)<900
if __name__=='__main__':
    lattice(np.diag([1.,1.,1.]))
    lattice(np.array([[2.5,2.2,-.7],[0.,1.35,.9],[0.,0.,1.3]]))
    for n in [3,4,5,6]:poly(n)
    signs()
    print('PASS')
