"""Small-volume test of the *combined* tilted integrand and its exact area derivative.
Uses the unrestricted contour near alignment, with the full finite Fourier operators.
There is no cutoff derivative in this test.  The finite-spin transfer is evaluated
from the physical Hamiltonian, independently of the Hessian formula.
"""
from math import comb
from functools import reduce
from numpy import sqrt
import numpy as np
from numpy.linalg import norm
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply
from uv_checks import heisenberg,symbols
from trace_checks import P
def unit(x):return x/norm(x,axis=-1,keepdims=True)
L=4
T=4
V=L*T
tau=1/16
rng=np.random.default_rng(142482)
def free():
    k,t=np.meshgrid(np.fft.fftfreq(L)*2*np.pi,np.fft.fftfreq(T)*2*np.pi)
    d,dp,m,w,y=symbols(k,t,tau)
    def f(sym):
        v=np.eye(V).reshape(T,L,V)
        return np.fft.ifft2(sym[:,:,None]*np.fft.fft2(v,axes=(0,1)),axes=(0,1)).reshape(V,V).real
    return ((-1)**np.arange(V))[:,None]*f(-1j*m*w),f(y)
U,K=free()
def tilt(q):
    u=U@q
    a=-np.cross(q,u)
    r=norm(a,axis=-1,keepdims=True)
    def sinc(r):
        return np.where(r==0,1,np.sinh(r)/np.maximum(r,1.e-100))
    C=np.cosh(r)
    h=sinc(r)
    D=np.cosh(.5*r)[:,:,None]*np.eye(2)
    B=.5*sinc(.5*r)[:,:,None]*np.einsum("ia,ajk->ijk",np.cross(q,a),P)
    return C*q+1j*a*h,D+B,D-B,u,a,r,C,h
def area(q,check=False):
    qc,D,Dm,u,a,r,C,h=tilt(q)
    x=np.zeros_like(q); x[:,0]=1
    x[np.abs(q[:,0])>.9]=[0.,1.,0.]
    f=unit(np.cross(x,q))
    g=np.cross(q,f)
    axes=np.stack([f,g],axis=1)
    J=np.zeros((2*V,2*V),complex)
    maxerr=0.
    for k in range(2*V):
        v=np.zeros_like(q);v[k//2]=axes[k//2,k%2]
        Da=-np.cross(v,u)-np.cross(q,U@v)
        adot=(a*Da).sum(1,keepdims=True)
        e2=r**2
        j=np.where(e2<1.e-5,1/3+e2/30+e2**2/840,(C-h)/np.maximum(1.e-50,e2))
        d=C*v+h*adot*q+1j*(Da*h+a*j*adot)
        if check:
            s=2.e-6
            obs=(tilt(unit(q+s*v))[0]-tilt(unit(q-s*v))[0])/(2*s)
            maxerr=max(maxerr,np.max(abs(obs-d)))
        # Coordinates in the projected original axes. Each two-form needs division by C.
        J[:,k]=np.einsum("ia,ija->ij",d,axes).ravel()
    assert maxerr<1.e-8
    assert np.max(abs(D@Dm-np.eye(2)))<1.e-12
    det=np.linalg.det(J)/np.prod(C)
    if check: print("differential error",maxerr,"log area",np.log(det))
    return det
def ket_data(q,S):
    qc,D,Dm,u,a,r,C,h=tilt(q)
    # Frames avoid the south pole in all cases here.
    v=unit(np.stack([1+q[:,2],q[:,0]+1j*q[:,1]],axis=1))
    v[1::2]=v[1::2,::-1].conj()*np.array([-1.,1.])
    vv=np.einsum("ia,ija->ij",v,D)
    vv0=np.einsum("ia,iaj->ij",v.conj(),Dm)
    n=2*S
    def lift(z):
        p=np.stack([sqrt(comb(n,j))*z[:,0]**(n-j)*z[:,1]**j for j in range(n+1)],axis=1)
        return np.array([reduce(np.kron,row) for row in p.reshape(T,L,n+1)])
    return lift(vv),lift(vv0)
def value(fields,S):
    A=heisenberg(S,L)
    B=-tau/S*(A+S*S*L*eye(A.shape[0]))
    k,u=map(np.stack,zip(*(ket_data(q,S) for q in fields)))
    z=u.shape
    y=expm_multiply(B,k.reshape(-1,z[-1]).T).T.reshape(z)
    return np.prod((np.roll(u,-1,axis=1)*y).sum(-1),axis=1)
def main():
    pole=np.zeros((V,3)); pole[:,2]=1
    v=rng.normal(size=(V,3))
    v[:,2]=0.
    small=unit(pole+.03*v)
    fields=[pole,small]
    for t in (lambda a:np.roll(a,1,axis=1),lambda a:a[(-np.arange(T))%T],
              lambda a:a[:,(-np.arange(L))%L],lambda a:-a):
        fields.append(t(small.reshape(T,L,-1)).reshape(V,3))
    z=np.array([area(q,True) for q in fields])*value(fields,2)
    for j in range(2,6):
        err=abs(z[j]/(z[1] if j==4 else np.conj(z[1]))-1)
        print("symmetry",j,"relative error",err)
        assert err<1.e-9
    h=1.e-3
    W=[pole,unit(pole+h*v),unit(pole+h*v/2),small]
    kin=.5*np.sum(v*(K@v))
    det=np.array([area(q) for q in W])
    print("tilted leading curvature",kin)
    last=1.e3
    for S in [1,2,3,4,5,6]:
        p=value(W,S)
        B=-np.log(p/p[0]*det/det[0])*2/S
        m=(16*B[2]-B[1])/(3*h**2)
        diff=abs(m-kin)
        assert diff<last
        last=diff
        direct=np.sum((small*(K@small)))/2
        print("S",S,"curvature",m,"S*err",S*diff,"finite action / kinetic",B[-1]/direct)
        assert B[-1].real>direct*.25
if __name__=="__main__":main()

