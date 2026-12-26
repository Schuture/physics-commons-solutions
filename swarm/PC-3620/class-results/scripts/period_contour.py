"""Displaced analytic block and a signed counting integral."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import eigvalsh,eigvals,norm,inv
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import roots_legendre
rng=np.random.default_rng(105579)
pi=np.pi
def tracebranch(A):
    v=eigvals(A)
    assert np.min(np.imag(v))>0
    return np.sum(np.log(v),axis=-1)
def star(A):
    return A.conj().swapaxes(-1,-2)
def one(d):
    n=5
    h=.18*d
    delta=.11*d*d
    a=rng.uniform(.68,1.2,n)*d
    b=rng.uniform(-.15,.15,n)*d*d
    l=rng.uniform(1.7,2.1,n)
    def herm():
        U=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        U=U+U.conj().T
        U-=np.diag(np.diag(U))
        return U/norm(U,2)
    P,Q=herm(),herm()
    def fun(z,u=0.):
        z,u=np.broadcast_arrays(np.asarray(z),np.asarray(u))
        z=z[...,None,None]
        u=u[...,None,None]
        A0=(z*z+2*a*z+b+l*u+u*u)*np.eye(n)
        E=-delta*(P+.4*(u+z)*Q)
        return A0,E
    def G(z):
        A,E=fun(z)
        return tracebranch(A+E)-tracebranch(A)
    def wt(x):
        t=x/h
        p=1-t*t
        return p**4,-8*t*p**3/h,8*p*p*(7*t*t-1)/h**2
    ratios=[]
    for _ in range(20):
        z=rng.uniform(-h,h)+1j*rng.uniform(.005*h,h)
        A,E=fun(z)
        assert abs(np.trace(inv(A)@E))<1.e-12
        v,w=roots_legendre(170)
        v,w=(v+1)*.5,w*.5
        R=inv(A+v[:,None,None]*E)
        value=-np.sum((w*(1.-v))*np.trace(R@E@R@E,axis1=1,axis2=2))
        cost=(w*(1.-v))@np.sum(abs(R)**2,axis=(1,2))*norm(E,2)**2
        ratios.append(abs(value)/cost)
        assert abs(value-G(z))<5.e-7 and abs(value)<=cost
    N=570
    x,w=roots_legendre(N)
    x,w=x*h,w*h
    f,fp,fpp=wt(x)
    top=np.sum(w*(f+1j*h*fp)*G(x+1j*h))
    # Cauchy-Green term at small y is multiplied by y
    t,q=roots_legendre(120)
    y,q=h*(t+1)*.5,q*h*.5
    term=sum(v*r*np.sum(w*fpp*G(x+1j*v)) for v,r in zip(y,q))
    # count the real roots of each increasing ordered eigenvalue
    inner=0.
    for m in [0.,1.]:
        def spec(x):
            A,E=fun(x)
            return eigvalsh(A+m*E)
        assert max(spec(-h))<0 and min(spec(h))>0
        for j in range(n):
            z=brentq(lambda x:spec(x)[j],-h,h,xtol=1.e-15)
            inner+=(2*m-1)*quad(lambda x:wt(x)[0],-h,z,epsabs=1.e-14)[0]
    err=abs((top-term).imag/pi-inner)/h
    print('d %.4g signed count/h %.6g contour error/h %.3g max Taylor ratio %.4g'%(d,inner/h,err,max(ratios)))
    assert err<1.e-6
    # inverse comparison to the Hermitian part and integration in a separate shift
    bound=bound2=0.
    for y in np.geomspace(.04*h,h,7):
        for x in [-.85*h,.3*h,.95*h]:
            v,w=roots_legendre(1400)
            u,w=d*d*.6*v,d*d*.6*w
            A,E=fun(x+1j*y,u)
            A=A+.6*E
            C=(A+star(A))*.5
            J=(A-star(A))/(2j)
            ev=eigvalsh(J)/(d*y)
            assert ev.min()>.5 and ev.max()<4.
            r=np.sum(abs(inv(A))**2,axis=(1,2))
            s=(1./(eigvalsh(C)**2+(d*y)**2)).sum(axis=-1)
            assert max(r/s)<12.
            assert (w@r)*d*y<10*n
            bound=max(bound,max(r/s))
            bound2=max(bound2,(w@r)*d*y/n)
    print('  max inverse comparison %.5g max integrated d*y/n factor %.6g'%(bound,bound2))
def support():
    n=70000
    for d in (.02,.001,1.e-5):
        eps=1.e-4
        s=rng.uniform(-.003,.003,(n,2))
        B=rng.uniform(-eps*d,eps*d,(n,2))
        C=rng.uniform(-eps*d/2,eps*d/2,(n,2))
        b=B-s
        c=C-s
        p=rng.uniform(-d,d,(n,2))+b
        g=(abs(p-c).max(axis=1)>=d/2)
        p,b,c=p[g],b[g],c[g]
        z=np.argmax(abs(p-b),axis=1)
        j=np.arange(len(p))
        sig=np.sign((p-b)[j,z])
        lo=np.maximum(-b-eps*d,-c-eps*d/2)
        hi=np.minimum(-b+eps*d,-c+eps*d/2)
        q=rng.uniform(lo,hi)
        w=(p+q)[j,z]*sig/d
        assert w.min()>.49 and w.max()<1.01
        print('d %.4g per-block signed radial coordinate / d [%.6g,%.6g]'%(d,w.min(),w.max()))
if __name__=='__main__':
    for d in [.18,.04,.002]:one(d)
    support()
    print('PASS')
