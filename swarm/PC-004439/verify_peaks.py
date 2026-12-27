#!/usr/bin/env python3
"""Peak loss, simultaneous recurrence and small-g statistics checks."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
from math import pi,comb
import itertools
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
from verify_hierarchy import unitary,eigen,configs

seed=443923
rng=np.random.default_rng(seed)
def omega(x,g):
    return np.arctan2(np.hypot(np.sin(g),np.cos(g)*np.sin(x)),np.cos(g)*np.cos(x))
def weight(x,g):
    return 1./(1.+(np.sin(x)/np.tan(g))**2)
def orbit():
    worst=np.zeros(6)
    for n in (1,2,3,4,5):
        for _ in range(10):
            g=rng.uniform(.005,.32)
            J=rng.uniform(-.9,.9,n-1)
            h=rng.uniform(-pi,pi,n)
            j=n//2
            U=unitary(h,J,np.repeat(g,n))
            Z=np.diag(configs(n)[:,j])
            z,Q=eigen(U)
            Zq=Q.conj().T@Z@Q
            y=np.conj(z)[:,None]*z
            N=rng.integers(20,137)
            M=rng.integers(1,N)
            zz=y[None,:,:]**np.arange(N)[:,None,None]
            A=np.sum(abs(Zq)**2*(1-zz.real),axis=(1,2))/len(z)
            L=np.cumsum(A)/np.arange(1,N+1)
            d=np.sum(np.arange(1,N+1)*L)*2/N**2
            B=Zq*zz.mean(axis=0)
            bn=norm(B,'fro')**2/len(z)
            diff=norm(Zq-B,'fro')**2/len(z)
            vals=[abs(bn-1+d),abs(diff-2*L[-1]+d),
                  norm(y**M*B-B,'fro')/(2*M*np.sqrt(len(z))/N),
                  max(A[:M+1])/(2*(np.sqrt(diff)+M/N)**2),
                  np.mean(abs(Zq.diagonal())**2)/bn]
            if n==1:
                pred=2*weight(h[0],g)*np.sin(np.arange(N)*omega(h[0],g))**2
                worst[-1]=max(worst[-1],np.max(abs(pred-A)))
            worst[:-1]=np.maximum(worst[:-1],vals)
    print("triangular identities, sum shift, peak and memory ratios, one spin",worst)
    assert max(worst)<1.000001 and max(worst[[0,1,5]])<1e-10
def recurrence():
    worst=np.zeros(7)
    kept=0
    for m in (1,2,3,4):
        signs=np.array(list(itertools.product((1,-1),repeat=m)))
        for _ in range(10):
            deg=2**m
            k=rng.integers(-3,4,m)
            if sum(k)%2==0: k[0]+=1
            d=rng.uniform(-1.,1.,m)
            if rng.random()<.4: d[:2]=.5
            v=signs@k
            assert (abs(v)>=1).all()
            # evaluate the norm polynomial on a circle, checking integer
            # leading coefficient and all modes above degree 2^m
            z=3.*np.exp(1j*np.arange(127)*2*pi/127)
            vals=np.prod((signs*k)@np.sqrt(1+(z[None,:]+d[:,None])**2),axis=0)
            co=np.fft.fft(vals)/len(z)/3.**deg
            worst[0]=max(worst[0],abs(co[deg]/np.prod(v)-1.))
            worst[1]=max(worst[1],max(abs(co[deg+1:]))/abs(np.prod(v)))
            x=rng.uniform(-1.,1.)
            freq=np.hypot(1.,x+d)
            g=rng.uniform(.002,.02)
            om=omega(g*(x+d),g)
            err=max(abs(om/g-freq))
            worst[2]=max(worst[2],err/(g*g*(1+max(abs(x+d)))**3))
            # Product kernel and Fourier-positivity test
            M=2
            N=500
            F=np.arange(1-N,N)
            c=np.array([comb(2*M,M+j)/4**M for j in range(-M,M+1)])
            grid=np.array(list(itertools.product(range(-M,M+1),repeat=m)))
            z=grid@om
            mass=np.prod(c[grid+M],axis=1)
            odd=(grid.sum(axis=1)%2==1)
            avg=np.prod(np.sin(F[:,None]*om)**(2*M),axis=1)
            val=np.sum(avg*(N-abs(F)))/N**2
            fourier=mass*(np.sinc(N*z/pi)/np.sinc(z/pi))**2
            worst[3]=max(worst[3],abs(val-np.sum(fourier*(1.-2*odd))))
            u=min(abs(np.sin(z[odd])))
            worst[4]=max(worst[4],max(fourier[odd]/mass[odd])*(u*N)**2)
            assert val>=c[M]**m-1./(u*N)**2-1.e-11
            if max(avg)>.5*c[M]**m:
                kept+=1
                n=F[np.argmax(avg)]
                worst[5]=max(worst[5],max(np.cos(n*om)**2)*M/np.log(2/c[M]**m))
            # upper bound via polynomial roots (lengths on fine real grid)
            y=np.linspace(-1.,1.,10001)
            f=k@np.hypot(1.,y[None,:]+d[:,None])
            small=1.e-4
            measure=np.count_nonzero(abs(f)<small)*.0002
            radius=(small*(3.*np.sum(abs(k)))**(deg-1))**(1./deg)
            worst[6]=max(worst[6],measure/(2*deg*radius+.0002*deg))
    b=1/500
    print("polynomial coefficient and leakage, expansion ratio, kernel error,"
          " odd cap, attainment ratio, grid mass",worst,"peak cases",kept)
    print("odd small ball exponent",(1./4-30*b)/16-4*b,
          "central cost",4*b,"negative cost",2*(1./3-1./4))
    assert min((1./4-30*b)/16-4*b,1./6-4*b)>b and kept>5
    assert np.isfinite(worst).all()
    assert max(worst)<1.00005 and max(worst[[0,1,3]])<1.e-7
def statistics():
    worst=np.zeros(5)
    for g in (.14,.04,.01,.0025):
        h=np.pi*(np.arange(2**16)+.5)/2**16
        s=np.sin(g)
        rho=((1-s)/(1+s))**2
        for j in (.46,g,.013,.78):
            shift=j*np.array([-2.,0,0,2.])
            diff=shift[:,None]-shift
            A=np.mean(weight(h[:,None]+shift,g),axis=1)
            sec=s*s*np.mean((1-rho**2)/((1-rho)**2+4*rho*np.sin(diff)**2))
            worst[0]=max(worst[0],abs(np.mean(A**2)-sec))
            worst[1]=max(worst[1],abs(np.mean(A)-s))
            c=1.25
            u=np.mean(-np.expm1(-c*A))
            # arctan transform creates narrow peaks. Refine in chunks
            accum=0.
            steps=int(np.ceil(.0002/(g*g)))
            for k in range(steps):
                x=np.tan((h+k*pi)/steps-pi/2.)
                B=np.mean(weight(np.arctan(s*x[:,None,None])+diff,g),axis=-1)
                accum+=np.mean(-np.expm1(-c*B)/B)
            w=s*accum/steps
            worst[2]=max(worst[2],abs(w-u))
            L=int(.8/g)
            worst[3]=max(worst[3],(-L*np.log1p(-u)-L*u)/(L*u*u))
            if j==g:
                v=sec/g
                worst[4]=max(worst[4],abs(v-13/40)/g)
                print("g",g,"ray second moment/g %.9f"%v)
    def lap(c,x):
        a=np.mean(1/(1+(x+np.array([-2.,0.,0.,2.]))**2))
        return -np.expm1(-c*a)
    c=1.25
    val,err=quad(lambda x:lap(c,x)/pi,-np.inf,np.inf)
    print("limit Laplace exponent for Lg=1 and argument 1.25 %.9f"%val,
          "quadrature err %.1g"%err)
    print("kernel second and first moment errors, change of measure,"
          " log remainder and second-moment limit ratios",worst)
    assert max(worst[:3])<1.e-10 and max(worst)<1.
if __name__=='__main__':
    print("seed",seed)
    orbit()
    recurrence()
    statistics()
