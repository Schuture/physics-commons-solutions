#!/usr/bin/env python3
"""Tests for the rare-resonance proof and for the time-uniform profile.
No tests at this precision can probe the asserted asymptotic small-g window."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.linalg import expm, schur
from scipy.optimize import linear_sum_assignment
from numpy.linalg import norm
from verify_kam import spin_basis
from math import pi

seed=443905
rng=np.random.default_rng(seed)


def geom(theta,n):
    t=np.remainder(theta+pi,2*pi)-pi
    return np.exp(.5j*(n-1)*t)*np.sinc(n*t/(2*pi))/np.sinc(t/(2*pi))


def loss(u,z,n):
    s,q=schur(u,output="complex")
    a=np.angle(s.diagonal())
    zz=q.conj().T@z@q
    return np.sum(abs(zz)**2*(1-geom(a[:,None]-a[None,:],n).real))/len(a)


def single(theta,g,n):
    omega=np.arctan2(np.hypot(np.sin(g),np.cos(g)*np.sin(theta)),
                     np.cos(g)*np.cos(theta))
    return (np.sin(g)/np.sin(omega))**2*(1-geom(2*omega,n).real)


def test_average():
    worst = [0.,0.,0.]
    X,s=spin_basis(1)
    z=np.diag(s[:,0])
    for _ in range(100):
        t,g=rng.uniform(-pi,pi),rng.uniform(.005,.2)
        U=expm(-1j*g*X[0])@expm(-1j*t*z)
        n=rng.integers(1,20000)
        err=abs(single(t,g,n)-loss(U,z,n))
        a=rng.uniform(-pi,pi,2000)
        b=a+rng.uniform(-1,1,2000)*10**rng.uniform(-7,0,2000)
        lip=np.max(abs(geom(a,n)-geom(b,n))*abs(np.expm1(1j*a))
                   /abs(np.expm1(1j*(a-b))))
        F=geom(a,n)
        fejer=np.abs(F)**2
        m=rng.integers(1,500)
        th=a[:15]
        ident=(2*sum(k*geom(th,k).real for k in range(1,m+1))
               -m)/m**2
        # Triangular average = (2 sum_{k=1}^m k A_k - m)/m^2
        ferr=np.max(np.abs(ident-abs(geom(th,m))**2))
        worst=np.maximum(worst,[err,lip,ferr])
    print("one-spin line error, phase ratio, triangular mean error",worst)
    assert worst[0]<1.e-8 and worst[1]<2.001 and worst[2]<1.e-10


def test_profile():
    # Uniform variable v=arctan(tan(theta)/sin(g)).
    N=200003
    v=pi*((np.arange(N)+.5)/N-.5)
    u=np.tan(v)
    for g in (.12,.04,.01,.002):
        th=np.arctan(np.sin(g)*u)
        x=g*np.hypot(1.,u)
        om=np.arctan(np.tan(g)*np.hypot(1.,u))
        w=np.sin(g)**2/(np.sin(g)**2+(np.cos(g)*np.sin(th))**2)
        jac=np.sin(g)*(1+u*u)/(1+np.sin(g)**2*u*u)
        assert np.max(abs(w*jac-np.sin(g)))<1.e-12
        maxratio=[0.,0.,0.]
        for n in (1,4,39,420,1999,9011):
            f=1-geom(2*om,n).real
            f0=1-np.sinc(2*n*x/pi)
            err=np.max(abs(f-f0)/np.minimum(1.,x))
            avg=np.sin(g)*np.mean(f)
            target=g*np.mean(f0)
            maxratio=np.maximum(maxratio,[err,abs(avg-target)/(g*g*(1+abs(np.log(g)))),
                                          n*abs(avg-np.sin(g))])
        print("g=%.3g local, profile, large-time ratios"%g,np.round(maxratio,6))
        assert maxratio[0]<4 and maxratio[1]<4 and maxratio[2]<2


def test_groups():
    # Groups for (i) a single near-resonant flip and (ii) a two-spin resonance
    # in a 4-spin irregular box. Each non-retained flip has zero group block.
    n=4
    x,s=spin_basis(n)
    d=len(s)
    ratios=np.zeros(5)
    counts=[]
    g=1.e-5
    rho=g**.62
    tiny=g**1.05
    threshold=g**(2-2/500-.62)
    for flips in ((1,),(1,2)):
        success=0
        for _ in range(400):
            h=rng.uniform(-pi,pi,n)
            J=rng.uniform(-.9,.9,n-1)
            f=tuple(flips)
            state=np.ones(n)
            state[list(f)]*=-1
            def energy(s):
                return s@h+(s[...,1:]*s[...,:-1])@J
            h[f[0]]+=.5*(energy(state)-energy(np.ones(n)))+1.35*g
            en=energy(s)
            # Pair each configuration only along the selected signed direction.
            target=np.zeros(n)
            target[list(f)]=1.
            diff=.5*(s[:,None,:]-s[None,:,:])
            same=(np.all(diff==target,axis=-1)|np.all(diff==-target,axis=-1)
                  |np.eye(d,dtype=bool))
            gaps=abs(np.expm1(1j*(en[:,None]-en)))
            if np.min(gaps[~same])<rho or np.min(gaps+4*np.eye(d))<tiny:
                continue
            A=np.diag(np.exp(-1j*en))
            retained=g*x[f[0]] if len(f)==1 else np.zeros_like(x[0])
            V=g*np.sum(x,axis=0)-retained
            assert np.max(abs(V[same]))==0
            U0=expm(-1j*retained)@A
            W=rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
            W+=W.conj().T
            W*=threshold/norm(W,2)
            U=expm(-1j*W)@expm(-1j*V)@U0
            a,q=schur(U0,output="complex")
            b,p=schur(U,output="complex")
            a,b=a.diagonal(),b.diagonal()
            aa,bb=linear_sum_assignment(abs(a[:,None]-b[None,:]))
            b,p=b[bb],p[:,bb]
            overlaps=np.abs((q.conj().T@p).diagonal())
            angles=np.sqrt(np.maximum(0.,2-2*overlaps))
            delta=norm(U-U0,2)
            r=norm(V,2)
            E=threshold+r*r/2.
            gapout=rho-2*g
            eps=E+2*delta**2/gapout
            groupmax=0.
            for j in range(d):
                i=np.argmax(abs(q[:,j]))
                group=same[i,:]
                outside=norm(p[~group,j])
                groupmax=max(groupmax,outside*gapout/delta)
            corr=max(abs(a-b))
            ratio=angles.max()*tiny/eps
            z=np.diag(s[:,1])
            m=12345
            F0=loss(U0,z,m)
            F=loss(U,z,m)
            major=(eps/tiny)**2+np.sqrt(max(F0,0.))*eps/tiny+F0*eps/tiny
            nref=np.sum(abs(q.conj().T@z@q)**2*(1-np.eye(d)))/d
            sumerr=abs(F-F0)
            if len(f)==1:
                hz=h[1]+J[0]*s[:,0]+J[1]*s[:,2]
                assert abs(np.mean(single(hz,g,m))-F0)<1.e-9
            else:
                assert abs(F0)<1.e-10
            ratios=np.maximum(ratios,[groupmax,corr/eps,ratio,
                                      sumerr/major,nref])
            success+=1
            if success==35:
                break
        counts.append(success)
    print("kept pairs of both kinds",counts)
    print("outside, eigenvalue, column, loss ratios and reference mass",np.round(ratios,7))
    assert min(counts)>=20 and ratios[0]<=2.1 and ratios[1]<=4. and ratios[2]<8.


def test_boundary():
    # The unitary exterior to the cut need not have localized eigenvectors.
    # Here Z on site 2 is internal. Operator A is affected by the internal
    # block, the scalar exterior phase drops out. A truncated R commutes
    # with any unitary supported at sites 4,5 on this trajectory.
    x,s=spin_basis(6)
    z=np.array([np.diag(v) for v in s.T])
    E=expm(-1j*.33*z[4]@z[5])
    Uo=expm(-1j*.2*x[5])
    E0=expm(-1j*.11*x[4])@E@expm(1j*.11*x[4])
    H=sum(z[i]*(i*.4+.1) for i in (0,1,3,4))
    W=.02*x[2]@z[1]
    B=expm(-1j*.3*x[2])@expm(-1j*.6*z[2]@z[3])
    R=expm(-1j*H)@expm(-1j*W)@B
    eps=1.e-6
    Wfull=W+eps*x[2]@z[4]
    Rfull=expm(-1j*H)@expm(-1j*Wfull)@B
    A=z[2]
    err=0.
    for n in (2,7,30,100):
        def evolve(U):
            u=np.linalg.matrix_power(U,n)
            return u.conj().T@A@u
        assert norm(evolve(R@Uo@E0)-evolve(R),2)<1.e-11
        err=max(err,norm(evolve(Rfull@Uo@E0)-evolve(R),2)/(2*n*eps))
    print("boundary propagation ratio %.6g"%err)
    assert err<=1.00001


if __name__=="__main__":
    print("seed",seed)
    test_average()
    test_profile()
    test_groups()
    test_boundary()
