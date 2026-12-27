#!/usr/bin/env python3
"""Numerical checks of the two-point estimates for the interval criterion.
No search over spatial histories, no certification of the hypothesis S.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import pi
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm, schur
from scipy.optimize import linear_sum_assignment
from verify_periodic import evolve, herm
from verify_kam import spin_basis

seed = 443907
rng = np.random.default_rng(seed)


def maxnorm(a):
    return np.max(np.linalg.norm(a,ord=2,axis=(-2,-1)))


def spectrum(u, ref=None):
    d,q=schur(u,output="complex")
    z=np.diag(d)
    if ref is not None:
        ii,jj=linear_sum_assignment(abs(ref[:,None]-z))
        assert (ii==np.arange(len(z))).all()
        return z[jj],q[:,jj]
    return z,q


def minsep(z):
    return np.min(abs(z[:,None]-z)+4*np.eye(len(z)))


def data(n):
    X,s=spin_basis(n)
    z_ops=[np.diag(w) for w in s.T]
    g=rng.uniform(.01,.28,n)
    bonds=rng.uniform(-.22,.22,n-1)
    bond=np.diag((s[:,1:]*s[:,:-1])@bonds)
    kick=sum(w*x for w,x in zip(g,X))
    def profile(h):
        return 2*np.array([np.diag(s@h)+bond,kick])
    def U(h):
        return expm(-1j*kick)@expm(-1j*(np.diag(s@h)+bond))
    return z_ops,profile,U


def test_spectral():
    worst=np.zeros(6)
    angles=[]
    for n in (1,2,3,4):
        for _ in range(35):
            ops,profile,U=data(n)
            h=rng.uniform(-pi,pi,n)
            z,q=spectrum(U(h))
            sg=minsep(z)
            v=np.array([np.diag(q.conj().T@p@q).real for p in ops])
            grad=v[:,:,None]-v[:,None,:]
            maxgrad=np.max(abs(grad),axis=0)
            m=min(sg,np.min(maxgrad+4*np.eye(len(z))))
            angles.append(m)
            assert m>0
            i,j=np.triu_indices(len(z),1)
            k=np.argmin(maxgrad[i,j])
            a,b=i[k],j[k]
            x=np.argmax(abs(grad[:,a,b]))
            e=np.zeros(n)
            e[x]=1
            d=min(.01,m*m/64)
            h2=h+d*e
            w,r=spectrum(U(h2),z)
            wd=abs(w-z)
            v2=np.diag(r.conj().T@ops[x]@r).real
            phase=-np.angle(w/z)
            error=abs(phase[a]-phase[b]-d*grad[x,a,b])
            f=np.diag((q.conj().T@U(h).conj().T@(U(h2)-U(h))/d@q)).imag
            # sin d / d correction for the exact finite displacement
            errors=[np.max(wd)/d, np.max(abs(v2-v[x]))*sg/(4*d),
                    error*sg/(8*d*d+2e-14), np.max(abs(v[x]+f/np.sinc(d/pi))),
                    abs(phase[a]-phase[b])/(2*d), 0.5*m*d/abs(phase[a]-phase[b])]
            worst=np.maximum(worst,errors)
            assert errors[3]<1e-4 and max(errors)<1.00005
            # Field gauge e^{i b(s)D_h} for the two layers
            period=evolve(profile(h))
            assert maxnorm(period[-1]-U(h))<2.e-13
            Dh=sum(hh*p for hh,p in zip(h,ops))
            B=expm(1j*Dh/2)
            assert maxnorm(B@period[1]-expm(-.5j*Dh-1j*(profile(h)[0]/2-Dh)))<2e-13
            K=profile(h)[1]
            G=B@K@B.conj().T
            assert maxnorm(0.5j*(ops[x]@G-G@ops[x]))<.560001
    print("level speed, velocity variation, Taylor ratio, HF error, slope upper"
          " and inverse-slope ratios",worst)
    print("minimum of m(B) in tests by length for 1,2,3,4 spins",
          np.min(np.reshape(angles,(4,-1)),axis=1))


def test_tail():
    worst=np.zeros(5)
    for n in (2,3,4,5):
        for _ in range(30):
            ops,profile,U=data(n)
            h=rng.uniform(-pi,pi,n)
            z,q=spectrum(U(h))
            gap=minsep(z)
            grad=np.array([np.diag(q.conj().T@p@q).real for p in ops])
            i,j=rng.choice(len(z),size=2,replace=False)
            x=np.argmax(abs(grad[:,i]-grad[:,j]))
            slope=grad[x,i]-grad[x,j]
            m=min(.9,gap,abs(slope))
            e=np.zeros(n)
            e[x]=1
            d=min(.003,m*gap/128)
            h2=h+e*d
            block=len(z)
            R0,Rdot=[np.array([herm(block),herm(block)]) for _ in range(2)]
            basis=herm(block)
            eps=min(gap**2/4096,m*gap/4096)
            r=eps*R0
            r1=r+d*eps*Rdot
            w=expm(1j*d*basis)
            f0=profile(h)
            f1=w.conj().T@profile(h2)@w
            a=f0-r
            a1=f1-r1
            za,pa=spectrum(evolve(a)[-1],z)
            za1,pa1=spectrum(evolve(a1)[-1],za)
            z1,p1=spectrum(evolve(f1)[-1],z)
            D=maxnorm(a1-a)
            rho=max(maxnorm(r),maxnorm(r1))
            dr=maxnorm(r1-r)
            assert D+rho<gap/8
            ph=-np.angle(z1/z)
            phi=-np.angle(za1/za)
            ratio=max(abs(ph-phi))/(dr+16*rho*D/gap+1.e-14)
            proj=np.array([norm(np.outer(y,y.conj())-np.outer(x,x.conj()),2)
                           for x,y in zip(q.T,pa.T)])
            correction=rng.uniform(-1.,1.)*d*m/16
            val=phi[i]-phi[j]+correction
            worst=np.maximum(worst,[np.max(proj)*gap/(2*rho),
                   max(abs(za-z))/rho,max(abs(za1-za))/D,ratio,.5*m*d/abs(val)])
    print("moving frame tests. Projection ratio, deleted-tail shift ratio,"
          " generator ratio, two-point difference of shifts, inverse ratio",worst)
    assert max(worst)<1.0001


def test_angular_integral():
    h=np.linspace(-pi,pi,32768,endpoint=False)+pi/32768
    xi=17./19.
    worst=np.zeros(3)
    for g in (.005,.17):
        phi=2*np.arccos(np.cos(g)*np.cos(h))
        v=2*np.cos(g)*np.sin(h)/np.sin(phi/2)
        for eta in (.1,.35,.6):
            for t in (.23,1.,3.5):
                d=abs(np.sin(.5*(phi-t)))
                good=(abs(v)>eta)
                # Here a split into two monotone intervals gives 2u/eta.
                for u in (.02,.08,.17,.44):
                    ratio=np.mean(good & (d<u))*eta/(2*u)
                    worst[0]=max(worst[0],ratio)
                # clip away sampling resolution for this Riemann sum check
                f=np.maximum(d,.001)
                worst[1]=max(worst[1],np.mean(f**(-xi)*good)*(1-xi)*(eta/2)**xi)
                ps=[f,np.roll(f,13),np.roll(f,26)]
                left=np.mean((np.prod(ps,axis=0))**(-xi/3)*good)
                right=np.prod([np.mean(j**(-xi)*good)**(1/3) for j in ps])
                worst[2]=max(worst[2],left/right)
    print("one-angle small ball, truncated fractional integral, Holder ratios",worst)
    assert max(worst)<1.001


def test_budgets():
    # natural logarithms of the ratios. The constants concern the algebra
    # of the exponents only. No smallness threshold for the theorem is fitted.
    rng2=np.random.default_rng(seed+11)
    beta=.999
    K=100
    a=1/(10000*K)
    lne=-25.
    lnd=-1.
    b=64.
    bs=b*(1+beta)/beta
    lng=-1.e6
    worst=np.full(5,-np.inf)
    for k in range(11):
        L=(1.+beta)**k
        M=L*(1.+beta/2)
        L1=L*(1.+beta)
        for _ in range(50):
            u=rng2.uniform(L,L1)
            r=rng2.uniform(beta*L,beta*u)
            p=(u-r)*(lng-lnd)-(2*u+rng2.uniform(0.,L)*2)*lne
            inc=np.log(4.)+p
            assert inc<np.log(.5)
            n=rng2.integers(1,19)
            a0=np.logaddexp(-n*np.log(2.)-b*L*lne,
                         np.log(n)-(n-1)*np.log(2.)-(b+11)*L*lne)
            a1=np.logaddexp(-b*M*lne,np.log(2.)-b*L*lne)
            worst=np.maximum(worst,[inc-np.log(.5),a0+b*M*lne,a1+b*L1*lne,
                               lng-lnd-(1+bs+32*K)*lne, 12*6*K*a-.5])
    print("algebraic log margins. Crowded, both half steps, decay, moment exponent",worst)
    assert max(worst)<0.


if __name__=="__main__":
    print("seed",seed)
    test_spectral()
    test_tail()
    test_angular_integral()
    test_budgets()
