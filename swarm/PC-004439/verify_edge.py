#!/usr/bin/env python3
"""Numerical checks of the geometric and tracial estimates in NOTES §1.1."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from math import exp,log,pi
from verify_hierarchy import eigen,unitary,configs
from verify_curvature import core
rng=np.random.default_rng(443959)
def laws():
    err=0.
    for p in (.01,.33,.62,.96):
        for n in (1,2,5,37,124):
            # sum over the total number of failures, each split equiprobable
            exact=1-sum((k+1)*p**2*(1-p)**k for k in range(n))
            model=(1-p)**n*(1+n*p)
            err=max(err,abs(exact-model))
    print("geometric tail error %.4g"%err)
    assert err<1.e-12
    ratios=np.zeros(5)
    for K in (log(2),2*log(2)):
        for c in (3.01,3.4,4.):
            for v in (25.,50.,200.,10000.,1.e6):
                # v=log m. Evaluate the scales in units of y_m.
                L=v-log(v)
                n=(1-6/v)/K
                np0=n*K*(L+c*log(L))
                ratios[0]=max(ratios[0],exp(log(1+np0)-np0+v+(c-2)*log(v)-12))
                # log(y_m/y_{m-1}) has leading order 1/v
                dy=(v-1)/v**2
                ratios[1]=max(ratios[1],(1-2/v)*exp(dy))
                ratios[2]=max(ratios[2],((1-6/v)+1.999/v)/(1-4/v))
                ratios[3]=max(ratios[3],((1-4/v)+1.999/v)/(1-2/v))
                i=v/log(2.)
                pL=K*(L+c*log(L))/(2*v*i**(1/3))
                ratios[4]=max(ratios[4],((.1/i**(1/3))/(1-exp(-pL)))**2)
    print("length, consecutive scale, two time margins, annulus ratios",ratios)
    assert max(ratios)<1.
    for c in (3.1,4.):
        out=[]
        for v in (20.,200.,2000.,20000.):
            L=v-log(v)
            a=(1-6/v)*(L+c*log(L))
            out.append(log(1+a)-a+v+(c-2)*log(v))
        print("scaled log length failure c",c,*(f"{x:.5f}" for x in out))
    # Geometric sequence of annuli for the obstruction.
    for i in (3.,10.,3000.,1.e7):
        z=3*((i-1)*log(i-1)-i*log(i))
        assert z<=-3*log(i)+1.e-10

def tracial():
    errs=np.zeros(5)
    for n in (1,2,3):
        d=2**n
        A=np.diag(configs(n)[:,0])
        for _ in range(12):
            h=rng.uniform(-2,2,n)
            J=rng.uniform(.18,.62,n-1)
            g=rng.uniform(.11,.54,n)
            V=unitary(h,J,g)
            z,Q=eigen(V)
            a=Q.conj().T@A@Q
            obs=np.diag(a)
            trace=abs(np.trace(V@A)/d)
            errs[0]=max(errs[0],trace/(np.linalg.norm(obs)/np.sqrt(d)))
            chord=abs(z[:,None]-z)
            np.fill_diagonal(chord,1.)
            coeff=np.abs(a)**2
            np.fill_diagonal(coeff,0.)
            cost=2*np.sum(coeff/chord)/d
            errs[1]=max(errs[1],abs(cost-core(V,A)[-1]/d))
            for N in (1,4,17,1024):
                q=z[:,None].conj()*z
                f=(1-q**N)/(N*chord)
                err=np.sum(coeff*abs(f)**2)/d
                errs[2]=max(errs[2],err*N/cost)
            # trace coefficient and conditional sublevel with both harmonics
            j=n-1
            T=np.arange(1201)*2*pi/1201
            Y=np.trace(V@A)/d
            a0=(V.diagonal()*A.diagonal())/d
            phases=configs(n)[:,j]
            b=a0[phases==1].sum();c=a0[phases==-1].sum()
            f=b*np.exp(-1j*T)+c*np.exp(1j*T)
            errs[3]=max(errs[3],abs(f[0]-Y))
            for w in (.02,.1,.25,.48):
                # relative to larger of two given coefficients
                errs[4]=max(errs[4],np.mean(abs(f)<w*max(abs(b),abs(c)))/w)
    print("trace, curvature normalization, geometric mean, field release and sublevel",errs)
    assert max(errs)<1.0000001 and max(errs[[1,3]])<1.e-9
if __name__=="__main__":
    print("seed 443959")
    laws()
    tracial()

def abel():
    err=np.zeros(6)
    # Test Abel filter, pinching pencil and exceptional-dimension interpolation.
    for L in (2,10,50,1600):
        z=np.exp(1j*np.r_[np.linspace(.0001,pi,2000),1./L,1.e-10/L])
        D=abs(1-z)
        F=1/abs(L-(L-1)*z)
        err[0]=max(err[0],max(np.minimum(1.,2/(L*D))/F)/np.sqrt(5.))
        err[1]=max(err[1],max(F**2*D*L/2))
        for n in (1,2,3):
            d=2**n
            x=rng.uniform(.1,.9)
            g=2*np.arctan(x)
            h=rng.uniform(0.,2*pi,n)
            J=rng.uniform(.09,.5,n-1)
            Z=np.diag(configs(n)[:,0])
            U=unitary(h,J,[g]*n)
            alpha=np.kron(U.conj().T,U.T)
            z,W=eigen(U)
            q=W.conj().T@Z@W
            T=(W*q.diagonal())@W.conj().T
            G=np.linalg.solve(L*np.eye(d*d)-(L-1)*alpha,Z.ravel()).reshape(d,d)-T
            G0=W@(q/(L-(L-1)*z.conj()[:,None]*z)-np.diag(q.diagonal()))@W.conj().T
            err[2]=max(err[2],np.linalg.norm(G-G0))
            e=np.exp(1j*(2*pi/16)*np.arange(16))*.05
            if d<=4:
                # sample numerator and denominator as polynomials in pencil variable
                num=[];den=[]
                for a in e:
                    Q=np.eye(d*d)-(1-a)*alpha
                    f=np.linalg.det(Q)
                    den.append(f/a**d)
                    num.append(f/a**d*a*np.linalg.solve(Q,Z.ravel()))
                out=np.mean(num,axis=0)/np.mean(den)
                err[3]=max(err[3],np.linalg.norm(out-T.ravel()))
            U0=unitary(h,J,[0.]*n)
            err[4]=max(err[4],abs(np.trace(U@Z)-np.cos(g)**n*np.trace(U0@Z)))
    for k in (.71,1.,2.,3.,6.,9.):
        for sigma in (1,2):
            if k<=sigma*log(2):continue
            h=2*log(2)/k
            L=1-sigma*log(2)/k
            d=2*log(2)/(k+(2-sigma)*log(2))
            assert 0<d<1
            err[5]=max(err[5],abs((1-d)*h-L*d))
            assert (1-(1+d)/2)*h<L*(1+d)/2
    print("Abel bound, integral, resolvent, pencil, trace and Hausdorff exponent",err)
    assert max(err)<1.0000001 and max(err[2:])<1.e-8
if __name__=="__main__":abel()
