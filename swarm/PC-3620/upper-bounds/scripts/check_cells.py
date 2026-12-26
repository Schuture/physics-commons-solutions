#!/usr/bin/env python3
"""3D tests of vector symbols, fine squares, and two interaction evolutions."""
import os
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
import scipy.linalg as la
from math import pi,sqrt
from check_charts import frame, G
rng=np.random.default_rng(97587)
stats={}
def check(k,a,b,etol=1e-11):
    assert a<=b+etol*max(1,abs(b)),(k,a,b)
    n,m=stats.get(k,(0,0))
    stats[k]=n+1,max(m,a/b if b>1e-15 else 0.)
def eq(k,x,y,tol=1e-10):
    check(k,la.norm(x-y),tol*max(1,la.norm(y)),1e-13)
def adj(x):
    return x.conj().T
def unit(x):
    return x/la.norm(x)
def d(p):
    return np.sqrt(1-p@p)
def M(p,s):
    return frame(p,s)*G(p)
def herm(n):
    h=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    a=(h+adj(h))/2
    return a/la.norm(a,2)
def trace(x):
    return la.svdvals(x).sum()
def rotation_band():
    for i in range(800):
        p=unit(rng.normal(size=2))*rng.uniform(0,.9)
        q=unit(rng.normal(size=2))*rng.uniform(0,.9)
        u=q-p
        s=(-1)**i
        Ch=M(q,s).T@M(p,s)-G(q)*G(p)*np.eye(2)
        check('two-polarization correction',la.norm(Ch),128*la.norm(u))
        v=unit(u)
        check('directional detuning slope',la.norm(u), abs((p/d(p)-q/d(q))@v))
        w=(rng.normal(size=2)+1j*rng.normal(size=2))
        T=rng.uniform(2,50)
        Q=max(la.norm(u),1/T)
        w=w/np.max(abs(w))*2**(-12)/(T*Q)
        check('complex kinetic shift',abs((d(p+w)-d(q+w))-(d(p)-d(q))),1/(16*T))
        check('complex frame multiplier',la.norm(M(p+w,s)),8)
        check('complex frame derivative',la.norm(M(p+w,s)-M(p,s)),128*la.norm(w))
    # A bivariate check of the entrywise Taylor product with reversal
    for k in range(120):
        p=unit(rng.normal(size=2))*rng.uniform(.02,.7)
        u=unit(rng.normal(size=2))*rng.uniform(.00001,.0005)
        v=unit(rng.normal(size=2))*rng.uniform(.00001,.0005)
        T=120
        def term(p,u,s):
            delta=(2*p@u+u@u)/(d(p)+d(p+u))
            return G(p+u)*G(p)*np.exp(1j*s*delta)
        a=lambda p:term(p,u,.3*T)
        b=lambda p:term(p,v,.82*T)
        def diff(fun,z,w):
            rho=.012
            s=np.arange(32)*2*pi/32
            w1,w2=np.meshgrid(s,s)
            h=np.array([w1.ravel(),w2.ravel()]).T
            f=np.array([fun(z+rho*np.exp(1j*j)) for j in h])
            H=1-np.prod(1/(1+np.exp(-1j*h)*w/rho),axis=1)
            return np.mean(H*f)
        eq('bivariate Taylor exchange',a(p+v)*b(p)-b(p+u)*a(p),diff(a,p+v,v)*b(p)-diff(b,p+u,u)*a(p),1e-10)
def pairs():
    for mode in ['same','opposite']:
        for rep in range(18):
            n=2
            p=.5*unit(rng.normal(size=2))
            q=.4*unit(rng.normal(size=2))
            sigma=(-1)**rep
            rho=sigma if mode=='same' else -sigma
            phi=la.norm(p-sigma*rho*q)
            side=phi*2**(-18)
            vec=unit(sigma*p/d(p)-rho*q/d(q))
            perp=np.array([-vec[1],vec[0]])
            pp=p+side*(rng.random(size=(n,2))-.5)
            qq=q+side*(rng.random(size=(n,2))-.5)
            V=herm(n)
            W=herm(n)
            C=herm(n)
            e=side*1e-5
            a=side*phi*.015
            t=1/a
            up=sigma*np.array([d(b) for b in pp])+rng.uniform(-4*a,4*a,n)
            uq=rho*np.array([d(b) for b in qq])+rng.uniform(-4*a,4*a,n)
            def mats(h):
                shift=h*vec+.2*side*perp
                Tp=la.block_diag(*[M(b+shift,sigma) for b in pp])
                Tq=la.block_diag(*[M(b+shift,rho) for b in qq])
                A=np.diag(np.repeat(up-sigma*np.array([d(b+shift) for b in pp]),2))-e*sigma*Tp.T@np.kron(V,np.eye(3))@Tp
                B=np.diag(np.repeat(uq-rho*np.array([d(b+shift) for b in qq]),2))-e*rho*Tq.T@np.kron(W,np.eye(3))@Tq
                D=np.kron(A,np.eye(2*n))-np.kron(np.eye(2*n),B.T)
                X=Tp.T@np.kron(C,np.eye(3))@Tq
                return D,X.ravel()
            for ang in np.linspace(.15,pi-.15,9):
                h=side*2*np.exp(1j*ang)
                D,x=mats(h)
                check('square pair imaginary part '+mode,phi*h.imag/8,la.eigvalsh((D-adj(D))/(2j))[0])
                check('square contour resolvent',la.norm(la.inv(D+1j*a*np.eye(D.shape[0])),2)*(a+phi*h.imag/8),1.)
            total=0.
            y,w=np.polynomial.legendre.leggauss(120)
            D0,X0=mats(0.)
            # artificial varying amplitude as well as the true vector frame
            for shift,ww in zip(y*side,w/2):
                D,x=mats(shift)
                lam,A=la.eigh(D)
                f=t*np.sinc(lam*t/(2*pi))*np.exp(.5j*lam*t)
                val=np.sum(abs(f*(adj(A)@x))**2)
                total+=ww*val
                check('finite-time Cauchy kernel',np.max(abs(f/t)**2*(1+(lam*t)**2)),8)
                check('real derivative in moving frame',la.norm(x-X0),256*abs(shift)*la.norm(C))
            check('time integral after shift '+mode,total,2**12*t*la.norm(C)**2/(side*phi))
def averaged_conjugate(H1,H2,X,T):
    u,P=la.eigh(H1)
    v,Q=la.eigh(H2)
    d=u[:,None]-v[None,:]
    return P@((adj(P)@X@Q)*np.exp(.5j*d*T)*(T*np.sinc(d*T/(2*pi))))@adj(Q)
def dynamics():
    for rep in range(110):
        n=14
        e=rng.uniform(.005,.08)
        r=e**(2/3)
        T=rng.uniform(1,r**-2)
        h=T/2
        # coarse and fine sectors with different, non-aligned boundaries
        p=rng.uniform(-.78,.78,n)
        i=p<.04
        j=~i
        cells=np.floor(p/.27)
        fc=cells[:,None]==cells[None,:]
        mc=i[:,None]==i[None,:]
        A=np.diag(rng.normal(size=n))
        B=herm(n)
        X=herm(n)
        H=A-e*(mc*B)
        F=A-e*(fc*B)
        a=la.expm(1j*h*H)
        b=la.expm(1j*h*F)
        Z1=la.expm(-1j*h*A)@a
        Z2=la.expm(-1j*h*A)@b
        Ym=lambda t:averaged_conjugate(H,H,X,t)
        Yf=lambda t:averaged_conjugate(F,F,X,t)
        R=Ym(h)
        S=Yf(h)
        ix=lambda U,V:np.ix_(U,V)
        pi0=fc[:,i].any(axis=1)
        pj0=fc[:,j].any(axis=1)
        check('fine endpoint support',la.norm(b[ix(i,~pi0)])+la.norm(b[ix(j,~pj0)]),1e-10)
        eq('dyadic propagation of actual coupling',Ym(T),R+a@R@adj(a))
        eq('dyadic propagation of finer coupling',Yf(T),S+b@S@adj(b))
        err=trace((Ym(T)-Yf(T))[ix(j,i)])
        rhs=2*trace((R-S)[ix(j,i)])+2*la.norm(Z1-Z2)*la.norm(S[ix(pj0,pi0)])
        check('paired evolution comparison',err,rhs)
        free1=averaged_conjugate(A,A,B*mc,h)
        free2=averaged_conjugate(A,A,B*fc,h)
        check('Duhamel difference of exponentials',la.norm(la.expm(1j*e*free1)-la.expm(1j*e*free2)),e*la.norm(free1-free2))
        check('difference by free crossings',la.norm(free1-free2)**2,2*(la.norm(free1-averaged_conjugate(A,A,B,h))**2+la.norm(free2-averaged_conjugate(A,A,B,h))**2))
        # off-resonant estimate for an arbitrary large diagonal and small perturbation
        n0=22
        x=rng.normal(size=n0)+1j*rng.normal(size=n0)
        a0=rng.normal(size=n0)*rng.uniform(.7,2.)
        D=np.diag(a0)+2*e*herm(n0)
        val,U=la.eigh(D)
        f=T*np.sinc(val*T/(2*pi))*np.exp(.5j*val*T)
        check('tail in perturbed difference generator',la.norm(f*(adj(U)@x)),(2+2*e*T)*la.norm(x/a0))
        check('short interval propagation difference',la.norm(a-b,2),2*e*h)
def angular_area():
    # Polar mass condition for opposite points, and the near and far
    # same-sign layers averaged against a simple transverse cut.
    n=300000
    x=rng.uniform(-.82,.82,(n,2))
    for phi in [.009,.03,.08,.17,.26]:
        for u in [np.array([phi,0.]),np.array([0.,phi]),np.array([.5*phi,.8*phi])]:
            y=x+u
            ok=(np.sum(x*x,axis=1)<.8**2)&(np.sum(y*y,axis=1)<.8**2)
            anti=(la.norm(2*x+u,axis=1)<2*phi)&ok
            check('opposite transverse area (sampled)',1.64**2*np.mean(anti),8*phi**2)
            delta=np.sqrt(1-np.sum(x[ok]**2,axis=1))-np.sqrt(1-np.sum(y[ok]**2,axis=1))
            m=phi**2
            prob=min(1,4*phi)
            check('same-sign near mass (sampled)',prob*1.64**2*np.sum(abs(delta)<m)/n,32*m)
            check('same-sign tail (sampled)',prob*1.64**2*np.sum(1/delta[abs(delta)>m]**2)/n,32/m)
if __name__=='__main__':
    rotation_band()
    pairs()
    dynamics()
    angular_area()
    print('Equality ratios are residual divided by tolerance.')
    for label,(n,m) in sorted(stats.items()):
        print(f'{label:47s} tests={n:5d} max ratio {m:.7g}')
    print('PASS')
