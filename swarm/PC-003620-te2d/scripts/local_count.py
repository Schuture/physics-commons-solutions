#!/usr/bin/env python3
"""Scaling and matrix tests of the local asymptotic for the number of states."""
from math import pi,sqrt,log2,ceil,sin,cos
import numpy as np
import scipy.linalg as la
from strip_assembly import test,stats,equal
from dilute import herm,random_matrix
from variance import op
rng=np.random.default_rng(1971540)
def charts():
    for h in [1/16,1/64,1/256,1/1024,1/2048]:
        n=2*ceil(10/h)
        for u in [-.1,0.,.1]:
            l=np.linspace(-pi+u,pi+u,101)/n
            x=np.linspace(.03,2.,71)[:,None]
            p=x*np.sin(l)
            y=x*np.cos(l)
            D=abs(y)+np.sqrt(1-p*p)
            test('slope distortion',np.max(abs(D-2)/(2*abs(x*x-1)+128./(n*n))),1.)
            test('sector mass',abs(n*2*sin(pi/n)*cos(u/n)-2*pi),100./n**2)
            # Compare active labels in each physical slice to the projected interval.
            ps=np.linspace(-1.,1.,40001)*5/n
            ds=np.sqrt(1-ps*ps)
            arc=abs(np.arcsin(ps)-u/n)<=pi/n
            for t in [1.e-3,1.e-4,1.e-5]:
                for v in [-.62*t,-.5*t,.43*t,.8*t]:
                    mark=abs(np.arctan2(ps,ds+v)-u/n)<=pi/n
                    test('lost slope length',(ps[1]-ps[0])*sum(mark!=arc),8*t+4*(ps[1]-ps[0]))
    print('Narrow sector slopes and lengths passed.')
def transport():
    for rep in range(300):
        h=rng.uniform(.004,.27)
        d=h*h/1000
        n=12
        m=6
        V=herm(n,d*.8)
        rho=np.eye(n)+V
        t=d*rng.uniform(.00001,.01)
        E=rng.uniform(-t,t,n)
        E[m:]=rng.choice([-1.,3.],n-m)
        H=np.diag(E)-V
        D=H[m:,m:]
        S=H[:m,:m]-H[:m,m:]@la.solve(D,H[m:,:m])
        theta=rng.uniform(-3.25,3.25,m)/ceil(20/h)
        p=np.sqrt(1+E[:m])*np.sin(theta)
        z=np.sqrt(1+E[:m])*np.cos(theta)
        J=np.diag(1/np.sqrt(z+np.sqrt(1-p*p)))
        tmp=la.eigvalsh(J@S@J)
        s=la.eigvalsh(S)
        a=la.eigvalsh(H,rho)
        for u in [t, .1*d, .3*d, .5*d, d]:
            test('mass count upper',(abs(a)<u).sum(),(abs(s)<(1+24*d)*u).sum())
            test('mass count lower',(abs(s)<(1-24*d)*u).sum(),(abs(a)<u).sum())
            test('congruence count upper',(abs(s)<(1+24*d)*u).sum(),(abs(tmp)<(1+8*h*h)*u/2).sum())
            test('congruence count lower',(abs(tmp)<(1-8*h*h)*u/2).sum(),(abs(s)<(1-24*d)*u).sum())
    print('Physical density transfer passed.')
def resolvent():
    for rep in range(240):
        n=19
        r=6
        nu=rng.uniform(.00001,.01)
        t=10.**rng.uniform(-4,-1)
        d=rng.normal(0,1,n)
        d[:9]*=t
        D=abs(d)+t
        Z=(D/t)**(1/64)
        K=herm(n,nu*rng.uniform(.01,1))
        X=random_matrix(r,n)
        X*=nu/op(X/(np.sqrt(D)*Z))
        B=herm(r)
        U=np.diag(np.sqrt(D)/Z)
        H=np.diag(d)+U@K@U+X.conj().T@B@X
        G=np.diag(1/(d+1j*t))
        S=X@G@X.conj().T
        test('inverse sandwich',op(S),nu)
        R=la.inv(H+1j*t*np.eye(n))
        test('resolvent norm',t*op(G-R),7*nu)
        x=rng.uniform(.4,.6)
        test('rank via resolvent',(abs(d)<x*t).sum(),(abs(la.eigvalsh(H))<(x+80*nu)*t).sum())
        test('flipped resolvent rank',(abs(la.eigvalsh(H))<x*t).sum(),(abs(d)<(x+80*nu)*t).sum())
    # Low-rank change to either matrix: singular-value interlacing for
    # resolvents counts intervals with just the rank cost.
    for _ in range(320):
        H=herm(24)
        q=int(rng.integers(1,4))
        X=random_matrix(24,q)
        B=H+X@herm(q)@X.conj().T
        a,b=la.eigvalsh(H),la.eigvalsh(B)
        for t in [.01,.03,.3,.7]:
            test('rank error',abs((abs(a)<t).sum()-(abs(b)<t).sum()),q)
    print('Two resolvents and low-rank tests passed.')
def constants():
    for h in np.geomspace(1.e-15,1./128,180):
        n=2*ceil(10/h)
        nu=2.**(-20)*h**3
        zeta=2.**(-30)*h**4
        d=h**2/1000.
        test('log loss budget',400+12*log2(n)-4*log2(nu)-2*log2(zeta)+4-2000+100*log2(h)+3.e3,3.e3-23+2*log2(h))
        test('short distances',4*n*zeta,2**(-15)*h*h)
        test('rank error allowance',2*1.2*n*80*nu,.02*h*h)
        test('weight error',128./n**2+20*d,h**2/2)
        test('up factor',(1./sqrt(2)+.5*h*h)*(1.+24*d),(sqrt(2)-.5*h*h)*(.5+4*h*h))
        test('down factor',(sqrt(2)+.5*h*h)*(.5-4*h*h),(1/sqrt(2)-.5*h*h)*(1-24*d))
    y=np.linspace(.25,1.,5000)
    test('threshold derivative',.15,np.min(y/(1.+y*y)**1.5))
    print('Power arithmetic passed.')
if __name__=='__main__':
    charts()
    transport()
    resolvent()
    constants()
    for name,(n,r) in sorted(stats.items()):
        print('%-36s %5d  peak ratio %.6g'%(name,n,r))
    print('PASS')

