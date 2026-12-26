#!/usr/bin/env python3
"""Numerical checks for the graph argument, escaping the strip and explicit constants."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
from math import pi,log,log2,sqrt
rng=np.random.default_rng(49755)
stats={}
def test(name,x,y,tol=1e-11):
    assert x<=y+tol*max(1,abs(y)),(name,x,y)
    n,m=stats.get(name,(0,0))
    stats[name]=n+1,max(m,x/y if y>0 else 0)
def equal(name,x,y):
    test(name,la.norm(x-y),1e-10*max(1,la.norm(y)),tol=1e-14)
def F(s,a):
    return a*a/(a*a+s*s)
def random_hermitian(n):
    Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    Z=(Z+Z.conj().T)/2
    return Z/la.norm(Z,2)
def graph():
    nonzero=0
    for j in range(1500):
        n=int(rng.integers(5,50))
        t=10.**rng.uniform(-5,0)
        diag=rng.normal(0,t*3,size=n)
        diag[::5]*=1/t
        d=abs(diag)+t
        A=np.diag(diag)
        V=10.**rng.uniform(-1,1)*t*random_hermitian(n)
        k=(d[:,None]*d[None,:])**-.5*V
        g=la.eigvalsh(k)
        p=np.sum(abs(diag)<t)
        q=np.sum(abs(la.eigvalsh(A+V))<4*t)
        r=np.sum(abs(g)>1/8)
        nonzero+=int(p>r)
        test('graph rank',p,q+r)
        # Test the intermediate estimate for inverse applied off the central window
        z,U=la.eigh(A+V)
        hi=abs(z)>=4*t
        if np.any(hi):
            x=rng.normal(size=hi.sum())
            x/=la.norm(x)
            y=U[:,hi]@(x/z[hi])
            test('D weighted inverse vector',la.norm(np.sqrt(d)*y),
                 1.25/sqrt(t)+la.norm(k@(np.sqrt(d)*y)))
        b,c=10**rng.uniform(-4,-1,size=2)
        k1=random_hermitian(n)*b
        k2=random_hermitian(n)*c
        tail=random_hermitian(n)/32
        test('singular rank split',np.sum(abs(la.eigvalsh(k1+k2+tail))>1/8),
             32*la.svdvals(k1).sum()+1024*la.norm(k2)**2)
    print('graph tests with positive predicted count:',nonzero)
def strip():
    for rep in range(48):
        e=10**rng.uniform(-3,-1.7)
        t=e*rng.uniform(.35,1)
        n=36
        p=rng.uniform(-.34,.34,n)
        p[0]=0.
        z=rng.uniform(-2.5,2.5,n)
        z[:12]=rng.choice([-1.,1.],12)*np.sqrt(1-p[:12]**2)+rng.normal(size=12)*t
        d=np.sqrt(1-p*p)
        G=1/np.sqrt(2*d)
        V=random_hermitian(n)
        A=np.r_[z-d,-z-d]
        GI=np.diag(G)
        S=np.hstack((GI,GI))
        inds=np.r_[z>=0,z<0]
        J=S*inds
        H0=np.diag(p*p+z*z-1)
        L=np.diag(A)-e*S.T@V@S
        val,T=la.eigh(L)
        X=T[:,abs(val)<4*t]
        test('strip maximal free energy',la.norm(A[:,None]*X,2),6*e)
        test('inactive z channels',la.norm(X[~inds,:],2),12*e)
        test('strip synthesis',.5,np.min(la.svdvals(J@X)))
        test('strip spectral domination',la.norm(X/np.sqrt(F(A,6*e)[:,None]),2),sqrt(2))
        R=(H0-e*V)@J@X
        expected=(np.hstack((np.diag(1/G),np.diag(1/G)))*inds)@L@X+J@((A*A)[:,None]*X)+e*V@(S-J)@X
        equal('strip residual identity',R,expected)
        test('strip filtered interior',la.norm(np.sqrt(F(np.diag(H0),2*e))[:,None]*R,2),50*t)
        zz=abs(z)
        small=zz<=2
        test('active z linear vs quadratic',np.max(F(zz[small]-d[small],6*e)/F(np.diag(H0)[small],24*e)),1)
        if np.any(~small):
            test('axial far tail',np.max(F(zz[~small]-d[~small],6*e)*zz[~small]**2),144*e**2)
def strip_average():
    for r in [1/128,1/512,1/2048]:
        N=np.arange(int(np.ceil(1/(4*r))),int(np.floor(1/(3*r)))+1)
        test('endpoint density',1/(r*len(N)),16)
        for w in range(280):
            x=rng.uniform(.22,.37)
            dist=10.**rng.uniform(-5,-1)
            y=(x+dist)*rng.choice([-1,1])
            # exact average over continuous shift h
            c=N*r
            prob=np.maximum(0,np.minimum(x+c,r/2)-np.maximum(x-c,-r/2))
            both=np.maximum(0,np.minimum(np.minimum(x+c,y+c),r/2)-np.maximum(np.maximum(x-c,y-c),-r/2))
            v=np.mean((prob-both)/r)
            test('random strip boundary',v,64*min(abs(x-y),abs(x+y)+r))
def leakage():
    for b in [.01,.048,.2]:
        for H in [-10,-1,0,.001,.1,2,50]:
            a=sqrt(max(0,H))
            fy=lambda y:F(y*y-H,b)
            val=2*(quad(fy,0,a)[0]+quad(fy,a,np.inf)[0])
            test('one variable tangency',val,10*sqrt(b))
        xi=rng.normal(size=(300000,2))
        for q in [.001,.15,.99,1.,1.45,1.996,2.,2.05,4.]:
            x,y=xi.T
            u=x*x+y*y-1
            v=(x+q)**2+y*y-1
            test('product of two weights',np.max(F(u,b)*F(v,b)/(F(u-v,b)*(F(u,b)+F(v,b)))),4)
            if q<1:
                on=abs(y)<.5
                test('small transfer vs energies',q,4*np.min(abs(u[on])+abs(v[on])))
            else:
                equal('coordinate parallel to q',q*(2*x+q),v-u)
            # product grid Gauss quadrature in polar coordinates with the first weight canceled
            # by the map radius^2 = 1 + b*tan(theta)
            xx,ww=np.polynomial.legendre.leggauss(160)
            lo,hi=-np.arctan(1/b),pi/2
            radius=np.sqrt(1+b*np.tan(.5*(lo+hi+(hi-lo)*xx)))[:,None]
            phi=(np.arange(4000)+.5)*2*pi/4000
            vv=radius*radius-1+q*q+2*radius*q*np.cos(phi)[None,:]
            weight=q if q<1 else np.sqrt(q*q+4*radius**2+4*radius*q*np.cos(phi)[None,:])+sqrt(b)
            val=.5*pi*(hi-lo)*b*(ww@np.mean(F(vv,b)*weight,axis=1))
            test('weighted leakage integral (quadrature)',val,200*b*b)
            if q>=1:
                val2=.5*pi*(hi-lo)*b*(ww@np.mean(F(vv,b),axis=1))
                test('unweighted tangent integral',val2,40*pi*b**1.5/q)
def constants():
    for k in [32,40,100,118,132,144,156,200,256,400,600]:
        L=1+k
        logt=26-4*k/3+8*log2(L)/3
        test('large t branch',min(1,2**(-k-logt)),1)
        if logt<=-k:
            test('dyadic levels',2+np.ceil(-logt),2*L)
            test('three-way rank split',(32*2**28+1024*2**19/L),2**34)
            test('error vs t',2**(34+4*log2(L)-2*k-1.5*logt),1/32)
            test('filtered leakage vs t',2**(13-2*k-1.5*logt),1)
            test('large energy cutoff',6*2**(-k-.5*logt),1/32)
        test('pure power conversion',2**(-k/30)*L**(8/3),2**15)
    test('maximizer pure conversion',2**(1/30)*np.exp(-80/30)*(80/log(2))**(8/3),2**15)
    test('full comm large',200*sqrt(128),2**15)
    test('full comm small',2*100*64*2,2**15)
    test('projection cost',2*(2**15+400),2**17)
    test('shifted forward error',2**19+2*sqrt(2*2**20*2**8),2**20)
    test('opposite cost',2*65+8*32*pi/3,2**9)
    test('exterior HS constant',2*(64*200*24**2+144),2**26)
    test('interior cutoff cost',4*sqrt(2)+24+12*sqrt(2),50)
    test('final comparison',2*sqrt(2)*51,2**8)
if __name__=='__main__':
    graph()
    strip()
    strip_average()
    leakage()
    constants()
    print('For equality tests max ratio is error divided by tolerance.')
    for k,(n,z) in sorted(stats.items()):
        print(f'{k:40s} n={n:5d} max ratio {z:.9g}')
    print('PASS')
