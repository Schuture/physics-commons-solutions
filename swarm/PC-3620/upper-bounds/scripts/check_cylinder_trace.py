#!/usr/bin/env python3
"""Check the oscillatory trace bounds in low dimensional Fourier models."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from check_labels import *
from numpy.polynomial.legendre import leggauss
def fcut(q,s):
    return np.prod(np.clip(2.-abs(q)/s,0.,1.),axis=-1)
def tint(y,S):
    return S*np.exp(.5j*S*y)*np.sinc(.5*S*y/np.pi)
def one_band(n):
    if n==1:
        p=np.linspace(-.81,.81,24000)[:,None]
    else:
        p=np.stack(np.meshgrid(*([np.linspace(-.81,.81,280)]*n),indexing="ij")).reshape(n,-1).T
    for _ in range(75):
        Q=rng.uniform(.04,.72)
        u=rng.normal(size=n);u=u/max(abs(u))*Q
        v=rng.uniform(-1.,1.)
        R=rng.uniform(Q,1.)
        S=2.**rng.uniform(-1.,8.)
        pm=p[(la.norm(p,axis=1)<min(R,.81))&(la.norm(p+u,axis=1)<.81)]
        if len(pm)==0:continue
        d=lambda x:np.sqrt(1.-np.sum(x*x,axis=1))
        g=v-(d(pm+u)-d(pm))
        fact=(1.62)**n/len(p)
        test("Hilbert-Schmidt slice",np.sum(abs(tint(g,S))**2)*fact,200*S*R**(n-1)/Q)
        if S>1:
            dg=(pm+u)[:,0]/d(pm+u)-pm[:,0]/d(pm)
            tc=tint(g,S)
            dr=(tint(g+dg*1.e-6,S)-tint(g-dg*1.e-6,S))/2.e-6
            test("differentiated time slice",np.sum(abs(dr)**2)*fact,
                      (1.+S*Q)**2*1200*S*R**(n-1)/Q)
        test("slope",la.norm(u),(np.sum((pm+u)*u,axis=1)/d(pm+u)-np.sum(pm*u,axis=1)/d(pm))/la.norm(u))
def finite(n):
    s=.08 if n==1 else .18
    L=95.;a=1./np.sqrt(L)
    side=int(.76/s)
    p=s*np.stack(np.meshgrid(*([np.arange(-side,side+1)]*n),indexing='ij')).reshape(n,-1).T
    p=p[la.norm(p,axis=1)<.765]
    q=p[:,None]-p
    m=len(p)
    V=H(m)
    V-=np.diag(np.diag(V))
    V/=tnorm(V)
    h=2.e-6
    for r in [a,.2,.4,.8]:
        c=np.maximum(np.abs(q).max(axis=-1),1.e-12)
        test("low projection supports",fcut(q,r)*(c>2*r),1.e-15)
        test("high projection supports",(1-fcut(q,r))*(c<r),1.e-15)
        Lo=V*fcut(q,r)
        test("smooth mask",tnorm(Lo),3**n*tnorm(V))
        v=np.eye(n)[0]
        d=lambda t:np.sqrt(1.-np.sum((p+v*t)**2,axis=1))
        def W(t,x):
            w=d(x)
            return Lo*np.exp(1j*t*(w[None,:]-w[:,None]))/np.sqrt(4*w[:,None]*w[None,:])
        D=np.diag(np.exp(1j*L*d(0)))
        for _ in range(6):
            tt=np.sort(rng.uniform(0,L,4))[::-1]
            x=tt[0]
            Z0=W(x,0.)
            Z1=(W(x,h)-W(x,-h))/(2*h)
            Z2=(W(x,h)+W(x,-h)-2*Z0)/(h*h)
            test("first smooth derivative",tnorm(Z1),100*(1+L*r))
            test("second smooth derivative",tnorm(Z2),2000*(1+L*r)**2)
            G=W(tt[1],0.)@W(tt[2],0.)@W(tt[3],0.)
            test("differentiated amplitude",abs(np.trace(D@Z1@G)),m*tnorm(Z1)*tnorm(G))
            test("two chosen factors",abs(np.trace(D@Z0@G)),la.norm(Z0)*la.norm(W(tt[1],0.))*tnorm(W(tt[2],0.))*tnorm(W(tt[3],0.)))
            # Smooth random angular boundary in the transverse interval
            t=rng.uniform(-.3,.3)
            A=np.eye(m)*np.exp(-.5*((p[:,0]-t)/.04)**2)/(.04*np.sqrt(2*np.pi))
            test("edge trace",abs(np.trace(D@Z0@A@G)),tnorm(Z0)*np.trace(A)*tnorm(G))
        for j in range(2,7):
            A=V*fcut(q,r)
            B=V*fcut(q,2*r)
            C=V*fcut(q,r/(4*j))
            claim=0.j
            for k in range(j):
                for i in range(j):
                    if i==k:continue
                    Z=D.copy()
                    for l in range(j):
                        X=B if l<k else A
                        Z=Z@(B-A if l==k else X-C if l==i else C if l<i else X)
                    claim+=np.trace(Z)
            close("two large transfers on diagonal",claim,np.trace(D@(np.linalg.matrix_power(B,j)-np.linalg.matrix_power(A,j))))
def triangles():
    # Integrate the high terms on an ordered simplex via dyadic squares.
    for S in [1.,2.4,31.,137.]:
        for _ in range(20):
            a,b=rng.uniform(.1,1.4,2)
            exact=(tint(a+b,S)-tint(a,S))/(1j*b)
            approx=0.j
            levels=13
            for j in range(levels):
                length=S*2**(-j-1)
                t=np.arange(2**j)*2*length
                v=tint(a,length)*tint(b,length)
                approx+=np.sum(np.exp(1.j*(a*(t+length)+b*t)))*v
                test("ordered level cost",abs(v)*len(t),S*min(length,2./np.sqrt(a*b)))
            test("simplex quadrature remainder",abs(exact-approx),S*S*2**(-levels-1))
def byparts():
    for n in [1,2]:
        for L in [64.,512.,1400.]:
            a=1./np.sqrt(L)
            for H0 in [a,2*a,.3]:
                r,w=leggauss(440)
                r=H0+.5*H0*r;w=w*H0/2.
                d=np.sqrt(1.-r*r);s=-d/r
                ds=1./d+d/r**2
                dds=r/d**3-1./(r*d)-2*d/r**3
                m=1./a
                p=np.poly1d([1.,-.5])**4*np.poly1d([1.,-1.5])**4
                F=lambda j:p.deriv(j)(r/H0)/H0**j
                f=F(0)*r**(n-1)*np.exp(1j*m*r)
                g=(F(1)+1j*m*F(0))*r**(n-1)*np.exp(1j*m*r)+(n-1)*f/r
                gg=(F(2)+2j*m*F(1)-m*m*F(0))*r**(n-1)*np.exp(1j*m*r)+2*(n-1)*(g-f/r)/r
                d1=g*s+f*ds;d2=gg*s*s+3*s*ds*g+(dds*s+ds*ds)*f
                v=w*np.exp(1j*L*d)
                close("radial integration once",v@f,-v@d1/(1j*L))
                close("radial integration twice",v@f,-v@d2/L**2)
                test("stationary order",abs(v@f),a**n)
    t=np.geomspace(1.,2.**40,300)
    a=t**-.5
    for n in [1,2]:
        for r in range(18):
            Q=np.minimum(1.,a*2.**r)
            H0=np.minimum(1.,Q*8)
            test("inner high radius bound",Q**(n-2)/t,a**n)
            test("outer high radius bound",H0**(n-1)*Q/(H0*t*Q),a**n)
            test("low radius twice",H0**n*(a/H0)**2,a**n)
            test("cost of one edge",H0**n/(H0*t),a**n)
if __name__=="__main__":
    for n in [1,2]:
        finite(n)
        one_band(n)
    triangles()
    byparts()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
