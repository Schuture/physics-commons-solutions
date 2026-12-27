#!/usr/bin/env python3
"""Diagnostics of the scalar-strip to TE transfer and of the two-circle estimate."""
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(517755)
ratios={}
def check(label,lhs,rhs,slack=3.e-12):
    assert lhs<=rhs*(1+slack)+slack,(label,lhs,rhs)
    count,worst=ratios.get(label,(0,0))
    ratios[label]=count+1,max(worst,lhs/rhs if rhs>0 else lhs-rhs)
def equal(label,X,Y):
    check(label,la.norm(X-Y),1e-9*(1+la.norm(Y)))
def f(a,E):
    return 1./(1+(E/a)**2)
def orientation(p,z):
    r=np.hypot(p,z)
    r0=np.where(r==0,1,r)
    s=np.where(z<0,-1,1)
    return s*p/r0,np.where(r==0,1,abs(z)/r0)
def geom(p,z,P,Z):
    r=np.hypot(p,z)
    R=np.hypot(P,Z)
    E=r*r-1.
    F=R*R-1.
    J=abs(p*Z-P*z)
    M=abs(E)+abs(F)+J
    d=np.minimum(np.hypot(P-p,Z-z),np.hypot(P+p,Z+z))
    check('distance to either sign',np.max(d-5*M),0.)
    x,y=orientation(p,z)
    X,Y=orientation(P,Z)
    g=x*X+y*Y
    inside=np.maximum(abs(P),abs(p))<=1/3
    good=(abs(E)+abs(F)<.5)
    check('orientation in both arcs',np.max(np.where(inside & good,-g,0)),0.)
    check('interior factor squared',np.max(np.where(inside,(1-g)**2-8*M,0)),0.)
    prob=12*np.clip(np.minimum(abs(P),1/3)-np.maximum(abs(p),.25),0,None)
    check('crossing probability',np.max(prob-12*d),0.)
    both=12*np.maximum(0,1/3-np.maximum(.25,np.maximum(abs(p),abs(P))))
    average=both*(1-g)**2+prob*g*g
    check('mean squared discrepancy',np.max(average-128*M),0.)
    return average
def samples():
    for batch in range(15):
        p=rng.uniform(-1/3,1/3,50000)
        z=rng.choice([-1.,1.],p.shape)*np.sqrt(1-p*p)
        a=10**(-batch)
        z+=a*rng.normal(size=p.shape)
        P=p+a*rng.normal(size=p.shape)
        Z=z+a*rng.normal(size=p.shape)
        geom(p,z,P,Z)
        geom(p,z,-P,-Z)
        geom(p,z,-P,Z)
        geom(p,z,p*rng.normal(size=p.shape),1e2*rng.normal(size=p.shape))
    u=np.array([0,0,0,.33,1/3,.35,1e6])
    v=np.array([0,0,-1,.01,1.,.78,-.95])
    geom(u[:,None],v[:,None],u[None,:],v[None,:])
def integrals():
    # Integrate f_a(E) after changing r^2=1+a*tan(theta). Compare
    # actual averaged discrepancy and determinant integral to their bounds.
    x,w=np.polynomial.legendre.leggauss(132)
    theta=(np.arange(1280)+.5)*2*pi/1280
    for a in [.005,.018,.08,.2]:
        lim=-np.arctan(1/a)
        r=np.sqrt(1+a*np.tan(.5*(pi/2+lim+(pi/2-lim)*x)))[:,None]
        p=r*np.cos(theta)[None,:]
        z=r*np.sin(theta)[None,:]
        E=p*p+z*z-1
        dA=pi*(pi/2-lim)*a/2
        integ=lambda W: dA*np.dot(w,np.mean(W,axis=1))
        check('polar integral',integ(np.ones_like(E)),pi*pi*a)
        for q in [0,.003,.08,.4,1,1.8,1.982,1.999,2,2.1,3.4]:
            for ang in [0.,.31,pi/2]:
                P=p+q*np.cos(ang)
                Z=z+q*np.sin(ang)
                D=abs(p*Z-z*P)
                F=P*P+Z*Z-1
                H=f(a,F)
                check('determinant integral',integ(D*H),.5*pi*pi*a*a)
                check('energy integral',integ((abs(E)+abs(F))*H),pi*pi*a*a)
                check('weighted mean TE integral',integ(geom(p,z,P,Z)*H),256*pi*pi*a*a)
def matrix_cases():
    # The residual inequalities use contractions and scalar-vector lifts.
    # No translation symmetry is needed for these checks.
    n=35
    for _ in range(100):
        p=rng.uniform(-.55,.55,n)
        p[0:5]=[0,.1,-.1,.26,-.26]
        z=np.where(rng.random(n)<.5,1.,-1.)*np.sqrt(1-p*p)
        e=10**rng.uniform(-4,-1.7)
        t=e**(4/3)
        z+=rng.uniform(-2,2,n)*t
        z[0]=0.
        z[6:11]=rng.normal(size=5)*4
        E=p*p+z*z-1
        Y=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        V=Y+Y.conj().T
        V=V/la.norm(V,2)
        a,b=orientation(p,z)
        R=np.vstack([np.diag(a),np.diag(b)])
        Rperp=np.vstack([np.diag(-b),np.diag(a)])
        grad=np.vstack([np.diag(p),np.diag(z)])
        H0=grad@grad.T-np.eye(2*n)
        V2=la.block_diag(V,V)
        H=H0-e*V2
        Z=V*(np.outer(a,a)+np.outer(b,b))
        equal('oriented coupling',R.T@V2@R,Z)
        equal('free symbol',H0@R,R*E)
        F=np.sqrt(f(2*e,E))
        B=(R*F)@R.T+np.sqrt(f(2*e,-1))*Rperp@Rperp.T
        g=np.min(abs(la.eigvalsh(H)))
        if g<=e:
            check('filtered TE',g/np.sqrt(2),np.min(la.svdvals(B@H)))
        inside=abs(p)<=rng.uniform(.25,1/3)
        d=np.sqrt(1-p[inside]**2)
        G=1/np.sqrt(2*d)
        A=np.r_[z[inside]-d,-z[inside]-d]
        on=np.r_[z[inside]>=0,z[inside]<0]
        S=np.eye(n)[:,inside]*G
        S=np.hstack((S,S))
        J=S*on
        L=np.diag(A)-e*S.T@V@S
        vals,U=la.eigh(L)
        X=U[:,abs(vals)<4*t]
        if not X.size: continue
        W=Z-inside[:,None]*V
        C=F[:,None]*(W@J)
        Ux=B@H@R@J@X
        approx=F[:,None]*((np.diag(E)-e*V)@J@X)*inside[:,None]
        equal('longitudinal residual',R.T@Ux,approx-e*C@X)
        check('perpendicular residual',la.norm(Rperp.T@Ux,2),2*e*e)
        check('scalar interior residual',la.norm(approx,2),50*t)
        check('pointwise projection majorant',la.norm(C@X)**2,2*la.norm(C*np.sqrt(f(6*e,A)))**2)
        check('total filtered residual',la.norm(Ux),52*t*np.sqrt(X.shape[1])+e*la.norm(C@X))
        check('norm lower bound',.5*np.sqrt(X.shape[1]),la.norm(R@J@X))
        check('gap times projection mass',g*np.sqrt(X.shape[1])/(2*np.sqrt(2)),la.norm(Ux))
def margins():
    check('filter constants',2*(4*144+128*2*pi*pi*24**2),2**24)
    check('scalar constants',4*np.sqrt(2)+24+12*np.sqrt(2),50)
    check('distance constant',2*np.sqrt(2)*53,2**8)
    check('width constant',2*2**8/.8,2**10)
    for k in [481,500,720,960,2000,10**6,10**9]:
        logt=160-4*k/3.
        assert logt<-k
        check('integrated error vs gap',12-2*k,1.5*logt,slack=0.)
if __name__=='__main__':
    samples()
    integrals()
    matrix_cases()
    margins()
    print('All tests passed. Comparisons to nonpositive targets report the largest positive violation.')
    for k,(n,r) in sorted(ratios.items()):
        print(f'{k:40s} {n:5d} max ratio {r:.9g}')
