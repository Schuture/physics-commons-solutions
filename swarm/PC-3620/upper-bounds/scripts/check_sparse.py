#!/usr/bin/env python3
"""Small checks of exceptional-direction, detuning and index estimates."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from check_windows import *
from check_extensions import d,grad,clip,dclip,points,ext,gp
from scipy.integrate import trapezoid

def dot(x,y):
    return np.sum(x*y,axis=-1)
def vecn(x):
    return la.norm(x,axis=-1)
def geometry():
    n=9000
    for H in [.2,.07,.004,.0005]:
        a=H*2**-16
        h=H*2**-24
        p=points(n,.76)
        p0=p+a*rng.uniform(-16,16,size=p.shape)
        alpha=p+points(n,3*h)
        eta=h*rng.uniform(-.5,.5,size=p.shape)
        w=rng.uniform(-10.,10.,size=p.shape)
        y=alpha+eta+h*w
        for sign in [-1,1]:
            u=points(n,6*a)
            v=sign*dot(grad(p),u)+H*vecn(u)*rng.uniform(-6,6,size=n)
            v[::2]=rng.uniform(1.,3.,size=len(v[::2]))*H
            q=np.sqrt(vecn(u)**2+v**2)
            good=(abs(dot(p,u)+sign*d(p)*v)>=H*q)|(q>H)
            det=v+sign*dot(2*p0+u,u)/(d(p0)+d(p0+u))
            test("enlarged good region",.5*H*q[good],abs(det[good]))
            # finite difference for the extended dispersion, suppressing cancellation
            z=ext(y,alpha,eta,h)
            zz=ext(y+u,alpha,eta,h)
            diff=-dot(zz+z,zz-z)/(d(zz)+d(z))+dot(grad(alpha),u-zz+z)
            det=v-sign*diff
            test("good extended dispersion",.5*H*q[good],abs(det[good]))
            test("slope in translated center",.5*vecn(u)**2,
                      -dot(u,grad(zz)-grad(z)+gp(alpha,u-zz+z)))
            bad=~good
            test("bad cell enlargement",abs(dot(p0,u)+sign*d(p0)*v)[bad],4*H*q[bad])
            # averaging with a common translated grid
            x=rng.uniform(-1.,1.,size=(20000,2))*a
            w0=a*rng.random((20000,2))
            u=points(1,.3*a)[0]
            idx=np.floor((x+w0)/a)
            idx1=np.floor((x+w0+u)/a)
            test("grid crossing probability",np.mean(np.any(idx!=idx1,axis=1)),
                 2.*vecn(u)/a+.02)
            tent=lambda z:np.prod(np.clip(2-abs(z)/(2*a),0.,1.),axis=-1)
            test("pinched filter identity",np.abs(1.-tent(points(n,np.sqrt(2)*a))),1.e-14)
            t=rng.uniform(-10*a,10*a,size=(n,2))
            test("smooth support",vecn(t[tent(t)>0.]),6*a)
    for H in [.04,.007]:
        q=points(5,1.)
        q=np.c_[q,rng.uniform(-.5,.5,len(q))]
        q/=vecn(q)[:,None]
        w=rng.normal(size=(100000,3));w/=vecn(w)[:,None]
        mass=np.mean(np.min(abs(w@q.T),axis=1)<=4*H)
        test("exceptional measure",mass,4*H*len(q)+.01)

def detuning():
    # slice at a central exclusion, compare to full slice bound
    for Q in 2.**np.linspace(-11,-2,8):
        u=.74*Q
        a=np.linspace(-.73,.73,180001)
        y=np.sqrt(1-a*a)-np.sqrt(1-(a+u)**2)
        for H in [.001,.035,.2]:
            z=.21*u
            for S in [1/Q,23/Q,370/Q,9000/Q]:
                t=y+z
                mask=abs(t)>.25*H*Q
                m=np.minimum(S,2/abs(t))
                test("whole slope",trapezoid(m**2,a),8.1*S/u)
                test("detuned slope",trapezoid(m**2*mask,a),64./(H*Q*u))
                test("complex time",abs((np.exp(1j*t*S-.031)-1)/(1j*t-.031/S)),
                     np.minimum(2*S,3./abs(t)))
def finite():
    # compare the commutator with the pinched full commutator
    for n in [7,13,24]:
        for k in range(35):
            p=np.sort(rng.uniform(-1.,1.,n))
            a=.41
            j=np.floor(p/a+rng.random())
            good=rng.random(7)>.34
            c=good[j.astype(int)+3]
            mask=(j[:,None]==j)&c[:,None]
            R,Q=rng.uniform(.05,.4,2)
            A=X(n)*(abs(p[:,None]-p)<=R)
            B=X(n)*(abs(p[:,None]-p)<=Q)
            C=A*mask; D=B*mask
            # intermediate mask by existence of an edge in a min-distance
            G=np.any((j[:,None]!=j)&(abs(p[:,None]-p)<=min(R,Q)+1.e-14),axis=1)
            E=(A@B-B@A)*mask-(C@D-D@C)
            test("pinching edge",n1(E),n2(A[:,G])*n2(B[G])+n2(B[:,G])*n2(A[G]))
            U=la.expm(1j*A);W=la.expm(1j*(A*(j[:,None]==j)))
            Z=la.expm(1j*B)
            J=np.diag(rng.random(n))
            err=n2(Z@J-J@U)
            test("comparison with good projection",err,
                 n2(U-W)+2*np.sqrt(np.sum(~c))+n2((Z@J-J@W)[:,c]))
def scales():
    n=38000
    H=2.**rng.uniform(-20,-2,n)
    r=H*2**rng.uniform(-20,0,n)
    phi=r*(H/r)**rng.random(n)
    S=r**(-2*rng.random(n))
    Q=2.**rng.uniform(-44,0,n)
    R=2.**rng.uniform(-44,0,n)
    P=rng.random(n)
    a=r*r/H
    b=np.maximum(Q,1/S);c=np.maximum(R,1/S)
    test("very slow slope gain",S*b*H*(Q<=a),1.)
    test("commutator scaling",np.minimum(1.,S*b*c)/(H*b*c),S/H)
    test("two crossing errors",S*np.minimum(Q,R)/H/np.sqrt(b*c),S/H)
    test("large step through windows",np.minimum(1.,Q/phi)**2/H/b/b,1./(H*phi**2))
    test("very slow step through windows",np.minimum(1.,Q/phi)**2*S/b*(Q<=a),S/H)
    test("product with area bound",np.minimum(np.sqrt(S),S*phi)
                 *((np.sqrt(S)+1./phi)/np.sqrt(H)+np.sqrt(P)),
                 S*(2./np.sqrt(H)+H*np.sqrt(P)))
    z=rng.uniform(0.,1.,n)
    E=.25*r*np.sqrt(H)*z
    v=E**2/H**7
    test("volume balance",E*H*np.sqrt(v*H**4),E**2/np.sqrt(H))
    test("volume power",E**2/np.sqrt(H),E**(13/7)*v**(1/14))
    for log in [11998.,13000.,16000.,24000.,48000.]:
        X=26./31*log-900.-24.*np.log2(log+1.)
        cost=52./31*log-1515.-48.*np.log2(log+1.)
        test("index critical power",3*26/31,78/31)
        test("volume exponent",13/7-78/434,52/31)
        test("period contradiction",2*X+100,cost)
        test("period perturbation",2*X+350+4*np.log2(log+1),2*log)
        test("packing short period",2./3*log+550,5./6*log)
        test("t small",log+100,cost)
def lattice():
    for i in range(32):
        A=np.eye(3)+rng.uniform(-.07,.07,size=(3,3))
        h=rng.uniform(1.4,4.)
        idx=np.arange(-9,10)
        v=np.stack(np.meshgrid(idx,idx,idx),axis=-1).reshape(-1,3)@A.T
        freqs=vecn(v)
        v0=1./abs(la.det(A))
        k=np.sum(freqs<=h)
        test("radius count",k,200*v0*h**3)
        # direct-space indicator ball with radius 1/h
        p=freqs[freqs>0]/h
        F=3*(np.sin(p)-p*np.cos(p))/p**3
        test("Bessel test",np.sum(F**2)+1.,v0*(2*np.pi)**3*h**3/(4*np.pi/3))
        test("central mass",.5,np.min(F[p<=1.]))
if __name__=='__main__':
    geometry()
    detuning()
    finite()
    scales()
    lattice()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:8d} max ratio {m:.9g}")
    print("PASS")
