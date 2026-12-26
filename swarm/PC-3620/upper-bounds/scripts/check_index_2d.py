#!/usr/bin/env python3
"""Planar ring sparsity, averaged interaction, geometry, index arithmetic."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from check_windows import *
from scipy.special import j0,j1
from numpy.polynomial.legendre import leggauss
def compare(k,a,b):
    test(k,np.asarray(a)/np.asarray(b),1.)
def filtration():
    # Fourier transform of 1_{[-4,4]} * 1_{[-1,1]}^2/4
    def ker(t):
        return 4./np.pi*np.sinc(4*t/np.pi)*np.sinc(t/np.pi)**2
    z,w=leggauss(32)
    y=np.arange(1000.)[:,None]+(1.+z)*.5
    for s in [-20.,-12.,-7.,-2.,0.,.7,1.95,9.,12.]:
        A=np.sum(ker(y)*np.cos(s*y)*w)
        test("spectral filter",abs(A-float(abs(s)<=2)),2.e-7)
    t=np.geomspace(1.e-4,1.e3,8000)
    test("filter tail",np.abs(ker(t)),2.*np.minimum(1.,t**-3))
    # direct finite rank and conjugation estimates
    for n in [5,12,30]:
        for _ in range(100):
            v=.06
            A=X(n)
            dt=rng.uniform(1.,40.)
            T=la.expm(1j*v*dt*A)
            q=rng.random(n)<.15
            test("good columns of exponential",n2((T-np.eye(n))[:,~q]),
                 v*dt*n2(A[:,~q]))
            test("excluded columns of exponential",n2(T-np.eye(n)),
                 2*np.sqrt(np.sum(q))+v*dt*n2(A[:,~q]))
            m=rng.uniform(-.74,.74,n)
            P=rng.uniform(.04,.3)
            g=rng.uniform(-1.,1.)
            Y=X(n)*(abs(m[:,None]+m)<=2*P)
            p=la.expm(1j*A)
            test("one endpoint trace change",n1(p@Y-Y),n2(p-np.eye(n))*n2(Y))
            Y=np.diag((abs(2*m+g)<=2*P)*v)
            test("one transfer trace",n1(Y),v*np.count_nonzero(abs(2*m+g)<=2*P))
            k=rng.uniform(-2,2,n)
            l=rng.uniform(-2,2,n)
            W=X(n)
            T=rng.uniform(.1,3.)
            J=np.exp(1j*T*(k[:,None]-l[None,:]))*W
            G=np.diag(k)@W-W@np.diag(l)
            Q=np.array(la.expm(1j*np.diag(k)*T)@G@la.expm(-1j*np.diag(l)*T))
            test("detuning tensor generator",n2(Q-(k[:,None]-l[None,:])*J),1.e-11)
def detuning():
    p=np.linspace(-.768,.768,200001)
    for _ in range(47):
        u=rng.uniform(-.8,.8)
        v=rng.uniform(-.7,.7)
        q=np.hypot(u,v)
        a=rng.uniform(.02,.1)*q
        z=p[abs(p+u)<=.768]
        D=v+np.sqrt(1.-z*z)-np.sqrt(1.-(z+u)**2)
        if abs(u)>=q/16:
            test("single excluded arc",np.mean(abs(D)<a)*len(z)*1.536/len(p),40*a/q)
            test("remaining denominator",np.sum(4./D[abs(D)>=a]**2)*1.536/len(p),200./(q*a))
        else:
            test("axial lower estimate",q/2,np.min(abs(D)))
    for F in [.02,.005,.001]:
        p=rng.uniform(-.76,.76,4000)
        y=-p+F*rng.uniform(-2,2,p.shape)
        l=np.sqrt(1.-p*p)+np.sqrt(1.-y*y)
        v=l+F*F*rng.uniform(-2048,2048,p.shape)
        q=np.hypot(y-p,v)
        test("angular sum distance",2.-np.hypot(y-p,l),8*F*F)
        test("far radial transfer detuned",6*F*F,np.min(abs((v-l)[abs(q-2.)>1024*F*F])))
def array(n):
    p=np.arange(-n,n+1)
    return np.stack(np.meshgrid(p,p),axis=-1).reshape(-1,2)
def ball(x):
    z=np.maximum(1.e-15,x)
    return 2*j1(z)/z
def lattices():
    for i in range(25):
        z=float(rng.uniform(6.,28.))
        A=np.array([[1.,rng.uniform(-.5,.5)],[0.,rng.uniform(.45,2.)]])/z
        v=1./abs(la.det(A))
        B=2*np.pi*la.inv(A).T
        Z=array(int(12*z))
        C=la.norm(Z@A.T,axis=-1)
        L=np.min(la.norm(array(5)@B.T,axis=-1)+1.e8*(la.norm(array(5),axis=-1)==0))
        Q=C[(C>0)&(C<=4)]
        rho=np.min(Q)
        test("dual minimum",L,2*np.pi*v*rho)
        test("dual minimum reverse",2*np.pi*v*rho,L)
        t=np.geomspace(rho,5.,45)
        test("disk count",np.searchsorted(np.sort(Q),t,side="right"),20*(v*t**2+t/rho))
        test("inverse square sum",np.sum(Q**-2),32*(v*np.log(8./rho)+rho**-2))
        w=v**(-2/3)*.6
        test("annulus count",np.sum(abs(C-2.)<=w),20*(v*w+w**(-.5)+v*np.sqrt(w)/L))
        # Fourier series at zero for the smoothed annulus
        if i<6:
            u=la.norm(array(140)@B.T,axis=-1)
            x=2.+2*w;y=2.-2*w
            T=np.pi*(x*x*ball(x*u)-y*y*ball(y*u))
            test("annulus Fourier estimate",abs(T),150*w/np.sqrt(np.maximum(1.,u)))
            smooth=v*T@ball(w*u/8)**4
            test("smoothed majorant",np.sum(abs(C-2.)<=w),smooth+2.e-3)
            test("absolute Fourier error",v*(abs(T)@np.minimum(1.,16./np.maximum(1.e-9,w*u))**4-16*np.pi*w),
                       512*(1/np.sqrt(w)+np.sqrt(w)*v/L))
    u=np.geomspace(1.,20000.,5000)
    test("circle transform decay",abs(2*np.pi*j0(u))*np.sqrt(u),10.)
    test("disk transform decay",abs(ball(u))*u,2.)
def scales():
    n=50000
    e=2.**rng.uniform(-200,-10,n)
    r=e**(2./3.)
    D=e**rng.random(n)
    phi=r**rng.random(n)
    T=e**(-2*rng.random(n))
    y=np.minimum(np.sqrt(T),1./np.sqrt(T)/D+e/(phi*D))
    compare("short detuned endpoint product",y,1/np.sqrt(D)+e**(1/3)/D)
    compare("bottom large detuning",np.sqrt(r)/D,e**(1/3)/D)
    compare("narrow band integral",np.minimum(T*np.sqrt(phi),np.sqrt(T/phi)),
         np.sqrt(T/phi))
    F=e**rng.uniform(.01,.95,n)
    T=F**-2
    compare("dispersion error from commutators",e**2*np.sqrt(F)*T**.75,e**2/F)
    v=e**(-9./5.)
    F=e**(13/20)
    Z=v*e**(8/9)
    w=e**(6/5)
    N=e**(-3/5.)
    q=e**(27/20)
    compare("thin shell area",v*w,N)
    compare("shell Fourier error",w**(-.5),N)
    compare("parallel lattice error",Z*w**.5,N)
    compare("near ring balance",e*F*np.sqrt(N),q)
    compare("large angles balance",e**2/F,q)
    compare("one way motion",e**1.5*np.sqrt(F*Z),q)
    for b in [11998.,15000.,30000.]:
        x=9./10*b-1300.-32.*np.log2(1.+b)
        cost=27./20*b-1700.-48.*np.log2(1.+b)
        compare("period discrepancy",1.5*x+100,cost)
        compare("period perturbation",2*x+410+4*np.log2(1+b),2*b)
        compare("annulus enlargement",1.2*b+10,1.3*b)
        compare("t small",b+200,cost)
if __name__=='__main__':
    filtration()
    detuning()
    lattices()
    scales()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:8d} max ratio {m:.9g}")
    print("PASS")
