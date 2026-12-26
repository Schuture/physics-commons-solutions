"""Checks for the optional prescribed-gaps result. No estimate uses these data as proof."""
import sympy as sp
import numpy as np
import math
from math import pi,log,sqrt,cos,acos,sin
rng=np.random.default_rng(267)

def algebra():
    x,a,r=sp.symbols("x a r",positive=True)
    f=(r**2-a**2-16*x**2)/(8*a*x)
    P=sp.expand((8*a*x)**2*(1-f**2))
    Q=sp.expand((8*a)**3*x**5*((1-f**2)*((1-x**2)*f.diff(x,2)-x*f.diff(x))
                                   +(1-x**2)*f*f.diff(x)**2))
    d=a*a-r*r
    assert sp.expand(P+256*x**4-32*(a*a+r*r)*x*x+d*d)==0
    expect=(1024*(r*r-4)*x**6+64*d*(r*r+12)*x**4-16*d*(3*a*a+5*r*r)*x*x+d**3)
    assert sp.expand(Q-expect)==0
    print("Q leading coefficients",sp.factor(Q.coeff(x,6)),sp.factor(Q.subs(r,2).coeff(x,4)))
    # Finite differences of the curved graphs and sublevel set lengths.
    ph=np.linspace(0,pi/2,40001)
    u=np.cos(ph)
    fun=sp.lambdify((x,a,r),f,'numpy')
    poly=sp.lambdify((x,a,r),(P,Q),'numpy')
    err=0
    for R in [.5,1.,1.5,2.,3.,4.]:
        for A in [.2,.6,1.,1.7,2.,2.001,3.,3.9,4.,5.2]:
            p,q=poly(u,A,R)
            valid=(np.abs(fun(u,A,R))<.96)&(u>.08)
            v=ph[valid]
            if len(v)>0:
                exact=abs(q[valid])/(u[valid]**2*p[valid]**1.5)
                F=lambda w:np.arccos(fun(np.cos(w),A,R))
                e=4.e-6
                measured=abs((F(v+e)-2*F(v)+F(v-e))/(e*e))
                err=max(err,np.max(abs(exact-measured)/(1+exact)))
            if A==R:continue
            for t in [1.e-4,1.e-6,1.e-8]:
                assert np.mean(abs(p)<=t)<4*t**.25
                lead=1024*abs(R*R-4 if R!=2 else A*A-4)
                assert np.mean(abs(q)<=t)<8*(t/lead)**(1./6)
        v=ph[(u<.95*R)&(u>.05)]
        f0=lambda w:np.arccos(np.cos(w)/R)
        d2=(f0(v+e)-2*f0(v)+f0(v-e))/(e*e)
        exact=(R**2-1)*np.cos(v)/(R**2-np.cos(v)**2)**1.5
        err=max(err,np.max(abs(d2-exact)/(1+abs(exact))))
    print('Scaled graph curvature error',float(err))
    assert err<.003
    # Dimensional powers, using h small throughout
    assert min(3*.7-.06,.7+1.93)>2
    assert .1>1-(1.93-.04)/2
    assert .04/2>.01 and .40/4-.05>.01 and (.4-.04)/6>.01
    for c in np.linspace(-.68,.4,201): # K=h^c
        assert (2-c)/3+1.78>2
        assert (2-c)/3+max(0,.11+c/2)<.99
    for h in [1.e-8,1.e-12,1.e-30,1.e-100]:
        for c in np.linspace(-.68,.4,21):
            K=h**c
            b=.01*h**(2/3)*K**(-1/3)
            assert 2*b*(2*K*b*b+h**1.78)<.125*h*h
    print('Cutoffs for both determinant arguments and point exponents passed.')

def build(N,l):
    h=pi/N
    scale=h*h*1.e-6
    w=sqrt(1+.259*h*h)*np.exp(1j*h*np.arange(2*N))/scale
    v=scale*(np.rint(w.real)+1j*np.rint(w.imag))
    return v+np.roll(v,-l)
def count():
    for N in [25,49,97,193]:
        h=pi/N
        L=log(N)
        qs=[build(N,l) for l in [1,3,5,7]]
        A,B,C,D=qs
        small=0.; single=0.;double=0.;triple=0.
        for z in [0.,.0099j*h]:
            det=abs(abs(z+A[:,None]+B[None,:])**2-4)
            small=max(small,float(np.sum(1/(1+det/h**2))))
        for rho in [.5,1.,1.5,2.,3.,4.]:
            for z in [0.,.0099*h,.011*h,1.,2.,2.08j,3.]:
                j1=1+abs(abs(z+A)**2-rho**2)/h**2
                d1=min(N,1+1/sqrt(abs(z))) if z else N
                j2=1+abs(abs(z+A[:,None]+B[None,:])**2-rho**2)/h**2
                for T in [1.,2.,5.,10.]:
                    single=max(single,float(T*np.sum((j1>=T*T)/j1)/d1))
                    double=max(double,float(T*np.sum((j2>=T*T)/j2)/N))
            if N>100:continue
            for z in [h**.01,2.,rho*1j]:
                v=z+B[:,None]+C[None,:]
                val=sum(np.sum(1/(1+abs(abs(v+t)**2-rho**2)/h**2)) for t in A)
                triple=max(triple,val/N**1.99)
        assert small<100*L and single<30 and double<100 and triple<100
        print('N',N,'S2 at 2 near zero over L',round(small/L,6),
              'one and two tail ratios',round(single,6),round(double,6),
              'S3/N^1.99',round(float(triple),6) if N<100 else 'skipped')
        if N==25:
            v=A[:,None]+B[None,:]
            for rho in [1.,2.,4.]:
                for z in [0.,rho,2j]:
                    val=sum(np.sum(1/(1+abs(abs(z+v+x+y)**2-rho**2)/h**2)) for x in C for y in D)
                    print('S4/N^2.99',rho,z,round(float(val/N**2.99),6))
                    assert val<200*N**2.99
    # The exclusion of N divisible by three for the two-shift estimate.
    for N in [97,193,769,3073,12289]:
        h=pi/N
        qs=[build(N,l) for l in [1,5]]
        z=.0099*h
        v=abs(abs(qs[0][0]+qs[1]+z)**2-4)
        m=np.arange(2*N)
        angle=np.abs((m+2)*h%(2*pi)-pi)
        assert np.min(abs(angle-pi/3))>=h*.33333
        if N>=193:assert np.all(v>.5*abs(angle-pi/3))
        print('distance from resonance in spacing units',N,round(float(min(v)/h),4))


def rows():
    for N in [49,193,769]:
        L=log(N)
        h=pi/N
        mat=np.stack([build(N,i) for i in range(1,N,2)])
        g=.30/np.arange(1,N,2)[:,None]
        for rho,D in [(.5,.25),(.93,1.),(1.2,2.),(2.,400.),(5.,25.)]:
            peak=0.;large=0.;counts=0.
            for t in [0.,.3,h/2,.774]:
                for p in [rho*np.exp(1j*t),mat[0,0]/2+1j*mat[0,0]*sqrt(max(0,rho**2/abs(mat[0,0])**2-.25))]:
                    if abs(abs(p)-rho)>1.e-6:continue
                    J=1+abs(abs(p-mat)**2-rho**2)/(h*h*D)
                    for T in [1,2,9,100,1/h,1/(h*h)]:
                        n=np.sum((J<=T)*g)/(L*sqrt(T))
                        counts=max(counts,n)
                        assert np.sum((J>=T)*g/J)*sqrt(T)<1000*L
                    peak=max(peak,np.sum(g/J))
                    large=max(large,np.sum(g[5:]/J[5:]))
            assert counts<300
            if rho>1:assert peak<6*sqrt(D)
            print('N rho D',N,rho,D,'max row and tail (l>9), count ratio',*(round(float(x),6) for x in (peak,large,counts)))
    for rho in [1.000001,1.2,2.,5.,100.]:
        N=12001
        h=pi/N
        r=sqrt(1+.259*h*h)
        ll=np.arange(1,80,2)
        for l0 in [1.,7.,55.]:
            c=r*cos(l0*h/2)
            b=ll*h/2
            d=4*r*np.cos(b)*(r*np.cos(b)-c)/h**2
            slope=-r*(2*r*np.cos(b)-c)*np.sin(b)/(2*b)
            assert np.max(abs(slope+.5))<.001
            assert np.all(abs(d)>=.24*abs(ll**2-l0*l0)-1.e-6)
            for D in [rho**2,1.e3*rho**2]:
                w=1/(1+np.maximum(0,abs(d)-.00001*(1+rho))/D)
                assert np.all(w*np.maximum(1,(ll-l0)**2)<=5*D)
                assert np.sum(w)<10*sqrt(D)
    print('Small odd lags, slope, rounding and summed majorant passed.')
def constants():
    for ratio in [1.,2.,10.,1e4,1e16]:
        B=1.e9*ratio
        assert 12*ratio/(B-1)<1.e-6
        assert .38*pi*pi/4/(1-B**(-1.5))<1
        d=.01999*pi**2/1.01**2/4**(4/3)
        assert d>.030
    print('width coefficient',d)
    for _ in range(50):
        basis=rng.normal(size=(2,2))
        basis=basis/(100*np.sum(np.linalg.norm(basis,axis=0)))
        P=.8*np.eye(2)
        u=basis@np.rint(np.linalg.solve(basis,P))
        assert np.linalg.norm(u-P,axis=0).max()<.01
        assert .6<np.linalg.det(u)<.7
        assert sum(np.linalg.norm(u,axis=0))<2
    for m in range(5,50,2):
        for count in range(m+1):
            exponents=[0,.5,.5,1,1.495]
            left=min(4,count)
            right=min(4,m-count)
            used=exponents[left]+exponents[right]+.5*(m-left-right)
            assert used<=(m-1)/2-.0049
    print('Reciprocal basis and all degree splits through 49 passed.')
if __name__=='__main__':
    algebra()
    count()
    rows()
    constants()

    # Conversion to a square filled with identical disks.
    for k in ([.5,1.],[.2,.4,.6,1.]):
        H=1.e9/k[0]
        for negpower in [10,22,35,50,120]:
            delta=10.**(-negpower)
            N=np.array([H**(len(k)-1-i)*(32/delta)**(2/3) for i in range(len(k))])
            h=pi/N
            gamma=np.min(k*h**2)*1.e-6
            P=2*pi/gamma
            m=math.ceil(500*P)
            aa=P/m
            assert .001<aa<=.0020000000001
            assert .030*delta**(4/3)/16>=.00187*delta**(4/3)
            print('Disk scaling for',len(k),'gaps, delta',delta,'high-frequency cost',float(14*delta/min(h)))
