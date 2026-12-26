#!/usr/bin/env python3
"""Numerical tests of the probability and algebra estimates for small spectral combs."""
from check_periods import *
from scipy.integrate import solve_ivp
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss

def Vgrid(c,M=120):
    t,w=leggauss(M)
    y=(t+1)*np.pi/2;dy=w*np.pi/2
    Y=(y[:,None]/2)*(1+t)
    s=c.c[:,None]+c.d[:,None]*np.cos(y)
    a=np.sqrt(s-c.b)
    da=dy*c.d[:,None]*np.sin(y)/(2*a)
    V=np.zeros_like(a)
    for j in range(c.N):
        r=c.c[j]+c.d[j]*np.cos(Y)
        A=np.prod(np.where(c.I[j],1.,np.abs(r[:,:,None]-c.g)/
             np.sqrt(np.where(c.I[j],1.,abs((r[:,:,None]-c.l)*(r[:,:,None]-c.u))))),axis=2)/np.sqrt(r-c.b)
        V[j]=((r-c.g[j])*A)@(w/4)*y
    test("slit heights positive", -V+1.,1.)
    return a.ravel(),da.ravel(),V.ravel()

def slit_integrals(c):
    a,w,v=Vgrid(c,400 if c.N<=2 else 180)
    h=2./c.N
    test("unweighted slit estimate",v,16*np.sqrt(h))
    test("weighted slit estimate",v*a,16*h*np.log(2*c.N))
    close("Cauchy mass",c.mean-c.b,4*np.sum(w*v)/np.pi)
    for z in [.3+1.j,.7+.2j,1.2+.05j,2.35+.7j,-.23+.5j]:
        k=np.sqrt(z-c.b)
        v1=1+np.dot(w*v,(a-k)**-2+(a+k)**-2)/np.pi
        close("Cauchy derivative",v1,2*k*c.pc_prime(z),2.e-7)
        test("mean derivative in upper half plane",abs(v1-1.),20*h*np.log(2*c.N)**2/z.imag)

def div(c,ph):
    mu=c.c+c.d*np.cos(ph)
    dmu=-c.d*np.sin(ph)*c.phase_rhs(0.,ph)
    return mu,dmu
def tangents(c,ph):
    # evaluate via the inverse-angle derivative and via gap integrals
    m,r=div(c,ph)
    a=np.sqrt((m-c.b)*np.where(c.I,1.,(m[:,None]-c.l)*(m[:,None]-c.u)).prod(axis=1))
    Q=chebvander(m-1.,c.N-1).T*c.sign/a
    t=(2*c.d*np.sin(ph))@la.solve(Q,c.T)
    x=c.x[:,:,None]-m
    u=(-c.sign[:,None]*np.sum(r/x,axis=-1)*x.prod(axis=-1)/c.topt).mean(axis=1)
    close("tangent representation",u,t,3.e-8)
    return t

def gv(c,ph,z):
    m,r=div(c,ph)
    k=np.sqrt(complex(z)-c.b)
    X=z-m
    F=np.prod(X)
    g=F/np.prod(np.sqrt(complex(z)-c.l)*np.sqrt(complex(z)-c.u))
    a0=-.5*np.sum(r/X)
    sz=1j*k/g
    dz0=.5*np.sum(r/X**2)
    dzs=sz*(.5/(z-c.b)+.5*np.sum(1./(z-c.l)+1./(z-c.u))-np.sum(1./X))
    return np.array([g,a0,sz,dz0,dzs])
def point(c,p,z,j=None):
    m,r=div(c,p)
    X=z-m
    F=np.prod(X)
    fx=-F*np.sum(r/X)
    R=(z-c.b)*np.prod((z-c.l)*(z-c.u))
    b=(R+.25*fx*fx)/F
    if j is not None:
        A=np.sqrt(abs(z-c.b))*np.sqrt(abs(np.where(c.I[j],1.,(z-c.l)*(z-c.u)))).prod()
        k0=np.sqrt((j+1)*2/c.N)
        M=2./c.N*A*50*np.log(c.N+1)**4
        test("symmetric matrix control",np.abs([k0*F,fx,b/k0]),M)
        test("divisor lower bound",1.,abs(k0*F/(2./c.N*A))*50*np.log(c.N+1)**4)
    return np.array([[F,fx/2.],[fx/2.,b]])

def curve_test(c,count=3):
    n=c.N;h=2/n
    for _ in range(count):
        x0=rng.uniform(-np.pi,np.pi,n)
        t=tangents(c,x0)
        test("tangent size",abs(t),h*50*np.log(2*n)**5)
        tr=solve_ivp(c.phase_rhs,[0.,2.],x0,method="DOP853",rtol=2.e-12,atol=2.e-13,dense_output=True)
        assert tr.success
        a=np.sqrt(h*np.arange(1,n+1))
        for j in [0,n//2,n-1]:
            for theta in np.linspace(.1,2*np.pi,9):
                z=c.c[j]+.45*h*np.exp(1j*theta)
                X=point(c,x0,z,j)
                aa=tr.sol(.00003)
                bb=tr.sol(.00006)
                d=(-3*X+4*point(c,aa,z)-point(c,bb,z))/(.00006)
                U=c.b-2*np.dot(c.d,np.cos(x0))
                A=np.array([[0.,1.],[U-z,0.]])
                close("symmetric evolution",A@X+X@A.T,d,3.e-6)
        for z in [.37+.4j,.9+.18j,1.7+.7j]:
            t,w=leggauss(230);x=(t+1)
            g,u,s,uz,sz=np.array([gv(c,tr.sol(i),z) for i in x]).T
            k=np.sqrt(z-c.b)
            q=np.dot(w,s-1j*k)
            qp=np.dot(w,sz-1j/(2*k))
            aa=gv(c,x0,z);bb=gv(c,tr.sol(2.),z)
            b=bb[3]/(2*bb[2])-aa[3]/(2*aa[2])
            close("z-variation of reduced phase",qp,1j*np.dot(w,g-1)/(2*k)-b)
            close("cancellation in phase derivative",k*qp+q/(2*k),.5j*np.dot(w,(g-1)**2/g)-k*b)
            test("phase derivative error bound",abs(k*qp+q/(2*k)),
                 .5*np.dot(w,abs(g-1)**2/abs(g))+abs(k*b)+1.e-10)
            test("phase integral bound",abs(q),20*(np.sqrt(h/z.imag)+h*2/abs(k))*np.log(2*n)**4)
            U=c.b-2*c.d@np.cos(x0)
            g0,u0,s0,_,_=aa
            for sign in [-1.,1.]:
                vals=[gv(c,tr.sol(t),z) for t in [0.,.00003,.00006]]
                d=(4*vals[1]-vals[2]-3*vals[0])/.00006
                close("Riccati identity",d[1]+sign*d[2]+(u0+sign*s0)**2,U-z,3.e-6)
        def r0(x):
            mu,r=div(c,tr.sol(x))
            return -.5*np.sum(r/(c.b-mu))
        t,w=leggauss(150)
        F=c.b-2*c.d@np.cos(tr.sol(t+1.))
        R=np.array([r0(u+1.) for u in t])
        close("bottom Riccati primitive",np.dot(w,F-c.b),r0(2.)-r0(0.)+np.dot(w,R*R),1.e-6)
        test("primitive",abs(np.dot(w,F-c.b)),40*np.log(2*n)**5*(np.sqrt(h)+h))
def finite_gibbs(c):
    n=c.N
    M=15
    p=np.array(np.meshgrid(*([np.pi*(np.arange(M)+.5)/M]*n),indexing='ij')).reshape(n,-1).T
    a=c.c+c.d*np.cos(p)
    logw=np.zeros(a.shape[0])
    for j in range(n):
        logw+=np.log(a[:,j,None]-a[:,:j]).sum(axis=1)-.5*np.log(a[:,j]-c.b)
        for i in range(n):
            if i!=j:logw-=.5*np.log(abs((a[:,j]-c.l[i])*(a[:,j]-c.u[i])))
    logw-=logsumexp(logw);w=np.exp(logw)
    D=abs(np.arange(n)[:,None]-np.arange(n))
    C=-.25*np.log(1.-.76**2/np.maximum(1,D)**2)*(D>0)
    test("inverse dependence matrix",la.norm(la.inv(np.eye(n)-C),2),4.)
    for mode in range(5):
        b=rng.uniform(-1,1,n)
        f=np.cos(p)@b
        for s in [1.,-1.,2.,-2.]:
            test("weighted Gibbs concentration",logsumexp(logw+s*(f-w@f)),s*s*8.*(b@b))
    for z in [.37+.4j,.2+.85j,1.7+.7j]:
        F=(np.log(z-a)-.5*np.log(z-c.l)-.5*np.log(z-c.u)).sum(axis=1)
        close("exponential and mean",np.exp(F)@w,2*np.sqrt(z-c.b)*c.pc_prime(z))
        test("log variance",abs(F-F@w)**2@w,50*2/n/z.imag)
        test("bias of exponential",abs(np.dot(w,np.exp(F-F@w))-1.),50*2/n/z.imag)
if __name__=="__main__":
    for n in [1,2,3,4,6,8,11]:
        c=Curve(rand_edges(n))
        slit_integrals(c)
        if n<5:finite_gibbs(c)
        curve_test(c)
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
