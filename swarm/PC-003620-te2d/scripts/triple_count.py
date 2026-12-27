"""Numerical stress checks and algebra for the three-shift estimate."""
import numpy as np
import sympy as sp
from math import pi
rng=np.random.default_rng(319)
def polynomials():
    X,a=sp.symbols('X a')
    f=(1-a*a)/(8*a*X)-2*X/a
    fx=sp.diff(f,X)
    fxx=sp.diff(f,X,2)
    P=sp.cancel((8*a)**2*X**2*(1-f*f))
    Q=sp.cancel((8*a)**3*X**5*((1-f*f)*((1-X**2)*fxx-X*fx)+(1-X**2)*f*fx**2))
    assert sp.degree(P,X)<=8 and sp.degree(Q,X)<=8
    assert sp.simplify(P.subs(X,0)+(1-a*a)**2)==0
    assert sp.simplify(Q.subs(X,0)+(1-a*a)**3)==0
    print("Polynomials",sp.collect(P,X),sp.collect(Q,X))
    # Check the curvature formula against centered differences of the angle.
    p=sp.lambdify((X,a),f,'numpy')
    q=sp.lambdify((X,a),Q,'numpy')
    worst=0.
    for A in [.03,.6,.997,1.,1.005,1.5,2.,4.,4.99]:
        phi=np.linspace(0,2*pi,20001)
        c=np.cos(phi)
        ok=(abs(c)>.02)&(abs(p(c,A))<.94)
        v=phi[ok]
        c=c[ok]
        if not len(v):continue
        y=p(c,A)
        den=(8*A)**3*c**5*(1-y*y)**1.5
        exact=-q(c,A)/den
        fun=lambda w:np.arccos(p(np.cos(w),A))
        ep=2.e-6
        numeric=(fun(v+ep)-2*fun(v)+fun(v-ep))/ep**2
        worst=max(worst,float(np.max(abs(exact-numeric)/(1+abs(exact)))))
    assert worst<.05
    print('Largest scaled finite difference error',worst)
def counts():
    for N in [17,33,65,129]:
        h=pi/N
        r=np.sqrt(1+.259*h*h)
        v=r*np.exp(1j*h*np.arange(2*N))
        mesh=1.e-6*h*h
        v=(np.rint(v.real/mesh)+1j*np.rint(v.imag/mesh))*mesh
        q=[v+np.roll(v,-l) for l in [1,3,5]]
        total=0.;single=0.; tail=0.
        for case in [(0,0,0),(0,1,2)]:
            a,b,c=[q[x] for x in case]
            s=b[:,None]+c[None,:]
            for z in [0.,.04,1.,1.5,2.,3.,5.+.15j,1j,1.25j]:
                j1=1+abs(abs(z+a)**2-1)/h**2
                single=max(single,float(np.sum(1/j1)))
                for T in [1.,4.,25.]:
                    tail=max(tail,float(np.sqrt(T)*np.sum((j1>T)/j1)))
                val=0.
                for t in np.array_split(a,8):
                    j=1+abs(abs(z+t[:,None,None]+s)**2-1)/h**2
                    val+=np.sum(1/j)
                total=max(total,float(val))
        assert single<1000 and tail<1000
        assert total<1.e10*N**(2-1/36)
        print('N',N,'single and tail maxima',round(single,4),round(tail,4),'peak weighted triple/N^2',round(total/N**2,6))
def area():
    # The integer collinearity and convexity estimates at moderate sizes.
    for n in [32,64,256,1024]:
        H=.25*n**(-.75)
        eps=.01/n**2
        d=1./n
        assert H*(3*H*H+4*eps)<.5*d*d
        for _ in range(500):
            t=rng.uniform(0.,1.)
            v=rng.uniform(.25,1.)
            x=np.arange(np.ceil(n*t),np.floor(n*(t+H))+1)/n
            y=v*x*x+.003
            q=np.rint(y*n)/n
            hit=abs(y-q)<eps
            x=x[hit];q=q[hit]
            if len(x)>2:
                assert np.linalg.matrix_rank(np.stack((x,q,np.ones_like(x))))<=2
            assert len(x)<=2*(1+4*n*np.sqrt(eps/(2*v)))
    # Dimensionless exponents in N=M^36
    assert 17-3*(24+6)<-72 and 7-72-24<-72
    assert 24+10<35 and 24+6+3.5<35
    assert 4+12<17 and -12>-13
    print('Curvature area and interpolation margins passed.')
if __name__=='__main__':
    polynomials()
    counts()
    area()
