"""Numerical and exact checks for the transverse spread calculation."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[v]='1'
from itertools import product
from fractions import Fraction as Fr
from math import prod, comb, exp, sqrt, cos, log
import cmath
import numpy as np
from scipy.integrate import quad

def layer(width,beta):
    a=width**2
    st=np.array(list(product((-1.,1.),repeat=a)))
    edges={(min(i,j),max(i,j)) for i in range(a)
           for j in [(i+width)%a,(i//width)*width+(i+1)%width] if i!=j}
    u=sum((st[:,i]*st[:,j] for i,j in edges),np.zeros(len(st)))
    eig,U=np.linalg.eigh(np.exp(beta*(st@st.T+.5*(u[:,None]+u[None,:]))))
    # Plane rows with two copies of a square. Use actual displacement in
    # the square, without shortest-path wrapping. This permits real theta.
    z=U.T@(U[:,-1,None]*st)
    keep=(z*z).sum(axis=1)>1.e-14
    z=z[keep]
    eig=eig[keep]
    q=eig/eig[-1]
    assert np.min(q)>0 and np.max(q)==1
    h0=np.sum(z.sum(1)**2)
    d=np.arange(a)%width
    d=d[:,None]-d[None,:]
    T=[]
    for n in range(40):
        M=z.T@((q**n)[:,None]*z)/h0
        assert M.min()>-1.e-10
        T.append(M)
    T=np.array(T)
    mn,mx=10.,0.
    for tilt in (0,.01,.1,.2):
        m=(T*np.exp(tilt*d)).sum(axis=(1,2))
        assert m.min()>=.5-1.e-9
        p=np.convolve(m,m)[:len(m)]/(np.arange(1,len(m)+1)*m)
        vec=[m[i+j]/(m[i]*m[j]) for i in range(20) for j in range(20)]
        mn=min(mn,min(vec),p.min())
        mx=max(mx,max(vec),p.max())
    print('width beta min/max of tilted product and convolution ratios',
          width,beta,round(mn,6),round(mx,6))
    for theta in (0,.05,.1,1,3.7,12.1):
        h=(T*np.cos(theta*d)).sum(axis=(1,2))
        w=abs(z@np.exp(1j*theta*(np.arange(a)%width)))**2/h0
        assert np.allclose(np.array([w@q**n for n in range(40)]),h,
                           rtol=1.e-11,atol=1.e-11)
        for k in range(1,9):
            for j in (0,1,3,4):
                v=sum((-1)**l*comb(k,l)*h[(k+l)*j] for l in range(k+1)) if 2*k*j<40 else 0
                assert v>=-2.e-10
            for r in (.1,.45,2.,15.):
                y=np.exp(r*(q-1))
                v=sum((-1)**l*comb(k,l)*(w@y**(k+l)) for l in range(k+1))
                assert v>=-2.e-10 and abs(v-w@((y*(1-y))**k))<2.e-10
    print('positive Fourier representation and Poisson differences passed')

def identities():
    for k in range(1,23):
        B=Fr(1,k*comb(2*k,k))
        for z in (Fr(-2),Fr(-3,7),Fr(2,3),Fr(41,2),Fr(0)):
            P=prod(j/(j-z) for j in range(k,2*k+1))
            assert B*P==sum((-1)**l*comb(k,l)/(k+l-z) for l in range(k+1))
        for s in (Fr(1,17),Fr(12),Fr(100)):
            for a in (6,10,1000):
                P=prod(j/(j+s/a) for j in range(k,2*k+1))
                assert B*(s/a)*P==sum((-1)**l*comb(k,l)*s/(s+a*(k+l)) for l in range(k+1))
    print('rational residue and constant-function identities passed for k through 22')

def contour():
    # Two symmetric Gaussian semigroups, one with a falling weight.
    # After Poisson interpolation their rates are r_i(z) = 1-exp(-m_i-c_i*z).
    b=1000.
    delta=.015
    a0,a1=10.,150.
    spec=((.69,0.,1.),(.31,.012,.4))
    def F(s,z):
        return sum(w*cmath.exp(s*(cmath.exp(-m-c*z)-1)) for w,m,c in spec)
    def W(r):
        return r/(a0+r)-r/(a1+r)
    def Z(r):
        return delta*(1/b+1/(1+r))
    def P(k,v):
        return prod(j/(j-v) for j in range(k,2*k+1))
    def B(k):
        return 1/(k*comb(2*k,k))
    def residue(k,a,s):
        return P(k,-s/a)*s/a*F(s,Z(-a))
    def total(k,a,s):
        return sum((-1)**l*comb(k,l)*s/(s+(k+l)*a)*F(s,Z(s/(k+l)))
                   for l in range(k+1))/B(k)
    def direct(k,r):
        return W(r)/B(k)*sum(w*(y*(1-y))**k for w,m,c in spec
                    for y in (exp(r*(exp(-m-c*Z(r))-1)),))
    def integrate(f):
        return quad(lambda x:f(exp(x)), -27,23,epsabs=2.e-9,epsrel=2.e-9,limit=500)[0]
    for k in (1,2,4,6):
        I=integrate(lambda r:direct(k,r))
        X=integrate(lambda s:(total(k,a0,s)-total(k,a1,s)).real)
        J=quad(lambda s:(residue(k,a0,s)-residue(k,a1,s)).real/s,0,k)[0]
        assert I>=0 and abs(I-X)<1.e-6
        print('k, positive integral, changed variables, pole contribution on s<=k',
              k,'%.8f %.8f %.8f'%(I,X,J))
    # Test the vertical line integral for the difference from the pole.
    for k in (1,3,6):
        for a in (5.,20.,1000.):
            for s in (.03,.1,1.,float(k)):
                def g(y):
                    v=s*(-.5+1j*y)
                    return (P(k,v)*(F(s,Z(s/v))-F(s,Z(0)))*s/(s+a*v)).real*s/np.pi
                rem=quad(g,0,np.inf,epsabs=1.e-13)[0]
                assert abs((total(k,a,s)-residue(k,a,s)).real-rem)<1.e-9
    print('vertical-contour sign and subtractions passed')
    def limit(a):
        return sum(w/(log(2)+a*(1-exp(-m-c*Z(-a)))) for w,m,c in spec)
    print('limiting pole difference %.8f'%(limit(a0)-limit(a1)))
    assert limit(a0)-limit(a1)>0
    # Check the rectangle and the imaginary-part bound used at s >= k.
    largest=0
    for k in (1,2,10,100):
        for lam in (1/8,1/4,3/8):
            for f in np.linspace(0,1,25):
                x=-lam+(8+lam)*f
                for v in [-lam+8j*f,8+8j*f,x+8j]:
                    z=k*v
                    assert abs(P(k,z))<=exp(-k/25)
                    for s in k*np.array([1.,2.,5.,20.,1.e4,1.e8]):
                        for d in (1.,10.,100.,1.e6):
                            L=abs(cmath.sqrt(1/d+z/(s+z)).imag)
                            scale=min(sqrt(k/s),sqrt(d)*k/s)
                            largest=max(largest,L/scale)
    assert largest<40
    print('largest sampled imaginary part / test scale %.6f'%largest)
    # A positive tilted Gaussian integral on a long scale.
    for z in (0.,.0001,.01,.1):
        h=z*z
        for j in (1,5,30,100):
            M=sum(w*exp(j*(-m+c*z*z)) for w,m,c in spec)
            assert .69<=M/exp(j*h)+1.e-12<=1+2.e-12
    print('tilted moment comparisons passed')
if __name__=="__main__":
    identities()
    for w in (2,3):
        for v in (.13,.22,.3):
            layer(w,v)
    contour()

