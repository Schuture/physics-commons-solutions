"""Van Vleck correction, line averages and stationary-phase tests for shortened times."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.special import roots_legendre
from numpy.linalg import norm
from ray_action import solve,w,v,offset
rng=np.random.default_rng(53821)
def primitive(x,y,a,t):
    # Directional primitives of the derivatives of orders one to three.
    c=a*(w@(x-y))
    G=t[:,None]*np.exp(1j*(a*w@y+offset)[None,:]+.5j*t[:,None]*c[None,:])*np.sinc(t[:,None]*c[None,:]/(2*np.pi))
    mx=0.
    for j in range(1,4):
        rr=(np.array([np.kron(row,np.kron(row,row)) for row in w]) if j==3 else
             np.array([np.kron(row,row) for row in w]) if j==2 else w)
        mx+=norm(((1j**j)*G*v[None,:]).real@rr,axis=1).max()
    return mx
def density(delta,count=6):
    a=delta**.75
    r=.65/(a*np.sqrt(delta))
    t0,b=roots_legendre(200)
    t0=(t0+1)/2
    tt=np.linspace(0,1,501)
    vals=[]
    for k in range(count):
        y=2*np.pi*rng.random(3)/a
        direction=rng.normal(size=3)
        direction/=norm(direction)
        x=y+r*direction
        s=r/2
        eta=delta*a*a*s*s
        prob=primitive(x,y,a,tt)
        Vv=solve(x,y,s,delta,a)
        A=Vv[3]**2
        phases=a*((y+t0[:,None]*(x-y))@w.T)+offset
        lap=-np.cos(phases)@(np.sum(w*w,axis=1)*v)
        first=-eta*np.sum(b*t0*(1-t0)*lap)
        ratio=abs(A-1-first)/(eta*prob)**2
        bend=a*norm(Vv[1]-(x-y)/(2*s))*s/(eta*prob)
        assert ratio<5 and bend<5.
        vals.append([A-1,first,ratio,bend])
    vals=np.array(vals)
    print('delta %.4g ar %.5g  largest first, residual / eta^2 Xi^2, end displacement ratio'%(delta,a*r),np.round(abs(vals).max(axis=0),7))
def rescale(mode):
    # Directly integrate the trilinear convolution in chord and fraction,
    # then integrate after changing to two ray lengths. x is the height
    # on the unit sphere, and the torus average is explicit for cosine waves.
    v,w=roots_legendre(int(60+3*mode))
    b=(v+1.)*.5
    p,q=roots_legendre(int(40+mode))
    r=1+.5*p
    # Test bump on length [1/2,3/2] in r variable
    f=lambda z:np.maximum(0.,1.-4*(z-1)**2)**8
    # W=cos(z), H=cos(2z), angular and cell average is sinc((1-2b)r)/4
    A=.25*np.sinc(mode*r[:,None]*(1-2*b[None,:])/np.pi)
    left=(q*.5*r**2*f(r))@A@(w*.5*b*(1-b))
    s=1.5*b
    R=s[:,None]+s[None,:]
    wt=s*w*.75
    C=f(R)/R
    right=.25*wt@(C*np.sinc(mode*(s[:,None]-s[None,:])/np.pi))@wt
    avg=np.sinc(mode*v*1.5/(2*np.pi))
    ray=mode*.5*np.dot(w,avg**2)
    # Integrated square of sup of primitive, one Fourier mode
    vv=mode*v
    T=np.linspace(0,1,513)
    sup=(T[:,None]*np.sinc(T[:,None]*vv/(2*np.pi)))**2
    sup2=mode*.5*np.dot(w,sup.max(axis=0))
    print('ar',mode,'line second moments times ar %.6g %.6g trilinear times ar %.6g variable change error %.4g'%(ray,sup2,mode*abs(left),abs(left-right)))
    assert max(ray,sup2)<10 and mode*abs(left)<1 and abs(left-right)<1.e-8
def stationary(r):
    t,w=roots_legendre(int(100+1.7*r))
    z=.5+.22*t
    A=1.007
    # Imaginary correction and next real order
    u=.3*r**(-.2)
    amp=A*(1.-t*t)**12*(1+1j*u*(2*z)-.3*u*u)
    y=amp*z**(-1.5)*.22*np.exp(1j*r*(z+1/(4*z)-1))
    test=np.sqrt(r)*np.sum(w*y)
    exact=np.sqrt(2*np.pi/4)*np.exp(1j*np.pi/4)*A*(1+1j*u-.3*u*u)*2**1.5
    x1=np.sqrt(2*np.pi/4)*np.exp(1j*np.pi/4)*A*2**1.5
    err=abs(abs(test)**2-abs(x1)**2)/(u*u+1/r)
    print('r',r,'stationary error * sqrt r %.6g nonoscillatory error ratio %.6g'%(abs(test-exact)*np.sqrt(r),err))
    assert err<500. and abs(test-exact)*np.sqrt(r)<100.
if __name__=='__main__':
    for d in (.02,.001,.0001):density(d)
    for m in [3,11,50,120,400]:rescale(m)
    for m in [64,200,400,800,1600]:stationary(m)
    print('PASS')
