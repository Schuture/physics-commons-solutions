"""Slow phase with no small angular denominators and the symmetric angular substitution."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(822364)
def unit(a):
    return a/norm(a,axis=-1,keepdims=True)
Q0=10.**np.linspace(-10,-1.7,40)
q=Q0[:,None]*unit(np.c_[np.ones(40),rng.uniform(-.45,.45,(40,2))])
v=rng.uniform(.3,1.,40)*np.exp(1j*rng.uniform(-np.pi,np.pi,40))
v=v/(2*np.sum(abs(v)))
delta=2.e-5
def profile(P,X,dx=0,m=0,w=None):
    # exact paired formula, optional repeated angular derivative
    v0=np.exp(1j*X@q.T)*v
    dot=P@q.T
    square=Q0**2
    pos=1/(2*dot+square)
    neg=1/(-2*dot+square)
    # avoid cancellation for the paired real part
    r=2*square/(square**2-4*dot**2)
    h=pos-neg
    if m:
        import math
        forden=2*(q@w)
        fac=math.factorial(m)*(-forden)**m
        r=fac*((2*dot+square)**(-m-1)-(2*dot-square)**(-m-1))
        h=fac*((2*dot+square)**(-m-1)+(2*dot-square)**(-m-1))
    if dx:
        return delta*(np.einsum('iq,xq,qj->ixj',r,-v0.imag,q)+1j*np.einsum('iq,xq,qj->ixj',h,v0.real,q))
    return delta*(r@v0.real.T+1j*h@v0.imag.T)
def tests():
    p=unit(np.c_[np.ones(63),rng.uniform(-.15,.15,(63,2))])
    X=1.e10*rng.uniform(-1.,1.,(70,3))
    b=profile(p,X)
    b1=profile(-p,X)
    db=profile(p,X,dx=1)
    assert max(abs((b-b1.conj()).flat[:]))<1.e-12
    assert np.max(abs(b.real))<delta and np.max(norm(db,axis=-1))<2*delta
    d2=-delta*((Q0**2/(2*(p@q.T)+Q0**2))@(np.exp(1j*X@q.T)*v).T+(Q0**2/(-2*(p@q.T)+Q0**2))@(np.exp(-1j*X@q.T)*v.conj()).T)
    H=-2j*np.einsum('ij,ixj->ix',p,db)-d2
    V=2*np.real((np.exp(1j*X@q.T)*v).sum(axis=1))
    err=np.max(abs(H-delta*V))
    assert err<1.e-16 and np.max(abs(H-delta*V-(db*db).sum(axis=2)))<5*delta**2
    print('phase |Im|max %.7g |Re|max/delta %.6g |gradient|max/delta %.6g residual identity %.3g'%(
        np.max(abs(b.imag)),np.max(abs(b.real))/delta,np.max(norm(db,axis=-1))/delta,err))
    w=unit(np.array([.9,.4,.1]))
    import math
    for m in (1,2,4,8,12):
        val=profile(p,X,dx=1,m=m,w=w)
        scale=np.max(norm(val,axis=-1))/delta/math.factorial(m)
        print('angular differential order',m,'gradient divided by m! delta %.4g'%scale)
        assert scale<5.**(m+1)

def angles(r,s,z,u,e):
    # p-p'=d*u, z=sin(angle away from exact backscattering /2)
    d=np.sqrt((r+s)**2-4*r*s*z*z)
    a=(d*d+r*r-s*s)/(2*d*r)
    c=(d*d+s*s-r*r)/(2*d*s)
    b=2*r*s*z*np.sqrt(1-z*z)/d
    p=r*a*u+b*e
    f=-s*c*u+b*e
    return p,f,d
def geometry():
    u=np.array([1.,0.,0.])
    e=unit(np.array([0.,-.3,.8]))
    X=np.array([[0.,0.,0.],[1.,0.,0.],[.4,.3,-.1]])/delta**2
    for j in range(20):
        r,s=1+rng.uniform(-1,1,2)*delta
        vals=[]
        for z in [1.e-9,1.e-6,.001,.04,.09]:
            p,f,d=angles(r,s,z,u,e)
            assert abs(norm(p)-r)<1.e-12 and abs(norm(f)-s)<1.e-12 and norm(p-f-d*u)<1.e-12
            ph=profile(p[None,:],X).imag-profile(f[None,:],X).imag
            pc,fc,_=angles(1.,1.,z,u,e)
            sym=profile(pc[None,:],X).imag-profile(fc[None,:],X).imag
            # Change of phase after removing its output-only value at box centre.
            err=(ph-sym)[0]
            vals.append(max(abs(err-err[0])))
            pc2,fc2,_=angles(1.,1.,-z,u,e)
            sym2=profile(pc2[None,:],X).imag-profile(fc2[None,:],X).imag
            assert np.max(abs(sym-sym2))<2.e-12
            # rational expression for the symmetric imaginary multiplier
            a=np.sqrt(1-z*z)*(q@u)
            b2=z*z*(q@e)**2
            g=sum(1/(2*a+t*Q0**2-2*z*(q@e))+1/(2*a+t*Q0**2+2*z*(q@e)) for t in (-1,1))
            h=sum(2*(2*a+t*Q0**2)/((2*a+t*Q0**2)**2-4*b2) for t in (-1,1))
            assert np.max(abs(g-h)*Q0)<1.e-12
        assert max(vals)<8.
        if j<4:print('radial differences / delta',np.round((np.array([r,s])-1)/delta,5),'max anchored phase errors',np.round(vals,6))
    # angular density identity, equal and unequal radii
    for r,s in [(.86,1.03),(1.,1.),(1.,1.15)]:
        lo,hi=abs(r-s),r+s
        val=8*np.pi**2*r*s*.5*(hi*hi-lo*lo)
        assert abs(val-16*np.pi**2*r*r*s*s)<1.e-10
if __name__=='__main__':
    tests()
    geometry()
    print('PASS')
