"""Periodic calculations for the iid half-separation ensemble.  NumPy convention for DFT.
The periodization is a numerical approximation to the infinite model, with its own exact
stealth constraints.  All lengths in units of the cell side.
"""
import math
from functools import lru_cache
import numpy as np
from scipy.integrate import solve_ivp

pi = np.pi

@lru_cache(maxsize=1)
def bump_primitive():
    def bump(x, _):
        return [math.exp(-1/(1-x*x)) if x < 1 else 0.]
    r = solve_ivp(bump, [0., 1.], [0.], method='DOP853', rtol=3.e-14, atol=2.e-16,
                  dense_output=True, max_step=.02)
    return r.sol

def cutoff(q, scale=1.0):
    """Convolve the indicator of [-2,2] with the smooth even bump on [-1,1]."""
    x = np.abs(q)/scale
    out = np.ones(x.shape)
    out[x >= 3.] = 0.
    i = (x > 1.) & (x < 3.)
    y = 2. - x[i]
    b = bump_primitive()
    if len(y):
        out[i] = .5 + .5*np.sign(y)*b(np.abs(y))[0]/b(1.)[0]
    return out

def freqs(shape, real=True):
    result = []
    for j,n in enumerate(shape):
        axis = np.fft.rfftfreq if (real and j == len(shape)-1) else np.fft.fftfreq
        result.append((2*pi*axis(n)).reshape((1,)*j+(-1,)+(1,)*(len(shape)-1-j)))
    return result

def moment(c,a,n):
    return 0.5*((c+a)**n+(c-a)**n)

def lattice(a, order=10, tol=2.e-16, maxiter=28, scale=1., return_info=False):
    """Scalar displacement along the first coordinate in any dimension (small samples)."""
    a = np.asarray(a)
    q = freqs(a.shape)
    chi = cutoff(q[0],scale)
    for qq in q[1:]:
        chi = chi*cutoff(qq,scale)
    if scale > pi/3:
        raise ValueError("support of cutoff would wrap around the torus")
    w = -1j*q[0]
    c = np.zeros_like(a)
    for k in range(maxiter):
        # Horner with the factorials carried separately
        z = np.zeros(chi.shape,complex)
        for n in range(order,1,-1):
            z += np.fft.rfftn(moment(c,a,n))/math.factorial(n)
            z *= w
        b = np.fft.irfftn(-chi*z,s=a.shape,axes=tuple(range(a.ndim)))
        err = np.max(np.abs(b-c))
        c = b
        if err < tol:
            break
    if err >= tol:
        raise ValueError('no convergence')
    if return_info:
        return c,k+1,err
    return c

def structure(a,c,q_indices,axis=0):
    """Unnormalized scattering amplitudes by direct summation (remove forward mode)."""
    coords = np.indices(a.shape)
    ans = []
    for idx in q_indices:
        t = 2*pi*np.array(idx)/np.array(a.shape)
        base = sum(t[i]*(coords[i]+.5) for i in range(a.ndim))
        ans.append(2*np.sum(np.exp(-1j*(base+t[axis]*c))*np.cos(t[axis]*a)))
    return np.array(ans)

def rotation(phi):
    cp = np.cos(phi)
    sp = np.sin(phi)
    return np.stack([np.stack([cp,sp],axis=-1),np.stack([-sp,cp],axis=-1)],axis=-2)

def segment(z,d,p=1.):
    """Transfer of u''+z u=0 in (u,u'/p) coordinates."""
    r = np.sqrt(z+0j)
    arg = r*d
    t = np.sinc(arg/np.pi)*d
    u = np.cos(arg)
    row1 = np.stack([u,p*t],axis=-1)
    row2 = np.stack([-z*t/p,u],axis=-1)
    return np.stack((row1,row2),axis=-2)

def cells(a,c,b,E,W,p=1.):
    """Host k^2=E.  Scatterer strength W multiplying a unit L1 shape."""
    if b == 0.:
        inc = np.array([[1.,0.],[W/p,1.]],complex)
    else:
        inc = segment(E-W/b,b,p)
    r = .5 - .5*b - a
    return segment(E,r-c,p) @ inc @ segment(E,2*a-b,p) @ inc @ segment(E,r+c,p)

def monodromy(mat):
    z = np.eye(2,dtype=mat.dtype)
    for m in mat:
        z = m@z
    return z

C = np.array([[1.,1.],[1j,-1j]])
Ci = np.linalg.inv(C)
J = np.array([[0.,1.],[-1.,0.]])

def lie_xuy(a,c,b,p,order=12):
    """Upper right entries X,U,Y in traveling basis, for real p.
    Compute U by a divided difference, valid even on a resonant periodic grid."""
    n = a.size
    t = 2*pi*np.fft.fftfreq(n)
    chi = cutoff(t)
    q = 2*p
    ph = np.exp(-1j*p)
    f = np.sinc(q*b/(2*pi))
    m = np.sinc(q/(2*pi))
    r = np.exp(1j*q)
    X = 2*ph*(f*np.exp(-1j*q*c)*np.cos(q*a)-m)/(1j*q)
    U = np.zeros(n,dtype=complex)
    U[0] = n*2*ph*(f-m)/(1j*q*(1.-r))
    bad = np.abs(t-q) < 1.e-10
    for j in range(2,order+1):
        g = np.empty_like(U)
        g[~bad] = (q**(j-1)-chi[~bad]*t[~bad]**(j-1))/(np.exp(1j*t[~bad])-r)
        g[bad] = -(j-1)*q**(j-2)/(1j*r)
        U -= 2*ph*f*((-1j)**(j-1))*g*np.fft.fft(moment(c,a,j))/math.factorial(j)
    U = np.fft.ifft(r*U)
    return X,U,pY(a,c,b,p)/p

def off(x):
    z = np.zeros(x.shape+(2,2),complex)
    z[...,0,1] = x
    z[...,1,0] = np.conjugate(x)
    return z

def exp_off(x):
    z = off(x)
    r = np.abs(x)
    return (np.cosh(r)[...,None,None]*np.eye(2)+
            (np.sinh(r)/np.where(r>0,r,1.))[...,None,None]*z)

def conjugated(a,c,b,p,W):
    _,U,_ = lie_xuy(a,c,b,p)
    return (exp_off(-W*np.roll(U,-1)) @ Ci @
            cells(a,c,b,p*p+2*W,W,p) @ C @ exp_off(W*U))

def Bzero(a,c,b):
    return (1.-b+b*b)/3 - 2*a + 4*a*a + 4*c*c

def pY(a,c,b,p):
    """p times Y_12 via the cumulative-square formula, using local polynomials."""
    s = .5+c-a
    u = .5+c+a
    def interval(l,h,v,slope):
        # F(x)=v+slope*(x-l), h=length. Integrate square after Taylor of phase.
        z = -2j*p*h
        b0 = v*v
        b1 = 2*v*slope*h
        b2 = (slope*h)**2
        poly = 0.
        for n in range(18,-1,-1):
            poly = (b0/(n+1)+b1/(n+2)+b2/(n+3))+z*poly/(n+1)
        return np.exp(-2j*p*l)*h*poly
    total = interval(0.,s-b/2,0.,-2.)
    if b:
        total += interval(s-b/2,b,-2*s+b,1./b-2.)
    total += interval(s+b/2,2*a-b,1.-2*s-b,-2.)
    if b:
        total += interval(u-b/2,b,1.-2*u+b,1./b-2.)
    total += interval(u+b/2,1.-u-b/2,2.-2*u-b,-2.)
    return .5j*total

def spec(x,q,nlag=32):
    """Covariance estimate with symmetric lag truncation, circular samples."""
    z = np.asarray(x)-np.mean(x)
    out = np.mean(np.abs(z)**2)
    for l in range(1,nlag+1):
        out += 2*np.real(np.mean(np.conjugate(z)*np.roll(z,l))*np.exp(1j*l*q))
    return out
