"""Cubic family of pairs. Numerical tests for the dilute expressions."""
import itertools
import numpy as np
from scipy.special import gamma
from scipy.interpolate import CubicSpline
from multipole import surface,volume,couple
from stealth import cutoff, lattice
from numba import njit
pi=np.pi

def clusters(d):
    """Signed-permutation orbits of the two seeds in (19.1)."""
    uv=[]
    for i in range(2):
        u0=np.arange(1,d+1)+d*i
        v0=np.arange(d)<=i
        for p in itertools.permutations(range(d)):
            for s in itertools.product([-1,1],repeat=d):
                uv.append((np.array(s)*u0[list(p)],np.array(s)*v0[list(p)]))
    return np.array(uv).transpose(1,0,2)

def closed_form(d,lam):
    u,v=clusters(d)
    n=len(v)
    s_d=d*volume(d,1.)
    radii=2*np.linalg.norm(v,axis=1)
    if d==2:
        vx=(1.-2*np.log(2.)**2)*n/(2*pi)**2
    else:
        vx=(.5-np.log(2.)**2)*np.sum(radii**-2)/(4*pi)**2
    alpha=lam/(1.+lam/d)
    var=((1.-2.**(1-2*d))/(2*d-1)-((1-2.**(1-d))/(d-1))**2)
    vy=(d-1)*(alpha**2/s_d)**2*var*np.sum(radii**(-2*d))
    return vx,vy

def newton(t,d):
    if d==2:return -np.log(t)/(2*pi)
    return 1./(4*pi*t)

def radial_pair(d,r,lam,L,g):
    """Free electrostatic pair solved by regular-solid-harmonic matching.
    Coordinates divided by a, r=actual radius/a, centers on first axis.
    Return axial and one transverse entry of the susceptibility correction
    (divide by 2 f^2 a^-d, subtract the isolated-sphere constants)."""
    x,P,q,D=surface(d,r,0.,lam,L,g)
    f=volume(d,r)
    alpha=lam/(1.+lam/d)
    c=np.sum(P,axis=1)
    def solve(t):
        y=x[:,None,:]-x[None,:,:]
        y[:,:,0]+=t
        G=newton(np.linalg.norm(y,axis=2),d)
        K=couple(P,G,D)
        H=couple(P,G.T,D)
        B=np.block([[np.eye(len(q)),-K*q[None,:]],[-H*q[None,:],np.eye(len(q))]])
        inc=np.linalg.solve(B,np.vstack((c,c))).reshape(2,-1,d)
        radial=(1.+q[:,None])*inc.sum(axis=0)
        fac=lam*f*d/((2*pi if d==2 else 4*pi)*(1.+lam))
        z=fac*(c.conj().T@radial)
        assert np.max(abs(z.imag))<2.e-10*f
        assert np.max(abs(z-np.diag(np.diag(z))))<2.e-9*f
        return (np.diag(z.real)[:2]-2*alpha*f)/(2*f*f)
    return solve

def interpolator(d,a,lam,L=5,g=9):
    rho=a**(.5/d)
    solve=radial_pair(d,rho,lam,L,g)
    knots=np.geomspace(2.,4.*np.sqrt(2.),49)
    return CubicSpline(knots,np.stack([solve(t) for t in knots]))

def row_map(coords,v,n):
    """Coordinates of the point as (transverse labels, integer step along v)."""
    k=np.flatnonzero(v)[0]
    h=v[k]*coords[k] % n
    m=np.zeros_like(h)
    for j in range(len(v)):
        if j!=k:
            m=n*m+((coords[j]-v[j]*h)%n)
    return n*m+h

def lines(s,a):
    """s in [1,2], array of rows of independent labels."""
    n=s.shape[-1]
    w=-2j*pi*np.fft.rfftfreq(n)
    chi=cutoff(w.imag)
    A=a*s
    c=np.zeros_like(A)
    for _ in range(9):
        # At a<=0.001 a 7th degree Taylor expansion leaves <1.e-20 per unscaled position.
        z=np.zeros((len(s),n//2+1),complex)
        for j in range(7,1,-1):
            y=.5*((c+A)**j+(c-A)**j)
            z=(z+np.fft.rfft(y,axis=1)/float(facts[j]))*w
        b=np.fft.irfft(-chi*z,n=n,axis=1)
        e=np.max(abs(c-b))
        c=b
        if e<5.e-23:break
    if e>5.e-21:raise ValueError(e)
    return c

facts=[1,1,2,6,24,120,720,5040]

@njit(cache=False)
def scalar_cell(u,v,s,c,a):
    """All same-cube Coulomb pairs except the two members of each selected pair,
    omitting the additive constants for collapsed pairs. Return the contribution
    normalized by 2 f^2 a^(2-d). For d=2 constants also remove log(a).
    """
    n,d=u.shape
    res=np.zeros(len(s))
    t=1./np.sqrt(a)
    for i in range(n):
        for j in range(i):
            h=(u[i,0]-u[j,0])*t
            k=(u[i,1]-u[j,1])*t
            z=(u[i,d-1]-u[j,d-1])*t if d==3 else 0.
            base=h*h+k*k+z*z
            for l in range(len(s)):
                x=c[l,i]
                y=c[l,j]
                p=s[l,i]
                q=s[l,j]
                val=0.
                for aa in [-1,1]:
                    for bb in [-1,1]:
                        xx=x+aa*p
                        yy=y+bb*q
                        r=h+xx*v[i,0]-yy*v[j,0]
                        o=k+xx*v[i,1]-yy*v[j,1]
                        if d==2:
                            val-=np.log((r*r+o*o)/base)
                        else:
                            w=z+xx*v[i,2]-yy*v[j,2]
                            val+=1./np.sqrt(r*r+o*o+w*w)-1./np.sqrt(base)
                res[l]+=val
    return res/(4*np.pi)

def checks():
    rng=np.random.default_rng(294111)
    lam=7.
    for d in (2,3):
        u,v=clusters(d)
        print('d, families, normalized scalar variance and Maxwell coefficient',d,len(u),*closed_form(d,lam))
        s_d=d*volume(d,1.)
        alpha=lam/(1.+lam/d)
        axes=np.array([d-1.,-1.])
        for a in (.001,.0001,.00001,.000001):
            f=volume(d,a**(.5/d))
            f1=radial_pair(d,a**(.5/d),lam,5,9)
            val=f1(2.)
            diff=val-alpha**2*axes/(s_d*2**d)
            der=(f1(2.0002)-f1(1.9998))/.0004
            der0=-d*alpha**2*axes/(s_d*2**(d+1))
            print('  a, normalized total pair, error / sqrt(a), d_t error / sqrt(a)',
                a,val,diff/np.sqrt(a),(der-der0)/np.sqrt(a))
            assert max(abs(diff))<np.sqrt(a)
            assert max(abs(der-der0))<2*np.sqrt(a)
        a=1.e-5
        fn=interpolator(d,a,lam)
        exact=radial_pair(d,a**(.5/d),lam,8,12)
        err=max(np.max(abs(fn(x)-exact(x))) for x in [2.013,2.36,3.19,4.26,5.621])
        print('  interpolation and angular truncation error (selected points)',err)
        assert err<1.e-6
        data=rng.uniform(1.,2.,(3,64))
        z=lines(data,a)
        err=max(np.max(abs(z[i]-lattice(data[i]*a,order=11,tol=1.e-19))) for i in range(3))
        print('  center vs scalar solver',err)
        assert err<1.e-19
        labels=rng.uniform(1.,2.,(30,len(u)))
        ct=rng.uniform(-1.,1.,labels.shape)
        for a in [1.e-3,1.e-4,1.e-5]:
            rem=scalar_cell(u,v,labels,ct*a,a)
            print('  max interfamily residual / a^((d-1)/2)',np.max(abs(rem))/a**((d-1)/2))
            assert np.max(abs(rem))<a**((d-1)/2)
    print('Dilute coefficient checks passed.')
if __name__=='__main__':checks()
