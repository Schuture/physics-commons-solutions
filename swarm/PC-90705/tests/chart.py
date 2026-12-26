"""Microscopic current algebra, log coordinate and endpoint energy. Numerical only."""
import numpy as np
from numpy import pi
from scipy.special import expit
from scipy.integrate import simpson
from local_fields import omega

def current():
    worst=0.
    for n in range(2,20):
        for a in range(3):
            for b in range(3):
                acc=0.
                for p in range(1,n):
                    q=n-p
                    d=sum(omega(((b,q),(b,p),(a,-r),(a,r-n))) for r in range(1,n))
                    worst=max(worst,abs(d-p*q/2))
                    acc+=d
                worst=max(worst,abs(acc-n*(n*n-1)/12))
    print("Current pair and vacuum norm, largest error",worst)
    assert worst<1.e-11

def tchart(e):
    # I=(0,1/2), t=log tan(pi*x), w=sin(2*pi*x)/(2*pi)
    L=1<<15
    grid=np.arange(L)/L
    i=grid[1:L//2]
    t=np.log(np.tan(pi*i))
    # Gaussian tests, fast cutoff on t corresponds to smooth vanishing at the ends
    f=lambda t: np.exp(-1.6*(t-.31)**2+.2j*t)
    g=lambda t: np.exp(-1.1*(t+.47)**2+.74j*t)
    gg=lambda t: (-2.2*(t+.47)+.74j)*g(t)
    def current_test(fn):
        a=np.zeros(L,dtype=complex)
        a[1:L//2]=fn(t)
        k=np.arange(1,L//2)
        return np.sqrt(k/2)*np.fft.fft(a)[-e*k]/L
    c=current_test(f)
    d=current_test(g)
    h=current_test(gg)
    gram=np.vdot(c,d)
    modular=np.vdot(c,(-e*2j*pi)*h)
    def ft(k,s,freq,mid):
        return np.sqrt(pi/s)*np.exp(-(k+freq)**2/(4*s)+1j*mid*(k+freq))
    k=np.arange(-12000,12000)*.003+.0015
    a=ft(k,1.6,.2,.31)
    b=ft(k,1.1,.74,-.47)
    # spectral density for each handedness
    weight=e*k/(-np.expm1(-2*pi*e*k))/(8*pi**2)
    ref=(.003*weight*a.conj()*b).sum()
    rmod=(.003*weight*a.conj()*b*(-2*pi*e*k)).sum()
    z=max(abs(ref-gram),abs(rmod-modular))
    print("Handedness %2d.  Gram = %.7f%+.7fi   error %.3g"%(e,gram.real,gram.imag,z))
    assert z<1.e-10
    # Check commutator sign by computing via stress modes with support extension sin(2pi x)/(2pi)
    a0=np.zeros(L,dtype=complex)
    a0[1:L//2]=g(t)
    coef=np.fft.fft(a0)/L
    m=np.arange(1,240)
    ans=0
    for l in [-1,1]:
        a=-e*m-l
        w=l/(4j*pi)
        ans+=4*pi*pi*e*a*coef[a]*w
    assert np.max(abs(np.sqrt(m/2)*ans+e*2j*pi*h[:len(m)]))<1.e-8

def rhat(t):
    # e_1''(x)=delta_0-3 on [0,1/2], +1 on [1/2,1].
    return .5*np.sinc(.5*t)*(-3*np.exp(-.5j*pi*t)+np.exp(-1.5j*pi*t))

def octave():
    # A constant-density logarithmic grid. Truncation error is only numerical.
    y=np.linspace(-16,44,200001)
    x=np.exp(y)
    r=rhat(x)
    u=rhat(x/2)-r
    cov=[]
    for m in range(28):
        w=rhat(x*2.**(-m-1))-rhat(x*2.**(-m))
        cov.append(simpson((w.conj()*u).real,x=y)/6)
    ca=cov[0]+2*sum(cov[1:])
    print("Endpoint dyadic variance increments",*(f"{a:.8g}" for a in cov[:6]))
    print("Summed %.9f  prediction %.9f"%(ca,np.log(2)/6))
    assert abs(ca-np.log(2)/6)<3.e-6
    for m in [1,2,4,8,12,16,24]:
        tot=simpson(abs(rhat(x/2**m)-r)**2,x=y)/6
        from_cov=m*cov[0]+2*sum((m-i)*cov[i] for i in range(1,m))
        assert abs(tot-from_cov)<3.e-5
        print("Steps %2d  computed %.8f   remainder %.8f"%(m,tot,tot-m*np.log(2)/6))

def chart_limit():
    # Circle with period B, interval lengths in [1/4,1]. Compare the first octave
    # with its real-line value. Transform normalized variables on the unit circle.
    n=1<<15
    y=np.linspace(-18,30,80001)
    x=np.exp(y)
    target=simpson(abs(rhat(x/2)-rhat(x))**2,x=y)/6
    errs=[]
    for B in (4,8,16,32,64):
        grid=np.arange(n*B)/n
        def w(a,b):
            return np.where((a<=grid)&(grid<=b),np.sin(pi*(grid-a)/B)*np.sin(pi*(b-grid)/B)/
                            (pi*np.sin(pi*(b-a)/B)),0.)
        g=.5*(w(0,1.)-w(.5,1.)-w(0,.25)+w(.25,.5))
        k=np.arange(2,len(grid)//2)
        # cap frequencies to avoid roundoff in very small Fourier coefficients
        k=k[:B*2500]
        s=(4*pi*pi)**2*np.sum(k*(k*k-1)*abs(np.fft.rfft(g)[k]/len(grid))**2)/6
        errs.append(abs(s-target))
        print("Circle B=%2d    octave norm^2 %.8f   line %.8f"%(B,s,target))
    assert errs[-1]<5.e-5

if __name__=="__main__":
    current()
    tchart(1)
    tchart(-1)
    octave()
    chart_limit()
    print("PASS")

