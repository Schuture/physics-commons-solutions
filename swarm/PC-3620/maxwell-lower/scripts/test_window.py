"""Test the complex Riccati resolvent, Poisson windows of squared momentum,
and constants in POLARIZATION.md. Unscaled two-gap dynamics plus a small-
amplitude Fourier example to stay in the half-plane of contraction.
"""
import numpy as np
from test_polarization import periodic,solve_ivp,leggauss
def inequalities():
    # Window and arc estimates
    assert .16/(4*np.pi)>.012
    assert .012/.351>.034
    assert .5*.04*.159*.034>1.e-4
    assert 2*.019*.08*.03*1.e-4/.11>8.e-8
    assert 8/np.pi*2*100*2<1100
    assert 100*np.sqrt(2.e-80*80*np.log(10))<2.e-37
    assert 1100*2.e-37/(6.e-7)**4<2.e-9
    assert (9/16-1/4)/np.pi<.1
    assert .1*6/.07**4<3.e4
    assert 3*.1*2.e-9+3.e4*(3.e-6)**3*1100<3.e-9
    assert (8/np.pi)*.5*8.e-8-3.e-9>8.e-8
    assert 1.e6*np.sqrt(2.e-80)*(80*np.log(10))**3<1.e-26
    assert 101*np.sqrt(3)*1.e-10/(80*np.log(10))**.5<1.e-5
    assert (20/(1.e-4-1.e-5))**2<1.e11
    print("arc lower bound",2*.019*.08*.03*1.e-4/.11,
          "Fourier power lower after errors",(8/np.pi)*.5*8.e-8-3.e-9)
    h=3.e-6
    p=np.linspace(.25,.5625,21)
    root=np.sqrt(-p-1j*h)/2
    print("smallest real part in the window",min(root.real))
    assert min(root.real)>6.e-7
    def single(g2,h):
        return (np.arctan((9/16-g2)/h)-np.arctan((1/4-g2)/h))/np.pi
    def mask(g2):return 2*single(g2,h)-single(g2,2*h)
    v=np.linspace(-3,3,1001)*h
    terms=2*h/(v*v+h**2)-2*h/(v*v+4*h**2)
    assert np.max(abs(terms/(6*h**3/((v*v+h*h)*(v*v+4*h*h)))-1))<1.e-14
    assert min(mask(np.linspace(.32,.48,91)))>.5
    assert max(mask(np.r_[np.linspace(0.,.16,200),np.linspace(.64,4.,125)]))<3.e4*h**3
    print("min inner weight",min(mask(np.linspace(.32,.48,91))),
            "outside weights",mask(.16),mask(.64))
def trace():
    F,L=periodic()
    n=4096
    x=L*np.arange(n)/n
    a=np.arange(F.N)
    phi=np.array([.29,.73])
    sol=solve_ivp(lambda t,y:F.velocity(y),[0,L],phi,t_eval=x,method="DOP853",
                  rtol=1.e-12,atol=3.e-14,max_step=.12)
    traj=sol.y.T
    W=np.array([F.V(p) for p in traj])
    gf=np.fft.fftfreq(n,L/n)*2*np.pi
    wf=np.fft.fft(W)/n
    wts,weights=leggauss(128)
    t=(wts+1)*np.pi/2
    k2=F.m[:,None]+F.r[:,None]*np.cos(t)
    dk=np.pi/2*F.r[:,None]*np.sin(t)*weights/(2*np.sqrt(k2))
    v=np.array([F.v(i,t) for i in a])
    def norm2(U):return np.sqrt(np.mean(abs(U)**2))
    for s in [2+.4j,1.3-.9j,2j+3]:
        # For these values the finite-gap formula has a continuous square root with
        # the indicated large-s asymptotic.
        rho=s*np.sqrt(np.prod((1+F.a/s**2)*(1+F.b/s**2)))
        Fm=np.array([F.fw(p,-s*s) for p in traj])
        b=Fm[:,1]+rho*(-s*s)**F.N/Fm[:,0]-s
        full=4/np.pi*np.sum(dk*v*k2/(k2+s*s))
        es=abs(np.mean(b*b)-full)
        free=np.sum(abs(wf)**2/(gf**2+4*s*s))
        bound=max(abs(W))*norm2(W)**2/s.real**4
        print("s",s,"trace error",es,"Riccati comparison / bound",abs(free-full)/bound)
        assert es<1.e-9 and abs(free-full)<bound
    # Independent periodic fixed point iteration on a smaller potential.
    W*=.001
    wf=np.fft.fft(W)/n
    h=.23
    p,w=leggauss(40)
    p=1/4+(1+p)*(.5625-.25)/2
    w*=.5*(.5625-.25)
    def mask(g2):
        return (np.arctan((9/16-g2)/h)-np.arctan((1/4-g2)/h))/np.pi
    weight=np.sum(abs(wf)**2*mask(gf**2))
    freeintegral=actual=worst=0.
    for z,dz in zip(p,w):
        s=np.sqrt(-z-1j*h)/2
        assert max(abs(W))<s.real**2
        def Lf(W):
            return np.fft.ifft(np.fft.fft(W)/(1j*gf+2*s))
        U=Lf(W)
        Y=U
        for i in range(20):
            Y=Lf(W-Y*Y)
        correction=max(abs(W))*norm2(W)**2/s.real**4
        assert max(abs(Y))<=max(abs(W))/s.real
        assert norm2(Y)<=norm2(W)/s.real
        dev=abs(np.mean(U*U-Y*Y))
        assert dev<correction
        worst=max(worst,dev/correction)
        freeintegral+=dz/np.pi*np.mean(U*U).imag
        actual+=dz/np.pi*np.mean(Y*Y).imag
    print("test window",h,"mask error",abs(weight-freeintegral),"corrected error",abs(actual-weight),
          "largest ratio",worst)
    assert abs(weight-freeintegral)<1e-15
if __name__=="__main__":
    inequalities()
    trace()

