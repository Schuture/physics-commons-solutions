"""Sanity checks for two complex resolvent comparisons and the Gaussian sheet limit.
Only finite-dimensional tests and scalar quadratures. No estimate of a threshold T_l."""
import numpy as np
from scipy.special import dawsn,beta
from scipy.integrate import quad
from scipy.stats import norm
from numpy.polynomial.legendre import leggauss
pi=np.pi

def integrated(rng):
    # Test the radial estimates of Sections 31 to 33 with coupled transverse
    # and longitudinal branches and a perturbation of the nominal linewidth.
    for mu in [1,2]:
        E=.015
        m=1.23
        for H in [.17,.057,.011]:
            for delta in [.08,.4,1.]:
                W=E**mu*H
                z=E+1j*delta*W
                p0=np.sqrt(E)*m
                t=np.r_[np.linspace(0.,2*p0,100001),np.geomspace(2*p0,10.,200)]
                A=np.zeros((len(t),2,2),complex)
                A[:,0,0]=t*t-m**2*z
                A[:,1,1]=t*t*.75*(mu-1)-m**2*z
                B=A.copy()
                D=np.array([[1.,.15],[.15,-.76]])
                B-=.05*delta*W*D
                a=np.linalg.inv(A)[:,:,0]
                b=np.linalg.inv(B)[:,:,0]
                eps=np.linalg.norm(.05*D)
                y=np.sqrt(E)*delta*W*np.trapezoid(np.sum(abs(b)**2,axis=1),t)
                e=np.sqrt(E)*np.trapezoid(abs(a[:,0]-b[:,0]),t)
                f=max(np.linalg.norm(b,axis=1)/np.linalg.norm(a,axis=1))
                print(f'mu={mu}, H={H:.3g}, delta={delta:.3g}, integrated squared norm scaled {y:.6f}, integrated error scaled {e:.6g}, max factor {f:.6g}')
                assert y<1.5 and e<2*eps and f<1/(1-eps)
def comparison(rng):
    # The transverse source is held fixed. Test S^a and a reference S_f.
    n=10
    D=np.diag([.4,.4,.4,0.,.7,.8,2.,3.,4.,5.])
    X=np.diag([1.,1.,1.,1.,.5,.3,0.,0.,0.,0.])
    U=rng.normal(size=(n,n))
    K=X@(U.T@U/n+.6*np.eye(n))@X
    z=.4+1.e-10j
    e=np.eye(n)[:,:3]
    Sf=D-(.4+.013j)*np.eye(n)
    base=np.linalg.solve(Sf,e)
    for y in np.geomspace(1.e-7,1.,7):
        S=D-z*np.eye(n)-(.001+1j*y*.013)*K
        Y=np.linalg.solve(S,e)
        test=y*np.linalg.norm(Y)/np.linalg.norm(base)
        resid=np.max(abs(Y-(base+np.linalg.solve(S,(Sf-S)@base))))/np.linalg.norm(Y)
        print(f'y={y:.4g} scaled ratio {test:.5g}, comparison residual {resid:.2g}')
        assert test<3 and resid<1.e-11

def peak():
    def analytic(x,s):
        return np.sqrt(2)/s*dawsn(x/(np.sqrt(2)*s))+1j*np.sqrt(pi/2)/s*np.exp(-x*x/(2*s*s))
    def fourier(x,s,a):
        f=lambda u: np.exp(-a*u-s*s*u*u/2)
        return (quad(lambda u:f(u)*np.sin(x*u),0.,np.inf,epsabs=5.e-13)[0]+
                1j*quad(lambda u:f(u)*np.cos(x*u),0.,np.inf,epsabs=5.e-13)[0])
    for s in [.25,1.,2.]:
        err=max(abs(analytic(x,s)-fourier(x,s,0.)) for x in [0.,s,3*s])
        loss=(-1./fourier(0.,s,0.)).imag
        print(f'Gaussian scale {s:.3g}, integral residual {err:.3g}, inverse loss {loss:.7f}')
        assert err<1.e-10 and abs(loss/np.sqrt(2/pi)-s)<1.e-11
    # Product characteristic functions of the actual U_l distribution, not a
    # Gaussian fitting procedure. Include all l through 100 L and account for
    # residual variance in the normalization analytically.
    from scipy.special import zeta
    q,w=leggauss(74)
    w=w*(1-q*q)**80/beta(.5,81)
    w/=np.sum(w)
    for L in [3,6,18,36,80,200,500]:
        n=np.arange(L+2,100*L+1,dtype=float)
        h=np.sqrt(zeta(4,L+2)/163)/16.
        p=(1./(16*n**2*h))
        powers=[]
        for t in [.3,1.,2.,3.]:
            v=np.prod(np.cos(np.outer(t*p,q))@w)
            powers.append(v)
        err=max(abs(np.array(powers)-np.exp(-.5*np.array([.3,1.,2.,3.])**2)))
        print(f'L={L}, H_L={h:.9g}, characteristic values',np.round(powers,7),'max diff',round(err,9))
        assert err<.02/np.sqrt(L)
def spatial():
    # Scaled plane response with m^2=1.2, D_*=.9 and the CLT argument.
    r=1.2
    d=.9
    t=.9
    v,w=leggauss(256)
    v=8.*v
    w=w*8*norm.pdf(v)
    for mu in [1,2]:
        for H in [.04,.015,.004,.001]:
            E=.01
            W=H*E**mu
            P=np.sqrt(E*r)
            y=2*P*t/W
            delta=.1
            a=r*E+W*(v*d+1j*r*delta)
            q=np.sqrt(a)
            out=np.sum(w*P/q*np.exp(1j*(q-P)*y))
            target=np.exp(-r*delta*t-(t*d)**2/2.)
            err=abs(out-target)
            print(f'mu={mu}, H={H}, normalized residue {out:.9g}, limit {target:.8f}, error {err:.3g}')
            assert err<2*W/E
if __name__=='__main__':
    rng=np.random.default_rng(332941)
    comparison(rng)
    integrated(rng)
    peak()
    spatial()
    print('Gaussian limit checks passed')
