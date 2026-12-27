"""Small tests for negative tilt, angle memory and joint limits in Section 69.
The finite-memory example is the same as in check_pressure.py. These are
checks of the inequalities and signs, without any infinite-volume inference."""
import numpy as np
from check_pressure import theta,d,e,S,pressure,J
from check_coherent import rho,coefficients,response
from scipy.integrate import quad_vec

def power_moments():
    # Angular integral and recurrence for sech powers. Midpoint angles avoid
    # the maxima of the angular density. The cubature is for mild condition
    # numbers only.
    t=(np.arange(32768)+.5)*np.pi/32768
    for x in [0.,.13,.53,1.06,2.1]:
        y=.5*np.log(np.exp(2*x)*np.cos(t)**2+np.exp(-2*x)*np.sin(t)**2)
        def integrand(u):
            Y=np.mean(np.exp(-y)*np.cos(u*y))
            j=np.arange(1.,6.)
            return 2*rho(u)*Y*np.cumprod(np.r_[1.,((2*j-1)**2+u*u)/(4*j*j)])
        ref=np.cosh(x)**(-2*np.arange(1.,7.))
        err=np.max(abs(quad_vec(integrand,0.,53.,epsabs=1e-11,epsrel=1e-11)[0]-ref))
        print('x, max 6-moment quadrature error',x,err)
        assert err<2.e-10
    for L,D,phi,mu in [(0.,0.,.647,2.17),(.7,.3,1.61,1.3),(5.,10.,0.,1.4)]:
        def integrand(u):
            a=abs(coefficients(u,mu,1024)[:96])**2
            j=np.arange(1,len(a))
            b=a[0]+2*a[1:]@(np.exp(-2*j*j*(L+D))*np.cos(2*j*phi))
            h=np.arange(1.,5.)
            return (2*rho(u)*np.exp(-.5*(1+u*u)*L)*b*
                    np.cumprod(np.r_[1.,((2*h-1)**2+u*u)/(4*h*h)]))
        arr=quad_vec(integrand,0.,46.,epsabs=1e-12)[0]
        print('L, D, phi, mu, powers',L,D,phi,mu,arr)
        assert np.all(np.diff(arr)<0.) and np.all(np.diff(np.log(arr),n=2)>=-1.e-10)
        if not L:
            p=(1+.25*(mu-1/mu)**2*np.sin(phi)**2)**-1
            assert max(abs(arr-p**np.arange(1.,6.)))<1.e-10

def direction_test():
    rng=np.random.default_rng(29416972)
    # A pair of slightly different projective paths, with initial difference.
    # Test the endpoint Wronskian estimate for independently chosen increments.
    errors=[]
    for j in range(120):
        n=int(rng.integers(5,151))
        b=.14
        t=rng.random()*np.pi
        tp=t+.2
        u=np.array([np.cos(t),np.sin(t)])
        v=np.array([np.cos(tp),np.sin(tp)])
        ang=abs(np.linalg.det([u,v]))
        z=ang
        for l in range(n):
            A=np.array([[np.cos(theta),np.sin(theta)],[-np.sin(theta),np.cos(theta)]])
            M=A@np.array([[1.,0.],[b*rng.normal(),1.]])
            P=M@np.array([[1.,0.],[.001*rng.normal(),1.]])
            a=M@u
            q=P@v
            k=np.linalg.norm(a)*np.linalg.norm(q)
            z=(z+np.linalg.norm(M)*np.linalg.norm(P-M))/k
            u=a/np.linalg.norm(a)
            v=q/np.linalg.norm(q)
            ang=abs(np.linalg.det([u,v]))
            assert ang<=z+1.e-12
        errors.append(ang/z)
    print('angle upper estimate ratios min,max',min(errors),max(errors))
    # Check one inequality for a diluted independent interval enlargement
    r=.07/(1+np.arange(500)/4.)**3
    C=3.5
    print('extra label multiplier, exp bound',np.prod(1+(C-1)*r),np.exp((C-1)*r.sum()))
    assert np.prod(1+(C-1)*r)<=np.exp((C-1)*r.sum())
    for s in [-2.,-1.,.25,.85]:
        a=pressure(45,.01,s)
        target=(s-.5*s*s)*S/2.
        print('s, pressure/eps^2, quadratic prediction',s,a,target)
        assert abs(a-target)<.003
        rr=[J(s,x)*np.exp(s*x) for x in [0.,1.,5.,23.]]
        assert .45<=min(rr)<=max(rr)<=10.
    for x in [.08,.55,1.,1.5,3.]:
        opt=x-1.
        def phi(t):return t+.5*t*t if t>=-1. else -.5
        res=opt*x-phi(opt)
        print('x, optimizer and rate',x,opt,res)
        assert abs(res-.5*(x-1)**2)<.000001
        assert max([t*x-phi(t) for t in np.linspace(-5,5,1501)])<=res+1.e-10

if __name__=="__main__":
    direction_test()
    power_moments()
    print("all small checks passed")
