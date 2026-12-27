"""Numerical stress tests for the two-ended inverse.

All inputs are generated here. The proofs do not rely on floating point.
Run with python3 test_inversion.py. The two rows of a table stand for
two fields on a coordinate section, possibly separated by a forbidden gap.
"""
import numpy as np
import math

def stress():
    rng = np.random.default_rng(663145)
    b, lam = 0.13, 1.5
    def nu(x, dist):
        return np.max(np.abs(x)) + b*abs(x[1]-x[0])/dist

    maxerr, maxfrac, maxw, maxf, maxlip = 0., 0., 0., 0., 0.
    crosses = tested = 0
    for k in range(3200):
        l,r = rng.integers(1,6,size=2)
        core = int(rng.integers(2,7))
        n = core+l+r
        m = b*np.exp(-lam*n)
        dist = math.exp(rng.uniform(-6,4))
        # All four possible sizes of support increment, including the
        # interaction that reaches both ends.
        scale = 10**rng.uniform(-7,0)
        z = rng.uniform(-2,2,size=4)
        x = rng.uniform(-1,1,size=4)
        tab = np.column_stack([z,z+x*dist])
        tab[1:] *= b*scale/25
        # Force denominators of both signs and of very different sizes.
        if k%4==0:
            tab[0,0] = 1.05*m*(-1 if k%8 else 1)
        if k%4==1: tab[0,1] = -tab[0,0]
        a,L,R,H = tab
        A,B,C,D = a,a+L,a+R,a+L+R+H
        vals = np.array([A,B,C,D])
        if np.min(np.abs(vals)) < m: continue
        if np.max(np.abs(vals[:,1]-vals[:,0])) > 2*dist: continue
        crosses += int(np.min(vals[:,0]*vals[:,1]) < 0)
        tested += 1
        p,q,t,u = (1/v for v in vals)
        lhs = u-t-q+p
        rhs = -u*t*H + (u*q*t*(R+H)+q*t*p*R)*L
        err = np.max(np.abs(lhs-rhs)) / (1+np.max(np.abs(1/vals))+
              np.max(np.abs(u*t*H))+np.max(np.abs(u*q*t*(R+H)*L))+
              np.max(np.abs(q*t*p*R*L)))
        maxerr = max(err,maxerr)
        im = max(nu(v,dist) for v in 1/vals)
        maxlip = max(maxlip, im/(3/b*math.exp(2*lam*n)))
        # The scalar product rule and the simple Lipschitz estimate.
        ll,rr,hh = (nu(v,dist) for v in tab[1:])
        bound=im**2*hh + im**3*(2*rr+hh)*ll
        maxfrac=max(maxfrac,nu(lhs,dist)/bound)
        maxf=max(maxf,nu(q-p,dist)/(im**2*ll))
        mu=10.5
        w = ll*math.exp(mu*l)+rr*math.exp(mu*r)+hh*math.exp(mu*(l+r))
        boundw=im**2*w+3*im**3*w*w
        maxw=max(maxw,nu(lhs,dist)*math.exp(mu*(l+r))/boundw)
    assert tested>1500 and crosses>150
    # Direct subtraction may lose a few digits when increments are tiny.
    assert maxerr<1.e-8 and maxfrac<1.002 and maxw<1.002
    assert maxlip<=1 and maxf<1.002
    print("mixed difference tests",tested,"including sign crossings",crosses)
    print("max normalized identity residual %.4g" % maxerr)
    print("max ratio to bound for inverse, single difference, mixed difference, weighted mixed")
    print("%.7g %.7g %.7g %.7g" % (maxlip,maxf,maxfrac,maxw))

def rectangle():
    rng = np.random.default_rng(663130)
    # E contains one nonzero diagonal interaction for each interval.
    # We pretend all of these hit the flip at the central site.
    for n in range(3,11):
        for site in range(n):
            coeff = rng.uniform(-1.,1.,size=(site+1,n-site))
            w = 1.4
            i,j=np.indices(coeff.shape)
            coeff*=np.exp(-w*(i+j))*0.01
            full=np.sum(np.abs(coeff)*np.exp(w*(i+j)))
            for bare in [1.,-1.3,0.0009]:
                gap=bare+np.cumsum(np.cumsum(coeff,axis=0),axis=1)
                inv=1./gap
                terms=np.diff(np.diff(inv,axis=1,prepend=0.),axis=0,prepend=0.)
                np.testing.assert_allclose(np.sum(terms),inv[-1,-1],rtol=1.e-9)
                for l in range(site+1):
                    for r in range(n-site):
                        if not l+r: continue
                        sup=np.max(np.abs(inv[:l+1,:r+1]))
                        bound=(sup**2*full+3*sup**3*full**2)*math.exp(-w*(l+r))
                        assert abs(terms[l,r]) <= bound+1.e-10
    print("two-sided telescoping on intervals of 3 through 10 sites passed")

if __name__=='__main__':
    stress()
    rectangle()
