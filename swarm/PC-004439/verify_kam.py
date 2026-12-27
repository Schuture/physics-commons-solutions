#!/usr/bin/env python3
"""Small numerical stress checks for the finite-box proof. No proof by numerics.
Usage: python3 verify_kam.py. No downloads or external inputs."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import math
import sys
import itertools
import numpy as np
import scipy
from scipy.linalg import expm, schur
from math import pi

SEED = 44390663
rng = np.random.default_rng(SEED)


def inverse_jet(x, eta):
    """Values and first three real derivatives of f_eta."""
    x = np.asarray(x)
    y = np.exp(1j*x)
    a = -np.expm1(1j*x)
    da, dda, ddda = -1j*y, y, 1j*y
    t = (2*np.sin(x/2)/eta)**2
    dt = 2*np.sin(x)/eta**2
    ddt = 2*np.cos(x)/eta**2
    dddt = -dt
    z = np.maximum(t, 1.)
    u = np.maximum(0., 1.-t)
    p = np.where(t>=1.,1/z,1+u+u**2+u**3)
    p1 = np.where(t>=1.,-1/z**2,-1-2*u-3*u**2)
    p2 = np.where(t>=1.,2/z**3,2+6*u)
    p3 = np.where(t>=1.,-6/z**4,-6.)
    dp = p1*dt
    ddp = p2*dt**2+p1*ddt
    dddp = p3*dt**3+3*p2*dt*ddt+p1*dddt
    return np.asarray([a*p, da*p+a*dp, dda*p+2*da*dp+a*ddp,
                       ddda*p+3*dda*dp+3*da*ddp+a*dddp])/eta**2


def check_inverse():
    worst = np.zeros(4)
    inv_err, conj_err = 0., 0.
    for eta in (1., .5, .01, .001, .00001):
        x = np.r_[np.linspace(-3*eta, 3*eta, 12001),
                  np.linspace(-2*pi, 2*pi, 8193)]
        j = inverse_jet(x, eta)
        worst = np.maximum(worst, (np.abs(j).max(axis=1)
                                   *eta**np.arange(1,5)))
        q = -np.expm1(-1j*x)
        sel = np.abs(q) >= 1.000001*eta
        inv_err = max(inv_err, np.max(np.abs(q[sel]*j[0,sel]-1.)))
        conj_err = max(conj_err, np.max(np.abs(j[0]-inverse_jet(-x,eta)[0].conj())))
    print("max eta^(p+1) |f^(p)|,", np.round(worst,4),
          " inverse, conjugation errors %.2g %.2g" % (inv_err,conj_err))
    assert np.all(worst < 1000.) and inv_err < 1.e-10 and conj_err < 1.e-10


def check_differences():
    # Four corner values d00=x, d10=x+l, d01=x+r, d11=x+l+r+m.
    # Each jet is the value and one partial derivative, norm |u|+|u'|.
    n = 100000
    def star(u):
        return np.abs(u).sum(axis=0)
    def f(d, eta):
        j = inverse_jet(d[0], eta)
        return np.array([j[0],j[1]*d[1]])
    def sample():
        return rng.uniform(-1,1,(2,n))*10**rng.uniform(-3,-1,n)
    l,r,m = sample(),sample(),sample()
    m[:,::2] = 0
    eta = 10**rng.uniform(-2,0,n)
    x = rng.uniform(-2,2,(2,n))
    x[0] *= eta
    z = f(x,eta)
    zl,zr = f(x+l,eta),f(x+r,eta)
    zm = f(x+l+r+m,eta)
    one = np.max(eta**3*star(zl-z)/star(l))
    both = np.max(eta**4*star(zm-zl-zr+z)/(star(m)+star(l)*star(r)))
    print("scaled one-side and mixed ratios %.4g %.4g" % (one,both))
    assert one < 1.e5 and both < 1.e5
    # Explicit interval decomposition, summing terms meeting a fixed flip.
    # Left and right excesses are independent nonnegative indices a,b.
    k = .7
    a,b = np.indices((4,5))
    wt = np.exp(k*(a+b))
    cost = rng.uniform(.001,.01,(4,5))/wt
    width = 2
    W = rng.uniform(-.5,.5,(width,4,5))*cost[None,:,:]
    d = W.cumsum(axis=1).cumsum(axis=2)
    d[0] += .39
    d[1] += 2.
    eta = .4
    values = f(d,eta)
    pieces = np.diff(np.diff(values,axis=1,prepend=0.),axis=2,prepend=0.)
    err = star(pieces.sum(axis=(1,2))-values[:,-1,-1])
    assert err < 1.e-12
    L,R = cost.sum(axis=1),cost.sum(axis=0)
    major = cost+L[:,None]*R[None,:]
    major[0,:] += R
    major[:,0] += L
    major[0,0] += 1.
    Wt = np.sum(wt*cost)
    ratio = np.max(eta**4*star(pieces)/major)
    print("telescoping error %.2g, weighted ratio %.4g, cost sum %.4g" %
          (err,ratio,Wt))
    assert ratio < 1.e5
    assert np.sum(wt*major) <= 1.+3*Wt+Wt*Wt+1.e-12


def configs(n):
    return 1.-2.*((np.arange(2**n)[:,None] >> np.arange(n-1,-1,-1))&1)


def spin_basis(n):
    x = []
    for j in range(n):
        x.append(np.eye(2**n)[np.arange(2**n) ^ (1 << (n-1-j))])
    return np.array(x), configs(n)


def herm_log(u):
    t,q = schur(u,output='complex')
    a = (q*(-np.angle(t.diagonal())))@q.T.conj()
    return (a+a.T.conj())/2


def log_step(a,v):
    d = np.diag(np.diag(v))
    u = expm(1j*a)@expm(-1j*v)@expm(-1j*(a-v+d))@expm(1j*d)
    return herm_log(u)


def op(x):
    return np.linalg.norm(x,2)


def test_boxes():
    # Transversality including an oscillatory diagonal correction.  Every
    # configuration and nonempty flip for a 5-spin box, with one frequency.
    n = 5
    X,s = spin_basis(n)
    h = rng.uniform(-pi,pi,n)
    J = rng.uniform(-1.,1.,n-1)
    grid = np.linspace(-pi,pi,4097,endpoint=False)
    h[2] = 0
    d0 = s@h+(s[:,:-1]*s[:,1:])@J
    d0 = d0[:,None]+s[:,2,None]*grid
    W = (s[:,1]*s[:,2]*s[:,3])[:,None]*.04*np.sin(grid)
    d = d0 + W
    m = 1.e3
    rate = 0.
    eta = .025
    for i,j in itertools.combinations(range(len(s)),2):
        if s[i,2] == s[j,2]:
            continue
        dd = d[i]-d[j]
        m = min(m,np.min(np.abs(np.diff(dd)/(grid[1]-grid[0]))))
        rate = max(rate,np.mean(np.abs(np.expm1(1j*dd))<=2*eta))
    print("smallest discrete gap slope %.4f, largest bad fraction %.5f (eta=%.3f)"
          % (m,rate,eta))
    assert m >= 1 and rate < 3*eta
    # Tail outside a collar. Every interval carrying diagonal Pauli products
    # with coefficient exp(-k |J|)*u_J, sum |u_J|<=.1.
    worst = 0.
    n,k = 7,.8
    s = configs(n)
    u = rng.uniform(-.003,.003,(n,n))
    w = np.abs(np.triu(u)).sum()
    for i in range(n):
        for r in range(1,n+1-i):
            tail = np.zeros(len(s))
            for a in range(n):
                for b in range(a,n):
                    if a>i+r-1 or b<i or (a>=i-r and b<i+2*r):
                        continue
                    tail += u[a,b]*np.exp(-k*(b-a+1))*np.prod(s[:,a:b+1],axis=1)
            for flip in range(1,2**r):
                f = np.arange(len(s))^(flip<<(n-i-r))
                worst = max(worst,np.max(np.abs(tail-tail[f]))/(2*w*np.exp(-k*r)))
    print("max tail / simple collar bound %.5f" % worst)
    assert worst <= 1.


def test_conjugation():
    n = 5
    x,s = spin_basis(n)
    h = rng.uniform(-pi,pi,n)
    J = rng.uniform(-pi/2,pi/2,n-1)
    d = s@h+(s[:,:-1]*s[:,1:])@J
    v = .003*np.sum(x,axis=0)
    u = expm(-1j*v)*np.exp(-1j*d)
    p = np.eye(len(d))
    z = np.diag(s[:,n//2])
    maxerr = 0.
    print("step |V| |A| |V'| |V'|/[|V|(|V|+|A|)] reconstruction error")
    for j in range(4):
        diff = d[:,None]-d[None,:]
        q = -np.expm1(-1j*diff)
        mask = ~np.eye(len(d),dtype=bool)
        a = np.zeros_like(q)
        a[mask] = v[mask]/q[mask]
        assert op(a-a.conj().T)<1.e-11
        a = (a+a.conj().T)/2
        assert op(a-np.exp(-1j*diff)*a-(v-np.diag(v.diagonal())))<1.e-11
        p = expm(1j*a)@p
        nv = log_step(a,v)
        d += v.diagonal().real
        err = op(p@u@p.conj().T-expm(-1j*nv)*np.exp(-1j*d))
        maxerr = max(maxerr,err)
        assert err < 1.e-10
        rat = op(nv)/((op(a)+op(v))*op(v))
        print(j," ".join("%.3g"%t for t in (op(v),op(a),op(nv),rat,err)))
        if (op(a)+op(v))*op(v) > 1.e-12:
            assert rat < 10.
        v = nv
        if op(v) < 1.e-10:
            break
    dressed = p.conj().T@z@p
    diff = op(z-dressed)
    res = op(u@dressed-dressed@u)
    assert res < 2*op(v)+2*maxerr+1.e-12
    worst = 0.
    for t in (1,2,4,37,500,3000):
        ut = np.linalg.matrix_power(u,t)
        zz = ut.conj().T@z@ut
        c = np.trace(zz@z).real/len(z)
        assert abs(2*(1-c)-np.sum(np.abs(zz-z)**2)/len(z)) < 1.e-10
        worst = max(worst,op(zz-z)/(2*diff+t*res))
        assert 1-c <= .5*(2*diff+t*res)**2+1.e-10
    print("dressed distance %.4g, commutator %.4g, max telescoping ratio %.5f"
          % (diff,res,worst))
    assert worst < 1.0001


def test_log():
    # Disconnected cancellation and terms with arbitrarily small V vs A.
    def rand(n):
        mat = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
        return (mat+mat.conj().T)/2
    ratio = 0.
    disc = 0.
    for _ in range(12):
        a,b,c,d = (rand(2)*.003 for _ in range(4))
        ia,ib,ic,id_ = [np.kron(m,np.eye(2)) for m in (a,b,c,d)]
        ja,jb,jc,jd = [np.kron(np.eye(2),m) for m in (a,b,c,d)]
        log = log_step(ia+jc,ib+jd)
        disc = max(disc,op(log-log_step(ia,ib)-log_step(jc,jd)))
        for factor in (1.,1.e-2,1.e-4,1.e-6):
            A,V = a,b*factor
            ratio = max(ratio,op(log_step(A,V))/((op(A)+op(V))*op(V)))
    print("max logarithm ratio %.5f, disconnected error %.2g" % (ratio,disc))
    assert ratio < 10 and disc < 1.e-11


if __name__ == '__main__':
    print("python",sys.version.split()[0],"numpy",np.__version__,
          "scipy",scipy.__version__,"seed",SEED)
    check_inverse()
    check_differences()
    test_boxes()
    test_conjugation()
    test_log()
