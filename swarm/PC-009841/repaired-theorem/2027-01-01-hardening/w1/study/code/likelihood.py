"""Numerical small-mask check of the smoothing argument in K-A.

This script tests all edges at each of a few circuits. It does not test
the limiting mean from F2, S1 in general or the asymptotic transfer rate.
"""
from time import monotonic
from math import log, sqrt
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy


def mask_law(U, k, nu, H=None):
    """Inclusion-exclusion, with analytic directional circuit derivative."""
    m = len(U)
    R = U[:, :k]
    A = sqrt(nu/(1+nu))*(R@R.T)
    if H is not None:
        B = H@A + A@H.T
    data = np.zeros((2, 1<<m))
    for s in range(1<<m):
        idx = np.flatnonzero([(s>>j)&1 for j in range(m)])
        block = np.ix_(idx,idx)
        a = A[block]
        T = np.eye(len(a))-a.conj().T@a
        # Vacuum outside the block, with all allowed occupations inside.
        mass = (1+nu)**(-k/2)*np.exp(-np.linalg.slogdet(T)[1]/2)
        data[0,s] = mass
        if H is not None:
            data[1,s] = mass*np.trace(np.linalg.solve(T,a.conj().T@B[block])).real
    for bit in range(m):
        tmp = data.reshape((2,-1,2,1<<bit))
        tmp[:,:,1,:] -= tmp[:,:,0,:]
    assert min(data[0])>-2e-13 and abs(sum(data[0])-1)<1e-12
    data[0] = np.maximum(data[0],0.)
    return data


def noise(x, m):
    y = x.copy()
    for j in range(m):
        tmp = y.reshape((-1, 2, 1<<j))
        tmp[:] = (m*tmp+tmp[:,::-1,:])/(m+1.)
    return y


def statistic(data, m, d):
    P, Pdot = data
    h = np.array([s.bit_count() for s in range(1<<m)])
    logref = h*log(1-d)+(m-h)*log(d)
    Q, Qdot = noise(P,m), noise(Pdot,m)
    assert min(Q)>0 and np.max(P/Q) <= np.exp(1.)+1e-10
    Z = np.log(Q)-logref
    g, gdot = P@Z, Pdot@Z + (P/Q)@Qdot
    slack = np.sum(xlogy(P,P))-P@logref-g
    assert slack >= -1e-12
    return Z, g, gdot, slack


def check(m, k, nu, U, H):
    d = 1/(1+k*nu/m)
    data = mask_law(U,k,nu,H)
    P, Pdot = data
    Z,g,gdot,slack = statistic(data,m,d)
    L = 1+log(m+1)+abs(log(d/(1-d)))+abs(log(min(d,1-d)))
    assert abs(gdot) <= 8*(1+nu)*(m*L+np.exp(1))
    neighbors = np.arange(1<<m)[None,:] ^ (1<<np.arange(m))[:,None]
    edge = np.max(np.abs(Z[neighbors]-Z))
    assert edge <= L
    er = (sqrt(1+nu)+sqrt(nu))**2
    C1 = 40*er+1
    G = er*(16*C1*C1+1)
    X = Z-g
    # Check the centered moment recursion, using expm1 near zero.
    for sign in (1,-1):
        t = sign/(2*sqrt(G*m)*L)
        for _ in range(10):
            f = np.expm1(t*X/2)
            var = P@((f-P@f)**2)
            energy = ((f[neighbors]-f)**2).sum(axis=0)@P
            ms = P@np.exp(t*X)
            assert var <= G*energy+1e-22
            assert energy <= m*(L*t)**2*ms+1e-22
            assert log(ms) <= 4*G*m*t*t*L*L + 1e-12
            t /= 2
    # Compare analytic derivative at the same U to finite differences.
    step = 2e-5
    phi = [statistic(mask_law(expm(s*step*H)@U,k,nu),m,d)[1] for s in (1,-1)]
    err = abs((phi[0]-phi[1])/(2*step)-gdot)
    assert err < 1e-6
    return err, edge/L, slack, np.sum(abs(Pdot)), g


def main():
    start=monotonic()
    rng = np.random.default_rng(22001)
    for m in (5,6,8,10,12):
        k=m//2
        for nu in (.3,1.):
            x = rng.standard_normal((m,m))+1j*rng.standard_normal((m,m))
            h = x-x.conj().T
            h /= np.linalg.norm(h)
            z = rng.standard_normal((m,m))+1j*rng.standard_normal((m,m))
            q,r = np.linalg.qr(z)
            for name,U in (('diagonal',np.eye(m)),('mixed',q*np.sign(r.diagonal().real))):
                err,edge,slack,speed,g = check(m,k,nu,U,h)
                print(f"m={m:2d} k={k} nu={nu} {name:8s} "
                      f"gdot error={err:.3g} edge/L={edge:.3f} "
                      f"KL loss={slack:.4g} |dP|_1={speed:.4g} g={g:.4g}")
    print("elapsed %.2fs"%(monotonic()-start))


if __name__ == "__main__":
    main()
