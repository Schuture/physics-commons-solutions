"""Numerical limit prediction for the slope columns of conditional.py.

Only the real radial response is needed at the product target. Compute it
in an orthonormal matched triple by one-dimensional quadrature. This is
not a proof of the sign in F14.
"""
from time import monotonic
from math import sqrt,exp
import numpy as np
from scipy.integrate import quad_vec
from conditional import scalar


def compute(p):
    a,t,lam,c,z = p.a,p.t,p.lam,p.c,p.z
    g = p.q/p.d
    y2 = g+a*a*z/t
    g2 = z/t
    b1 = sqrt(.5*(y2/lam**2+p.mu/lam))
    b2 = sqrt(.5*(y2/lam**2-p.mu/lam))
    b3 = sqrt(g+g2-y2/lam**2)
    # In the active-real, i times active-imaginary and inactive basis,
    # X supplies A and M-A, orthogonal after normalization.
    M = np.array([b1,b2,b3])
    Y = lam*np.array([b1,-b2,0.])
    A = (Y-a*M)/t
    X = np.column_stack([A/sqrt(g),(M-A)/sqrt(g2)])
    E = np.column_stack([X,np.cross(*X.T)])
    assert np.linalg.norm(E.T@E-np.eye(3))<1e-10
    s = np.array([lam,-lam,0])
    H = E.T @ np.diag((s-a)/(t-c*(s-a))) @ E

    def f(y):
        T = g*t*y
        R = t*exp(-T)
        d = 1-R
        u = a/t
        # The click probability d is included in the final weight.
        # There is no click response on the dark component.
        Mprime = 1/d-2*T*R/d**2
        B = -u*R/d**2*(2-T*(1+R)/d)
        rad = sqrt(g*y)*np.array([1/sqrt(g),R/d/sqrt(g2)])
        Tdot = -u*T*(1+R)/d
        Rdot = -R*(u+Tdot)
        V0 = u/t*(1/d-T*R/d**2) + u*((Rdot*(1-T)-Tdot*R)/d**2
                                               -2*T*R*Rdot/d**3)
        F = Mprime*np.outer(rad,rad)
        return exp(-y)*d*np.r_[F.ravel(),B*sqrt(g*y)*rad,V0]
    a1,err = quad_vec(f,0.,np.inf,epsabs=1e-11,epsrel=1e-11)
    D = np.zeros((3,3))
    D[:2,:2] = a1[:4].reshape(2,2)-c*np.eye(2)
    B = np.r_[a1[4:6],0.]
    Wp = np.linalg.solve(np.eye(3)-H@D,H@B)
    xp = a1[6]+2*t*(B@Wp)
    slope = 1-xp*(.5/p.x+.5/(p.x+p.alpha)-1/(1+p.x))
    return xp,slope,err


if __name__=="__main__":
    start=monotonic()
    for alpha,nu in ((.25,2.),(.125,4.)):
        v = scalar(alpha,nu)
        xp,sl,err = compute(v)
        print("alpha %.5f nu %.3f xprime %.10g predicted slope %.10g "
              "quadrature error estimate %.2g"%(alpha,nu,xp,sl,err))
    print("elapsed %.2fs"%(monotonic()-start))
