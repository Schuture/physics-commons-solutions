"""Finite diagnostics on the fixed-base reference completion of Appendix K.

Sample approximate bases from the product target for actual scalar data.
No pilot, determinant or true-data reweighting. Rejection for feasibility
only. The diagnostic has no role in proving any size or probability bound.
"""
from argparse import ArgumentParser
from copy import copy
from math import exp, sqrt
from time import monotonic
from types import SimpleNamespace
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from root import planted, basis, place, branch, norm
from jets import vec, cvec, realify


def scalar(alpha, nu):
    rho = alpha*nu
    d, lam = 1/(1+rho), sqrt(nu/(1+nu))
    assert alpha*(3+rho)<2

    def lhs(q, return_data=False):
        ell, t = q/(1-q), d/(1-q)
        z = quad(lambda x: exp(-(1+ell)*x)*ell*x*t/(1-t*exp(-ell*x)),
                 0, np.inf, epsabs=2e-14, epsrel=2e-14)[0]
        a, c = 1-t, 1-z
        def L(s):
            return (s-a)/(t-c*(s-a))
        if return_data:
            return t, z
        return alpha/2*(L(lam)+L(-lam))+(1-alpha)*L(0)
    q = brentq(lhs, 1e-6, 1-d-1e-6, xtol=2e-14)
    t,z = lhs(q,True)
    c,a = 1-z,1-t
    x = c*a/t
    mu = rho-x
    assert abs(lhs(q))<1e-11
    assert abs(.5*np.log(x*(alpha+x))-np.log(1+x)+np.log(lam/a)) < 1e-10
    pivot = d*q*(1-alpha)*t*z/(t+a*c)
    return SimpleNamespace(alpha=alpha,nu=nu,rho=rho,d=d,lam=lam,q=q,z=z,
                           c=c,t=t,a=a,x=x,mu=mu,pivot=pivot)


def change(ref,v):
    r = copy(ref)
    k,m = r.k,r.m
    r.t = 1-v
    s = np.r_[np.full(k,r.lam),np.zeros(m-k),np.full(k,-r.lam),np.zeros(m-k)]
    r.sectors = (s-v)/(r.t-r.c*(s-v))
    return r


def draw(m, params, rng):
    # Choose the active real and imaginary input lists on axes 0 and 1.
    # Active real rotations and inactive unitaries leave H and P_I unchanged.
    k = round(params.alpha*m)
    assert k>=2 and k<m and abs(k/m-params.alpha)<1e-12
    p = SimpleNamespace(m=m,k=k,nu=params.nu,t=params.t,lam=params.lam,c=params.c)
    r = change(p,params.a)
    for trial in range(5000):
        w = sqrt(params.q/2)*(rng.normal(size=(m,1))+1j*rng.normal(size=(m,1)))
        r.A = w/sqrt(params.d)
        dark = r.t*np.exp(-r.t*abs(r.A)**2)
        r.click = rng.random(size=(m,1))>=dark
        M = r.A*r.click/(1-dark)
        Y = params.a*M+r.t*r.A
        active = norm(Y)**2/r.lam**2
        diff = np.vdot(M,Y).real/r.lam
        squares = [(active+diff)/2,(active-diff)/2,norm(M)**2-active]
        if min(squares)<1e-7:
            continue
        f,g,h = np.sqrt(squares)
        inputs = np.zeros((m,2), complex)
        inputs[[0,1,k]] = [[f,r.lam*f],[1j*g,-1j*r.lam*g],[h,0]]
        r.U = basis(np.hstack([M,Y]),rng)@basis(inputs,rng).conj().T
        r.attempts = trial+1
        return r
    raise RuntimeError("no feasible draw")


def xsite(r, A):
    T = r.t*abs(A)**2
    R = r.t*np.exp(-T)
    return ((1-r.t)/r.t*r.click*(1/(1-R)-T*R/(1-R)**2)).mean()


def log_shift(r, h):
    return change(r,(1-r.t)*exp(h))


def compressed(r):
    """Evaluate K4 by exact real traces and the antilinear correction,
    plus the directional correction for the Gram coefficients. No m^2
    skew directions are enumerated in this route.
    """
    U,A,k,m = r.U,r.A,r.k,r.m
    p = place(U,r,A,True)
    R = np.linalg.inv(p.J)
    assert norm(p.F) < 5e-11
    M,B = p.M,p.B
    I = np.eye(2*m)
    P = I-realify(U[:,:k] @ U[:,:k].conj().T)
    Pd = np.tile(~r.click[:,0],2)
    Z = cvec(P@vec(M))
    V = (~r.click)*A
    t,v = r.t,1-r.t
    Y = v*M+t*A
    mu = np.vdot(M,Y).real/m
    RH = R@p.H
    MR = (p.D+r.c*I)@R
    MRH = (p.D+r.c*I)@RH
    ma = [A,M,Z,V]
    Jlog = np.linalg.slogdet(p.J)[1]
    def contribution(T, arg):
        tlin = (np.trace(T)+1j*(np.trace(T[m:,:m])-np.trace(T[:m,m:])))/(2*m)
        minus = (T[:m,:m]-T[m:,m:]+1j*(T[m:,:m]+T[:m,m:]))/2
        X = np.hstack(ma)
        return ((tlin/m)*(X.conj().T@arg).ravel() -
                (arg.conj().T@minus@X.conj()).ravel()/m**2)
    rows = np.array([
        contribution(R,A)-contribution(RH,B),
        contribution(MR,A)-contribution(MRH,B),
        contribution(I,Z)-contribution(P,M)+contribution(P@MR,A)-contribution(P@MRH,B),
        contribution(Pd[:,None]*R,A)-contribution(Pd[:,None]*RH,B)])
    eta = rows.conj().T - rows
    X = np.hstack([A,M,Z])
    # X*C columns have length sqrt(m). The Gram matrix is real at every root.
    Gram = X.conj().T@X/m
    assert norm(Gram.imag)<1e-10
    C = np.linalg.inv(np.linalg.cholesky(Gram.real).T)
    Ahat = eta[2,:3]@C
    Bhat = C.T@eta[:3,3]

    def skew_dC(F):
        act = F@X
        dA = cvec(R@vec(act[:,0:1])-RH@vec(F@B))
        dM = cvec((p.D+r.c*I)@vec(dA))
        dZ = act[:,2:3]+cvec(P@vec(dM-act[:,1:2]))
        dX = np.hstack([dA,dM,dZ])
        tmp = (X@C).conj().T@(dX@C)/m
        E = tmp+tmp.conj().T
        assert norm(E.imag)<1e-8 * (1+norm(E))
        # dC=-C*R where R is upper triangular, R+R^T=E.
        return -C@(np.triu(E.real,1)+np.diag(.5*E.real.diagonal()))

    def dC(G):
        return skew_dC((G-G.conj().T)/2) + 1j*skew_dC((G+G.conj().T)/(2j))

    for j in range(3):
        Ahat -= dC(Z@X[:,j:j+1].conj().T/m)[j,:]/m
        Bhat -= dC(X[:,j:j+1]@V.conj().T/m)[j,:]/m
    p0 = eta[2,3]
    om = Ahat*Bhat/p0

    # Full alignment response using the real gradient and the augmented solve.
    T = t*abs(A)**2
    dark = t*np.exp(-T)
    u = v/t
    Bstar = -u*r.click*dark/(1-dark)**2*(2-T*(1+dark)/(1-dark))*A
    Wp = cvec(RH@vec(Bstar))
    h = 1e-5
    V0 = (xsite(log_shift(r,h),A-h*u*(M-A)) -
          xsite(log_shift(r,-h),A+h*u*(M-A)))/(2*h)
    xp = V0 + 2*t*np.vdot(Bstar,Wp).real/m
    x = xsite(r,A)
    slope = 1-xp*(.5/x+.5/(x+k/m)-1/(1+x))
    origins = np.linalg.norm(R,'fro')/sqrt(2*m)
    return SimpleNamespace(p0=p0,om=om,mu=mu,x=x,xp=xp,slope=slope,
                           Jlog=Jlog,inv_rms=origins)


def verify():
    err = np.zeros(4)
    for m in (5,6,7,8,9,10):
        r = planted(m)
        a = compressed(r)
        h = 2e-5
        p = []
        for s in (h,-h):
            r1 = log_shift(r,s)
            p.append(xsite(r1,branch(r.U,r1)))
        xp = (p[0]-p[1])/(2*h)
        omega = np.array([y.a.item() for y in r.h.omega])
        err = np.maximum(err,[abs(a.p0-r.h.p0.a.item()),norm(a.om-omega),
                              abs(a.xp-xp),abs(a.xp-xp)/(1+abs(a.xp))])
    print("direct small-size check errors p0, omega vector, xprime (abs, scaled)",err,flush=True)
    assert max(err[:2])<1e-9 and err[3]<1e-6


def main():
    pa = ArgumentParser(description=__doc__)
    pa.add_argument("--m",type=int,nargs="+",default=[32,64,128,256])
    pa.add_argument("--trials",type=int,default=5)
    pa.add_argument("--seed",type=int,default=75201)
    pa.add_argument("--alpha",type=float,default=.25)
    pa.add_argument("--nu",type=float,default=2.)
    a=pa.parse_args()
    start=monotonic()
    verify()
    params=scalar(a.alpha,a.nu)
    print("scalar data",params,flush=True)
    print("m feasible/attempts positive slopes/trials | median abs errors p0, "
          "omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec", flush=True)
    for m in a.m:
        rng=np.random.default_rng(a.seed+m)
        elapsed=monotonic()
        rows=[]
        tries=pos=0
        for _ in range(a.trials):
            r=draw(m,params,rng)
            tries+=r.attempts
            z=compressed(r)
            pos += int(z.slope>0)
            rows.append([abs(z.p0-params.pivot),abs(sum(z.om)-z.mu),abs(z.om[2]),
                         abs(z.x-params.x),abs(z.mu-params.mu),z.slope,z.Jlog/m,z.inv_rms])
        print(f"{m} {a.trials}/{tries} {pos}/{a.trials}",
              " ".join("%.5g"%x for x in np.median(rows,axis=0)),
              "%.2fs"%(monotonic()-elapsed),flush=True)
    print("elapsed %.2fs"%(monotonic()-start))


if __name__ == "__main__":
    main()
