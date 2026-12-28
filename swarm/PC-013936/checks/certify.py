#!/usr/bin/env python3
"""Ball arithmetic certificate for the first changed cumulant.
See certification.md. Python >= 3.10, python-flint 0.9.0, NumPy, SciPy.
No saved floating point solution is trusted.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = '1'
import sys
from fractions import Fraction
from math import comb
from flint import arb, acb, ctx
import numpy as np
from scipy.linalg import solve

ctx.prec = 100
pi = arb.pi()
one = arb(1)

def check(cond, message):
    if not cond:
        raise ArithmeticError(message)

def show(a):
    return a.str(14, radius=True)

def n_bound(z, q):
    """U(2 +/- 2 i q), series tail bound with Re(2 +/- 2 i q) >= 1."""
    def U(a):
        check(a.real >= 1, 'complex strip')
        t, s = acb(1), acb(1)
        for j in range(1, 37):
            t *= z / (j*(a+j-1))
            s += t
        r = z / 37**2
        check(r < 1, 'tail ratio')
        e = abs(t).upper()*r/(1-r)
        return s + acb(arb(0, e), arb(0, e))
    y = 2*acb(0,1)*q
    b = (z/4)**2 * U(2+y)*U(2-y)
    return abs(b/(q*q*(q*q+one/4)+b))

def strip(tau, radius):
    """Verify |n| < 4 on [0,9]+i[0,radius]. Reflection covers all needed disks."""
    def visit(a,b,c,d,depth):
        q = acb(arb((a+b)/2,(b-a)/2), arb((c+d)/2,(d-c)/2))
        if n_bound(4*tau,q) < 4:
            return 1
        check(depth < 20, 'strip check failed')
        if b-a >= d-c:
            return (visit(a,(a+b)/2,c,d,depth+1)
                    +visit((a+b)/2,b,c,d,depth+1))
        return (visit(a,b,c,(c+d)/2,depth+1)
                +visit(a,b,(c+d)/2,d,depth+1))
    return visit(arb(0),arb(9),arb(0),radius,0)

def TBA(x,tau):
    b = 2+acb(0,2*x)
    z = acb(4*tau)
    U = z.hypgeom_0f1(b)
    c = tau**2 * abs(U)**2
    n = c/(c+x*x*(x*x+one/4))
    h = 1+(z*z.hypgeom_0f1(b+1)/(b*U)).real
    return n,h,1/(4*c)

def quadrature(tau, order, L):
    # Composite Gauss on [0,8] and [8,L]. Use analytic disks of
    # radius equal to half the panel width, using the Gauss remainder.
    pieces = 32 if tau > one/6 else 64
    radius = arb(4)/pieces
    count = strip(tau,radius)
    print('strip boxes',count,flush=True)
    # Far disks satisfy |Re x| >= 7, |x +/- i/2| >= 7
    check(tau**2*(4*tau/7).exp()/7**4 < one/2, 'far strip')
    gl = [arb.legendre_p_root(order,j,weight=True) for j in reversed(range(order))]
    xx, ww = [], []
    def add(a, width, num):
        for i in range(num):
            for x,w in gl:
                xx.append(a+width*(i+(x+1)/2))
                ww.append(width*w/2)
    add(0, 2*radius, pieces)
    check((L-8)%3 == 0 and L>=20, 'choose L=8+3i')
    add(8,arb(3)/2,2*((L-8)//3))
    err = arb(L)*2**(2*order)/((2*order+1)*comb(2*order,order)**2)
    return xx,ww,err

def P(x):
    return (1/pi)/(1+x*x)

def solve_float(X,N,W):
    # The sole non-certified calculation. Only candidate point values.
    x,n,wt = (np.array([float(ai) for ai in a]) for a in (X,N,W))
    def apply(y):
        return (1./np.pi)/(1+y*y)
    A = apply(x[:,None]-x)
    B = apply(x[:,None]+x)
    wt = wt*n
    W0 = solve(np.eye(x.size)-(A-B)*wt, 2*x)
    R0 = solve(np.eye(x.size)-(A+B)*wt, apply(x))
    return [arb(float(w)) for w in W0], [arb(float(r)) for r in R0]

def residuals(X,N,weights,H,W,R):
    # Compute T^- W, T^+ R, T^+ h with symmetry in i,j.
    # T^+ h <= h - 0.99 certifies a positive inverse and a norm bound.
    d = [wt*n for wt,n in zip(weights,N)]
    vectors = [[u*v for u,v in zip(d,U)] for U in (W,R,H)]
    qw, qr, qh = vectors
    sw,sr,sh = [[arb(0) for _ in X] for _ in vectors]
    ip = 1/pi
    for i,x in enumerate(X):
        for j in range(i+1):
            a,b = x-X[j],x+X[j]
            p,q = ip/(1+a*a), ip/(1+b*b)
            even,odd = p+q, p-q
            sw[i]+=odd*qw[j]
            sr[i]+=even*qr[j]
            sh[i]+=even*qh[j]
            if i!=j:
                sw[j]+=odd*qw[i]
                sr[j]+=even*qr[i]
                sh[j]+=even*qh[i]
    check(all(h-shi>arb('0.99') for h,shi in zip(H,sh)), 'discrete stability')
    ew = max(abs(2*x+y-w).upper() for x,y,w in zip(X,sw,W))
    er = max(abs(P(x)+y-r).upper() for x,y,r in zip(X,sr,R))
    return ew,er

def certify(c_over_d, L=98, order=30):
    print('c/d',c_over_d,'L',L,'order',order,flush=True)
    g = Fraction(c_over_d)
    tau = arb(g.denominator)/g.numerator
    X,weights,eq = quadrature(tau,order,L)
    print('nodes',len(X),flush=True)
    N,H,_ = list(zip(*(TBA(x,tau) for x in X)))
    _,H0,alpha = TBA(arb(0),tau)
    W,R = solve_float(X,N,weights)
    ew,er = residuals(X,N,weights,H,W,R)
    print('discrete defects',show(ew),show(er))
    Hmax = 1+2*tau
    def tail(a):
        return tau*tau*(4*tau/a).exp()
    B = Hmax*2/pi*(16+tail(4)/16)
    check(all(u < Hmax+one/1000 for u in H),'h bound')
    # uniform complex disk estimates (r <= 3/4)
    C = 16*one/7
    Pmax = C/pi
    Rmax = Hmax*Pmax
    Wmax = 2*(L+1)+B*C
    # quadrature defects of the integral equations
    ew += eq*2*Pmax*4*Wmax
    er += eq*2*Pmax*4*Rmax
    # pointwise tail errors
    A = tail(L)
    tw = A/L**4*(2*L+B)
    tr = A/L**4*Hmax/pi
    # T^+ Omega estimate with split at L/2
    omega1 = 4/(pi*L)+16*tail(arb(L)/2)/L**4
    omega_input = max((8/(3*pi*L)).upper(), (16*tail(arb(L)/2)/L**4).upper())
    check((1+eq*2*Pmax)*omega_input < omega1,'tail stability')
    def correct(v,x,e,t,h):
        omega = 1-((L-x).atan()+(L+x).atan())/pi
        return v+arb(0,t*omega+(e+t*omega1)*h/arb('0.99'))
    M,G = arb(2),arb(0)
    for x,wt,n,h,w,r in zip(X,weights,N,H,W,R):
        w = correct(w,x,ew,tw,h)
        r = correct(r,x,er,tr,h)
        M+=wt*4*x*P(x)/(1+x*x)*n*w
        G+=2*wt*r*n*(1-n)*h*w
    # derivative of P(x) in complex disks via the two simple poles
    eM = eq*2*16/pi*4*Wmax
    eG = eq*2*Rmax*4*5*C*Hmax*Wmax
    # tail r(y) <= D/(pi*y^2), h(y) <= 1+(D-1)/y^2, y>=L
    D = 1+8*tau+16*Hmax*tail(arb(L)/2)/L**2
    tailM = 4/pi*A*(2*one/(5*L**5)+B/(6*L**6))
    tailG = 2*D/pi*(1+(D-1)/L**2)*A*(one/(2*L**4)+B/(5*L**5))
    print('Gauss errors for M,G',show(eM),show(eG))
    print('tail bounds for M,G',show(tailM),show(tailG))
    M+=arb(0,eM)+arb(tailM/2,tailM/2)
    G+=arb(0,eG)+arb(tailG/2,tailG/2)
    check(M>2 and G>0,'M and Gamma')
    C6 = -300*alpha*H0**2*G**4/(2*pi*tau**2*M**3)
    print('M',show(M),'Gamma/c',show(G),'H0',show(H0),'alpha*c^2',show(alpha))
    print('RESULT',c_over_d,show(C6),flush=True)
    return C6

if __name__=='__main__':
    certify(sys.argv[1] if len(sys.argv)>1 else "1/2",
            int(sys.argv[2]) if len(sys.argv)>2 else 98,
            int(sys.argv[3]) if len(sys.argv)>3 else 30)
