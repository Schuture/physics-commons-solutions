#!/usr/bin/env python3
"""Fast numerical calculator for the paired prediction and its Taylor derivatives.

Usage: python3 predict.py c/d lambda [order]
Example: python3 predict.py 3 -0.7 8
All rates are in units of d^2. Use moderate parameters for floating point.
The mesh, cutoff and residual checks are numerical. See predict.md.
"""
from scaling import np, expit, leggauss, odds, pi, log, sqrt
from math import factorial, exp
from scipy.special import ive
from scipy.linalg import lu_factor, lu_solve
import argparse

class Shift:
    """Y, N(l+Y), N(1-N) and the nonlinear part of p(l+Y) in Taylor order."""
    def __init__(self,n,holes):
        self.y=[0]
        self.m=[n]
        self.c=[n*holes]
        self.lin=holes-n

    def nonlinear(self):
        j=len(self.y)
        return sum(i*self.y[i]*self.m[j-i] for i in range(1,j))/j

    def append(self,y):
        j=len(self.y)
        self.y.append(y)
        m=sum(i*self.y[i]*self.c[j-i] for i in range(1,j+1))/j
        self.m.append(m)
        self.c.append(self.lin*m-sum(self.m[i]*self.m[j-i] for i in range(1,j)))

def update(left,right):
    # Negative log of the Bernoulli affinity, stable for close reservoirs.
    dl,dr=(np.sqrt(expit(t)) for t in (left,right))
    hl,hr=(np.sqrt(expit(-t)) for t in (left,right))
    s=0.5*((dl-dr)**2+(hl-hr)**2)
    base=-np.log1p(-np.minimum(s,0.9))
    B=0.5*(np.logaddexp(0,left)+np.logaddexp(0,right))
    V=0.5*(np.logaddexp(0,-left)+np.logaddexp(0,-right))
    base=np.where(s<0.9,base,-np.logaddexp(-B,-V))
    mid=expit((left+right)/2)
    def shifted(y):
        # Use the equivalent log-sum form for large y.
        return np.where(y<10,base-np.log1p(mid*np.expm1(-np.minimum(y,10))),
                        -np.logaddexp(-B,-V-y))
    return shifted,mid

def compute(gamma,lam,num,cut,order):
    tau=1./gamma
    tauR=tau*exp(lam)
    smallest=min(tau,tauR)
    geometric=smallest*2.**np.arange(0,max(0,int(np.ceil(-np.log2(smallest)))))
    edges=np.unique(np.r_[geometric,np.linspace(0,4,17),np.arange(5,cut+1)])
    edges=edges[np.r_[True,np.diff(edges)>1.e-14]]
    u,w=leggauss(order)
    x=(edges[:-1,None]+.5*(1+u)*np.diff(edges)[:,None]).ravel()
    T=(.5*w*np.diff(edges)[:,None]).ravel()
    plus=1+(x[:,None]+x)**2
    minus=1+(x[:,None]-x)**2
    Pp=(T/pi)*(1/plus+1/minus)
    Pm=(T/pi)*(4*x[:,None]*x)/(plus*minus)
    del plus,minus
    ll=odds(x,2*sqrt(tau))
    rr=odds(x,2*sqrt(tauR))
    n,holes=expit(ll),expit(-ll)
    shift,mid=update(ll,rr)
    theta=np.max(Pm@mid)
    if not(theta<1 and np.max(Pp@n)<1):
        raise ValueError("unresolved contraction, refine the quadrature")
    y=np.zeros_like(x)
    for _ in range(2000):
        z=shift(y)
        u=Pm@z
        err=np.max(abs(u-y))
        if err<=1.e-14*max(1.e-16,np.max(abs(u))):break
        y=u
    else:
        raise RuntimeError("fixed-point iteration incomplete")
    fac=-2.0/(pi*tau**2)
    weight=T*x
    g=fac*(weight@z)-np.expm1(lam)**2/(2*pi*cut**2)
    rho=-fac*(weight@mid)*err/(1-theta)

    # Taylor recursion uses only the two unbiased dressing matrices.
    lu1=lu_factor(np.eye(x.size)-Pp*n)
    lu2=lu_factor(np.eye(x.size)-Pm*n)
    def solve1(vec):
        return lu_solve(lu1,vec)
    def solve2(vec):
        return lu_solve(lu2,vec)
    h=solve1(np.ones_like(x))
    r=solve1(1/(pi*(1+x*x)))
    W=solve2(2*x)
    M=2+T@(4*x*n*W/(pi*(1+x*x)**2))
    G=2*T@(r*n*holes*h*W)
    H=1+2*T@(n*h/(pi*(1+x*x)))
    D=2*sqrt(tau)
    alpha=exp(-4*D)/(4*tau*tau*(ive(1,2*D)/D)**2)
    delta6=-300*alpha*H**2*G**4/(2*pi*tau**2*M**3)
    slopes=[0.]
    d=Shift(n,holes)
    star=Shift(n,holes)
    d.append(2*h)
    star.append(h)
    for j in range(2,num+1):
        nl=d.nonlinear()
        source=.5*nl-star.nonlinear()
        B=solve2(Pm@source)
        Z=source+n*B
        slopes.append(fac*factorial(j)*(weight@Z)-(2**j-2)/(2*pi*cut**2))
        if j<num:
            Y=solve1(Pp@nl)
            d.append(Y)
            star.append(.5*Y-B)
    values=np.array([g,delta6,*slopes])
    if not np.isfinite(values).all():
        raise FloatingPointError("parameters out of range")
    return values,rho

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gamma",type=float,help="c/d")
    parser.add_argument("field",type=float,help="lambda")
    parser.add_argument("order",type=int,nargs="?",default=6)
    parser.add_argument("--cut",type=int,default=32,help="starting cutoff in k/c (default 32)")
    args=parser.parse_args()
    if not (.05<=args.gamma<=100 and abs(args.field)<=3 and 1<=args.order<=16):
        parser.error("this double-precision example is set up for .05<=c/d<=100, |field|<=3, 1<=order<=16")
    print("c/d",args.gamma,"lambda",args.field,"all slopes divided by d^2")
    print("numerical estimates; differences between meshes are diagnostics only")
    print("cut order iteration_error_estimate")
    rows=[]
    # Resolve both reservoir scales before using the large-x expansion.
    edge=2*sqrt(max(1.,exp(args.field))/args.gamma)
    L=max(args.cut,8,int(np.ceil(2.5*edge)))
    for cut,order in [(L,8),(L,13),(2*L,13),(3*L,15)]:
        values,rho=compute(args.gamma,args.field,args.order,cut,order)
        print(cut,order,"%.4g"%rho,flush=True)
        rows.append(values)
    print("quantity      last_mesh       quadrature_change    first_cut_change    final_change")
    for name,(u,v,w,z) in zip(["g","gap6",*[f"g{j}" for j in range(1,args.order+1)]],
                               zip(*rows)):
        print(f"{name:10s} {z:17.10g} {v-u:17.5g} {w-v:17.5g} {z-w:17.5g}")
    print("g = paired slope at the field; gap6 = (g-f_dyn)^(6)(0); gj = g^(j)(0)")

if __name__=="__main__":
    main()
