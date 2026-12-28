#!/usr/bin/env python3
"""Enclose the absolute cumulants through order six at c/d=3.
One untrusted floating solve followed by rigorous error propagation.
See absolute.md. Uses the shared grid routines from certify.py.
"""
from certify import arb,acb,pi,one,check,show,np,TBA,P,quadrature
from math import factorial
from scipy.linalg import lu_factor,lu_solve
import sys

def delta_series(x,tau):
    """Log-odds shift for density d exp(t). Taylor coefficients to degree 5."""
    b=2+acb(0,2*x)
    z=acb(4*tau)
    c=acb(1)
    a=[z.hypgeom_0f1(b)]
    for j in range(1,6):
        c*=z/(b+j-1)
        a.append(c*z.hypgeom_0f1(b+j))
    # Stirling numbers for derivatives (z d/dz)^k.
    S=[1]
    u=[acb(1)]
    D=[acb(0)]
    for k in range(1,6):
        S=[0]+[S[r-1]+(r*S[r] if r<k else 0) for r in range(1,k+1)]
        u.append(sum(t*s for t,s in zip(a,S))/(factorial(k)*a[0]))
        D.append(u[k]-sum(j*D[j]*u[k-j] for j in range(1,k))/k)
    return [arb(0)]+[2*D[j].real+(2 if j==1 else 0) for j in range(1,6)]

def cumulants(n):
    # kappa_r(n) / n for r>=2
    p=n*(1-n)
    return [0,0,1-n,(1-n)*(1-2*n),(1-n)*(1-6*p),
            (1-n)*(1-2*n)*(1-12*p),(1-n)*(1-30*p+120*p*p)]

def F(d,k,j):
    # Coefficient of order j in sum_{m>=2} k_m D^m/m!
    t=0
    a=d[:j]
    for m in range(2,j+1):
        a=[0]*m+[sum(a[l]*d[r-l] for l in range(m-1,r))
                   for r in range(m,j+1)]
        t+=k[m]*a[j]/factorial(m)
    return t

def source(d,b,k,j):
    return F(d,k,j)/2-F([d[i]/2-b[i] for i in range(j)],k,j)

def candidates(X,T,N,D):
    x,w,n=(np.array([float(a) for a in xs]) for xs in (X,T,N))
    delta=np.array([[float(r) for r in row] for row in D]).T
    p=lambda y:1/(np.pi*(1+y*y))
    op=(p(x[:,None]-x)-p(x[:,None]+x))*(w*n)
    lu=lu_factor(np.eye(len(x))-op)
    V=lu_solve(lu,x)
    B=[0,0]
    for j in range(2,6):
        f=source(delta,B,cumulants(n),j)
        B.append(lu_solve(lu,op@f))
    return [[arb(float(y)) for y in z] for z in [V,*B[2:]]]

def residuals(X,T,N,D,trials):
    V=trials[0]
    m=len(X)
    A=[[t*n*v for t,n,v in zip(T,N,V)]]
    for j in range(2,6):
        row=[]
        for i,n in enumerate(N):
            b=[0,0]+[trials[k-1][i] for k in range(2,j+1)]
            f=source(D[i],b,cumulants(n),j)
            row.append(T[i]*n*(b[j]+f))
        A.append(row)
    S=[[arb(0) for _ in X] for _ in A]
    AS=list(zip(A,S))
    base=1/pi
    for i,x in enumerate(X):
        for k in range(i+1):
            a,b=x-X[k],x+X[k]
            p=base/(1+a*a)-base/(1+b*b)
            for w,s in AS:
                s[i]+=p*w[k]
                if i!=k:
                    s[k]+=p*w[i]
    return [max(abs(s[i]+(X[i] if j==0 else 0)-trials[j][i]).upper() for i in range(m))
            for j,s in enumerate(S)]

def abs_solve(L=170,order=42):
    tau=one/3
    X,T,eq=quadrature(tau,order,L)
    print('gamma 3 cutoff',L,'order',order,'nodes',len(X),flush=True)
    N=[TBA(x,tau)[0] for x in X]
    D=[delta_series(x,tau) for x in X]
    trials=candidates(X,T,N,D)
    check(all(max(abs(v).upper() for v in row)<1 for row in trials[1:]),'B hats')
    err=residuals(X,T,N,D,trials)
    print('node defects V, B2..B5',*[show(e) for e in err],flush=True)
    # Real majorants, then analytic majorants.
    H=1+2*tau
    c0=16*one/7
    tail=lambda x:tau*tau*(4*tau/x).exp()
    Kr=[one]*7
    Kz=[0,0,4*5,4*5*9,4*5*(1+6*20),4*5*9*(1+12*20),
        4*5*(1+30*20+120*400)]
    d=[0,2*H]
    b=[0,0]
    direct=[0,2*one]
    g=[0,0]
    for j in range(2,7):
        direct.append(F(d,Kr,j))
        g.append(direct[j]/2+F([x/2+y for x,y in zip(d,b)],Kr,j))
        d.append((H-1)*direct[j])
        b.append((H-1)*g[j])
    dz=[0]+[c0*t for t in d[1:]]
    bz=[c0*t for t in b]
    gz=[0,0]+[F(dz,Kz,j)/2+F([x/2+y for x,y in zip(dz,bz)],Kz,j)
                 for j in range(2,7)]
    pmax=c0/pi
    bound=H/pi*(16+tail(4)/16)
    Vmax=L+1+c0*bound
    rho=2*(pi*tau).atan()/pi+eq*2*pmax*4
    check(rho<1,'contraction')
    omega=[1-((L-x).atan()+(L+x).atan())/pi for x in X]
    om1=4/(pi*L)+16*tail(arb(L)/2)/L**4
    check((1+eq*2*pmax)*max((8/(3*pi*L)).upper(),
          (16*tail(arb(L)/2)/L**4).upper())<om1,'omega')
    t=tail(L)*(L+bound)/L**4
    ev=(err[0]+eq*2*pmax*4*Vmax+t*om1)/(1-rho)
    V=[a+arb(0,ev+t*om) for a,om in zip(trials[0],omega)]
    e=[0,0];w=[0,0]
    for j in range(2,6):
        # Source perturbation from the B coefficients of lower orders.
        u=[d[i]/2+(one if i>=2 else 0) for i in range(j)]
        ee=[x+y for x,y in zip(u,e)]
        ww=[x+y for x,y in zip(ee,w)]
        extra=rho*(F(ee,Kr,j)-F(u,Kr,j))+om1*(F(ww,Kr,j)-F(ee,Kr,j))
        quad=eq*2*pmax*(4*bz[j]+gz[j])
        t=tail(L)*H*g[j]/L**4
        e.append((err[j-1]+quad+extra+t*om1)/(1-rho))
        w.append(t)
        print('B',j,'uniform + tail profile',show(e[j]),show(w[j]))
    sums=[arb(0) for _ in range(7)]
    for i,x in enumerate(X):
        btrial=[0,0]+[trials[j-1][i]+arb(0,e[j]+w[j]*omega[i]) for j in range(2,6)]
        for j in range(2,7):
            sums[j]+=T[i]*V[i]*N[i]*source(D[i],btrial,cumulants(N[i]),j)
    # Scalar integral tails
    d0=8*tau+16*H*tail(arb(L)/2)/L**2
    dt=[0]+[direct[j]*d0/L**2+(2 if j==1 else 0) for j in range(1,6)]
    ut=[dt[j]/2+g[j]*d0/L**2 for j in range(6)]
    A=tail(L)
    un=tau*tau*(one/4+4*tau+4*tau*tau*((2*tau/L).exp()+(4*tau/L).exp()))+A*A/L**2
    values=[]
    for j in range(2,7):
        sup=F(dt,Kr,j)/2+F(ut,Kr,j)
        geom=(sup-(one*2**(j-1)+1)/factorial(j))*L**2
        lead=one*(2**(j-1)-1)/factorial(j)
        er=A*(geom+1200*sup*A/L**2)+un*lead+d0*A*sup
        errtail=er/(4*L**4)
        quad=eq*Vmax*gz[j]
        scale=2*factorial(j)/pi/tau**2
        val=-scale*(sums[j]+tau**2*lead/(2*L**2)+arb(0,errtail+quad))
        print('order',j,'scalar Gauss, tail errors',show(scale*quad),show(scale*errtail))
        print("ABSOLUTE",j,val.str(14,radius=True,more=True),flush=True)
        values.append(val)
    return values

if __name__=='__main__':
    abs_solve(*(int(v) for v in sys.argv[1:]))
