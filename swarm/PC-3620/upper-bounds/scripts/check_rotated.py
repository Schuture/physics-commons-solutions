#!/usr/bin/env python3
"""Rotating the cutoff, preconditioning, and forward estimate constants."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from math import sqrt,exp,pi
from scipy.integrate import quad
from scipy.optimize import minimize
import scipy.linalg as la
stats={}
rng=np.random.default_rng(672032)
def check(name,x,y):
    r=np.atleast_1d(x)/y
    h=float(r.max())
    assert np.isfinite(h) and h<=1+1.e-7,(name,h)
    n,v=stats.get(name,(0,0.))
    stats[name]=(n+r.size,max(v,h))
def close(name,x,y):
    check(name,abs(x-y),1.e-9*max(1.,abs(y)))
def norm(x):
    return la.norm(x,axis=-1)
def sphere(n):
    i=np.arange(n); z=1-(i+.5)*2/n
    phi=pi*(np.sqrt(5)-1)*i
    D=np.sqrt(1-z*z)
    return np.array([np.sin(phi)*D,np.cos(phi)*D,z]).T
def geom(b,s,a,l,o,e):
    N=20000
    d=.55
    z=sphere(N)
    J=(1+l-a)**3/(6*(1+l))
    H=(1-(a/(1+l))**3)/6
    F=sqrt(2*J*(H+J/(1-l)**2))
    close("axis moment",quad(lambda t:max(0,(1+l)*t-a)**2/2,-1,1,points=[a/(1+l)])[0],J)
    close("cap moment",quad(lambda t:t*t/2,a/(1+l),1)[0],H)
    close("coarea normalization",quad(lambda t:pi*max(0,t-a)**2,d,1,points=[a])[0],2*pi*(1-a)**3/6)
    for _ in range(180):
        x,y=rng.normal(size=(2,3))
        x*=rng.uniform(1-l,1+l)/norm(x)
        y*=rng.uniform(1-l,1+l)/norm(y)
        if rng.random()<.3:y=.98*x+.02*y
        if norm(y)<1-l:y*=(1-l)/norm(y)
        u=np.maximum(z@x-a,0.);v=np.maximum(z@y-a,0.)
        sin2=1-((x@y)/(norm(x)*norm(y)))**2
        m=(u-v)**2+u*v*sin2
        check("scalar derivative average",np.mean((u-v)**2),H*norm(x-y)**2)
        check("projection angle",sin2,norm(x-y)**2/(1-l)**2)
        check("projected difference average",np.mean(m),F*norm(x-y))
        check("projected diameter average",np.mean(m),2*J)
        ax=rng.normal(size=3);ax/=norm(ax)
        p=x-(x@ax)*ax
        if norm(p)<=sqrt(1-d*d):
            q=p+ax*sqrt(1-norm(p)**2)
            xd=max(0,x@ax-a) if abs(norm(x)-1)<=o else 0.
            qd=max(0,q@ax-a)
            delta=sqrt((xd-qd)**2+xd*qd*max(0.,1-((x@q)/norm(x))**2))
            check("moving trial mismatch",delta,max(2,(1-a)/o)*norm(x-q)+1e-14)
    # Include distant momenta and jumps at both cutoff boundaries.
    h=rng.uniform(d,1.,N)
    diff=rng.choice([1.,-1.],N)*10**rng.uniform(-6,1,N)
    R=np.sqrt((h+diff)**2+1-h*h)
    f=np.maximum(0.,h+diff-a)*(abs(R-1)<=o);f0=np.maximum(0.,h-a)
    m2=(f-f0)**2+f*f0*(1-h*h)*diff**2/R**2
    check("full support jump estimate",np.sqrt(m2),max(2,(1-a)/o)*abs(diff))
    for i in range(20):
        P=rng.normal(size=(12,3))
        P=P/norm(P)[:,None]*rng.uniform(1-l,1+l,(12,1))
        V=rng.normal(size=(12,12))
        V=V+V.T;V/=la.norm(V,2)
        V=np.kron(V,np.eye(3))
        def M(P):
            return la.block_diag(*[max(0,w[2]-a)*(np.eye(3)-np.outer(w,w)/(w@w)) for w in P])
        def com(P):return M(P)@V-V@M(P)
        check("positive commutator norm",la.norm(com(P),2),1+o-a)
        A=P+[0.,0.,s*e]
        check("near-shift perturbation",la.norm(com(A)-com(P),2),2*(1+(1+o-a)/(1-l-s*e))*s*e+1.e-14)
        H0=la.block_diag(np.diag(rng.uniform(-2.,2.,12)),np.diag(rng.uniform(-2.,2.,12)),np.diag(rng.uniform(-2.,2.,12)))
        A=H0-e*V;gap=np.min(abs(la.eigvalsh(A)))
        P0=np.diag(b*e/np.sqrt((b*e)**2+np.diag(H0)**2))
        check("adapted inverse bound",gap,la.svdvals(P0@A)[-1]*sqrt(1+((1+gap/e)/b)**2))
    r=np.linspace(-s*e,s*e,501)
    close("weighted axial shift",quad(lambda r:exp(-2*abs(r)*(1/b+e)),-s,s)[0],(1-exp(-2*s*(1/b+e)))/(1/b+e))
    t=rng.random(len(r))
    q=rng.uniform(-3,3,len(r))
    f=lambda u:b*e/np.sqrt((t+u*u-1)**2+(b*e)**2)
    check("log derivative of weight",f(q+r),f(q)*np.exp(abs(r)*(1/b/e+1)))
    far=np.abs(np.hypot(np.sqrt(t),q)-1)>l
    check("far shift weight",f(q+r)[far],b*e/((l-s*e)*(2-l+s*e)))
def bounds(b,s,a,l,o,e,g,expected):
    d=.55
    D=pi*(1-d*d);r=1/(2*d);G=sqrt(r)
    check("trial support",sqrt((1+o)**2-a*a),sqrt(1-d*d))
    check("shifted cutoff",l+s*e,o)
    A=(1-exp(-2*s*(1/b+e)))/(1/b+e)
    amp=1+o-a
    j=(1-a)**3/6
    J=(1+l-a)**3/(6*(1+l))
    H=(1-(a/(1+l))**3)/6
    F=sqrt(2*J*(H+J/(1-l)**2))
    kn=amp*sqrt(1.5)*G
    C1=(b/((l-s*e)*(2-l+s*e))+(r+s)/l)*kn+2*sqrt(1.5)*G*s*(1+amp/(1-l-s*e))
    C2=b*kn+b*amp*r*G/(a+d)
    C3=sqrt(2/A*pi**3/2*(2+l)*(r+s)*b*r*F)
    c0=sqrt(2*pi*j)-max(2,(1-a)/o)*r*G*sqrt(D)*e
    pr=sqrt(1+((1+g)/b)**2)
    c=2/(1-e)*pr*(C3+sqrt(e*D)*(C1+C2))/c0
    print("e0",e,"H J F A K C1 C2 C3 c0 precondition w",*(f"{x:.9g}" for x in [H,J,F,A,kn,C1,C2,C3,c0,pr,c]))
    check("constant direct",c,expected)
    zeta=[.203,28.1,2.,3.41,1.281,1.12,.0542] if e>.0001 else [.298,290,1.5,3.23,1.165,1.16,.067]
    c0a,c1a,c2a,c3a,pra,Aa,Fa=zeta
    for i,(x,y) in enumerate(zip([c0a,C1,C2,C3,pr,Aa,F],[c0,c1a,c2a,c3a,pra,A,Fa])):
        check("rounded constant "+str(i),x,y)
    c=2/(1-e)*pra*(c3a+sqrt(e)*1.481*(c1a+c2a))/c0a
    check("rounded constant width",c,expected)
    print("rounded combined",f"{c:.9g}")
for args,g,bound in [((2.5,.75,.65,.055,.056,.001),1.,64),((1.68,1,.56,.005,.0051,1e-8),.0032,26)]:
    geom(*args)
    bounds(*args,g,bound)
# Exploratory minimization of the limit of the coefficient, not needed for the result.
for vec in 0,1:
    def asympt(p):
        b,s,a=p
        eta=1/(2*a)
        A=(1-exp(-2*s/b))*b
        J=(1-a)**3/6
        D=(1-a**3)/6
        return 2*sqrt((1+1/b**2)*pi*pi*(eta+s)*b*eta*sqrt(2*(D/J+vec))/A)
    ans=minimize(asympt,[1.5,.6,.6],bounds=[(.1,3),(.1,1.5),(.3,.9)])
    print('limiting scalar/vector trial optimization',vec,f"{ans.fun:.5f}")
for name,(n,h) in sorted(stats.items()):print(name,n,f"maximum ratio {h:.8g}")
