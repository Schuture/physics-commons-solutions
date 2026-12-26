"""Numerical regression checks only. Use python3 submission/audit/spot_checks.py.
No claims are inferred from Monte Carlo or non-rigorous quadrature.
"""
import mpmath as mp
from random import Random
from math import sqrt, exp, pi, log
from fractions import Fraction
mp.mp.dps=44
rng=Random(90659)
p=mp.pi
m=mp.mpf
log2=mp.log(2)
alpha=(4/(9*p))**(m(1)/3)
A=(1-log2)/p**2
X=log2/6-3*mp.zeta(3)/(4*p**2)
ca=alpha*(p**2-6)/(24*p**3)
cb=alpha*(p**2-12*log2)/(4*p**3)
lam=alpha*(7*p**2/6-12*log2-1)/(4*p**3)
def show(label,val):
    print(label,mp.nstr(val,21))
def f(u):
    if u>10**7: return 1/(3*u**2)-1/(5*u**4)+1/(7*u**6)
    return 1-u*mp.atan(1/u)
def on_u(g):
    return mp.quad(g,[0,1,mp.inf])
def constants():
    Bdir=m(1)/4+(-m(11)/6-m(8)/3*log2+2*log2**2)/p**2
    Blw=A*(mp.log(4*alpha/p)-m(1)/2)+3/p**3*on_u(lambda u:f(u)**2*mp.log(f(u)))
    for k in ("alpha","A","X","Blw","Bdir"):show(k,locals().get(k,globals().get(k)))
    show("C",Blw+Bdir+X)
    assert abs(ca+cb-lam)<m("1e-40")
    assert abs(on_u(lambda u:f(u)**2)-p*(1-log2)/3)<m("1e-35")
    I=on_u(lambda u:f(u)**2/(1+u*u)**2)
    show("ring moment",I)
    assert abs(I-p*(p**2-6)/48)<m("1e-35")
    assert abs(ca-2*alpha*I/p**4)<m("1e-35")
    for k in ("ca","cb","lam"):show(k,globals()[k])
def R(x,u):
    h=lambda t:t/(t*t+u*u)
    w=lambda t:(max(0,1-(t-x)**2)-max(0,1-(t+x)**2))/(4*x)
    return mp.quad(lambda t:w(t)*h(t),[max(0,x-1),abs(1-x),1+x])
def P(k,x,v):
    return (8*x/k**2)*(4*x*x*mp.log1p(k*v/(4*x*x))-k*v)+v*v/x
def ring():
    mx=m(0); count=0
    for u in map(m,["0.0001","0.5","1","10","1000"]):
        for x in map(m,["0.0001","0.02","0.2","0.5","0.9","1","1.2","4.5"]):
            v=R(x,u); t=f(u) if x<=m(".5") else m(0)
            assert 0<=v<=2
            if t:
                h=lambda z:z/(z*z+u*u)
                L=lambda y: (1-y)/2-int(y<0)
                M=lambda y: -(1-abs(y))**2/4
                d=x*mp.quad(lambda y:(L(y)+x*M(y))*h(1+x*y),[-1,0,1])
                assert abs(v-t-d)<m("1e-36")
                err=abs(v-t+x*x/(3*(1+u*u)**2))*(1+u*u)/x**4
                mx=max(mx,err)
                assert err<100
            for k in map(m,["1e-8","1e-4","0.02"]):
                D=P(k,x,v)-P(k,x,t)
                tol=m("1e-20")
                assert -tol<=P(k,x,v)<=k*v**3/(6*x**3)+tol
                assert abs(D)<=abs(v*v-t*t)/x*min(1,k/(2*x*x))+tol
                if t:
                    assert abs(D)<=10*x/(1+u*u)+tol
                    if x>=mp.sqrt(k):
                        err2=D+k*t*t/(6*x*(1+u*u)**2)
                        assert abs(err2)<=100*(k*x+k*k/x**3)/(1+u*u)+tol
                count+=1
    show("max scaled even slice residual",mx)
    for a in map(m,["1e-8","0.001","0.3"]):
        J=(1-a*a)/2*mp.log1p(a)+a*a/2*mp.log(a)-a/2
        assert abs(J-a*a/2*(mp.log(a)-m(".5")))<=a**3/3
    print("ring triple checks",count)
def plus(*vs):return tuple(map(sum,zip(*vs)))
def neg(v):return tuple(-z for z in v)
def dot(a,b):return sum(z*w for z,w in zip(a,b))
def n2(v):return dot(v,v)
def norm(v):return sqrt(n2(v))
def near(v,d):return tuple(d*round(y/d) for y in v)
def hole(q):
    r=q[-1]
    # Samples the lune using longitudinal slices. It need not be uniform.
    t=max(0,r/2-1)+(1+r/2-max(0,r/2-1))*rng.random()
    inner=max(0,1-(t+r/2)**2);outer=max(0,1-(t-r/2)**2)
    rad=sqrt(inner+(outer-inner)*rng.random())
    from math import cos,sin
    y=2*pi*rng.random()
    return (rad*cos(y),rad*sin(y),t-r/2)
def exchange():
    maxK=0
    for _ in range(3000):
        r=10**rng.uniform(-3,1.7)
        q=(0,0,r);a=hole(q);b=hole(q)
        v=plus(q,a,b);t=norm(v)
        gap=lambda q,z:(n2(plus(q,z))-n2(z))/2
        A1,A2=gap(q,a),gap(q,b)
        B1,B2=gap(v,neg(b)),gap(v,neg(a))
        D=A1+A2
        assert A1>0 and A2>0 and B1>0 and B2>0
        assert abs(D-dot(q,v))<1e-9 and abs(D-B1-B2)<1e-9
        assert 0<D<=r*t*(1+1e-8)
        assert r<4 or D>=r*r/2
        assert t<4 or min(B1,B2)>=t*t/4
        K=1/(r*r*t*t*D)
        assert K<=D**(-3)*(1+1e-8)
        maxK=max(maxK,K*D**3)
        B,m0,Q,G,RR=100.,.001,.01,.00004,9.
        def cut(r):
            return (Q<r<=RR)*(exp(-r*r/(4*B*B))-exp(-r*r/(4*m0*m0)))
        loss=1-cut(t)*cut(r)*D/(D+4*G)
        assert 0<=loss<=1
        assert loss<=sum(float(z<=Q or z>RR)+z*z/(4*B*B)+exp(-Q*Q/(4*m0*m0)) for z in (r,t))+min(1.,4*G/D)+1e-14
        d=.00013
        aq,bq,qq=[near(y,d) for y in (a,b,q)]
        tt=plus(aq,bq,qq)
        for c0,c1 in [(q,qq),(v,tt)]:
            rr=norm(c0)
            assert norm(plus(c0,neg(c1)))<=9*d
            chi=min(4,n2(c0)/n2(c1)) if n2(c1) else 0
            assert abs(chi-1)<=min(3,100*d/rr)+1e-12
        dev=lambda P:abs(n2(P)-1)/2
        for A0,y,z in ((B1,aq,bq),(B2,bq,aq)):
            bb=dev(plus(y,qq))+dev(z)
            assert abs(A0-bb)<=100*(1+t)*d
            if bb<.02*norm(tt):
                assert t<=4 and A0/t<=.02+501*d/t
    print("exchange phase samples",3000,"max K*D^3",format(maxK,'.12g'))
    for U in [m(".01"),m(".5"),m(3)]:
        j0=mp.quad(lambda v:U*v/(U+v)**3,[0,1,mp.inf])
        assert abs(j0-m(".5"))<m("1e-34")
        # Regulated gap loss for 0 < v < 3.
        for y in [m(".01"),m(".1"),m("1.5")]:
            j1=mp.quad(lambda v:U*v/(U+v)**3*y/(U+v+y),[0,y,3])
            assert j1<=m(".5")*min(1,y/U)
    print("exchange slice checks OK")
if __name__=="__main__":
    constants()
    ring()
    exchange()
    print("PASS (numerical only)")
