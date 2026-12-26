"""Small-case checks of the real-variable estimates in the sharp Lean modules."""
import mpmath as m
from itertools import product
m.mp.dps=50
def primitive(u):
    t=m.pi/2-m.atan(u)
    a=u/(1+u*u)
    b=1/(1+u*u)
    return -(t**3/6+t**2*a/2+5*t/4-3*t*b/2-5*a/4)
def ringrow(k,x,v):
    return 8*x*(4*x*x*m.log1p(k*v/(4*x*x))-k*v)/(k*k)+v*v/x
cases=0
maxima=[0]*4
assert abs(-primitive(0)-m.pi*(m.pi**2-6)/48)<1e-45
for u,x in product(map(m.mpf,["1e-5",".3","1","15","300"]),map(m.mpf,["1e-4",".03",".2",".5"])):
    D=1+u*u
    f=1-u*m.atan(1/u)
    assert abs(m.diff(primitive,u)-f**2/D**2)<1e-45
    h=lambda t:t/(t*t+u*u)
    ell=lambda t:(1-(t-x)**2)/(4*x)
    line=lambda t: 1/D+(t-1)*(u*u-1)/(D*D)
    def strips(F):
        return (m.quad(lambda t:ell(t)*F(t),[1-x,1+x])
                -m.quad(lambda t:t*F(t),[1-x,1]))
    assert abs(strips(line)+x*x/(3*D*D))<1e-45
    for j in range(-16,17):
        t=1+x*j/16
        err=abs(h(t)-line(t))*D/x**2
        maxima[0]=max(maxima[0],err)
        assert err<=16
    d=strips(h)
    err=abs(d+x*x/(3*D**2))*D/x**3
    maxima[1]=max(maxima[1],err)
    assert err<=96 and abs(d)*D<=100*x*x
    R=f+d
    for k in map(m.mpf,["1e-9","1e-4",".01",".25"]):
        diff=ringrow(k,x,R)-ringrow(k,x,f)
        err=abs(diff)*D/x
        assert err<=800
        maxima[2]=max(maxima[2],err)
        err=abs(diff+k*f*f/(6*x*D*D))*D/(k+k*k/x**3)
        assert err<=30000
        maxima[3]=max(maxima[3],err)
        cases+=1
print("primitive and strip moments verified numerically")
print("ring cases",cases)
print("normalized maxima (response integrand, strip, low, middle)")
print(*[m.nstr(y,12) for y in maxima])
print("PASS (numerical only)")


def f(u):
    return 1-u*m.atan(1/u)
def long_S(u):
    return (1+f(u))/(1+u*u)-3*f(u)
def anti(u):
    t=m.pi/2-m.atan(u)
    return -t+u*t*t+t**3/3-u*(1-u*t)**2/2
tests=0
for u in map(m.mpf,["1e-6",".01",".3","1","3","10","500"]):
    assert abs(m.diff(anti,u)-(f(u)*long_S(u)+m.mpf("1.5")*f(u)**2))<1e-42
    assert abs(long_S(u))<=5/(1+u*u)
    for k in map(m.mpf,["1e-5",".1",".75"]):
        r=m.quad(lambda q:q*f(u)/(q*q+k*f(u)),[0,m.sqrt(k*f(u)),1])
        assert abs(r-f(u)/2*m.log((1+k*f(u))/(k*f(u))))<1e-40
        assert abs(r+m.log(k)*f(u)/2)<=1
        for q,R in product(map(m.mpf,["1e-4",".2",".95","4"]),[f(u),m.mpf(".1"),m.mpf("1.5")]):
            L=lambda y:q*y/(q*q+k*y)
            assert abs(L(R)-L(f(u)))<=abs(R-f(u))/q
            tests+=1
print("insertion derivative, radial integral and kernel bounds",tests)
print("PASS (numerical only)")

