"""A finite-band check of noncommuting slow amplitudes in the fast-mode expansion,
and a boxwise laminate test in a rotated frame."""
from itertools import product
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(24)
I=np.eye(3)
n=np.array([2.,-1.,1.])
S=np.diag([.5,.3,-.4])
C=np.array([[.2,.4,.2],[.4,-.3,0.],[.2,0.,-.6]])
V={(1,0):S,(1,1):1j*C,(-1,0):S,(-1,-1):-1j*C}
p=np.array([.12,.29,.5])
nu=np.array([.4,-.5,.27])
def jet(n,p):
    v=[-np.outer(n,n),-np.outer(n,p)-np.outer(p,n),I-np.outer(p,p)]
    for j in range(3):
        if j>0:v[j]-=2*(n@p)*v[j-1]
        if j>1:v[j]-=(p@p-1)*v[j-2]
        v[j]/=n@n
    return v
def P(y):return (y@y-1)*I-np.outer(y,y)
def add(d,key,v):d[key]=d.get(key,0)+v
def slow(t):
    f=rng.normal(size=3)+1j*rng.normal(size=3)
    f=f/norm(f)
    M={(0,0):f}
    # V(t) has amplitude t^2, weights contain one slow Fourier shift
    # Include nonzero fast modes through t^4 in J, with up to two steps.
    one={};two={}
    for (i,j),a in V.items():
        x=[b@a@f for b in jet(i*n,p+j*nu)]
        add(one,(i,j),sum(t**(2+k)*u for k,u in enumerate(x)))
        for (l,m),b in V.items():
            if i+l:
                add(two,(i+l,j+m),t**4*jet((i+l)*n,p+(j+m)*nu)[0]@b@x[0])
    for d in [one,two]:
        for key,y in d.items():add(M,key,y)
    A={}
    for (i,j),z in M.items():
        add(A,(i,j),P(p+j*nu+n*i/t)@z)
        for (l,m),b in V.items():
            add(A,(i+l,j+m),-t**2*b@z)
    e=np.sqrt(sum(norm(u)**2 for (i,j),u in A.items() if i!=0))
    D={(0,0):P(p)@f}
    for (i,j),a in V.items():
        for (l,m),b in V.items():
            if i+l==0:add(D,(0,j+m),-t**4*b@jet(i*n,p+j*nu)[0]@a@f)
    slow_err=max(norm(A[key]-u) for key,u in D.items())
    print("t",t,"high residual / t^3",e/t**3,"slow residual / t^5",slow_err/t**5)
    assert e<100*t**3 and slow_err<100*t**5
for t in [.2,.05,.0125,.003125]:slow(t)
worst=0
for delta in [.5,.3,.05,.005,.0001]:
    d=delta/1024
    for _ in range(50):
        basis=np.linalg.qr(rng.normal(size=(3,3)))[0]
        m=1+rng.uniform(-2*d,2*d)
        a=m+d*d*rng.uniform(-5,5,3)
        F=m+10*d*d
        r=np.sqrt(1-a/F)
        c=1+delta/2
        E=0
        for s in product([-1.,1.],repeat=3):
            fact=np.array(s)*r
            dielectric=c*F*np.prod(1+fact)
            assert 1<dielectric<1+delta
            E+=dielectric*basis@np.diag(1-fact)@basis.T/8
        worst=max(worst,norm(E-c*basis@np.diag(a)@basis.T))
        assert max(r)<=5*d
print("max rotated local corrector flux error",worst)
assert worst<1e-12

