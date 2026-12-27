"""Check the sign counterexample at a non-extremal allowed value.
The exact argument is in refs/sign.md.
"""
from math import sqrt,pi,asin,sin,cos
import numpy as np
def step(e,g,h,L):
    rho=h*(1+g)
    q=sqrt(rho*e)
    c=cos(q*L);s=sin(q*L)
    return np.array([[c,rho*s/q],[-q*s/rho,c]])
def mono(e,h):
    return step(e,h,4,1)@step(e,h,1,2)
r=asin(sqrt(8)/3)
a=(r/2)**2;b=((pi-r)/2)**2
print('angle, acoustic edges, ratio',r,a,b,b/a)
g=.05;g1=.025
a1=a/(1-g1);ag=a/(1-g);bg=b/(1+g)
a2=(a1+ag)/2
assert a<a1<a2<ag<bg and ag-a1<bg-ag
print('a,a1,a2,a(g),b(g),b',a,a1,a2,ag,bg,b)
f=a/(1-.8*g)
assert a2<f<ag
print('allowed value, eigenvalue, distances from excluded endpoints',-.8,f,f-a1,bg-f)
q=3
for n in [1,2,3,16]:
    M=np.linalg.matrix_power(mono(f,-.8*g),2*n)
    v=np.linalg.svd(M-np.eye(2),compute_uv=False)[-1]
    print('torus side, smallest singular of full monodromy minus I',2*q*n,v)
    assert v<1e-11
for z in (.01,a,(a+b)/2,b,b+.01):
    v=np.trace(mono(z,0))/2
    assert abs(v-1+2.25*sin(2*sqrt(z))**2)<1.e-14
    print('energy, half trace',z,v)
# Closed-form tests of the correct interval and the two-sided tail used for FK.
for h in np.linspace(-g1,g,32):
    assert a/(1+h)<=a1+1e-12 and b/(1+h)>=bg-1.e-12
for y in [.125,.25,.375,.875,1.]:
    x,w=np.polynomial.legendre.leggauss(5)
    z=1-y/2+x*y/2
    val=y*sum(w*(1-z)**3)
    print('width, symmetric law endpoint tail',y,val)
    assert abs(val-y**4/2)<1.e-14
print('all checks passed')

