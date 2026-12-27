"""Numerical and finite algebra tests for proof/jitter.md."""
from itertools import permutations,product
from math import pi,factorial,comb,exp
from fractions import Fraction as Fr
import numpy as np
rng=np.random.default_rng(1816204)
# Compute the coefficient of z_1^2 ... z_m^2 in the Taylor polynomial
# for a collinear path. Only the local power is needed at each new vertex.
def path(p):
    a=[Fr(1),Fr(0),Fr(0)]
    for i,j in zip(p,p[1:]):
        h=abs(i-j)
        y=[Fr(0)]*3
        # (h+sig*(z_j-z_i))^-3
        for t in range(3):
            u=2-t
            for v in range(3):
                r=u+v
                y[v]+=a[t]*comb(r+2,2)*comb(r,u)*(-1)**u*Fr((-1 if j>i else 1)**r,h**(r+3))
        a=y
    return a[2]*(2**len(p))
for m in (3,4,5,6):
    z=[path(p) for p in permutations(range(m))]
    assert min(z)>0
    trace=(-1)**(m-1)*(2+(-2)**(m-1))/(3*(4*pi)**(m-1))
    t=trace*float(sum(z))
    assert t>2**(-4*m*m)
    print('m, smallest scalar mixed derivative, normalized sum',m,float(min(z)),t)
    assert 12*m*factorial(2*m+1)*128**(2*m+1)<2**(60*m*m)
    assert factorial(m)*20**(m-1)<2**(10*m*m)
assert (4*pi/3)**2/20**3/32**3/800**2/2>2**-50
for l in range(1,80):
    assert l*l**l*2**(l-1)/factorial(l)<12**l
# Proper marginal match and chi-square bound in a 3-group toy model.
m=3
beta=.08
Z=np.array(list(product((-1.,1.),repeat=m*3)))
buttons=Z.reshape(-1,3,m).prod(-1)
bias=np.array([[1.,.2,-.8],[-.8,.8,.2],[-.2,-1.,.6]])
r=np.mean(np.prod(1+beta/2*buttons[:,None,:]*bias[None,:,:],axis=2),axis=1)
err=0.
for mask in product((0,1),repeat=m*3):
    if sum(mask)<2*m:
        v=np.prod(Z[:,np.array(mask,dtype=bool)],axis=1)
        err=max(err,abs((r-1)@v/len(v)))
x=3*beta**2/4
dist=abs(r-1).mean()/2
assert err<1.e-13 and 0<dist<x and np.mean((r-1)**2)<=exp(x)-1-x
print('max low-order discrepancy, total variation, upper',err,dist,x)
# Conditional sign realization of perturbed law
a=rng.uniform(-1,1,size=5)
b=.01
z=0
for signs in product((-1.,1.),repeat=5):
    z+=(1+16*b*np.prod(signs))*np.prod(1+a*signs/2)/32
assert abs(z-(1+b*np.prod(a)/2))<1.e-15
print('hidden sign density discrepancy',z-1-b*np.prod(a)/2)
# Conditional density distortion along triangular coupling.
for b in [2.**-10,2.**-14,.25]:
    z=rng.uniform(-1,1,size=(18,18,18))
    z=(z-np.mean(z))/2
    a=1+b*z/2
    for q in range(3):
        r=a.sum(axis=tuple(range(q+1,3)))
        r/=r.mean(axis=q,keepdims=True)
        assert np.max(abs(r-1))<2*b
        assert np.max(abs(np.cumsum(r-1,axis=q)/18))<2*b
# derivative estimate for a finite sum with small signed terms
from itertools import product
loss=rng.random(7)
def F(z,h):
    v=0
    for w,c in zip(list(product((0,1),repeat=3))[1:],loss):
        p,q=np.where(w,z,1-z),np.where(w,h,-h)
        v+=c*p.prod()*(q/p).sum()
    return v
h=np.array([1.,1.1,1.2])
d=np.array([.125]*3)
for q in range(30):
    weights=rng.uniform(-1.,1.,10)
    weights[0]+=1.-sum(weights)
    delta=1.e-7
    A=0
    for a,b in product(weights,repeat=2):
        A+=a*b*F(d+delta*rng.uniform(-1,1,3),h+delta*rng.uniform(-1,1,3))
    assert A>.001*sum(loss)
print('example of biased derivative, reference',A,F(d,h))
print('PASS')
