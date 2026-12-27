"""Complex directional response, scale checks, two-point energy and crossing tests."""
from math import sqrt,pi,log2
import numpy as np
rng=np.random.default_rng(764323)
N=40000
p=rng.normal(size=(N,3,2))
p/=np.linalg.norm(p,axis=(1,2))[:,None,None]
p[0]=[[sqrt(1/3),0],[0,sqrt(2/3)],[0,0]]
A=p@p.transpose(0,2,1)-np.eye(3)/3
I=np.eye(3)
q=I+.04*rng.uniform(-1,1,(N,3,3))
q[0]=I
r=np.linalg.norm(q,axis=2)
n=q/r[:,:,None]
a=n@A
b=(a*n).sum(2)
grad=(5*b[:,:,None]*n-2*a)*3/(4*pi*r[:,:,None]**4)
val=np.linalg.norm(grad,axis=2)
assert val[0,0]<1e-12
assert np.min(np.linalg.norm(A,axis=(1,2)))>=1/sqrt(6)-1e-12
assert np.min(np.linalg.svd(n,compute_uv=False))>=.76
assert .96<=r.min()<=r.max()<=1.05
assert np.min(val.sum(1))>=.12
# differences of actual projected pair energies
v=rng.normal(size=q.shape)
def energy(d):
    r=np.linalg.norm(d,axis=2)
    b=(d@A*d).sum(2)
    return -3*b/(4*pi*r**5)
err=abs((energy(q+1e-6*v)-energy(q-1e-6*v))/(2.e-6)-(grad*v).sum(2)).max()
assert err<1e-7
print("min triad, single cancellation, diff. error",val.sum(1).min(),val[0,0],err)
low=6*.76/(4*pi*1.05**4*sqrt(6))
a=12*12/(4*pi*(.15*64)**4)
b=18*12*68/(4*pi*(.7*64)**4)
c=2*.04*(4*pi*.4**3/3)**2*.1*1e-8/64**3
assert sqrt(2)/8-1.08/64>.15
assert (.99-2*(1/8+.54/64))>.7*.99
assert low>.12 and a+b<.003 and c>2e-17
assert 1/8+1/64<1/6
assert 1/8+(.54+.45)/64<1/6
d=1e-32
assert 1e8*d<1.e-18
print("lower, losses, response, derivative error allowance",low,a,b,c,1e8*d)
v0=(4*pi/3)**2/(32**3*160**3)/(2*6400**2)
assert v0>2.**-70
print("per visit mass",v0)
assert 4*20*pow(2.,-80)<1e-12
# A rank-two matrix of trace one can be exactly stationary at one bearing.
m=np.diag([1/3,2/3,0.])
assert abs(np.trace(m)-1.)<1.e-10 and np.linalg.det(m)==0.
for k in [2,4,12,24,40]:
    N=3*k
    s=np.arange(N)
    d=np.minimum(s,N-s)
    x=(s%3).astype(float)
    x=np.exp(4*x)
    x/=x.sum()
    w=x[:,None,None]*x[None,:,None]*x[None,None,:]
    D2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
    conv=np.fft.ifftn(abs(np.fft.fftn(w))**2).real
    assert (conv*D2).sum() >= (N**2-9)/4-1e-10
    assert conv[0,0,0]*k**3<=1+1.e-9
print("ordered energy inequalities passed")
for N in [2,3,9,12]:
    for k in range(100):
        w=rng.exponential(size=(N,)*3);w/=w.sum()
        d=np.minimum(np.arange(N),N-np.arange(N))
        Q2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
        C=np.fft.ifftn(abs(np.fft.fftn(w))**2).real
        rad=np.sqrt(Q2.max())
        for r in [1,2,rad]:
            p=C[Q2>r*r].sum()
            assert (1-p)<=C[0,0,0]*(2*r+1)**3+1e-10
            assert abs(C.sum()-1)<1e-10
        if k==0:
            assert np.allclose(C[1,1,0],np.sum(w*np.roll(w,(1,1),(0,1))))
print("participation vs diameter inequalities passed")
# Holder loss and subadditive summations used for the energy distribution.
for m in [16,128,8192]:
    w=rng.pareto(.89,(m,7));q=rng.random((m,7))
    Y=(q*w)**.75
    r=7/6
    assert (np.mean(Y.sum(1)**r))**(1/r)<=np.sum((np.mean(Y**r,axis=0))**(1/r))
    h=(w.max(1)>200).astype(float)
    assert np.mean(Y.sum(1)*h) <= np.mean(Y.sum(1)**r)**(1/r)*np.mean(h)**(1/6)+1e-10
print("crossing moment and rare set estimates passed")
