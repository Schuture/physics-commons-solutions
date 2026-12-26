"""Finite checks on Möbius transforms, complementary intervals and entropy slopes."""
from spin import *

def s(x):
    return np.abs(np.sin(np.pi*x))
def tfunc(a):
    w=np.diff(np.r_[a,a[0]+1])
    return np.log(s(w[0])*s(w[2])/(s(w[1])*s(w[3])))
def mob(x,z):
    v=np.exp(2j*np.pi*x)
    y=np.angle((v-z)/(1-np.conj(z)*v))/(2*np.pi)
    der=(1-abs(z)**2)/abs(1-z.conjugate()*v)**2
    return y,der
rng=np.random.default_rng(26403)
c=1/3
maxerr=np.zeros(4)
for _ in range(200):
    a=np.sort(rng.uniform(size=4))
    z=.75*rng.uniform()*np.exp(2j*np.pi*rng.uniform())
    y,d=mob(a,z)
    y=y+(y<y[0])
    e=np.max(np.abs(s(y[:,None]-y)-np.sqrt(d[:,None]*d)*s(a[:,None]-a)))
    t=tfunc(a)
    dt=abs(t-tfunc(y))
    # pin down every t using arcs (x, b, x, 1-b-2x)
    x=np.arctan(np.exp(t/2))/np.pi
    tdiff=abs(t-tfunc(np.cumsum([0,x,.5-x,x])))
    # zero-mean test removes both one-point summands of the covariance change
    u=rng.normal(size=4);u-=u.mean()
    K=np.log(s(a[:,None]-a)+np.eye(4))
    Kp=np.log(s(y[:,None]-y)+np.diag(d))
    maxerr=np.maximum(maxerr,[e,dt,tdiff,abs(u@(Kp-K)@u)])
print("Möbius distance, cross ratio, test configuration, covariance errors")
print(np.array2string(maxerr,precision=3))
assert max(maxerr)<1e-9

# Smooth height phase on a lifted interval, under translations with winding.
x=np.linspace(0,1,8192,endpoint=False)
def bump(y):
    return np.exp(-1/np.maximum(1e-30,1-y*y))
w=bump((x-.21)/.13)
h=np.cumsum(w)/w.sum()
a=bump((x-.73)/.15);a=2*np.pi*a/a.sum()
assert abs(np.exp(1j*a@h)-1)<1e-12
assert np.max(abs(h[np.where((x>.4)&(x<.9))]-1))<1e-12
print('Winding commutation phase for separated arcs',f'{abs(np.exp(1j*a@h)-1):.3g}')
print('N    n       r       S(n)-S(r)        chord prediction       n*backward slope     slope prediction')
for n in [6,8,10,12,14,16]:
    v=ground(n)[1]
    entvals=np.array([ent(reduce(v,n,range(k))) for k in range(n//2+1)])
    diff=np.diff(entvals)
    for m in range(2,n//2+1):
        for r in range(1,m):
            sl=(entvals[m]-entvals[r])/(m-r)
            assert sl>=diff[m-1]-1e-10 and sl<=diff[r]+1e-10
    for m in [n//3,n//2]:
        r=max(m//2,1)
        print(f"{n:2}  {m:3}   {r:4}      {entvals[m]-entvals[r]:14.9f}       {c*np.log(s(m/n)/s(r/n)):14.9f}        {m*diff[m-1]:14.9f}      {c*np.pi*m/n/np.tan(np.pi*m/n):14.9f}")
# Check the concavity difference quotients uniformly up to the midpoint
for n in [30,40,500,1000]:
    t=np.arange(1,n)/n
    a=c*np.log(s(t))
    diff=np.diff(a)
    slope=c*np.pi*t[1:-1]/np.tan(np.pi*t[1:-1])
    assert np.min(n*t[1:-1]*diff[:-1]-slope)>-1e-11
    assert np.min(slope-n*t[1:-1]*diff[1:])>-1e-11
print('PASS')
