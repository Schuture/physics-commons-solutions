"""Checks of local partial fractions and scale-dependent phase estimates."""
import numpy as np
from math import pi,log,sqrt,exp,ceil
from scipy.special import logsumexp
rng=np.random.default_rng(7032)
def local(z):
    m=len(z)
    j=np.arange(3*m)
    ext=np.pad(z,m)
    v=np.arange(m)+m
    dist=j-v[:,None]
    reciprocal=np.where(dist==0,0,1./np.where(dist==0,1,dist))
    H=reciprocal@ext
    total=0
    err=0.
    dmin=1.e6
    for sign in [1,-1]:
        theta=.5+sign*ext/.90
        den=j-j[:,None]
        den=1./np.where(den==0,1,den)
        np.fill_diagonal(den,0.)
        vals=np.log(theta)+np.log1p(theta*den).sum(axis=1)
        err=max(err,abs(np.exp(vals).sum()-theta.sum()))
        assert err<1.e-8
        dmin=min(dmin,np.min(vals[v]-sign*H/.9))
        assert dmin>-14.
        total+=np.exp(vals).sum()
    assert logsumexp(2*abs(H))<log(1.e13)+1.8*log(m)
    return err,dmin,np.exp(2*abs(H)).sum()/m**1.8
for m in [2,5,17,49,111,275]:
    out=np.array([local(x) for x in [
        np.full(m,.437),.437*np.sign(np.arange(m)-m*.45),
        .437*(-1.)**np.arange(m),rng.uniform(-.437,.437,m)]])
    print(m,'max partial fraction error, minimum log margin, max scaled sum',
          *('%.6g'%x for x in [out[:,0].max(),out[:,1].min(),out[:,2].max()]))
assert .5-.437/.90>.014
assert (6*exp(14))**1.8<1.e13
assert exp(2*.874*(sum(1/i for i in range(1,13))+log(2)))<1000
assert 26*exp(.37)<40
for D in [14,55,310]:
    N=7*D+10
    d=np.arange(N)[None,:]-np.arange(N)[:,None]
    c=np.where((abs(d)>12)&(abs(d)<=D),1/np.where(d==0,1,d),0.)
    M=np.where((abs(d)>0)&(abs(d)<=D),1/np.where(d==0,1,d),0.)
    vec=np.r_[:N]
    for z in [rng.uniform(-.437,.437,N),.437*np.sign(vec-4*D),np.full(N,.437)]:
        t=np.exp(2*abs(c@z))
        assert all(np.sum(t[i:i+D])<1.e18*D**1.8 for i in range(0,N,D))
        near=M@z
        r=1
        while r<=D:
            ids=np.arange(r-1,min(2*r-1,D))
            h=M[ids,:4*r]@z[:4*r]
            localH=1./np.where(d[ids,:4*r]==0,1,d[ids,:4*r])
            localH[d[ids,:4*r]==0]=0
            assert np.max(abs(near[ids]-localH@z[:4*r]))<.437*log(D/r)+2
            assert np.sum(t[ids]/(ids+1))<=1.e20*D**.874
            r*=2
        assert np.sum(t/(vec+1))<1.e20*D**.874
    print('D',D,'weighted sum and block averages checked')
def phi(x):
    return 1+np.sqrt(L)*np.minimum(np.sqrt(x),1/np.sqrt(x))
for L in [12.,40.,90.,942.]:
    # Evaluate via log-scale to cover all possible placements of a dyadic maximum.
    j=np.arange(1,ceil(12*L)+1)
    for omega in np.linspace(-1,13*L,61):
        f=1+np.sqrt(L)*np.exp(-.5*abs(omega-j*log(2)))
        assert f.sum()<20*L and (f*f).sum()<40*L
    X=np.logspace(-12,16,200)
    for c in [.25,.5,.68,1.8,2.,3.,4.]:
        assert max(phi(c*X)/phi(X))<=2
    # Split the large translation scales at h = T/(1000 L A)^2.
    for a in [1.,5.,1.e4]:
        for H in [10.**(-j) for j in range(2,13)]:
            v=2.**np.arange(0,30)
            l=H/(2*v)
            large=l>(1000*L*a)**(-2)
            assert v[large].sum()<=(1000*L*a)**2*H
            v=v[~large]
            l=l[~large]
            cst=1.e4*np.sqrt(12*v/H)
            norm=np.linalg.norm((2*l+H*20*a*phi(1.e5*l)*np.sqrt(l))*cst/.95)
            assert norm<=1.e5*sqrt(H)+1.e7*a*sqrt(L)*H
    print('log n',L,'dyadic bounds and detuning groups checked')
# Small example of real-linear first order evolution with off-diagonal rotation.
L=15.
T=500.
step=.01
k=.83
x=np.arange(512)*step
B=.026*np.sin(1.716*x)+.012*np.sin(2.9*x+.21)
U=1.
Z=.8+.4j
values=[[U,Z]]
for t,b in zip(x,B):
    p=np.exp(2j*k*t)
    W=Z/p
    c=np.cosh(2*b*step)
    s=np.sinh(2*b*step)
    U,Z=c*U+s*W.real,p*(s*U+c*W.real+1j*W.imag)
    values.append([U,Z])
values=np.array(values)
zmax=np.max(np.linalg.norm(values,axis=1))
intB=np.r_[0,np.cumsum(step*B*np.exp(2j*k*x))]
incr=[]
for h in 2**np.arange(10):
    norm=phi(k*h*step)*sqrt(h*step/T)
    incr.append([np.max(abs(intB[h:]-intB[:-h]))/norm,
                 np.max(np.linalg.norm(values[h:]-values[:-h],axis=1))/norm])
K,H=np.max(incr,axis=0)
assert H<20*K*zmax
print('evolution',K,H,H/(20*K*zmax))
# Scalar margins in logarithmic variables.
lg=6000.
def less(c,p,d,q):
    assert log(c,10)+p*lg<log(d,10)+q*lg and p<=q
less(1.e32,.874+.01,1,1)
less(1.e32,.8+.01,1,1)
less(1.e6,.51,1,.53)
less(3.e11,.5,.01,.51)
less(3.e11,1.5-1.53,.001,0)
less(1.e8,1.51-1.53,.01,0)
less(1.e8,.5-1.03/2,.005,0)
less(4*125*1.e6,.5-10.,1.,-9.)
less(125*1.e7,1.53+1.-6.7,1,-4.15)
less(2.612,13.4-4.189**2/1.306,1,0)
less(1.e11,1.03+2*1.53-4.15,.0001,0)
less(1.e7,1.03+1.01-6.6,.0001,0)
less(4,-6.7,.5,-6.6)
less(1.,-9.,.5,-6.6)
less(1.e7,1.+1.03-4.15,.01,0)
assert .333*sqrt(160/(1+log(2.04)/(lg*log(10))))>4.20
assert .603/160.1>.00375
print('tail, contrast and width',4.189**2/2.612,.333*sqrt(160/(1+log(2.04)/(lg*log(10)))),.603/160.1)
print('envelope checks passed')
