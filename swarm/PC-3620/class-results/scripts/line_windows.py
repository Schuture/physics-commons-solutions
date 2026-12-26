"""Checks for the two-parameter analytic Schur complement in one space dimension."""
import numpy as np
import scipy.linalg as la
from scipy.optimize import root
from itertools import product
from scipy.special import roots_legendre
rng=np.random.default_rng(2026334)
# A few shells with small separations in a local rectangle.
c=.64
s=.00032
d=.04*s
p=np.r_[c+s*np.array([-.157,.17,.22]),-c+s*np.array([-.027,.084]),.01,-3.,c+33*s, -c+39*s]
n=len(p)
np0,nm=3,2
nz=np0+nm
pos=np.arange(np0)
neg=np.arange(np0,nz)
off=np.arange(nz,n)
a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
a=a+a.conj().T
a/=la.norm(a,2)
def mat(x,y):
    return np.diag(p**2-c**2+2*p*x-y)-d*a

def schur(x,y):
    h=mat(x,y)
    lift=np.vstack((np.eye(nz),-la.solve(h[nz:,nz:],h[nz:,:nz])))
    return (h@lift)[:nz],lift
def pairs(z,i,j,vec=False):
    x,y=s*np.array(z)
    S,L=schur(x,y)
    ep,up=la.eigh(S[:np0,:np0])
    em,um=la.eigh(S[np0:,np0:])
    if vec:
        u,v=up[:,i],um[:,j]
        return u,v,L[:,:np0]@u,L[:,np0:]@v
    return np.array([ep[i],em[j]])/s
G=[]
Z=[]
freq=[]
J=[]
for i,j in product(pos,np.arange(nm)):
    sol=root(pairs,[0.,0.],args=(i,j))
    assert max(abs(sol.fun))<1.e-8 and max(abs(sol.x))<1
    u,v,U,V=pairs(sol.x,i,j,True)
    G.append(np.kron(U,V.conj()))
    Z.append(np.kron(u,v.conj()))
    freq.append(sol.x)
    h=1.e-5
    deriv=np.array([(pairs(sol.x+e*h,i,j)-pairs(sol.x-e*h,i,j))/(2*h) for e in np.eye(2)])
    J.append(-np.linalg.det(deriv))
G,Z=np.stack(G,1),np.stack(Z,1)
Delta=(2*(p[:,None]-p[None,:])).ravel()
D=G.conj().T@(Delta[:,None]*G)
small=(2*(p[pos,None]-p[None,neg])).ravel()
A=Z.conj().T@(small[:,None]*Z)
print('preimages',len(J),'det orthogonality and derivative err %.6g'%abs(D-np.diag(J)).max())
print('frame norm %.8g, min Jacobian %.8g, Gram correction %.5g'%(la.norm(Z,2),min(J),la.norm(D-A,2)))
assert abs(D-np.diag(J)).max()<1.e-7
assert min(J)>1 and la.norm(D-A,2)<.1*la.norm(Z,2)**2
assert la.norm(Z/np.sqrt(J)[None,:],2)<1
# Spectral weights in the local rectangle, continuous quadrature.
f=rng.normal(size=(np0,nm))+1j*rng.normal(size=(np0,nm))
for k in (32,80):
    z,w=roots_legendre(k)
    t=.13*s
    tot=0.
    for i,j in product(range(k),repeat=2):
        x=s*z[i]
        y=2*s*z[j]
        S,L=schur(x,y)
        ep,up=la.eigh(S[:np0,:np0])
        em,um=la.eigh(S[np0:,np0:])
        f2=abs(up.conj().T@f@um)**2/((abs(ep[:,None])+t)*(abs(em[None,:])+t))
        tot+=2*s*s*w[i]*w[j]*f2.sum()
        B=-d*a[:np0,np0:nz]
        assert la.norm(S[:np0,np0:nz]-B,2)<.2*d*d/s
        assert la.norm(L[nz:],2)<d/s
    print('two variable average k=%d %.7g ratio %.6g'%(k,tot,tot/((2*np.log(1+4*s/t))**2*la.norm(f)**2)))
    assert tot<(2*np.log(1+4*s/t))**2*la.norm(f)**2
# Monotone crossing and exact lifting. Test inertia with actual small distances.
rat=[]
for k in range(500):
    x,y=rng.uniform(-s,s),rng.uniform(-2*s,2*s)
    S,L=schur(x,y)
    h=mat(x,y)
    assert np.max(abs(h@L-np.vstack((S,np.zeros((n-nz,nz))))))<1.e-14
    t=.99*min(abs(la.eigvalsh(h)))
    assert min(abs(la.eigvalsh(S)))>t
    diag=la.block_diag(S[:np0,:np0],S[np0:,np0:])
    e,u=la.eigh(diag)
    W=1/np.sqrt(t+abs(e))
    norm=la.norm(W[:,None]*(u.conj().T@(S-diag)@u)*W[None,:])**2
    assert (abs(e)<t/3).sum()<=8*norm
    X=np.diag(2*p)
    dS=L.conj().T@(X+2*x*np.eye(n))@L
    assert min(la.eigvalsh(dS[:np0,:np0]))>.6 and la.norm(dS,2)<3.
    for z in np.linspace(-1,1,5):
        k0=c+s/2*z
        for a0 in (-1,1):
            y0=k0**2-c**2-s**2
            S0,_=schur(a0*s,y0)
            inds=abs(p[:np0]-k0)<=s/4
            if np.any(inds):
                val=la.eigvalsh(a0*S0[:np0,:np0][inds,:][:,inds])[0]
                rat.append(val/s)
assert min(rat)>.2
print('crossing min endpoint margin / s %.7g'%min(rat))
# Sum the sizes of the two momentum windows across bin centres,
# integrated in k by unfolding. One large transfer is counted exactly once per path.
mx=0.
for s in [1.e-4,2.e-5]:
    c0=np.arange(.4,1,s)
    for i in range(250):
        q=rng.uniform(.4,2.5)
        L,M=32*s*2.**rng.integers(0,9,2)
        lo=np.maximum(c0-L,q-c0-M)
        hi=np.minimum(c0+L,q-c0+M)
        ratio=np.maximum(hi-lo,0).sum()/(10*L*M/s)
        mx=max(ratio,mx)
        assert ratio<1
    for i in range(10000):
        c=rng.uniform(.4,1.)
        r=rng.integers(1,15)
        L=32*s*2**r
        p0=c+rng.choice([-1,1])*rng.uniform(L/2,L)
        if p0<0:
            continue
        a0=abs(p0**2-c*c)
        assert (2*p0+2)*s/a0<.23
        assert L/(a0-2*(p0+1)*s)<8
        assert p0*L/(a0-2*(p0+1)*s)<4
print('worst integrated window ratio %.7g'%mx)
assert sum(16/(32*2.**(r/2)) for r in range(1,200))<2
assert 2*8*4*2*100*(200**2)*18<=1.e11
print('PASS')
# Size of excluded intervals, nearest sums and asymptotic choices for the application.
for power in (1,2,3,5,15,40):
    for N in (1,4,7,41,150):
        s=1.e-4/(1+N)
        assert 4*70*s*N <.04
        for delta in (1.e-5*s,.3e-6*s,1.e-12*s):
            y=np.log(2/delta)
            logt=np.log(1.e16)+2*np.log(power+1)+2*np.log(y)+2*np.log(delta)+2*power*np.log(2*delta/s)
            assert np.log(3)-logt<=4*(power+1)*y
            assert 1.e11*16/1.e16<.001
            if logt<np.log(delta):
                assert np.exp(logt-np.log(delta))<1
assert 1.6e17*4.e8 <1.e26
assert 4.e-8 < .1
print('multistep constants passed')
assert 1.e11*16/2.e15 <.001
assert 1.6e16*4*4.e8 <1.e26
assert 10**26*10**(-16)>200
print('improved depth prefactor passed')
