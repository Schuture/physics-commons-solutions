"""Finite tests of the scalar order argument, Sections 50-54.

The null directions are complex and use the bilinear quadratic form.
The small polynomial, sign, torus and scale models test identities or
bounds, not realizability of all their coefficients by an indicator.
"""
import numpy as np
import itertools
import math
from scipy.special import factorial

rng=np.random.default_rng(294150)
print("Null directions and harmonic projections")
for d in (2,3):
    F=np.linalg.qr(rng.normal(size=(d,d)))[0]
    n=F[:,0]+1j*F[:,1]
    assert abs(n@n)<2e-14
    # amplitudes of two periodic choices on a common reciprocal mesh
    h=np.array([v for v in itertools.product(range(-3,4),repeat=d)
                if any(v) and sum(np.square(v))>=2],float)
    w=np.prod(np.cos(.8*h),axis=1)**2
    b=np.sum(h*h,1); a=h@n
    poles=-.5*b/a
    diff=np.abs(poles[None,:]-poles[:,None])+np.diag(1+np.abs(poles))
    i=np.argmin(np.abs(poles)+np.where(w>.05,0.,1e3))
    rr=min(diff[i])*.11
    z=poles[i]+rr*np.exp(2j*np.pi*np.arange(96)/96)
    def f(z): return np.sum(w/(b+2*z[...,None]*a),axis=-1)
    res=np.mean((z-poles[i])*f(z))
    err=abs(res-w[i]/(2*a[i])); assert err<1e-10
    # harmonic part of (x.h)^n projected by trace subtraction
    # H_j(P) = sum_i c_i (x.x)^i (lap^i P)
    t=.037
    tay=sum(np.sum(w*(-2*t*a/b)**m/b) for m in range(13))
    etay=abs(tay-f(np.array(t)))
    assert etay<1e-12
    degree=6; c=[1.]
    for l in range(1,1+degree//2):
        c.append(-c[-1]/(2*l*(d+2*degree-2*l-2)))
    def harmonic(x):
        v=np.asarray(x); X=np.sum(v*v,-1)
        return sum(c[l]*X[...,None]**l*math.factorial(degree)/math.factorial(degree-2*l)
                  *(v@h.T)**(degree-2*l)*b**l for l in range(len(c)))
    assert np.max(abs(harmonic(n)-a**degree)/(1+abs(a)**degree))<5e-12
    X=rng.normal(size=(6,d)); st=.0003
    lap=sum((-harmonic(X+2*st*e)+16*harmonic(X+st*e)
             -30*harmonic(X)+16*harmonic(X-st*e)-harmonic(X-2*st*e))
             /(12*st**2) for e in np.eye(d))
    rel=np.max(abs(lap))/(1+np.max(np.abs(harmonic(X))))
    print('d',d,'separation',np.min(diff),'residue error',err,'Taylor error',etay,
          'projected Laplacian relative error',rel)
    assert rel<5e-6

print("Torus action and exact reanchoring to the last revealed sign")
# one cut through a lattice, support (-2,0,3) spans < half the period.
# A sign monomial innovates at the last sign in it even with overlaps.
N=17
sign=rng.choice([-1.,1.],N)
q=np.arange(N)*2*np.pi/N
phase=np.exp(1j*np.arange(N)[:,None]*q)
A=phase/np.sqrt(N)
def make(terms,canonical=False):
    X=np.zeros((N,N),complex)
    Y=X.copy()
    for c,m,l,sites in terms:
        j0=max(sites) if canonical else 0
        mm=m-j0; ll=l-j0
        V=np.prod([np.roll(sign,-s+j0) for s in sites],axis=0)
        for j,y in enumerate(V):
            X[(j+mm)%N,(j+ll)%N]+=c*y
            Y+=c*y*np.exp(-1j*q*(j+mm))[:,None]*np.exp(1j*q*(j+ll))/N
    assert np.max(abs(Y-A.conj().T@X@A))<1e-12
    return X
def terms():
    return [(rng.normal(),rng.integers(-5,6),rng.integers(-5,6),ss)
        for ss in [(-2,),(0,),(3,),(-2,0),(0,3),(-2,3),(-2,0,3)]]
u,v=terms(),terms()
X=make(u);Y=make(v)
err=np.max(abs(make(u,True)-X))
Z=np.zeros_like(X)
for c,m,l,ss in u:
    for b,r,s,tt in v:
        for j in range(N):
            Z[(j+m)%N,(j+l-r+s)%N]+=c*b*np.prod([sign[(j+i)%N] for i in ss])*np.prod(
                [sign[(j+l-r+i)%N] for i in tt])
prod=np.max(abs(X@Y-Z))
print('reanchor',err,'product',prod)
assert err<2e-14 and prod<2e-13
# Check covariance equality in canonical representation
from collections import defaultdict
coeff=defaultdict(complex)
k=.38; p=.92
for c,m,l,S in u:
    coeff[tuple(s-max(S) for s in S)]+=c*np.exp(1j*(p*(l-max(S))-k*(m-max(S))))
raw=sum(c*b*np.exp(1j*(p*(s-l)-k*(r-m)+(p-k)*j)) for c,m,l,S in u
        for b,r,s,T in u for j in range(-6,7) if S==tuple(t+j for t in T))
direct=sum(abs(x)**2 for x in coeff.values())
print('pair sum and innovation',raw,direct)
assert abs(raw-direct)<1e-12

print("Cutoff division, scaled Fourier bounds, cancellation across scales")
# q' and q have one real coordinate each in this norm model.
def step(y):
    a=np.exp(-1/np.maximum(y,1.e-7))
    b=np.exp(-1/np.maximum(1-y,1.e-7))
    return a/(a+b)
side=768
Q=np.fft.fftfreq(side)*2*np.pi
x=Q[:,None]; y=Q[None,:]
R=np.hypot(x,y); Q2=R**2
N2=np.hypot(np.fft.fftfreq(side)*side, (np.fft.fftfreq(side)*side)[:,None])
def norm(A,scale):
    return np.sum((1+scale*N2)**2*abs(np.fft.fft2(A)))/side**2
# near-zero order h=4, high-frequency harmonics have amplitude ~2^(-4.5 l)
# subtract Taylor terms in the sum
F=np.zeros_like(R)
for l in range(13):
    W=2.**l
    F+=W**(-4.5)*(np.cos(W*x)-1+(W*x)**2/2)
F*=1-step(R-1.)
for l in range(1,6):
    r=2.**(-l)
    rho=r
    chi=1-step(R/r-1)
    ann=step(R/r-1)-step(R/(2*r)-1)
    div=ann/np.maximum(Q2,1.e-15)
    a=norm(chi,rho)
    b=norm(F*chi,rho)/r**4
    c=norm(F*div,rho)/r**2
    d=norm(div,rho)*r**2
    print('scale',r,'cutoff',a,'fourth jet',b,'difference',c,'division',d)
    assert max(a,b,c,d)<1000
print("Gauges, high and low")
# high removes R and transports D to the next order, all with adjoints
rng=np.random.default_rng(507)
k=.042
q=np.linspace(-.5,.5,51); Q=q*q
z=k*k
L=np.maximum(abs(q[:,None]),abs(q[None,:]))
mask=step((L/k-4)/2)
X=Q[:,None]+Q
R=rng.normal(size=X.shape)+1j*rng.normal(size=X.shape);R=(R+R.T.conj())*L**6
V=rng.normal(size=X.shape)+1j*rng.normal(size=X.shape);V=(V+V.T.conj())*L**4
B=rng.normal(size=X.shape)+1j*rng.normal(size=X.shape);B=(B+B.T.conj())*L**2
safe=np.maximum(X,1e-12)
D2=mask*R/safe; D3=mask*(V+2*D2)/safe
G=z**2*D2+z**3*D3; S=np.eye(len(q))+G
H=np.diag(Q-z); W=z**2*R+z**3*V+z**4*B
trans=H-S.conj().T@(H-W)@S
lin=(1-mask)*(z**2*R+z**3*(V+2*D2))+z**4*(B+2*D3)
quadr=G@W+W@G+G@(W-H)@G
err=np.max(abs(trans-lin-quadr))
print('noncommuting gauge formula',err,'linear change on low',np.max(abs(lin-W)[L<3*k]))
assert err<1.e-14
assert np.max(abs(lin-W)[L<3*k])<1.e-22
for N in range(4,11):
    h=2 if not N%2 and N>4 else N%2
    scaled=[]
    for l in [4,7,10,13]:
        k=2.**(-l)
        r=2.**(-np.arange(l+1,dtype=float))
        C=k**(N-h)*r**h
        scaled.append(sum(C**2/r**2)/k**N)
    print('order',N,'returned / input bound models',*scaled)
    assert np.all(np.diff(scaled)<0) and scaled[-1]<1e-6
