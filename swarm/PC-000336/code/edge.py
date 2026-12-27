"""Checks on constants and a small periodic Fourier example for Theorem E."""
from math import pi,exp,log2,ceil,sqrt
import numpy as np
from scipy import linalg as la
rng=np.random.default_rng(803565)

def counts(F,d0,pr=True):
    g=d0/F
    d=d0/2**27
    R=F/d
    q=ceil(512*F)
    m=ceil((2**14*ceil(log2(R)))**(1/3))
    if m**3<2**14*ceil(log2(R)):m+=1
    M=(q*m)**3
    logB=log2(10**24*M)+8*log2(R)
    L=(4096*(ceil(1/d)+ceil(logB)))**2
    failure=log2(54)+3*log2(L)+3*log2(q)-m**3/16
    assert g<=1/16 and R>=2**31
    assert log2(M)<=8*log2(R) and L<=R**4 and failure<-100*log2(L)
    assert d0/512/2**14==16*d and abs(g*F-d0)<1.e-14*d0
    if pr:print('F d0 g d q m M L log2(failure margin)',F,d0,g,d,q,m,M,L,failure+100*log2(L))
for a,b in [(1,.0625),(2,.002),(2,.00025),(1024,2**-16)]:counts(a,b)
for j in range(500):
    counts(2**rng.uniform(0,36),2**-rng.uniform(4,80),False)
print('extreme bad fraction bound base',(1+1/32)*2**(-1/8),2**(-1/16))
assert (1+1/32)*2**(-1/8)<2**(-1/16)
r=.75+2*sqrt(3)*2*pi/512
print('r, residual margin cubical',r,sqrt(1-r*r)-sqrt(1/8))
assert r<.8 and sqrt(1-r*r)-sqrt(1/8)>.25
rw=.25+2*sqrt(3)*2*pi/512
gap=sqrt((7/8)*(4*pi/3)*.45**3)*sqrt(1-rw**2)-rw
print('r, residual margin balls',rw,gap)
assert rw<.3 and gap>.25
for C in np.linspace(1,7,70):
    c=2*C/(1+C)
    a=np.linspace(1,C,501)
    assert abs(1-c/a).max()<=(C-1)/(C+1)+1.e-14

# Fourier trial on an 8^3 grid, material multiplication in physical space.
# The magnetic space consists of two polarizations at each retained momentum.
# Test initial-space suppression and the reverse min-max bound on random spans.
k=np.indices((3,3,3)).reshape(3,-1).T-1.
k=k[np.all(k!=2.,axis=1)]
k+=np.array([.27,.16,.11])
def cross(v):
    x,y,z=v
    return 1j*np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
T=la.block_diag(*[cross(v)@la.null_space(v[None,:]) for v in k])
x=np.indices((8,8,8)).reshape(3,-1).T/8
D=np.kron(np.exp(2j*pi*x@k.T)/sqrt(len(x)),np.eye(3))@T
assert np.linalg.norm(D.conj().T@D-np.diag(np.repeat(np.sum(k*k,axis=1),2)))<1.e-11
def form(u):return D.conj().T@(D/np.repeat(u,3)[:,None])
g=1/16
worst=np.full(4,np.inf)
for j in range(50):
    host=1.+rng.uniform(0,5)*rng.uniform(size=len(x))
    t=rng.uniform(size=len(x))
    H=form(host)
    R=form(host*(1+g*t))
    U=H/(1+g)
    n=rng.integers(1,len(k)*2)
    a,V=la.eigh(H);b,W=la.eigh(R)
    lo=V[:,:n]
    hi=W[:,:n+1]
    lower=1-la.eigvalsh(lo.conj().T@R@lo,lo.conj().T@H@lo)[-1]
    upper=la.eigvalsh(hi.conj().T@R@hi,hi.conj().T@U@hi)[0]-1
    worst=np.minimum(worst,[lower/g,upper/g,(1-sqrt(b[n-1]/a[n-1]))/g,(sqrt(b[n]*(1+g)/a[n])-1)/g])
assert min(worst)>2**-14
print('minimum relative form and ordered frequency changes per unit g',worst)
print('order exponents',97+103,103-97,97*3,103*2)
print('all checks passed')

