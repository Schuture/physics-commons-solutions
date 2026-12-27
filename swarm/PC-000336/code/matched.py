"""Checks for the common-amplitude, all-resolution twist comparison."""
from math import exp,log2,pi,sqrt
import numpy as np
from fractions import Fraction as Q
s=Q(3,4)
assert Q(1,16)-s/64>Q(1,20)
assert Q(1,16*20)-Q(4,8192)>Q(1,512)
for n in [10000,20000,1000000]:
    x=2.**100*n**10
    a0=.75*pi*x/128
    for N in (8192,1000000):
        assert 60*n+18*(2*n+log2(N))-a0*N/(512*np.log(2)) < -n*N
    for M in [1,10,1000000]:
        logAF=n+28+n//(40*M+1)+log2(x)
        assert logAF <=2*n
        assert log2(6)+3*log2(600001)+3*logAF<8*n
        assert log2(4000)+8+194*n/200-8*n < -25-103*n/200
        assert 2*n+7*n+32*n+16<42*n
    assert 3+5*n*2+2*n*3+20 < 2*n*100
    print("n, alpha A lower, logAF upper",n,a0,2*n)
# Simple model with differently ordered branches. Every crossing found by variation.
# Here h=0.1 is a lower bound for the change at half twist in each branch.
theta=np.linspace(0,1,2049)
t=np.linspace(0.,1.,513)
h=.1
for level in [.31,.44,.56,.69]:
    q=np.array([1-t[:,None]+.06*np.sin(2*pi*theta)+.1*(1-np.cos(2*pi*theta)),
                .95-t[:,None]-.1*(1-np.cos(2*pi*theta))])
    ranks=np.sort(q,axis=0)
    assert abs(ranks[1,0,1024]-ranks[1,0,0])>=h
    for width in [.20,.05,.002]:
        def motion(z):
            clip=np.clip(z,level-width/2,level+width/2)
            return np.abs(np.diff(clip,axis=-1)).sum((0,2)).mean()/width
        V1,V2=motion(q),motion(ranks)
        print('frequency width branch and ordered variation',level,width,V1,V2)
        assert abs(V1-V2)<1.e-10 and V2>h/40
# One interior spectral split with an exact site potential offset,
# scalar shape ramp and index-derivative check.
from scipy.linalg import eigh
u=np.array([1.,1.,.7,.25,0.,0.])
sig=np.array([1.03,1.01,1.01,1.025,1.,1.02])
c,r=1.08,.02
D=np.diag(np.arange(1.,7.))+.1
def eig(t):
    W=np.diag(sig+u*(c-sig+r*t))
    return eigh(D,W)
v,X=eig(.38)
df=(eig(.380001)[0]-eig(.379999)[0])/2.e-6
check=-v*r*np.sum(X**2*u[:,None],axis=0)
print('test scalar generator derivative difference',max(abs(df-check)))
assert np.max(abs(df-check))<1.e-7


# Two-spectrum phase test. Ordered filtered eigenvalues of an affine
# noncommuting Hermitian matrix test the operator second derivative, including
# a multiple eigenvalue and an infinite-kernel analogue (zero cluster).
from math import comb,exp
for j in (1,2):
    # Fourier integral of |u|^j |b-hat(u)|/(2*pi) with a split at 1
    C4=2*sum(comb(5,k)*np.prod(range(2*k-3,2*k+1)) for k in range(2,6))
    upper=(2/(j+1)+C4/(3-j))/pi
    assert upper<10**6
    print("moment",j,"L1 bound order four",C4,"Fourier upper",upper)
assert 7/8*(1-exp(-1/4))-5/32>1/32
assert 3/32-(exp(1/4)-1)/8>1/32
assert Q(7,8)*Q(7,32)-Q(5,32)>Q(1,32)
assert Q(3,32)-Q(1,3)/8>Q(1,32)
rng=np.random.default_rng(18539)
A=rng.normal(size=(9,9))+1j*rng.normal(size=(9,9))
A+=A.T.conj()
A/=np.linalg.norm(A,2)
T=np.diag([-1.,0.,0.,0.,.8,1.,1.,1.1,1.8])
bw=.32
def filt(x):
    w,U=np.linalg.eigh(T+x*A)
    b=np.maximum(1-((w-1)/bw)**2,0)**5
    return (U*b)@U.T.conj()
step=1.e-4
curv=max(np.linalg.norm(filt(x+step)-2*filt(x)+filt(x-step),2)/step**2*bw**2
         for x in np.linspace(-.8,.8,61))
print("scaled second derivative",curv)
assert curv<10**6
# Periodic analytic sheets, one constant degeneracy. First and second
# derivative bounds sharpened here using |b'|<=10, |b''|<=90.
L=2**16
u=np.arange(L)*(2*pi/L)
b0=.24
amps=np.array([0.,.25,.25,.2,.04])
off=np.array([.01,.0,.0,-.12,.13])
ph=np.array([0.,.2,.2,.5,2.1])
angles=u[:,None]+ph
t=(off+amps*np.sin(angles))/b0
tt=1-t**2
trans=np.maximum(0.,tt)**5
dy=-10*t*np.maximum(0.,tt)**4*(amps*np.cos(angles)*2*pi/b0)
ranked=np.sort(trans,axis=1)[:,::-1]
R=len(amps)
D=(2*pi)**2*(90*(.25/b0)**2+10*.25/b0)
target=np.mean(abs(dy).sum(axis=1))
partial=np.cumsum(ranked,axis=1)
dd=L**2*(np.roll(partial,1,axis=0)+np.roll(partial,-1,axis=0)-2*partial)
for k in range(1,R+1):
    assert dd[:,k-1].min()>-k*D
    assert np.mean(abs(dd[:,k-1]))<2*k*D
for steps in (3000,500,100,20,5,1):
    tau=steps/L
    err=2.e-6
    def motion(w):
        return np.abs(w-np.roll(w,steps,axis=0)).sum(axis=1)/tau
    z=motion(ranked)
    alt=np.sort(np.maximum(0.,1-(t+err/b0*rng.uniform(-1,1,t.shape))**2)**5,axis=1)[:,::-1]
    discrepancy=abs(motion(alt)-z).max()
    print("step, integrated loss, bound, calibration error, bound",tau,
          target-z.mean(),D*R**2*tau,discrepancy,2*R*10*err/(b0*tau))
    assert -1.e-6<=target-z.mean()<=D*R**2*tau
    assert discrepancy<=2*R*10*err/(b0*tau)
print("one-sided concentration exponents at parameter 1/4",
      7/8*(1-exp(-1/4))-5/32,3/32-(exp(1/4)-1)/8)


# Finite material tolerance via the magnetic min-max formula. Use a
# non-diagonal curl surrogate so eigenvectors change between the two tests.
C=rng.normal(size=(16,9))
eps=1+.2*rng.random(16)
def spectra(a):
    return np.sqrt(np.linalg.eigvalsh((C.T/a)@C))
orig=spectra(eps)
for kappa in (.25,.05,.001,.000001):
    assert 1/np.sqrt(1-kappa)<=1+kappa
    assert 1/np.sqrt(1+kappa)>=1-kappa
    er=0.
    for j in range(80):
        moved=spectra(eps+kappa*rng.uniform(-1,1,len(eps)))
        ratio=moved/orig
        assert ratio.min()>=(1+kappa)**(-.5)-1.e-13
        assert ratio.max()<=(1-kappa)**(-.5)+1.e-13
        er=max(er,np.max(abs(1-ratio)))
    print("material error, maximum relative frequency shift",kappa,er)
    assert er<kappa

