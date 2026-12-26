"""Integer certificate and separate exploratory checks for WEIGHTED.md."""
from fractions import Fraction as Q
from math import factorial, isqrt, pi
import numpy as np
from scipy.optimize import brentq
from capacity import weight

# Equispaced 20 bins. Normalize the last column before use.
lines=[
 (0,0,115301),(0,9,60061),(0,10,46365),(0,11,68081),(0,12,27668),
 (0,18,4023),(1,1,132012),(1,14,27815),(1,16,4680),(2,2,106955),
 (2,15,22285),(3,3,92236),(3,12,20244),(4,4,66735),(4,13,41233),
 (5,5,11813),(5,7,51894),(5,8,66857),(6,6,33741)]
M=sum(w for i,j,w in lines)
h=[0]*20
for i,j,w in lines:
    for k in [i,i,j,j,18-i-j,19-i-j]:
        h[k]+=w
p=[Q(20*k,6*M) for k in h]

def numerical(seed=730883):
    rng=np.random.default_rng(seed)
    c=4/pi**2*.9999
    z=1-3*.0355-.312
    def f(x):
        v=(.0355+.312*x)*pi/2
        D=-np.log(np.sin(v))
        return 4/pi*np.sqrt(D)*np.tan(v)
    def G(x):
        v=(.0355+.312*x)*pi/2
        return -2/pi*np.log(np.sin(v))*np.tan(v)
    x=(np.arange(100000)+.5)/100000
    pp=np.array([float(t) for t in p])
    sq=(pp*pp)@(f(x)**2/weight(np.sqrt(x))).reshape(20,-1).mean(1)/20
    print('number of segments, total integer mass, p max',len(lines),M,max(pp))
    print('marginal mass, mean',pp.mean(),pp@((np.arange(20)+.5)/20)/20)
    print('sampled weighted square integral',sq)
    chords=0
    integ=0
    u=np.linspace(0,1,4097)
    for i,j,w in lines:
        t=np.array([(i+u)/20,(j+u)/20,(20-i-j-2*u)/20])
        assert abs(t.sum(0)-1).max()<1.e-12
        r=2*np.sqrt(c*(2*G(t).sum(0)-z))
        a=np.interp(u,[0.,1.],r[[0,-1]])
        assert min(r-a)>-1.e-12
        chords+=w*np.trapezoid(r[::512],u[::512])/M
        integ+=w*np.trapezoid(r,u)/M
    print('slope-normalized constant: eight chords per line, integral, upper bound',chords,integ,sq/chords**2)
    print('max radius sum after rounding', (1-8.e-6)*(1+3.e-6)+3.e-6)
    for _ in range(250):
        energy=rng.dirichlet([1,1,1])
        y=rng.uniform(.001,.997,3)
        s=rng.uniform(.05,1.5)
        X=np.sqrt(-c*np.log(np.sin(.5*pi*y))/s)
        a=X*X/c
        # common-spacing duality for the single-set costs
        def lam(v):
            return 2/pi*np.arcsin(np.exp(-a*v))
        def r(v):
            t=np.exp(-a*v)
            return (2/pi)*a*t/np.sqrt(1-t*t)
        v=brentq(lambda v:r(v).sum()-1,1.e-10,100)
        R=r(v)
        l=lam(v)
        z1=v+l.sum()
        assert abs(R.sum()-1)<1.e-7
        assert z1<=s+y.sum()+1.e-9
        U=rng.uniform(.00001,.999999,(200,3))
        assert min((U-R*np.log(np.sin(pi/2*U))/a).sum(1)-z1)>-1.e-7
        # width-support inequality allowing an arbitrary relaxed RHS
        F=f(energy)
        u=2*G(energy).sum()-z-(z1-1)
        assert X@F>=2*np.sqrt(c*max(u,0))-1.e-9
        # thickening proof uses a right hand side error of 2e-6 per set
        R1=(1.-8.e-6)*np.ceil(R*1.e6)*1.e-6+1.e-6
        assert R1.sum()<1 and min(R1-1.e-6-(1-8.e-6)*R)>-1.e-12
    print('250 random tangent, thickening, common-spacing and AM-GM tests passed')
    # Actual finite periodic sets and all pairwise sums with forbidden triple.
    for _ in range(200):
        n=int(rng.integers(4,50))
        a=rng.dirichlet([1,1,1,1])
        lam=a[:3]
        beta=a[3]
        t=rng.dirichlet([1,1,1])
        lengths=lam+t*beta
        assert abs(lengths.sum()-1)<1.e-14
        xx=np.array([np.arange(n)+rng.random(n)*ell for ell in lam])
        assert np.max(np.remainder((xx[0,:,None,None]+xx[1,None,:,None]+xx[2,None,None,:]),1))<1-beta+1.e-12
    print('200 separated discrete triples passed')

if __name__=='__main__':
    numerical()

# The following certificate uses rational numbers and integer floor and ceiling
# only. No special functions are evaluated with floating-point arithmetic.
scale=10**15
pl=Q(314159265,10**8)
pu=pl+Q(1,10**8)
def down(r):
    return (r.numerator*scale)//r.denominator
def up(r):
    return -down(-r)
def ceildiv(a,b):
    return -((-a)//b)

def muldown(a,b):return (a*b)//scale
def mulup(a,b):return ceildiv(a*b,scale)

def trig(x):
    # x in [0,1]. The two needed one-sided results are
    # a lower bound on 2D tan(v)/pi and upper bound on 16 D tan(v)^2/pi^2.
    y=Q(355,10000)+Q(312,1000)*x
    v=pl*y/2
    V=pu*y/2
    s=sum((-1)**k*v**(2*k+1)/factorial(2*k+1) for k in range(6))
    S=sum((-1)**k*V**(2*k+1)/factorial(2*k+1) for k in range(7))
    ca=sum((-1)**k*V**(2*k)/factorial(2*k) for k in range(6))
    Ca=sum((-1)**k*v**(2*k)/factorial(2*k) for k in range(7))
    a=down((1-S)/(1+S))
    b=up((1-s)/(1+s))
    assert 0<a<=b<=scale*9//10
    A=a
    B=b
    lo=0
    hi=0
    a2=muldown(a,a)
    b2=mulup(b,b)
    for i in range(121):
        lo+=A//(2*i+1)
        hi+=ceildiv(B,2*i+1)
        A=muldown(A,a2)
        B=mulup(B,b2)
    D=Q(2*lo,scale)
    E=Q(2*(hi+ceildiv(B*scale,243*(scale-b2))),scale)
    return Q(down(2*D*(s/Ca)/pu),scale),Q(up(16*E*(S/ca)**2/(pl**2)),scale)

def exact():
    assert M==999999 and max(p)<3
    assert sum(p)==20 and sum(u*(2*i+1) for i,u in enumerate(p))==800*Q(1,3)
    a=[pl**2/2*Q((-16)**j,factorial(2*j))*sum(
        (-pl**2)**i/(factorial(2*i)*(2*i+2*j+1)*(2*i+2*j+2)) for i in range(14)) for j in range(14)]
    # Reuse the rational error bound in CAPACITY.md
    def A(x):
        z=Q(0)
        for v in a[::-1]:z=v+x*z
        return z-Q(1,10**7)
    c=Q(4*9999,10000)/(pu**2)
    z=1-3*Q(355,10000)-Q(312,1000)
    g=[trig(Q(i,160))[0] for i in range(161)]
    assert 2*(g[0]*2+g[-1])-z>Q(33,100)
    # All segment endpoints and eighth points have denominator 160.
    S=0
    for i,j,w in lines:
        for k in range(9):
            a1,b1=i*8+k,j*8+k
            L=2*(g[a1]+g[b1]+g[160-a1-b1])-z
            q=4*c*L
            S+=isqrt(q.numerator*scale**2//q.denominator)*w*(1 if k in (0,8) else 2)
    B=Q(S,M*scale*16)
    print('rational check of weighted chord sum, lower bound',float(B))
    assert B>Q(9692,10000)
    N=4000
    S=0
    for i in range(N):
        x=Q(2*i+1,2*N)
        u=p[i*20//N]
        S+=up(trig(x)[1]*u*u/A(x))
    V=Q(S,N*scale)
    err=Q(3*400,24*N*N)
    print('rational check of weighted midpoint sum, quadrature error',float(V),float(err))
    assert V+err<Q(9566,100000)
    # Other elementary constants.
    assert Q(9566,10**5)*Q(1000081,10**6)/Q(9689,10000)**2<Q(102,1000)
    assert (10**6+1)*28**2<10**20*Q(1,10**10)
    assert Q(99992,10**5)*(1-Q(8,10**6))>Q(9999,10**4)
    print('final upper ratio',float(Q(9566,10**5)*Q(1000081,10**6)/Q(9689,10000)**2))
if __name__=='__main__':
    exact()

def more():
    rng=np.random.default_rng(1709468)
    n=4096
    k=6
    # Nested indicator family. Check the dyadic reduction pointwise.
    labels=rng.integers(0,2**k,n)
    f=(labels<=np.arange(2**k)[:,None]).astype(float)
    def osc(a,T):
        h=np.cumsum(np.tile(a,(1,2)),axis=1)
        y=(h[:,T:T+n]-h[:,:n])/T
        return np.max([np.abs(np.roll(y,i,axis=1)-y) for i in range(-T//2,T//2+1)],axis=0)
    for T in (4,16,32):
        R=osc(f,T)
        u=0
        for j in range(k+1):
            g=(labels//2**j==np.arange(2**(k-j))[:,None]).astype(float)
            u=u+np.max(osc(g,T),axis=0)
        assert min(u-np.max(R,axis=0))>=-1.e-12
    assert 21*28/np.sqrt(1.e16)<1.e-5
    # Ranges for all localizations via a larger proxy for delta.
    for l in (1.e4,1.e5,1.e10,1.e16,1.e17):
        assert np.log(2.e7*(1+l))+np.log(1.e46)-2*l/3<-100
    z=np.linspace(0,1,20001)
    v=(.0355+.312*z)*pi/2
    h=z[1]
    q=16/pi**2*(-np.log(np.sin(v)))*np.tan(v)**2/weight(np.sqrt(z))
    print('dyadic prefixes passed. Max finite second difference, estimate',max(abs(np.diff(q,2)))/h**2,400.)
    assert max(abs(np.diff(q,2)))/h**2<400.
    print('weighted transfer constants',.9692-2*55.e-6-2.5*(1.e-5+2.e-5)-3.e-6)
if __name__=='__main__':
    more()
