"""Tests for the additive triple obstruction. The polynomial integral uses fractions.
All union calculations in the transfer test use sets of equal small cells.
"""
import numpy as np
from fractions import Fraction as Q
from math import pi, sqrt, log, sin, cos, factorial
from capacity import weight

def exact():
    def prod(a,b):
        q=[Q(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):q[i+j]+=x*y
        return q
    p=Q(314159265,10**8)
    a=[p*p/2*Q((-16)**j,factorial(2*j))*sum(
        (-p*p)**i/(factorial(2*i)*(2*j+2*i+1)*(2*j+2*i+2)) for i in range(14)) for j in range(14)]
    r=[-Q(7,8)*t for t in a]
    r[0]+=1
    pw=[Q(7,5),-Q(4,5)]
    cur=prod(pw,pw)
    integral=Q(0)
    for j in range(6):
        integral+=Q(7,8)*sum(t/(i+1) for i,t in enumerate(cur))
        cur=prod(cur,r)
    print('exact degree-67 integral of upper approximation, decimal display',float(integral))
    assert integral<Q(9117,10000)
    assert Q(7,8)*Q(14,100)**6/(1-Q(14,100))+Q(2,10**7)<Q(1,10**5)
    # Lower bound for D(l)^(1/3), upper bound on size of tangent slope
    z=Q(126,1000)
    t=p*z/2
    T=(p+Q(1,10**8))*z/2
    lower=sum((-1)**i*t**(2*i+1)/factorial(2*i+1) for i in range(6))
    upper=sum((-1)**i*T**(2*i+1)/factorial(2*i+1) for i in range(7))
    y=(1-upper)/(1+upper)
    Y=(1-lower)/(1+lower)
    D=2*sum(y**(2*i+1)/(2*i+1) for i in range(41))
    Du=2*sum(Y**(2*i+1)/(2*i+1) for i in range(41))+2*Y**83/(83*(1-Y*Y))
    h=Q(11760116,10**7)
    H=h+Q(1,10**7)
    assert h**3<D<=Du<H**3
    k=p*sum((-1)**i*T**(2*i)/factorial(2*i) for i in range(6))/(6*upper*H**2)
    K=(p+Q(1,10**8))*sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(7))/(6*lower*h**2)
    print('certified tangent bounds',float(h),float(H),float(k),float(K))
    assert Q(18877,10000)<k<K<Q(18879,10000)
    assert (p+Q(1,10**8))**2/(27*Q(999,1000)*Q(3332,10000)*Q(2478,1000))<Q(76242,100000)**3
    # Cubed tangent proof beyond .4 by the power two lower bound
    assert p**2/8*Q(6,10)**2>(Q(76242,100000)*(Q(1854,1000)-Q(2478,1000)*Q(4,10)))**3
    assert 1.176+.126*1.8877>1.854*.76242 and 1.8879<2.478*.76242

def transfers(rng):
    runs=0
    steps=[]
    for T in [192,400,700]:
        u=14
        # Periodic residue sets with no zero sums. Random gaps and
        # unequal arc lengths introduce inhomogeneities.
        for period in [9,10,11,12]:
            l=np.arange(-T//2,T//2)
            ll=np.arange(-2*T,2*T)
            for k in range(12):
                a=set(int(i) for i in l if 1<=i%period<=2 and (i%period==1 or rng.random()>.35))
                b=set(int(i) for i in l if 0<=i%period<=2 and (i%period==0 or rng.random()>.2))
                C=set(int(i) for i in ll if 1<=i%period<=3 and (i%period==1 or rng.random()>.65))
                if k%2:
                    off=int(rng.integers(0,period))
                    a=set(int(i) for i in l if 1<=(i-off)%period<=3)
                    C=set(int(i) for i in ll if 1<=(i+off)%period<=3)
                # All triples avoid zero, including after transformation.
                def avoid():
                    return not any(-x-y in C for x in a for y in b)
                assert avoid()
                length=len(a)+len(b)
                j=0
                while len(b)>3:
                    n=len(b)
                    possible=[]
                    for s in range(-u,u+1):
                        add={i+s for i in b}
                        possible.append((len(add&a),s))
                    assert 0<sum(x[0] for x in possible)<(2*u+1)*n
                    # Linear interpolation in s on any cell allows a
                    # positive fraction if the discrete minimum is zero.
                    ne,s=min(x for x in possible if x[0])
                    if ne>=n:break
                    a,b=a|{i+s for i in b},{i for i in b if i+s in a}
                    j+=1
                    assert len(a)+len(b)==length
                    assert len(b)<n and len(b)>0
                    assert min(a)>=-T//2-u and max(a)<T//2+u
                    assert avoid()
                y=next(iter(b))
                N=sum(-i-y in C for i in l)
                assert length<=T+2*u-N+len(b)
                steps.append(j)
                runs+=1
    assert min(steps)>0
    print('transfer tests',runs,'max steps',max(steps))

def oscillation(rng):
    n=8192
    vals=[rng.random(n),rng.integers(0,2,n),((np.arange(n)//118)%2),1.*(np.arange(n)<n//4)]
    for f in vals:
        # Circular sliding averages at even lengths.
        def avg(w):
            h=np.r_[0.,np.cumsum(np.tile(f,2))]
            return (h[w:w+n]-h[:n])/w
        sq=0.
        for j in range(1,10):
            T=2**j
            pre=avg(2*T)
            target=np.roll(avg(T),-T//2)
            osc=np.max(np.abs(np.array([np.roll(avg(T),-k)-target for k in range(T+1)])),axis=0)
            B=0.
            for k in range(j+1):
                d=2*T//(2**k)
                a=avg(d//2)
                q=(a-pre)**2
                e=np.mean([np.roll(q,-l*d) for l in range(2**k)],axis=0)
                assert abs(e.mean()-((a*a).mean()-(pre*pre).mean()))<1.e-11
                B=B+2*sqrt(8)*2**(-k/2)*np.sqrt(e)
                pre=a
            assert np.min(B-osc)>-1.e-10
            sq+=np.mean(osc**2)
        print('sum of averaged squared oscillations',sq,'upper estimate',8**2/(1-2**(-.5))**2)
        assert sq<=32/(1-2**(-.5))**2*np.mean(f*f)
    assert 8/(1-1/sqrt(2))<28 and 28/10**5<.0003

def local(rng):
    x=np.linspace(.00001,.99999,100000)
    d=-np.log(np.sin(.5*pi*x))
    lower=.76242*np.maximum(1.854-2.478*x,0.)
    assert min(d**(1/3)-lower)>0.
    assert -.5*log(sin(pi/5)**2)>(2/3)*cos(pi/5)**2
    h=rng.random(len(x))**2*8
    y=x+.3332*h
    assert min(np.sqrt(4*.999/pi**2*d/h)+2.478*y)>1.854
    print('minimum sampled affine margin on relevant range',min((d**(1/3)-lower)[x<.75]))
    # Closed union of discrete intervals on a padded circle. Lengths measured
    # in units of h, using radius 4 and final radius 1 to test containment.
    for n in [125,283,549]:
        for _ in range(100):
            A=np.where(rng.random(n)<.09)[0]
            if not len(A):continue
            gaps=np.diff(np.r_[A,A[0]+n+9])
            count=sum(gaps>9)
            thick=lambda L:sum(min(int(t),L) for t in gaps)
            B=thick(9)
            allowed=B-count*6
            assert allowed>=3*count and allowed>=thick(3)
            assert B<=n+9
    print('padded circles and cluster count passed')

def global_bounds(rng):
    x=np.linspace(0,1,100000)
    p=1.4-.8*x
    w=weight(np.sqrt(x))
    v=np.trapezoid(p*p/w,x)
    assert v<.9117
    assert 2/pi*sqrt(.999**2*1.9208)>.8814
    assert .8814*(1-8.e-6)>.8813
    assert (1.028*(1-.00004)-2.478*(.0004+3.e-6)/3-3.e-6)/1.000001>1.027
    k=.6*.8813+.4*1.027
    assert .25002*4*.912/(9*k*k*(1.-1.e-6))<.115
    for j in range(10):
        f=rng.random(len(x))+.1
        if not j:f=p/w
        assert np.trapezoid(p*f,x)**2<=v*np.trapezoid(w*f*f,x)+1.e-13
    # Test marginal and the harmonic cutoffs numerically on representative logs.
    t=rng.exponential(size=(160000,3))
    t=t/t.sum(axis=1)[:,None]
    assert max(abs((t*t).mean(axis=0)-1/6))<.002
    for L in np.geomspace(1000.,10**12,2000):
        assert log(50*(1+L))-2*L/3<-100*log(10)
    assert 1.2*.0003<.0004
    assert 10**11/3>10**10+40
    print('integral, joint lower coefficient, final upper coefficient',v,k,.25002*4*.912/(9*k*k))

if __name__=='__main__':
    rng=np.random.default_rng(1781383)
    exact()
    local(rng)
    transfers(rng)
    oscillation(rng)
    global_bounds(rng)
