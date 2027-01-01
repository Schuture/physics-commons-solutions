"""Rational guarantees for the pulsed two-square trial. See PULSES.md."""
from fractions import Fraction as Q
from math import factorial as fact, ceil
from camera_witness import sqrt_up
from pair_test import bin_upper,compare
from square_test import f,N,brange
import square_bound
import pulse_bound

MU=Q(1,100)
SLOTS=30_000_000
POWER=Q(3,10**4)
MEAN=Q(1,10**4)
DIST=Q(7,10**5)
H1=Q(4788,10**11)
H2=Q(2304,10**8)
ROUNDS=200
CUT=168
NULL=Q("0.726")
ALT=Q("0.899")


def hh(j):
    """A common measurement cannot reduce affinity below this overlap."""
    if j==0:
        return Q(0)
    if j==1:
        return H1
    if j==2:
        return H2
    r=Q(1414213562373095,10**15)
    assert r*r<2<(r+Q(1,10**15))**2
    # first argument rounded up and second down. f decreasing on [0,1].
    a=f((2-r)/16)[0]**j
    b=f((2+r)/16)[1]**j
    assert a>b
    return 2-(a+b+r*(a-b))


def root_intensity(power,mean,dist):
    # pulse H^2 divided by MU
    d=Q(1,4)
    x=0
    for j in range(5):
        mass=MU**j/fact(j)/MU
        c=(j+MU)*(1+power)**j/(1-MU*power)
        k=(j*(j-1)+2*j*MU+MU**2)*(1+power)**j/(1-MU*power)
        rho=abs(j-MU)*mean+k*power**2/2
        ep=(c*power+rho)/(1-rho)
        assert rho<1 and ep<1
        h=sqrt_up(hh(j))+sqrt_up(j)*(2*dist+2*ep*d/(2-ep))
        x+=mass*(rho**2/(1-rho)+(1+rho)*h**2)
    x+=2*MU**4*(1+power)**5/fact(5)/(1-MU*(1+power)/6)
    return x


def test(x,n,p):
    # root affinity of two swaps >= (1-MU*x/2)^(2*n/MU)
    u=MU*x/2
    y=2*n*x/(1-u)
    assert 0<=y<8
    v=sum((-y/8)**j/fact(j) for j in range(12))
    return v>0 and v**8>1-(2*p-1)**2


def optical():
    a,A=f(Q(1,4))
    b,B=f(Q(1,8))
    L=(1-a)/2
    q,Qp=(1-2*B+a)/4,(1-2*b+A)/4
    c=Q(1,1000)
    base=Q(2,10**6)+c*L
    amp=DIST+Q(2,10**4)
    shift=(1-2*c)*q
    diff=shift-2*amp*(sqrt_up(base)+sqrt_up(base+Qp))-amp**2
    alpha=Q(45,100)
    beta=Q(55,100)
    dark=Q(3,10**6)
    gmax=beta*(sqrt_up(base+Qp)+amp)**2+dark
    rmax=beta*(sqrt_up(base)+amp)**2+dark
    bmax=N*(1+POWER)*rmax
    dmin=N*(alpha*diff-POWER*(gmax+rmax))
    assert dmin>0
    lo,hi=compare((bmax+dmin,)*2,(bmax,)*2)
    t=MU*(1+POWER)*gmax
    # mixture of binary hits versus Poisson of the mean
    error=3*SLOTS*t**2
    print("pulse max smaller mean",float(bmax),"min gap",float(dmin),
          "binary penalty",float(error),"power lower per round",float(lo-error))
    return lo-error


def pmf(n,rate,cut=240):
    """Two binomial laws at bracketing probabilities. Directed arithmetic."""
    L,U=rate
    assert 0<=L<=U<Q(1,100)
    # binomial weights relative to zero, odds exp(lambda)-1
    def ex(x,k):
        return sum(x**j/fact(j) for j in range(1,k))
    a,b=ex(L,16),ex(U,16)+2*U**16/fact(16)
    l,h=[10**60],[10**60]
    for k in range(1,cut+1):
        l.append(l[-1]*(n-k+1)*a.numerator//(k*a.denominator))
        h.append(-((-h[-1]*(n-k+1)*b.numerator)//(k*b.denominator)))
    w=b*Q(n-cut,cut+1)
    assert w<1
    rest=ceil(h[-1]*w/(1-w))
    # click probabilities
    return (l,h,rest,sum(l),sum(h)+rest),(a/(1+a),b/(1+b))


def mix(m,n):
    lm,hm,rm,sm,Sm=m
    ln,hn,rn,sn,Sn=n
    def con(p,q):
        r=[0]*(len(p)+len(q)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(q):
                r[i+j]+=a*b
        return r
    return con(lm,ln),con(hm,hn),rm*Sn+rn*Sm,sm*sn,Sm*Sn


def probability(x,y):
    # true y mean larger, ties by coin
    l,h,r,s,S=x
    m,k,t,z,Z=y
    def ordered(a,b):
        tot=g=0
        for i,j in zip(a,b):
            g+=j*(2*tot+i)
            tot+=i
        return g
    return Q(ordered(l,m),2*S*Z),Q(ordered(h,k)+2*(r*Z+t*S),2*s*z)


def nominal():
    c=Q(1,2000)
    numc=int(c*SLOTS)
    assert numc==c*SLOTS
    a,A=f(Q(1,4))
    b,B=f(Q(1,8))
    L0,L1=(1-A)/2,(1-a)/2
    q,Qp=(1-2*B+a)/4,(1-2*b+A)/4
    def means(j,e): # e=0 or 1 for control, else c
        u,v=sorted([e*e+(e-2*e*e)*k for k in (L0,L1)])
        f,g=sorted([(1-2*e)*k for k in (q,Qp)])
        return [MU*(t/2+Q(2,10**6)) for t in (u+j*f,v+j*g)]
    cases=[]
    for control in [False,True]:
        var=[0,0]
        law=[]
        avg=[]
        for j in (0,1):
            parts=[(numc,1),(SLOTS-numc,0)] if control else [(SLOTS,c)]
            m=None
            mu=0
            for count,phase in parts:
                poi,p=pmf(count,means(j,phase))
                m=poi if m is None else mix(m,poi)
                mu+=count*p[0]
                for i in (0,1):
                    var[i]+=count*p[i]*(1-p[i])
            law.append(m)
            avg.append(mu)
        u,v=probability(*law)
        aa=Q(int(u*10**8),10**8)
        bb=Q(ceil(v*10**8),10**8)
        assert bb-aa<=Q(2,10**8)
        band=brange((aa,bb),ROUNDS)
        print("binary","control" if control else "local",*[float(t) for t in avg],
              "win",float(aa),float(bb),"95 percent",band)
        if control:
            assert (aa,bb)==(Q(".68703161"),Q(".68703162"))
            assert band==(124,150)
        else:
            assert (aa,bb)==(Q(".97897430"),Q(".97897431"))
            assert band==(191,199)
        cases.append((aa,bb,var))
    (_,_,(l,L)),(_,_,(g,G))=cases
    print("binary variance ratio",float(g/L),float(G/l))
    assert Q("15.95548")<g/L<G/l<Q("15.95549")
    return cases[0][0]


def check():
    assert N==MU*SLOTS
    assert square_bound.check()<H1
    assert pulse_bound.check()<H2
    x=root_intensity(POWER,MEAN,DIST)
    y=root_intensity(0,0,0)
    print("pulse H^2 caps for triples and quadruples",*(float(hh(k)) for k in (3,4)))
    print("pulse H^2 per incident mean",float(y),float(x))
    assert test(x,N,NULL) and test(y,N,Q(".660"))
    op=optical()
    assert op>ALT
    size=bin_upper(CUT,NULL,ROUNDS)
    power=bin_upper(CUT,ALT,ROUNDS)
    print("threshold",CUT,"of",ROUNDS,float(size),float(power))
    pred=nominal()
    assert size<Q(".000102") and power>Q(".9965")
    for e,p,n in [(y,pred,23),(x,ALT,4)]:
        assert test(e,n*N,p)
        print("matched camera budget, ratio greater than",n)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

