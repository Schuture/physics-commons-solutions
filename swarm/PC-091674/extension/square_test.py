"""One-count-channel demonstration on the disk. See SQUARE.md for derivations."""
from fractions import Fraction as Q
from math import factorial as fact, comb
import square_bound
from pair_test import bin_upper,compare
from camera_witness import sqrt_up

N=300_000
ROUNDS=100
CAM=Q(664,1000)
WINS=82
DEL=Q(1,10**4)
WEIGHT=Q(4,10**4)
PLACEMENT=Q(1,10**4)
FIELD=Q(1,5000)


def f(x2):
    def term(k):
        return (-x2/4)**k/(fact(k)*fact(k+1))
    v=sum(term(k) for k in range(10))
    return v,v+term(10)


def camera(H2):
    # Input and Hellinger bounds. exp lower by odd alternating polynomial
    # on small arguments, reciprocal of exp upper otherwise via squaring.
    def expneg(x):
        assert 0<=x<8
        p=sum((-x/8)**i/fact(i) for i in range(12))
        assert p>0
        return p**8
    drift=WEIGHT/2/(2-WEIGHT)
    hh=sqrt_up(H2)+PLACEMENT+drift
    x=hh**2*(1+DEL)+DEL**2/(1-DEL)
    def test(n,p,h):
        return expneg(2*n*h)>1-(2*p-1)**2
    assert test(N,CAM,x)
    exact=Q(5842,10**4)
    assert test(N,exact,H2)
    print("camera, nominal / perturbed success at most",float(exact),float(CAM))
    return (lambda n,p:test(n,p,H2)),(lambda n,p:test(n,p,x))


def brange(p,n=ROUNDS):
    lo=max(k for k in range(n) if 1-bin_upper(k,p[0],n)<Q(1,40))
    hi=min(k for k in range(n+1) if bin_upper(k+1,p[1],n)<Q(1,40))
    return lo,hi


def check():
    H2=Q(4788,10**11)
    assert square_bound.check()<H2
    nominal_test, robust_test = camera(H2)
    a,A=f(Q(1,4))
    b,B=f(Q(1,8))
    L,l=(1-a)/2,(1-A)/2
    q,Qp=(1-2*B+a)/4,(1-2*b+A)/4
    assert 0<q<Qp
    c=Q(1,2000)
    def means(w):
        xa=(w+(2*c-4*w)*l/2)/2+Q(2,10**6)
        xb=(w+(2*c-4*w)*L/2)/2+Q(2,10**6)
        xa,xb=sorted((xa,xb))
        r=N*xa,N*xb
        s=N*(xa+(1-2*c)*q/2),N*(xb+(1-2*c)*Qp/2)
        return s,r,compare(s,r)
    results=[]
    for w in [c*c,c]:
        s,r,win=means(w)
        pmin,pmax=Q(int(win[0]*10**8),10**8),Q(1+int(win[1]*10**8),10**8)
        assert pmax-pmin<=Q(2,10**8)
        print("square", "local" if w==c*c else "joint", "means A, B",
              float(r[0]),float(s[0]), "accuracy",float(pmin),float(pmax),
              "95 percent",brange((pmin,pmax)))
        results.append((pmin,pmax,s,r))
    # Shot-noise variance of the count difference
    (u,U),(v,V)=[tuple(x[2][i]+x[3][i] for i in (0,1)) for x in results]
    assert Q("16.06813")<v/U<V/u<Q("16.06814")
    low,high=results[0][:2]
    # camera cost ratio to equal the nominal and perturbed accuracies
    assert nominal_test(86*N,low)
    cmax=Q(1,1000)
    base=Q(2,10**6)+cmax*L
    shift=(1-2*cmax)*q-WEIGHT*cmax*L
    amp=FIELD+PLACEMENT/2
    # The geometric bound applies uniformly even at fixed input slot.
    # Compare initial means at a common normalized flux.
    diff=shift-2*amp*(sqrt_up(base)+sqrt_up(base+Qp))-amp**2
    alpha=Q(45,100)
    beta=Q(55,100)
    dark=Q(3,10**6)
    gmax=beta*(sqrt_up(base+Qp)+amp)**2+dark
    rmax=beta*(sqrt_up(base)+amp)**2+dark
    bmax=N*(1+DEL)*rmax
    dmin=N*(alpha*diff-DEL*(gmax+rmax))
    assert dmin>0
    lo,hi=compare((bmax+dmin,)*2,(bmax,)*2)
    print("variance factor joint/local",float(v/u))
    print("max small mean",float(bmax),"min gap",float(dmin),
          "worst-mode success lower",float(lo))
    cut=Q(902,1000)
    assert lo>cut and robust_test(Q("9.3")*N,cut)
    size=bin_upper(WINS,CAM,ROUNDS)
    power=bin_upper(WINS,cut,ROUNDS)
    print("wins",WINS,"of",ROUNDS,"size upper, power lower",float(size),float(power))
    print("nominal and perturbed lower ratios to ideal camera at matched score >86, >9.3")
    assert size<Q("0.00051") and power>Q(".994")
    return results

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

