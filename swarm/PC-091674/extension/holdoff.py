"""Decision and detector-memory checks for the affine square test.
Uses exact integer lower sums and bounds errors without a fitted rate.
See HOLDOFF.md for the batch-reset and conditional hit assumptions.
"""
import argparse
import csv
from functools import lru_cache
from fractions import Fraction as Q
from math import factorial
import affine_test as aff
from pulse_test import SLOTS
from pair_test import bin_upper

SCALE=10**25
MAX=44
DEN=[1000**k*factorial(k) for k in range(MAX+1)]
CAP=Q(38,10**8)

@lru_cache(maxsize=None)
def exp_floor(x):
    # scale * exp(-x/1000), rounded down at all 35 doublings
    assert 0<=x<=20000
    n=1<<35
    v=SCALE*(1000*n-x)//(1000*n)
    for _ in range(35):
        v=v*v//SCALE
    return v


def compare(a,b,r):
    # Parameters in thousandths. Poisson bright, compound-Poisson dim.
    # Integrate only the terms i<=j<=MAX, half credit on the diagonal.
    total=0
    prefix=0
    for j in range(MAX+1):
        c=a+j*r
        dim=(exp_floor(c)*a*c**(j-1)//DEN[j] if j else exp_floor(c))
        bright=exp_floor(b)*b**j//DEN[j]
        total+=bright*(2*prefix+dim)
        prefix+=dim
    return Q(total,2*SCALE**2)


def envelope(r,step=1):
    assert r<=200 and 3200%step==0
    def bound(i):
        b=i+max(4148,4148*(i-901)//1798)
        return compare(i+step,b,r)
    return min((bound(i),i) for i in range(0,3200,step))


def recovery(g,r):
    assert 0<=r<1
    return SLOTS*CAP**2*(1+g/(1-r))


def counts(stream,g):
    """Rows in chronological order, batch 1/2 plus zero-based hit position.
    End each batch with its exclusive endpoint SLOTS. Hold-off in full gates.
    """
    ans=[0,0]
    batch=1
    last=-1-g
    for k,i in stream:
        if batch>2 or k!=batch or not 0<=i<=SLOTS:
            raise ValueError("Wrong batch, order or gate.")
        if i==SLOTS:
            last=-1-g
            batch+=1
        elif i<=last+g:
            raise ValueError("Duplicate, unordered or disabled gate.")
        else:
            ans[k-1]+=1
            last=i
    if batch!=3:
        raise ValueError("Need both complete batches.")
    return tuple(ans)


def check():
    a,d,loss,_=aff.optical()
    assert a-Q("0.90027")<Q("1.798") and d>Q("4.148")
    assert loss<3*SLOTS*CAP**2   # square of the per-gate upper mean in D13
    assert Q(".901")+Q("1.798")*11/9<Q("3.2")
    for g in [10,100]:
        assert counts([(1,0),(1,g+1),(1,SLOTS),(2,7),(2,SLOTS)],g)==(2,1)
        try:
            counts([(1,0),(1,g),(1,SLOTS),(2,SLOTS)],g)
        except ValueError:
            pass
        else:
            raise AssertionError("Disabled gate was counted.")
    # Hazard in thousandths, probability floor, power floor and dose multiplier.
    for r,prob,power,ratio in [(0,".9121",".9971",403),(1,".9118",".9970",402),
                               (10,".9095",".9957",393),(50,".8985",".9803",357),
                               (100,".8828",".9055",312),(200,".8442",".3808",227)]:
        lb,i=envelope(r)
        v=lb-recovery(100,Q(r,1000))
        p=Q(prob)
        assert v>p and i==2699
        assert bin_upper(aff.CUT,p)>Q(power)
        assert aff.test(aff.RATE,aff.N*ratio//100,p)
        print("detector hazard cap",r,"per thousand, min bin",i,
              "win lower",float(v),"power >",power,"dose ratio >",ratio/100)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record",nargs="?")
    parser.add_argument("--gates",choices=range(1,101),type=int,default=100,metavar="1..100")
    args=parser.parse_args()
    if args.record is None:
        check()
    else:
        with open(args.record,newline="",encoding="ascii") as fp:
            print(*counts((tuple(map(int,row)) for row in csv.reader(fp)),args.gates))
