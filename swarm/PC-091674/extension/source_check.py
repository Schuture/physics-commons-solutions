"""Private laser source audit for the disk test. See SOURCE.md.
This runs on the source controller, after all decisions are irrevocable.
"""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial as fact
import affine_test as a
from camera_witness import sqrt_up
from holdoff import compare
from pair_test import bin_upper

M=5_000_000
K=130
B=100_000
ROUNDS=200
T=30_000_000
MIN=Q(".95")
MAX=Q("1.05")
ERR=Q(".00007")
REF=Q(".00002")
GOOD=Q(".000015")
SIZE=Q("2e-9")
SLACK=Q(1000001,1000000)


def verify(table):
    passed=True
    for i in range(1,ROUNDS+1):
        total=[0,0]
        for j in range(8):
            ri,v,n,y=next(table,(-1,-1,-1,-1))
            if (ri,v)!=(i,j) or not 0<=n<=T or not 0<=y<=min(M,n):
                raise ValueError("Private audit record out of order or out of bounds.")
            total[j%2]+=n
            if n<M or y>K:
                passed=False
        if total!=[T,T]:
            raise ValueError("Number of steering commands differs from the scheduled total.")
    if next(table,None) is not None:
        raise ValueError("Extra records.")
    return passed


def audit():
    # Counts per monitored slot in the rejection port
    lo=MIN*B*Q(".4")*(ERR-REF)**2/2
    hi=MAX*B*GOOD**2/2+Q("3e-8")
    low=M*(lo-lo**2/2)
    high=M*hi
    # e^.69 < 2 < e^.694
    def poly(x):
        return sum(x**k/fact(k) for k in range(11))
    assert poly(Q(".69"))+Q(2,fact(11))<2<poly(Q(".694"))
    assert Q(".694")*K-low/2 < -28
    assert high-Q(".69")*K < -28
    assert M*Q(".694")-Q(T,8) < -40
    # e>2.71
    assert poly(Q(1))>Q("2.71")
    bound=8*ROUNDS*(Q("2.71")**-28+Q("2.71")**-40)
    print("source trigger bounds, unsafe and good",float(low),float(high),
          "run failure allowance",float(bound))
    assert bound < SIZE
    assert Q(".01")/SLACK+SIZE<Q(".01")
    assert 2*B*2*T*ROUNDS==2_400_000_000_000_000
    def example(first):
        return ((i,j,T//4,first if (i,j)==(1,0) else 0)
                for i in range(1,ROUNDS+1) for j in range(8))
    assert verify(example(K)) and not verify(example(K+1))


def check():
    audit()
    mu=MAX*a.MU
    x=a.H1+mu*a.H2/2
    for j in (3,4):
        x+=mu**(j-1)/fact(j)*(sqrt_up(a.hh(j))+sqrt_up(j)/200)**2
    x+=2*mu**4/120/(1-mu/6)
    rate=MAX*(sqrt_up(x)+2*ERR)**2
    assert rate<Q("4.439e-7")<a.RATE
    assert a.test(rate,a.N,a.CAM)
    print("common-gain mode, H^2 per nominal incident mean upper",float(rate))
    base,gap,loss,_=a.optical()
    cap=Q("4e-7")
    assert loss*MAX**2<3*T*cap**2
    assert base-Q(".90027")<Q("1.798") and gap>Q("4.148")
    assert Q(".901")+Q("1.798")*MAX*11/9<Q("3.5")
    assert bin_upper(a.CUT,a.CAM)+SIZE<Q(".000167")
    for r,floor,power in [(0,".9050",".9914"),(50,".8911",".9555")]:
        def bright(i):
            return i+max(int(4148*MIN),4148*(i-901)//1798)
        win,i=min((compare(i+1,bright(i),r),i) for i in range(3500))
        v=win-T*cap**2*(1+Q(100000,1000-r))
        p=Q(floor)
        assert v>p and i==2609
        b=bin_upper(a.CUT,p)-SIZE
        assert b>Q(power)
        # Independent checks of required nominal dose at the displayed floor
        ratio=max(j for j in range(101,501) if a.test(Q("4.439e-7"),3000*j,p))
        print("source audit, hazard",r/1000,"bin",i,
              "win and test power lower",float(v),float(b),"dose ratio >",ratio/100)
        assert ratio==[400,355][r==50]


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("counts",nargs="?")
    args=p.parse_args()
    if args.counts:
        with open(args.counts,encoding="ascii",newline="") as fp:
            ok=verify((tuple(map(int,row)) for row in csv.reader(fp)))
        print("Private source monitor", "PASS" if ok else "FAIL. Report failed study.")
    else:
        check()
