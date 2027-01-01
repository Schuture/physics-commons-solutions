"""Construction and certificate for ROBUST_PAIR.md. Standard library only.
Run with --table to export the discrete design. No private bits are generated.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import sys
from pair_test import bin_upper, compare

TILT_BITS=64
N=100_000
ROUNDS=800
TARGET=621
P_SEP=Q("0.72459")
P_HOM=Q("0.80315")
H=Q("0.00005")
# Rounded 8-point arcsine nodes. Rounding is covered in the ramp allowance.
COS=[980785280403,831469612303,555570233020,195090322016]
COS+= [-x for x in COS[::-1]]
assert len(COS)==8


def design():
    """Return weights in ascending order of K=-32,...,32."""
    den=2**TILT_BITS
    # exp(+x) approximated from below for 0 <= x <= 32
    assert 2*Q(32**161,factorial(161))<Q(1,10**40)
    def w(k):
        x=Q(k*k,32)
        term=s=Q(1)
        for j in range(1,161):
            term*=x/j
            s+=term
        return 1/s
    w0=[w(k) for k in range(33)]
    total=2*sum(w0)-w0[0]
    counts=[round(den*a/total) for a in w0]
    counts[0]=den-2*sum(counts[1:])
    counts=counts[:0:-1]+counts
    assert min(counts)>0 and sum(counts)==den
    return counts


def write_table(folder):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    with open(folder/'tilt.csv','x',encoding='ascii') as fp:
        print("K,weight,upper_exclusive",file=fp)
        cum=0
        for k,n in enumerate(design(),-32):
            cum+=n
            print(k,n,cum,sep=',',file=fp)
    with open(folder/'object.csv','x',encoding='ascii') as fp:
        print("index,cosine_times_1e12",file=fp)
        for i,n in enumerate(COS):
            print(i,n,sep=',',file=fp)


def check_table():
    counts=design()
    assert counts==counts[::-1]
    table=Path(__file__).resolve().parent/"controls"
    rows=(table/"tilt.csv").read_text().splitlines()[1:]
    assert rows==[f"{i-32},{w},{sum(counts[:i+1])}" for i,w in enumerate(counts)]
    rows=(table/"object.csv").read_text().splitlines()[1:]
    assert rows==[f"{i},{w}" for i,w in enumerate(COS)]
    # Verify cosine brackets by the double-angle recursion.
    # Each is a root of T8(x), with a disjoint rational bracket.
    def t8(x):
        for j in range(3):
            x=2*x*x-1
        return x
    radii=[(Q(a-1,10**12),Q(a+1,10**12)) for a in COS]
    assert all(t8(lo)*t8(hi)<0 for lo,hi in radii)
    assert all(lo>radii[i+1][1] for i,(lo,hi) in enumerate(radii[:-1]))
    # Reciprocal of exp(x) upper bound via positive partial sum
    def expminus(x):
        term=s=Q(1)
        for j in range(240):
            term*=x/(j+1)
            s+=term
        return 1/s
    # Fourier replicas for |j|>=1, Gaussian truncation, then reweighting
    replicas=2*expminus(121)/(1-expminus(121))
    cutoff=Q(1,4)*expminus(Q(1089,32))/(1-expminus(Q(67,32)))
    grid_err=2*(replicas+cutoff)+4*65*Q(1,10**40)+Q(64,2**64)
    arc_err=4*Q("0.101")**16/factorial(16)
    assert grid_err+arc_err<Q(1,10**12)
    print("discrete source, per-pair trace norm bound",float(grid_err+arc_err))


def root_upper(x,s):
    assert s>=0 and s*s>=x
    return s


def check():
    check_table()
    sigma=Q("1.9")
    amin,amax=Q(".04975"),Q(".05025")
    C=Q(5,16)*(2/sigma**4+Q(64,9))+1/(6*sigma**2)
    r=Q(99,400)*root_upper(2*N*C*amax**4,Q("1.7186566"))
    assert 0<r<1
    delta=root_upper(Q(4*N,3)*H**2,Q(".01825742"))
    drift=Q(2*N,10**12)
    p=Q(1,2)+(r-r**3/6+r**5/120)/2+delta+drift
    assert p<P_SEP

    eta=Q(".70")
    vis=Q(".99")
    dark=Q(".0001")
    jit=Q(".01")
    defect=lambda x: Q(4,3)*H*(amax*x+jit+H)
    cmax=(amax**2/100+jit**2)/3+defect(Q(1,10))
    gap=(1-2*jit**2)*(Q(99,100)*amin**2/3-amax**4/10)
    gap-=defect(Q(1,10))+defect(Q(1))
    assert gap>0
    low=N*(eta**2/2*(1-vis+vis*cmax)+dark)
    high=low+N*eta**2/2*vis*gap
    # Discrete arcsine draws integrated directly in these inequalities
    win=compare((high,high),(low,low))[0]
    assert win>P_HOM
    size=bin_upper(TARGET,P_SEP,ROUNDS)
    power=bin_upper(TARGET,P_HOM,ROUNDS)
    assert size<Q("0.000495") and power>Q("0.9734")
    print("robust blinded test, total incident photons",4*N*ROUNDS)
    print("separable success cap, HOM success floor",float(p),float(win))
    print("comparison means, narrow and broad",float(low),float(high))
    print("robust threshold, rounds, size upper, power lower",
          TARGET, ROUNDS, float(size), float(power))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    if len(sys.argv)==3 and sys.argv[1]=="--table":
        write_table(sys.argv[2])
    elif len(sys.argv)==1:
        check()
    else:
        raise SystemExit("usage: tilt_table.py [--table EMPTY_DIRECTORY]")

