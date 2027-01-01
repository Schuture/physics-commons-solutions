"""Balanced 18-way sweep for DRIFT.md. All schedule validation is rational.
The real zeros are used only to design the table. Its actual time moments
are integrated directly from the integer boundaries used by the lab.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial, lcm
from itertools import product
import sys,csv
import folds as f
if not __debug__: raise SystemExit("assertions required")

n=9
slots=1_065_000_000
names=["scene","+1","+0.7","0","-0.7","-1"]
settings=["E+","E-","O"]
pairs=list(product(names,settings))
lengths=[x//30 for x in [f.n_scene]+f.n_ref for i in range(3)]
assert sum(lengths)==slots
path=Path(__file__).resolve().parent/"controls"/"drift.csv"
ceilings=list(map(Q,[".00003",".004",".00003",".004",".006",".006",".004",".004"]))
tol=Q(9,10**6)

def zeros(fraction):
    # Solve the orthogonality conditions for the monic polynomial in t.
    m=[Q(1)]
    for i in range(2*n):
        m.append(m[-1]*(i+1-fraction)/(i+2))
    coef=f.mm([[-x for x in m[n:2*n]]],f.inverse([m[j:j+n] for j in range(n)]))[0]+[Q(1)]
    den=lcm(*(q.denominator for q in coef))
    q=[int(den*a) for a in coef]
    def val(k,d):
        # d^n times monic polynomial scaled by den at rational k/d
        v=q[-1]
        t=d
        for a in reversed(q[:-1]):
            v=v*k+a*t
            t*=d
        return v
    z=[]
    d=1024
    prev=val(0,d)
    for j in range(1,d+1):
        cur=val(j,d)
        if not cur:
            z.append(Q(j,d))
        if prev*cur<0:
            a,b,D=j-1,j,d
            for i in range(62):
                c=val(a+b,2*D)
                if not c:
                    a,b=a+b,a+b
                elif c*prev>0:
                    a,b=a+b,2*b
                else:
                    a,b=2*a,a+b
                D*=2
            z.append(Q(a+b,2*D))
        prev=cur
    assert len(z)==n and z==sorted(z)
    return z

def cutpoints(length):
    a=zeros(Q(length,slots))
    b=[1-x for x in reversed(a)]
    # Round signed endpoints with the largest fractional remainders first.
    signed=[x*slots for p in zip([-y for y in a],b) for x in p]
    floors=[v.numerator//v.denominator for v in signed]
    diff=length-sum(floors)
    assert 0<=diff<=2*n
    ix=sorted(range(2*n),key=lambda j:floors[j]-signed[j])
    for j in ix[:diff]:
        floors[j]+=1
    return [(-x if j%2==0 else x) for j,x in enumerate(floors)]

def design():
    edges=[]
    duration=0
    for j,L in enumerate(lengths[:-1]):
        duration+=L
        edges.append(cutpoints(duration))
    changes=sorted((x,j) for j,row in enumerate(edges) for x in row)
    start=0
    index=len(pairs)-1
    ans=[]
    for end,k in changes:
        assert end>start and index in (k,k+1)
        ans.append((start,end,*pairs[index]))
        index=2*k+1-index
        start=end
    assert index==len(pairs)-1
    ans.append((start,slots,*pairs[index]))
    return ans

def write(where):
    with open(where,'x',newline='',encoding='ascii') as out:
        c=csv.writer(out,lineterminator='\n')
        c.writerow(["start_ns","stop_ns","input","setting"])
        c.writerows(design())

def read():
    with path.open() as inp:
        z=csv.reader(inp)
        assert next(z)==["start_ns","stop_ns","input","setting"]
        return [(int(i),int(j),a,b) for i,j,a,b in z]

def discrepancy(rows):
    # Primitive of each shifted Chebyshev polynomial through degree 2n-1.
    cheb=[[Q(1)],[Q(-1),Q(2)]]
    while len(cheb)<2*n:
        cheb.append(f.sub(f.mul([-2,4],cheb[-1]),cheb[-2]))
    prim=[[0]+[c/(i+1) for i,c in enumerate(L)] for L in cheb]
    times={Q(j,slots) for i,j,*p in rows}|{Q(0)}
    table={t:[f.ev(a,t) for a in prim] for t in times}
    gap=[]
    for p,L in zip(pairs,lengths):
        inter=[(i,j) for i,j,a,b in rows if (a,b)==p]
        assert sum(j-i for i,j in inter)==L
        avg=f.scale(f.add(*(f.sub(table[Q(j,slots)],table[Q(i,slots)]) for i,j in inter)),Q(slots,L))
        err=f.sub(avg,table[Q(1)])
        assert err[0]==0
        gap.append(2*f.abscoef(err))
    return max(gap)

def check():
    rows=read()
    assert rows==design()
    end=0
    for i,j,a,b in rows:
        assert i==end and j>i and (a,b) in pairs
        end=j
    assert len(rows)==307 and end==slots
    least=min(j-i for i,j,*p in rows)
    assert least==455361
    gap=discrepancy(rows)
    # Taylor-free polynomial approximation by Chebyshev interpolation
    fourier=2*Q(22,7)**(2*n)/factorial(2*n)
    print("drift cycle windows, ns shortest, ns total",len(rows),least,slots)
    print("temporal polynomial mismatch, harmonic residual",float(gap),float(fourier))
    assert fourier<Q(2,10**6)
    factor=2*tol+gap*(1+tol)
    e=factor*sum(f.sqrt_up(q)*r for q,r in zip(f.weights2,ceilings))
    dv=3*factor*sum(q*r for q,r in zip(f.weights2,ceilings))
    slope=Q(".065")+e*sum(f.sqrt_up(q) for q in f.slopes2)
    bias=Q(".00905")+e*(1+Q("1.81"))
    print("drift error in vector and variance, slope, bias",*map(float,[e,dv,slope,bias]))
    assert gap<Q(78,10**8) and dv<217
    assert slope<Q(".071")<f.limit_delta and bias<Q(".0181")<f.limit_bias
    # A scene is covered by the uniform variance bound plus dv. For the
    # references keep the tighter componentwise bounds.
    assert all(q+dv<lim for q,lim in zip(f.drift_nodes,f.limit_nodes))
    assert f.drift_nodes[0]+dv<f.limit_v
    assert max(f.sup(f.mix(f.lagrange,a)) for a in product([-1,1],repeat=5))<Q("1.81")
    for L,N in zip(lengths[::3],[f.n_scene]+f.n_ref):
        assert L*30==N
    print("drift design preserves the D1 count and risk certificate")

if __name__=="__main__":
    if len(sys.argv)==1:
        f.certify(False)
        check()
    elif len(sys.argv)==3 and sys.argv[1]=="--table":
        write(sys.argv[2])
    else:
        raise SystemExit("usage: drift.py [--table NEW_FILE]")

