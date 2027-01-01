"""Offline receiver qualification for QUALIFICATION.md. Standard library.
All decision thresholds and arithmetic are rational. Floats are for display.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial, ceil
from itertools import product
import sys, csv
import folds as f

if not __debug__:
    raise SystemExit("Assertions must be enabled")
K, KEEP, DEG = 96, 36, 18
RND=10**20
G=7_000_000
aug2=[x+(3*x/G)**2 for x in f.weights2]
scale=Q(".132")
near=[1800000000,2600000000,3200000000,2600000000,1800000000]
wide_total=2_000_000_000
budgets=[3*b//2 for b in [f.n_scene]+f.n_ref]
cut=Q(".54")
delta=Q(".24")
rate_nodes=[6_350_000,3_850_000,5_650_000,3_850_000,6_350_000]
vmax=6_750_000
slope_limit=Q(".115")
vdiscrep=135000
norm_limit=Q(".006")
stat_limit=Q("0.00000215")
var_limit=Q("0.00000225")
path=Path(__file__).resolve().parent/"controls"/"wide.csv"


def cardinals():
    """Coefficients of the quotient by the five-node polynomial, indexed by j."""
    # integer polynomial in u, roots 4*k
    poly=[1]
    for i in range(-K,K+1):
        poly=[x-4*i*y for x,y in zip([0]+poly,poly+[0])]
    assert len(poly)==2*K+2
    for j in range(0,K+1):
        # Remove (u-4j) by synthetic division
        num=[0]*(2*K+1)
        for b in range(2*K,-1,-1):
            num[b]=poly[b+1]+(4*j*num[b+1] if b<2*K else 0)
        assert poly[0]+4*j*num[0]==0
        denom=(-1)**(K-j)*4**(2*K)*factorial(K+j)*factorial(K-j)
        # Divide by u^5 - (149/100)u^3 + (49/100)u
        qq=[Q(0)]*(2*K-4)
        for b in range(2*K,4,-1):
            x=num[b]
            num[b-2]+=Q(149,100)*x
            num[b-4]-=Q(49,100)*x
            qq[b-5]=x/denom if isinstance(x,Q) else Q(x,denom)
        if j==0:
            assert all(qq[b]==0 for b in range(0,len(qq),2))
        yield j,qq


def polys():
    plus={}
    omitted=Q()
    for j,qq in cardinals():
        if j>KEEP:
            omitted+=2*f.abscoef(qq)
        else:
            omitted+=(1 if j==0 else 2)*(f.abscoef(qq[DEG+1:])+Q(DEG+1,RND))
            plus[j]=[round(x*RND) for x in qq[:DEG+1]]
    out=[]
    for j in range(-KEEP,KEEP+1):
        # omega is odd, so the quotient at -j is -q_j(-u)
        out.append([(-a if j<0 and k%2==0 else a) for k,a in enumerate(plus[abs(j)])])
    return out,omitted


def qnorm2(q):
    return scale**2*Q(sum(4**j*t*t for j,t in enumerate(q)),RND**2)


def far_rates(u):
    # Wide scan nominal rate with known dark mean .00004. Large angles
    # are intentional. Degree-200 Taylor at zero, including signs.
    def trig(x,sine=False):
        assert abs(x)<=37
        # Horner form with integer recurrence
        # The input denominators are small.
        return sum((-1)**(j//2)*x**j/factorial(j)
                   for j in range(int(sine),201,2))
    assert Q(37**201,factorial(201))<Q(1,10**30)
    def d(y):
        return Q(1,2)-Q(999,2000)*trig(y)
    a,b=[d((u+s*Q(3,4))/4) for s in (-1,1)],[d((u-s*Q(4,5))/8) for s in (-1,1)]
    ans=[]
    for c,e in zip(a,b):
        ans.extend([c*e,c*(1-e)/8])
    c=d(u/4)
    e=Q(1,2)+Q(999,2000)*trig(u/8,True)
    ans.extend([c*e,c*(1-e),(1-c)*e/100,(1-c)*(1-e)/100])
    return [round((x/2+Q(4,100000))*RND) for x in ans]


def generate():
    coeffs,omitted=polys()
    # Tail and jump bounds for integer exposure allocation.
    points=list(range(-KEEP,KEEP+1))
    rates=[far_rates(Q(4*j)) for j in points]
    units=[f.sqrt_up(qnorm2(q)*3*sum(Q(x,RND)*a for x,a in zip(r,aug2)))
           for q,r in zip(coeffs,rates)]
    baseline=300_000
    free=wide_total-len(units)*baseline
    n=[baseline+int(free*v/sum(units)) for v in units]
    n[KEEP]+=wide_total-sum(n)
    assert n==n[::-1]
    return [[4*j,N]+row+q for j,N,row,q in zip(points,n,rates,coeffs)],omitted


def table():
    with path.open() as fd:
        rows=csv.reader(fd)
        next(rows)
        return [list(map(int,row)) for row in rows]


def write_table(out):
    rows=generate()[0]
    with open(out,'x',encoding='ascii',newline='') as fd:
        w=csv.writer(fd,lineterminator='\n')
        w.writerow(['u','incident']+[f'r{i+1}_times_1e20' for i in range(8)]
                   +[f'q{i}_times_1e20' for i in range(DEG+1)])
        w.writerows(rows)


def wide_variance(row,counts=None):
    u,N,*data=row
    q=data[8:]
    jumps2=[qnorm2(q)*9*r/(N*N) for r in aug2]
    mult=counts if counts is not None else [Q(N,3)*Q(z+1,RND) for z in data[:8]]
    return sum(c*x for c,x in zip(mult,jumps2)),max(jumps2)


def wide_stat(rows,counts):
    """Euclidean norm of the observed vector and its squared jump total."""
    vec=[[Q(0)]*5 for _ in range(DEG+1)]
    sv=Q()
    for row,c in zip(rows,counts):
        u,N,*data=row
        err=[Q(3*x,N)-Q(z,RND) for x,z in zip(c,data)]
        w=f.mm([err],f.W)[0]+[sum(3*a*r/G for a,r in zip(err,f.weights2))]
        for i,v in enumerate(data[8:]):
            vec[i]=f.add(vec[i],f.scale(w,Q(v,RND)))
        sv+=wide_variance(row,c)[0]
    val=scale**2*sum(4**i*(f.vnorm2(r)+r[4]**2) for i,r in enumerate(vec))
    return val,sv


def baseline_near():
    return [round(RND*r) for r in f.describe(f.resp(),False)[2]]


def near_stat(counts,ref=None):
    if ref is None: ref=baseline_near()
    probs=[f.scale(c,Q(3,n)) for c,n in zip(counts,near)]
    coefs=f.mm(f.ci,f.mm(probs,f.W))
    dist2=sum(Q(d,dk)*(x-int(i==j))**2 for i,(dk,row) in enumerate(zip(f.D2,coefs[1:]))
                  for j,(d,x) in enumerate(zip(f.D2,row)))
    vv=[sum(3*v*r for v,r in zip(f.weights2,row)) for row in probs]
    return dist2,max(abs(x-Q(r,RND)) for x,r in zip(vv,ref))


def exp_neg(x):
    # Positive series bound; truncating x itself upwards would be unsafe.
    x=min(Q(32),Q(x))
    a,b=x.numerator,x.denominator
    den=factorial(100)*b**100
    # geometric monotonicity of reciprocal of partial sums
    return Q(den,sum(a**i*b**(100-i)*(factorial(100)//factorial(i)) for i in range(101)))


def tail(v,j,t,factor=2):
    return factor*exp_neg(t*t/(2*(v+j*t/3)))


def evaluate(near_counts,wide_counts,verbose=True):
    rows=table()
    assert len(near_counts)==5 and len(wide_counts)==len(rows)==2*KEEP+1
    assert all(len(x)==8 and all(type(y)==int and y>=0 for y in x)
               for x in list(near_counts)+list(wide_counts))
    a,b=near_stat(near_counts)
    c,d=wide_stat(rows,wide_counts)
    ok=a<=slope_limit**2 and b<=vdiscrep and c<=norm_limit**2 and d<=stat_limit
    if verbose:
        print("qualification statistics and limits (display rounded)")
        for name,x,y in zip(("slope","node","wide","jump sum"),
                (f.sqrt_up(a),b,f.sqrt_up(c),d),(slope_limit,vdiscrep,norm_limit,stat_limit)):
            print(name,float(x),float(y))
        print("PASS" if ok else "NO PASS")
    return ok


def read_actual(file,labels):
    rows=list(csv.reader(Path(file).read_text().splitlines()))
    if [r[0] for r in rows]!=labels: raise ValueError("incorrect or missing input labels")
    counts=[[int(x) for x in r[1:]] for r in rows]
    if not all(len(c)==8 and min(c)>=0 for c in counts): raise ValueError("invalid counts")
    return counts


def check():
    rows,omitted=generate()
    assert rows==table() and sum(row[1] for row in rows)==wide_total
    # Nominal transfer and counts at the five near positions
    pp=f.resp()
    s0,r0,vi,v0,_,_=f.describe(pp,False)
    assert s0<Q("0.000001") and r0<Q("0.00734") and v0<6_073_000
    vref=[Q(a,RND) for a in baseline_near()]
    verror=2*f.variance_poly(pp)[1]+Q(1,RND)
    assert verror<1
    assert all(x+2*vdiscrep<=b for x,b in zip(vref,rate_nodes))
    leb=max(f.sup(f.mix(f.lagrange,a)) for a in product([-1,1],repeat=5))
    assert leb<Q('1.81')
    omega=[0,Q('0.49'),0,Q('-1.49'),0,1]
    assert f.sup(omega,pieces=48)<Q('.114')
    assert Q('.114')**2*Q(4,3)<scale**2

    # Wide-grid interpolation tail on the pupil
    assert (1-Q(1,6)+Q(1,120))**2<Q('.71')
    z=Q('.71')
    first=z**K/(1-z)
    deriv=first+K*z**(K-1)/(1-z)+z**K/(1-z)**2
    trace_err=2*(2*first+deriv)
    assert trace_err<Q('0.000000000006')
    total=sum(f.sqrt_up(x) for x in aug2)
    assert total<470000 and omitted<Q(35,10**12)
    assert all(-1<=v<=2*RND for row in rows for v in row[2:10])
    # Nominal Taylor and rounding, omitted coefficients, two interpolation tails
    qsum=sum(sum(abs(k) for k in row[10:]) for row in rows)
    assert qsum<2*RND
    err=total*(2*(1+leb)*trace_err+Q('.114')*(2*omitted+Q(qsum,RND**2)))
    assert err<Q('.000025')
    joint=2*norm_limit+err
    assert joint+r0<Q('.02')
    assert v0+leb*(2*vdiscrep+1)+G*joint<vmax

    # Stationary shift hypotheses: if any single true near variance is out
    # of range, bound acceptance on that prechosen index alone.
    sj,max_near_fail=Q(0),Q(0)
    for n,nom in zip(near,vref):
        jump=9*max(f.weights2)/n
        # Upper and lower tails for nominal variance measurement
        sj+=tail((nom+1)*jump,jump,Q(vdiscrep-1))
        # On either bad side the largest chance is at closest boundary
        max_near_fail=max(max_near_fail,
               tail((nom+2*vdiscrep)*jump,jump,Q(vdiscrep),factor=1))

    def slope_var(v):return sum(a*x/n for a,x,n in zip(f.slopes2,v,near))
    b=max(3*f.sqrt_up(max(f.weights2)*a)/n for n,a in zip(near,f.slopes2))
    nom_slope=tail(slope_var(vi),b,slope_limit-s0)
    # use norm tail directly for false pass
    false_slope=tail(slope_var(rate_nodes),b,delta-slope_limit)

    vv,jj=zip(*(wide_variance(row) for row in rows))
    var0=sum(vv)
    j2=max(jj)
    assert var0<Q('.0000014') and j2<Q('.000004')**2
    # Negative checks use upper bound on v-hat, an observable Poisson statistic.
    false_v=tail(j2*var_limit,j2,var_limit-stat_limit,factor=1)
    false_res=tail(var_limit,f.sqrt_up(j2),norm_limit)
    nom_v=tail(j2*var0,j2,stat_limit-var0,factor=1)
    # The printed wide table differs by <=1/RND from exact reference rates.
    # Bound the full weighted coefficient norm too, not only the supremum.
    nominal_center_error=total*sum(f.sqrt_up(qnorm2(row[10:])) for row in rows)/RND
    assert nominal_center_error<Q(1,10**10)
    nom_res=tail(var0,f.sqrt_up(j2),norm_limit-nominal_center_error)
    nominal_failure=sj+nom_slope+nom_v+nom_res
    false_pass=max(max_near_fail,false_slope,false_v,false_res)
    print("wide deterministic error, variance, largest jump",float(err),float(var0),float(f.sqrt_up(j2)))
    print("qualification nominal false rejection components",*map(float,[sj,nom_slope,nom_v,nom_res]))
    print("unsafe transfer false pass components",*map(float,[max_near_fail,false_slope,false_v,false_res]))
    print("unsafe pass upper / nominal pass lower",float(false_pass),float(1-nominal_failure))
    assert nominal_failure<Q('.02') and false_pass<Q('.003')
    risk=f.risk_bound(delta,Q('.02'),rate_nodes,vmax,budgets[0],budgets[1:],cut=cut,verbose=False)
    assert risk<Q('.00971')
    nt=sum(near)+wide_total+sum(budgets)
    print("qualification plus new estimation photons and risk bound",nt,float(risk))
    assert nt==29975000000 and f.camera_lower(False)>nt*Q('1.119')
    c1=[[round(f.ev(g,u)*n/3) for g in pp] for n,u in zip(near,f.nodes)]
    c2=[[round(Q(n*t,3*RND)) for t in row[:8]] for _,n,*row in rows]
    assert evaluate(c1,c2,False)
    assert not evaluate([[0]*8]*5,c2,False)
    assert not evaluate(c1,[[10**10]*8]*len(rows),False)
    val=[[round(f.ev(g,u)*n/3) for g in pp] for n,u in zip(budgets,[Q(1)]+f.nodes)]
    raw,d2,failed=f.readout(val,budgets,cut)
    assert not failed and f.vnorm2(f.sub(raw,[Q(1)]*4))<Q(1,10**5)


if __name__=="__main__":
    labels=["+1","+0.7","0","-0.7","-1"]
    if len(sys.argv)==1:
        check()
    elif sys.argv[1]=="verify" and len(sys.argv)==4:
        evaluate(read_actual(sys.argv[2],labels),read_actual(sys.argv[3],[str(r[0]) for r in table()]))
    elif sys.argv[1]=="estimate" and len(sys.argv)==3:
        raw,dsq,failed=f.readout(read_actual(sys.argv[2],["scene"]+labels),budgets,cut)
        print("fallback",failed)
        print("coefficient estimates",*[float(x)*d**.5 for x,d in zip(raw,dsq)])
    elif sys.argv[1]=="--table" and len(sys.argv)==3:
        write_table(sys.argv[2])
    else:
        raise SystemExit("usage: qualify.py [verify near.csv wide.csv | estimate data.csv | --table NEW_FILE]")

