"""Tiny exhaustive tests of the expansions and the hard-indicator calculation.

Only tests finite algebra. This script is not a gap certificate.
"""
from itertools import combinations, product
import cmath
from math import sqrt, pi, exp
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad

def subsets(items):
    items=tuple(items)
    for k in range(len(items)+1):
        yield from combinations(items,k)

def separation():
    """A model of mandatory inventories surrounded by selected defaults.

    A label may carry both a hidden choice and an outgoing one. Compare
    expanding under the full expectation and splitting by every connected
    component, checking the converse enumeration of disjoint collections.
    """
    n=5
    vertices=set(range(n))
    samples=np.array(list(product([-1.,1.],repeat=n)))
    ii={i:{i,(i+1)%n} for i in vertices}
    pr=[.94+.011*samples[:,i]+.022*samples[:,(i+1)%n] for i in range(n)]
    def weight(i,hidden,flags):
        return .041+.003j*samples[:,i]*samples[:,(i+1)%n]+.005*((i+1)%n in hidden)+.002*((i+1)%n in flags)
    def test(i,h,f):
        return .021j+.004*samples[:,i]-.006j*samples[:,(i+1)%n]+.001*((i+1)%n in h|f)
    def direct(flags):
        s=0j
        for h in subsets(vertices):
            hidden=set(h)
            w=np.ones(len(samples),complex)
            for i in vertices:
                w*=1-pr[i] if i in hidden else pr[i]
                if i in flags:
                    w*=weight(i,hidden,flags)
                w*=1+test(i,hidden,flags)
            s+=w.mean()
        return s
    # k=0 no hidden factor, 1 complement, 2 retained default, 3 opened
    # default failure. A nearby primary prevents opening (here only an
    # incident flag at the same site). All factors see spins i and i+1.
    a={}
    for i in vertices:
        for k in (0,1,2,3):
            for bad in (False,True):
                if k!=1 and (bad!=(k==2)):continue
                for extra in (False,True):
                    if k==0 and not extra and not bad:continue
                    a[i,k,bad,extra]=ii[i]
    bypos=[[(None,None,False,False)]+[key for key in a if key[0]==i] for i in vertices]
    # Add all connected selections with their internal eligibility rules.
    # The support used for a flag includes its own site, hence all
    # omitted-neighbor status checks are decided within a component.
    bank={}
    for choice in product(*bypos):
        pick=[key for key in choice if key in a]
        if not pick:continue
        used={pick[0]}
        for m in range(n):
            region=set.union(*(a[x] for x in used))
            used.update(x for x in pick if a[x]&region)
        if len(used)!=len(pick):continue
        flags={i for i,k,bad,extra in pick if bad}
        hidden={i for i,k,bad,extra in pick if k==1}
        w=np.ones(len(samples),complex)
        for key in pick:
            i,k,bad,extra=key
            if k==1:w*=1-pr[i]
            if k==2:w*=pr[i]
            if k==3:w*=pr[i]-1.
            if bad:w*=weight(i,hidden,flags)
            if extra:w*=test(i,hidden,flags)
        R=(frozenset(region),frozenset(flags))
        bank[R]=bank.get(R,0.)+w.mean()
    totals={b:0j for b in subsets(sorted(vertices))}
    def build(used,inv,w,keys):
        totals[tuple(sorted(inv))]+=w
        for i,k in enumerate(keys):
            region,flags=k
            if not used&region:
                build(used|region,inv|flags,w*bank[k],keys[i+1:])
    build(set(),set(),1.,list(bank))
    diffs=[abs(direct(set(k))-total) for k,total in totals.items()]
    assert max(diffs)<2.e-13
    print("inventory patterns",len(diffs),"grouped weights",len(bank),"largest discrepancy",max(diffs))

def forbidden():
    """Compute the resummed Mayer coefficients by subset inversion."""
    sets=[{0,1},{1,2},{2,3},{4},{5},{1},{3,4}]
    w=[(.01-.003j)*(i+1)*(-1)**i for i in range(len(sets))]
    def compatible(p):
        return all(not sets[a]&sets[b] for a,b in combinations(p,2))
    def partition(p):
        return sum(np.prod([w[i] for i in q]) for q in subsets(p) if compatible(q))
    logc={}
    allp=tuple(range(len(w)))
    for p in subsets(allp):
        logc[p]=cmath.log(partition(p))-sum(logc[q] for q in subsets(p) if q!=p)
    err=dis=0.
    for p,x in logc.items():
        if not p:continue
        touch={p[0]}
        for _ in p:
            reg=set.union(*(sets[x] for x in touch))
            touch.update(x for x in p if sets[x]&reg)
        if len(touch)<len(p):dis=max(dis,abs(x))
    for marks in subsets(range(6)):
        avail=[i for i in allp if not sets[i]&set(marks)]
        bg=partition(allp)
        for p,x in logc.items():
            if p and any(i not in avail for i in p):
                bg*=1+(cmath.exp(-x)-1)
        err=max(err,abs(bg-partition(avail)))
    print("disconnected log residual",dis,"forbidden log factor residual",err)
    assert max(err,dis)<1e-12

def hard():
    """Indicator of a positive half line with an observable in another row."""
    R=np.random.default_rng(787)
    error=dererr=0.
    for d in (3,6,10):
        for _ in range(5):
            x=R.normal(size=(d,d))
            s=np.eye(d)+x@x.T/d
            ds=R.normal(size=(d,d))*.13
            ds+=ds.T.copy()
            m=R.normal(size=2)*.35
            dm=R.normal(size=2)
            g=.21
            a=1.8
            def characteristic(t):
                C=(s+ds*t)[:2]@(s+ds*t)[:2].T*g*g
                mu=m+t*dm
                return np.exp(1j*a*mu[1]-.5*C[1,1]*a*a)*ndtr((mu[0]+1j*a*C[0,1])/sqrt(C[0,0]))
            l=s[:2];dl=ds[:2]
            C=l@l.T*g*g
            D=(l@dl.T+dl@l.T)*g*g
            r=C[1,0]/C[0,0]
            dr=(D[1,0]-r*D[0,0])/C[0,0]
            v=C[1,1]-r*C[1,0]
            dv=D[1,1]-dr*C[1,0]-r*D[1,0]
            def physical(x,diff):
                y=x-m[0]
                z=np.exp(-.5*y*y/C[0,0]-.5*a*a*v+1j*a*(m[1]+r*y))/sqrt(2*pi*C[0,0])
                if diff:
                    z*=y*dm[0]/C[0,0]+.5*D[0,0]*(y*y/C[0,0]-1)/C[0,0]-.5*a*a*dv+1j*a*(dm[1]+dr*y-r*dm[0])
                return z
            def total(diff):
                return sum(u*quad(lambda x: f(physical(x,diff)),0,np.inf,epsabs=1e-12)[0] for u,f in [(1,np.real),(1j,np.imag)])
            h=1.e-5
            error=max(error,abs(total(False)-characteristic(0)))
            dererr=max(dererr,abs(total(True)-(characteristic(h)-characteristic(-h))/(2*h)))
    print("hard physical-variable integration error",error,"first derivative error",dererr)
    assert error<1.e-10 and dererr<2.e-7

if __name__=='__main__':
    separation()
    forbidden()
    hard()
