#!/usr/bin/env python3
"""Test each regular spin in each row using the independent z recurrence.

This finite collection of point tests is additional to the all-parameter
proof. Contractions and matrix sign tests are exact over Q(sqrt(2)).
"""
from collections import defaultdict
from fractions import Fraction as F
from time import perf_counter
import argparse
import json
import multiprocessing as mp
from flint import ctx,fmpq as Q
from audit_physical import derivatives,monomials,moments,ensure,algebraic
import verify

def pos(x):
    a,b=x
    if a>0:return b>=0 or a*a>2*b*b
    return b>0 and 2*b*b>a*a

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def sub(x,y):
    return x[0]-y[0],x[1]-y[1]

def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c

def contract(a,m,p):
    x=y=Q(0)
    ensure(len(a)==len(m)==len(p))
    for w,(u,v),odd in zip(a,m,p):
        if odd:u,v=2*v,u
        x+=w*u
        y+=w*v
    return x,y

def pure(r):
    n=(r['L']+1)*(r['L']+3)//8
    ensure(len(r['alpha']) in (n,5*n))
    return len(r['alpha'])==n

def rect(r):
    return tuple(F(x,10**9) for x in r['box'])

def setup(r,odd,d):
    L=r['L']
    n=(L+1)*(L+3)//8
    x,X,y,Y=rect(r)
    if odd:
        ensure(not pure(r))
        l,h=max(x,y-d),min(X,Y-d)
        s=(l+h)/2
        e=s+d
    else:
        s,e=(x+X)/2,(y+Y)/2
    ensure(x<=s<=X and y<=e<=Y and (not odd or e-s==d))
    s,e=Q(str(s)),Q(str(e))
    def coeff(i):
        z=s if i==0 else e if i==1 else (s+e)/2
        w=r['alpha'][i*n:(i+1)*n]
        return [f(z) for f in derivatives(L,w,int(i!=4))]
    if odd:
        return [a-b for a,b in zip(coeff(2),coeff(4))],coeff(3)
    if pure(r):return [coeff(0)]
    return [coeff(0),[a+b for a,b in zip(coeff(2),coeff(4))],coeff(1)]

def check(task):
    t0=perf_counter()
    L,K,odd,d,items,gap=task
    H=[setup(r,odd,d) for k,r in items]
    parity=[a%2 for a,b in monomials(L)]
    n=0
    for ell in range(0,K-1,1 if odd else 2):
        N=max(1,K-2-ell) if ell else K-1
        if ell:
            dimensions=(ell+Q(101,100),ell+Q(31,16)) if odd else (Q(ell+1),ell+Q(28,27))
        else:
            dimensions=(gap,Q(16,3)) if odd else (gap,Q(23,6))
        # A lower bound row for a spectral window has a regular
        # positivity argument only on the complement of that window.
        # If relevant, use its upper endpoint and a point above it.
        stop=omitted_until(items,odd,ell)
        if stop is not None:
            ensure(stop>ell+1 and stop>=(ell+1 if ell else gap))
            dimensions=stop,stop+Q(1,17)
            print('Sampling above window',L,K,'odd' if odd else 'even',ell,stop,
                  'rows',len(items),flush=True)
        for Delta in dimensions:
            A,B=moments(L,Delta,ell,Q(str(d)),N)
            for (key,r),f in zip(items,H):
                x=contract(f[0],A,parity)
                if odd:
                    y=contract(f[1],B,parity)
                    ok=pos(sub(x,y) if ell%2 else add(x,y))
                else:
                    ok=pos(x)
                    if len(f)==3:
                        y,z=contract(f[1],A,parity),contract(f[2],A,parity)
                        ok=ok and pos(z) and pos(sub(mul((4,0),mul(x,z)),mul(y,y)))
                ensure(ok,key,ell,Delta,odd)
                n+=1
    print('PASS',L,K,'odd' if odd else 'even','d',d,'rows',len(H),'checks',n,
          'seconds',round(perf_counter()-t0,3),flush=True)
    return [(k,odd) for k,r in items],n

def groups(items):
    even=defaultdict(list)
    odd=defaultdict(list)
    for k,r in items:
        key=(r['L'],r['K'])
        even[key].append((k,r))
        if not pure(r):
            x,X,y,Y=rect(r)
            odd[key].append((y-X,Y-x,k,r))
    tasks=[(*key,False,F(0),v) for key,v in even.items()]
    # A group of odd rows can share the states if they admit a common
    # e-s. Intersect these intervals and use a small-denominator value.
    for (L,K),v in odd.items():
        todo=v
        while todo:
            h=min(b for a,b,k,r in todo)
            block=[(a,b,k,r) for a,b,k,r in todo if a<=h]
            todo=[(a,b,k,r) for a,b,k,r in todo if a>h]
            l=max(a for a,b,k,r in block)
            d=(l+h)/2
            if h>l:
                size=32
                while not l<d.limit_denominator(size)<h:size*=2
                d=d.limit_denominator(size)
            tasks.append((L,K,True,d,[(k,r) for a,b,k,r in block]))
    tasks.sort(key=lambda a:-a[0]**3*(1+.04*len(a[4])))
    return tasks

def omitted_until(items,odd,ell):
    endpoints=[]
    for _,r in items:
        if 'window' not in r or r.get('mode') in ('cap','orth'):continue
        c,j,a,b=r['window']
        ensure(c in ('even','odd') and Q(a)<Q(b))
        if (c=='odd')==odd and j==ell:endpoints.append(Q(b))
    return max(endpoints) if endpoints else None


def supplement_rows():
    from audit_tail import inputs
    plans={
        'alternate/magnitudes':4, 'certificates/quick':26,
        'certificates/ward':1, 'certificates/windows':56,
        'projection/full':9, 'projection/quick':7, 'multiplicity':2,
        'threshold/extra':2, 'threshold/lower-extra':2,
    }
    groups=defaultdict(list)
    already={'certificates/'+b for b in verify.FILES+verify.MAGNITUDES}
    already.update('threshold/'+b for b in ('gap','lower','threshold-magnitudes','lower-magnitudes'))
    ensure(not set(plans).intersection(already))
    for k,r in inputs(False):
        stem=k.split('#')[0]
        if stem in already:continue
        ensure(stem in plans)
        plans[stem]-=1
        gap={'threshold/extra':Q(29,10),'threshold/lower-extra':Q(11,4)}.get(stem,Q(3))
        groups[gap].append((k,r))
    ensure(not any(plans.values()))
    for gap,rows in groups.items():yield rows,gap


def sets(suite):
    if suite=='threshold':
        for prefix,base,g in [('threshold','gap',Q(29,10)),('lower','lower',Q(11,4))]:
            rows=[]
            for name in (base,prefix+'-magnitudes'):
                data=(verify.ROOT/'threshold'/(name+'.jsonl')).read_text().splitlines()
                rows.extend((name+'#'+str(i),json.loads(line)) for i,line in enumerate(data,1))
            yield rows,g
    elif suite=='strip':
        from audit_tail import inputs
        yield list(inputs(strip=True)),Q(3)
    elif suite=='supplement':
        yield from supplement_rows()
    elif suite=='stability':
        # Only the new records. Reused records already occur in the main audit.
        rows=[]
        for name in ('additional','primary'):
            data=(verify.ROOT/'stability'/(name+'.jsonl')).read_text().splitlines()
            rows.extend((name+'#'+str(i),json.loads(line)) for i,line in enumerate(data,1))
        yield rows,Q(3)
    else:
        ensure(suite=='main')
        yield verify.readfiles(verify.FILES+verify.MAGNITUDES),Q(3)


def run(workers,suite):
    ctx.threads=1
    t0=perf_counter()
    for i in range(-24,25):
        for j in range(-24,25):
            ensure(pos((i,j))==(algebraic(Q(i),Q(j)).a>0))
    print('Exact quadratic signs checked at 2401 pairs',flush=True)
    items=[]
    tasks=[]
    for rows,gap in sets(suite):
        if suite!='main':print('Supplement',suite,len(rows),'regular scalar threshold',gap,flush=True)
        items.extend(rows)
        tasks.extend(task+(gap,) for task in groups(rows))
    want={(k,False) for k,r in items}|{(k,True) for k,r in items if not pure(r)}
    neven=sum(r['K']//2 for k,r in items)
    nodd=sum(r['K']-1 for k,r in items if not pure(r))
    print('Tasks',len(tasks),'regular channels',neven,nodd,'rows',len(items),flush=True)
    seen=set()
    n=0
    with mp.get_context('fork').Pool(workers) as pool:
        for keys,count in pool.imap_unordered(check,tasks):
            ensure(len(set(keys))==len(keys) and not seen.intersection(keys))
            seen.update(keys)
            n+=count
    ensure(seen==want and n==2*(neven+nodd))
    print('ALL SPIN TESTS PASSED',n,'finite tests',len(items),'rows',
          round(perf_counter()-t0,3),'s',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=4)
    ap.add_argument('--suite',choices=('main','threshold','stability','supplement','strip'),default='main')
    a=ap.parse_args()
    run(a.workers,a.suite)
