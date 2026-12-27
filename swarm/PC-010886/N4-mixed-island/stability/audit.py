#!/usr/bin/env python3
"""Independent tests of unshifted physical scalar block bounds.

Use the Fourier calculation and exact derivatives from the point audit.
These are examples. The continuous verification is enclose.py.
"""
from enclose import C,read
import argparse
from collections import Counter
import multiprocessing as mp
from time import perf_counter
from flint import fmpq as Q,ctx
from audit_physical import I,Row,algebraic,derivatives,dot,ensure,monomials,moments,positive,tests
import audit_points
import primaries

PRIMARY=False


def coefficient(d,q):
    z=d-Q(1,2)
    if not z:
        ensure(q==Q(1,4))
        return Q(5,6)
    # Reconstruct d_N directly at the two arguments, with N=22.
    def reduced(x):
        u=Q(2)
        for i in range(22):
            u*=x+Q(1,2)+i
        for i in range(1,11):
            u*=2*x+2*i
        return u
    t=Q(5,6)+Q(2,3)*(q-Q(1,4))**2*reduced(0)/(z*reduced(z))
    B=(d-2*q)**2/(3*d*(2*d-1))
    ensure(0<t<=1+B)
    return t


def guard(r,s,e,d,row):
    L,K=r['L'],r['K']
    m=monomials(L)
    if row is None:
        w=[p(s) for p in derivatives(L,r['alpha'],1)]
        v=dot(m,w,moments(L,d,0,Q(0),K-1)[0])
        (v+w[0]*(1200 if PRIMARY else C*coefficient(d,Q(0)))).strict(d,s)
        return
    F=[[p(z) for p in v] for v,z in zip(row.F,[s,e]+[(s+e)/2]*3)]
    Iden=sum(F[i][0] for i in (0,1,2,4))
    ensure(Iden>0)
    if d>Q(1,2):
        A=moments(L,d,0,Q(0),K-1)[0]
        x,z,c,f=[dot(m,v,A) for v in (F[0],F[1],F[2],F[4])]
        h=Iden*(1200 if PRIMARY else C*coefficient(d,Q(0)))
        positive([x+h,c+f,z+h],d,'extra even')
    B,D=moments(L,d,0,e-s,K-1)
    w=dot(m,F[2],B)+dot(m,F[3],D)+dot(m,F[4],B)*(-1)
    q=(e-s)**2
    if PRIMARY:
        a=Q(1,2)
        price=Q(1)
        if a<d<min(s,a+primaries.DELTA):
            price=max(price,primaries.PRICE*(d-2*q)**2/(3*d*(2*d-1)))
        h=1200*Iden*price
        negative=(w+1200*Iden).b<0
    else:
        h=C*Iden*coefficient(d,q)
        negative=False
    (w+h).strict(d,'extra odd')
    return negative


def sample(task):
    name,r=task
    _,kind,_,dt=audit_points.one((name,r,Q(3)))
    s,S,e,E=[Q(i,10**9) for i in r['box']]
    a,b=(s+S)/2,(e+E)/2
    row=Row(r) if kind=='mixed' else None
    choices=[Q(500001,10**6),Q(3,4),Q(1),Q(2),Q(2999,1000)]
    threshold=Q(1,2)+primaries.DELTA
    if PRIMARY:choices.insert(1,threshold)
    negative=[]
    for d in choices:
        if guard(r,a,b,d,row):
            negative.append(str(d))
    short=bool(row and s==Q(1,2) and e<=1<=E)
    if short:
        guard(r,Q(1,2),Q(1),Q(1,2),row)
    return name,kind,len(choices),int(short),negative


def main(n,primary):
    global PRIMARY
    PRIMARY=primary
    ctx.threads=1
    t0=perf_counter()
    tests()
    tasks=primaries.read() if PRIMARY else read()
    if PRIMARY:print('Primary couplings only. Extra odd threshold',Q(1,2)+primaries.DELTA,flush=True)
    count=Counter()
    short=0
    failed=[]
    seen=set()
    with mp.get_context('fork').Pool(n) as p:
        for tag,kind,c,k,negative in p.imap_unordered(sample,tasks):
            ensure(tag not in seen and c==5+int(PRIMARY))
            seen.add(tag)
            count[kind]+=1
            failed.extend((tag,d) for d in negative)
            short+=k
            print('PASS',tag,kind,c,'additional scalar dimensions',k,'short',flush=True)
    ensure(seen==set(tag for tag,_ in tasks) and len(seen)==len(tasks) and short>0)
    if PRIMARY:
        print('Specimens where the unweighted finite bound would fail',len(failed),sorted(failed),flush=True)
    print('PHYSICAL STABILITY AUDIT PASSED',dict(count),len(seen),'rows',short,
          'short tests',round(perf_counter()-t0,3),'s')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=4)
    ap.add_argument('--primary',action='store_true',help='audit primaries.py instead')
    args=ap.parse_args()
    main(args.workers,args.primary)
