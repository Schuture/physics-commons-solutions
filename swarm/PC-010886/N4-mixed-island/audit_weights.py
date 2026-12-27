#!/usr/bin/env python3
"""Audit the normalization of both estimates entering the window weights.

Compare the two constants at the midpoint using an independent radial
reconstruction and rational intervals. This is a spot test. The full
all-dimensions proof is in windows.py and mass.py.
"""
from windows import Model,Proof,Box,v,finish,format_result,validate
from mass import light_margin,interval_bound
from audit_physical import Row,Q,ctx,dot,I,positive,ensure,moments,power,HERE
from time import perf_counter
from fractions import Fraction as F
import json,argparse


def extended(x):
    u=x
    j=0
    while u>2:
        u/=2
        j+=1
    f=power(u)
    for i in range(j):f=f*f
    return f

def check(r,model=None):
    validate(r)
    cap=r.get('mode') in ('cap','orth')
    orth=r.get('mode')=='orth'

    C,l,a,b=r['window']
    d=(Q(a)+Q(b))/2
    even=C=='even'
    L,K=r['L'],r['K']
    edge=Q(l+1) if l else Q(3)
    ensure(d>edge)
    n=max(1,K-2-l) if l else K-1
    M=Model(L,K,sorted({0,l})) if model is None else model
    ensure(M.L==L and M.K==K and 0 in M.odd and l in M.odd)
    box=Box(*[Q(t,v.D) for t in r['box']],r['t'])
    ends=list(map(Q,r['ends']))
    rays=list(map(Q,r['wedge']))
    p=Proof(M,box,r['alpha'],rays,ends=ends,factored=L>=33)
    L0=light_margin(p)
    z0=interval_bound(p,r['window'],4,physical=cap,orth=orth)
    w=finish(L0,z0,r)
    ensure(w>0)
    # Any normalization mismatch in the two estimates may invalidate
    # the weight even when the omission of the window is impossible.
    s,e=box.sc,box.ec
    row=Row(r)
    vals=[[f(t) for f in col] for col,t in zip(row.F,[s,e]+[(s+e)/2]*3)]
    def f(i,m):return dot(row.terms,vals[i],m)
    def H(x,j,N):
        m=moments(L,x,j,Q(0),N)[0]
        return f(0,m),f(2,m)+f(4,m),f(1,m)
    def G(x,j,N):
        m,u=moments(L,x,j,e-s,N)
        return f(2,m)+f(3,u)*((-1)**j)+f(4,m)*(-1)
    x,y,z=H(e,0,K-1)
    m=G(s,0,K-1)
    identity=sum((I(vals[j][0]) for j in [0,1,2,4]),I(0))
    for t in [rays[1],rays[3],(rays[1]+rays[3])/2]:
        for A in ends:
            tlight=(x+y*t+z*(t*t))*power(e)+m*power(s)
            (identity+tlight*(A*A)+(-L0)).strict('margin')
    # Compare the regular block at both endpoints and the center.
    result=format_result(w,r)
    value=Q(str(F(result.split()[-1])))
    for x in [Q(a),d,Q(b)]:
        factor=extended(x)
        scale=factor if cap else I(1)
        if even:
            u,vv,z=H(x,l,n)
            a0,b0,c0=Q(1),Q(0),Q(1)
            if orth:
                den=s*s+e*e
                a0,b0,c0=e*e/den,-2*s*e/den,s*s/den
            positive([u*scale+(-z0*a0),vv*scale+(-z0*b0),z*scale+(-z0*c0)],'target')
        else:
            (G(x,l,n)*scale+(-z0)).strict('target')
        if cap:
            (I(L0)+I(z0)*value).strict('upper bound')
        else:
            (I(L0)+factor*(z0*value)).strict('lower bound')
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('rows',nargs='+',type=int,help='one-based window IDs')
    ap.add_argument('--batch',action='store_true',help='reuse one table for rows at the same L and K')
    args=ap.parse_args()
    ctx.threads=1
    ctx.prec=160
    data=list(map(json.loads,(HERE/'certificates'/'windows.jsonl').read_text().splitlines()))
    t=perf_counter()
    batch=None
    if args.batch:
        ensure(all(1<=i<=len(data) for i in args.rows))
        chosen=[data[i-1] for i in args.rows]
        (L,K),={(r['L'],r['K']) for r in chosen}
        spins=sorted({0}|{r['window'][1] for r in chosen})
        print('Building order',L,K,'spins',spins,flush=True)
        batch=Model(L,K,spins)
        print('Model ready in',round(perf_counter()-t,2),'s',flush=True)
    for i in args.rows:
        ensure(1<=i<=len(data))
        r=data[i-1]
        print('PASS',i,r['window'],check(r,batch),round(perf_counter()-t,2),'s',flush=True)
    print('PHYSICAL WINDOW AUDIT PASSED',len(args.rows),'rows')
