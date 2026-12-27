#!/usr/bin/env python3
"""Independent check of the geometry and numerical input of the full proof.

This is an optional test. The source of parameters is the list of
claimed bounds in verify.py and projection/corollaries.py, cross-checked against result.json.
No crossing kernels, positivity tests or coverage routines are reused.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import re
from flint import ctx, arb_mat as Mat, fmpq as Q

import verify as target  # constants only

HERE=Path(__file__).resolve().parent
D=10**9
BEFORE=(-1,F(0))
AFTER=(1,F(0))


def need(ok,*details):
    if not ok: raise ValueError(details)


def at(n):
    return (0,F(n))


def arcs(iv):
    """Return closed intervals on [-infinity,+infinity].
    Orient the two endpoints of the projective arc so that rotation
    from u to v through their positive cone is counterclockwise. The
    slope increases until a passage through the point at infinity.
    """
    if iv is None:
        return [(BEFORE,AFTER)]
    a,b,c,d=map(F,iv)
    need(a*d!=c*b,'collinear endpoints')
    if a*d<c*b:a,b,c,d=c,d,a,b
    l=at(b/a) if a else BEFORE
    h=at(d/c) if c else AFTER
    if l<h:return [(l,h)]
    return [(BEFORE,h),(l,AFTER)]


def union(pieces):
    ans=[]
    for lo,hi in sorted(pieces):
        need(lo<hi,'interval order')
        if ans and lo<=ans[-1][1]:
            ans[-1]=(ans[-1][0],max(hi,ans[-1][1]))
        else: ans.append((lo,hi))
    return ans


def includes(U,l,h):
    return any(a<=l and h<=b for a,b in U)


def tests():
    # Compare the oriented arcs with the coefficients from a linear
    # solve in the original, signed representatives of the rays.
    p=[xy for xy in product(range(-2,3),repeat=2) if xy!=(0,0)]
    count=0
    for (a,b),(c,d) in product(p,repeat=2):
        det=a*d-b*c
        if det==0:continue
        v=arcs((a,b,c,d))
        for (x,y) in p:
            s=F(x*d-c*y,det)
            t=F(a*y-b*x,det)
            if x:
                z=at(F(y,x))
                ok=includes(v,z,z)
            else:
                ok=includes(v,AFTER,AFTER) or includes(v,BEFORE,BEFORE)
            need(ok==((s>=0 and t>=0) or (s<=0 and t<=0)),'sector')
            count+=1
    a=arcs((0,-1,1,2))
    b=arcs((1,2,0,1))
    need(union(a+b)==arcs(None))
    need(len(union(a+arcs((1,F(2)+F(1,10**30),0,1))))==2,'small hole')
    need(len(union(arcs((1,1,-1,1))))==2,'interior hole')
    print('Arc probes',count,'including both orientations, vertical and wraparound')


def check_statement():
    out=json.loads((HERE/'result.json').read_text())['statement']
    claimed=[F(t) for t in re.findall(r'(?<![A-Za-z0-9.])([0-9]+\.[0-9]+|3(?=\]))',out)]
    from projection import corollaries as co
    need(tuple(F(x,D) for x in target.INNER)==co.S+co.E and target.RATIO==co.R)
    need(tuple(target.OPE[0,sign] for sign in (1,-1))==co.A)
    need(tuple(target.OPE[1,sign] for sign in (1,-1))==co.B)
    wanted=[F(u,D) for u in target.OUTER+target.INNER]+list(target.RATIO)
    wanted+=list(co.FINE_A+co.FINE_B)+[100*co.MAX_AREA,F('1.523')]
    need(claimed==wanted,'decimal claim',claimed,wanted)
    print('Statement agrees with all 14 exact endpoints and 2 percentages')


def bits(mask):
    while mask:
        l=mask & -mask
        yield l.bit_length()-1
        mask-=l


def strips(all_rows,axis):
    i=2*axis
    a,b=target.OUTER[i:i+2]
    xs=set([a,b])
    for r in all_rows:xs.update(r['box'][i:i+2])
    for w in (target.INNER,target.PLAIN,target.EARLY_BOX,target.MID_BOX):xs.update(w[i:i+2])
    xs=sorted(x for x in xs if a<=x<=b)
    result=[]
    for x,y in zip(xs,xs[1:]):
        m=sum(1<<j for j,r in enumerate(all_rows) if r['box'][i]<=x<y<=r['box'][i+1])
        result.append((x,y,m))
    return result


def read():
    tasks=[]
    files={p.stem for p in (HERE/'certificates').glob('*.jsonl')}-{'quick','ward','windows'}
    need(files==set(target.FILES+target.MAGNITUDES),'certificate names')
    ctx.prec=160
    ctx.threads=1
    n=maxbits=0
    for name in sorted(files):
        p=HERE/'certificates'/(name+'.jsonl')
        for line in p.read_text().splitlines():
            r=json.loads(line)
            need(('ope' in r)==(name in target.MAGNITUDES),'magnitude files')
            need(not ('ope' in r and 'ends' in r))
            L=r['L']
            alpha=r['alpha']
            width=sum(range(1,(L+1)//2+1))
            need(all(type(z) is int for z in alpha))
            need(len(alpha) in [width,5*width])
            r['pure']=len(alpha)==width
            need(not r['pure'] or not {'ends','ope','wedge'}.intersection(r))
            for a,x in zip(alpha,Mat(len(alpha),1,alpha).entries()):
                need(x.lower().fmpq()<=Q(a)<=x.upper().fmpq(),'integer conversion')
                n+=1
                maxbits=max(maxbits,abs(a).bit_length())
            r['arcs']=arcs(r.get('wedge'))
            if 'ends' in r:
                l,h=map(F,r['ends'])
                u,v=target.MID_A
                need('wedge' in r and 0<l<=u<v<=h,'prerequisite interval')
            tasks.append(r)
    print('Integer coordinates enclosed',n,'max bits',maxbits,'rows',len(tasks))
    return tasks


def solve(T):
    def masks(test):
        return sum(1<<i for i,r in enumerate(T) if test(r))
    pure=masks(lambda r:r['pure'])
    free=masks(lambda r:'ope' not in r and 'ends' not in r)
    plain=masks(lambda r:'wedge' not in r)&free
    scan=masks(lambda r:'ope' not in r)
    def mags(bounds):
        return [masks(lambda r:'ope' in r and tuple(r['ope'][:2])==k and F(r['ope'][2])==v)
                for k,v in bounds.items()]
    first=mags({(0,1):target.EARLY_A[0],(0,-1):target.EARLY_A[1]})
    mid=mags({(0,1):target.MID_A[0],(0,-1):target.MID_A[1]})
    joined=free|masks(lambda r:'ends' in r and F(r['ends'][0])<=target.EARLY_A[0]
                      and F(r['ends'][1])>=target.EARLY_A[1])
    last=mags(target.OPE)
    S=strips(T,0)
    E=strips(T,1)
    count=Counter()
    cache={}
    def U(mask):
        if mask not in cache:cache[mask]=union(pair for i in bits(mask) for pair in T[i]['arcs'])
        return cache[mask]
    for x,y,sm in S:
        need(sm&pure,'pure sigma hole',x,y)
        for l,h,em in E:
            z=sm&em
            cell=(x,y,l,h)
            def inside(rect):
                a,b,c,d=rect
                return a<=x<y<=b and c<=l<h<=d
            if not inside(target.PLAIN):
                need(z&plain,'unrestricted direction hole',cell)
                count['plain']+=1
            for label,mask,B,(lo,hi),aux in [
                    ('preliminary',free,target.EARLY_BOX,target.EARLY_RATIO,first),
                    ('conditional',joined,target.MID_BOX,target.MID_RATIO,mid),
                    ('final',scan,target.INNER,target.RATIO,last)]:
                u=U(z&mask)
                if not inside(B):
                    need(u==arcs(None),label,'dimension hole',cell,u)
                    count[label+' outside']+=1
                else:
                    need(includes(u,BEFORE,at(lo)) and includes(u,at(hi),AFTER),
                         label,'slope hole',cell,u)
                    for m in aux:
                        need(includes(U(z&m),at(lo),at(hi)),label,'magnitude hole',cell)
                    count[label+' inside']+=1
    print('Global grid',len(S),'by',len(E),'cells',len(S)*len(E),'distinct unions',len(cache))
    print(dict(count))


if __name__=='__main__':
    tests()
    check_statement()
    T=read()
    solve(T)
    def damaged(name,keep):
        try: solve([r for r in T if keep(r)])
        except ValueError as e:
            print('Rejected',name,'at',e.args[0][:2])
        else: raise ValueError(name,'mutation accepted')
    damaged('missing early wedges',lambda r: 'wedge' not in r or 'ope' in r or 'ends' in r)
    damaged('missing nonconditional lower cut',lambda r: 'ope' not in r or
            r['ope'][:2]!=[0,1] or F(r['ope'][2])!=target.EARLY_A[0])
    damaged('missing intermediate upper a cut',lambda r:'ope' not in r or
            r['ope'][:2]!=[0,-1] or F(r['ope'][2])!=target.MID_A[1])
    damaged('missing upper b cut',lambda r: 'ope' not in r or r['ope'][:2]!=[1,-1])
    damaged('missing boundary',lambda r: r['box'][2]>D//2)
    print('FULL GEOMETRY AUDIT PASSED')
