"""Rational rectangle coverage and independent replay of single-correlator exclusions."""
import json
from pathlib import Path
from fractions import Fraction as F

from radial import require,indices
from targets import verify_alpha
from coarse import RECT

WIDE=tuple(map(F,['.5005','1.1','.5','3']))
ROOT=Path(__file__).resolve().parent


def rectangle(items):
    require(len(items)==4 and all(isinstance(v,str) for v in items),'use rational strings')
    b=tuple(map(F,items))
    require(b[0]<=b[1] and b[2]<=b[3],'backwards rectangle')
    return b


def within(A,B):
    """A is a subset of B."""
    x0,x1,y0,y1=A
    a,b,c,d=B
    return a<=x0<=x1<=b and c<=y0<=y1<=d


def cover(outer,rects):
    """Suffices to cover the closure of every open x-strip, including both edges."""
    x0,x1,y0,y1=outer
    require(x0<x1 and y0<y1,'empty cover request')
    xs=sorted({x0,x1}|{a for w in rects for a in w[:2] if x0<a<x1})
    for a,b in zip(xs,xs[1:]):
        intervals=sorted((y,z) for u,v,y,z in rects if u<=a and b<=v)
        s=y0
        for c,d in intervals:
            if c>s:
                break
            s=max(s,d)
        require(s>=y1,('uncovered',a,b,s))
    return len(xs)-1


def inflate(L,compact):
    """Compact data have only odd total orders for the first functional."""
    pairs=indices(L)
    require(len(compact)==sum((m+n)%2 for m,n in pairs),'bad component count')
    v=iter(compact)
    col=[next(v) if (m+n)%2 else 0 for m,n in pairs]
    return [col]+[[0]*len(col) for _ in range(3)]


def exclusion_row(data):
    x0,x1,y0,y1,params,compact=data
    box=rectangle([x0,x1,y0,y1])
    stats=verify_alpha(box,'exclude',None,params,inflate(params[0],compact))
    return box,stats


def read(name):
    return json.loads((ROOT/'certificates'/name).read_text())


def frame(name,outer,inner,pool=None):
    data=read(name)
    work=map(exclusion_row,data) if pool is None else pool.imap(exclusion_row,data)
    rects=[]; counts=[0]*4
    for box,stats in work:
        rects.append(box)
        counts=[u+v for u,v in zip(counts,stats)]
    require(within(inner,outer),'frame nesting')
    n=cover(outer,rects+[inner])
    print(name,'PASS',len(rects),'exclusions,',n,'strips',counts,flush=True)
    return rects


if __name__=='__main__':
    frame('outer.json',WIDE,RECT)

R1=tuple(map(F,['.516','.51825','1.37','1.415']))
R2=tuple(map(F,['.5165','.518225','1.37','1.415']))
