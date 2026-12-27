"""Independent two-step elimination of the last two coordinates.

Use just integers and fractions. In the normalized coordinates every
row r means r[0] + sum_i r[i+1] X[i] <= 0. Keep the conic coefficients
of all the original inequalities. This is also used to export explicit
two-dimensional faces with rational combination witnesses.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd


def need(ok,*reason):
    if not ok:raise ArithmeticError(reason)


def combine(a,b,u,v):
    need(len(u)==len(v))
    return tuple(a*r+b*s for r,s in zip(u,v))


def primitive(t):
    g=gcd(*t)
    if not g:return t
    return tuple(y//g for y in t)


def scale(u,q):
    return tuple(F(y,q) for y in u)


def eliminate(rows):
    lo=[(p,w) for p,w in rows.items() if p[-1]<0]
    hi=[(p,w) for p,w in rows.items() if p[-1]>0]
    out={p[:-1]:w for p,w in rows.items() if p[-1]==0}
    need(lo and hi,'bounded coordinate')
    for (a,x),(b,y) in product(lo,hi):
        h=combine(b[-1],-a[-1],a,b)
        need(h[-1]==0)
        # The normalized domain always contains the unit box bounds.
        # Only discard constraints strict everywhere on that box.
        if sum(map(abs,h[1:])) < -h[0]:continue
        if not any(h[1:]):
            need(h[0]<=0,'empty projection')
            continue
        p=primitive(h[:-1])
        if p not in out:
            out[p]=scale(combine(b[-1],-a[-1],x,y),gcd(*h))
    return out


def flatten(cuts):
    bounds=[(-1,)+tuple(q*int(i==j) for j in range(4)) for i in range(4) for q in [-1,1]]
    start=bounds+list(map(tuple,cuts))
    need(all(len(p)==5 and all(type(x) is int for x in p) for p in start))
    working={p:tuple(F(i==k) for i in range(len(start))) for k,p in enumerate(start)}
    rows=eliminate(eliminate(working))
    for p,w in rows.items():
        need(all(t>=0 for t in w) and len(w)==len(start))
        need(tuple(sum(t*q[j] for t,q in zip(w,start)) for j in range(5))==p+(0,0),
             'invalid combination')
    return start,rows


def val(p,u):
    return p[0]+p[1]*u[0]+p[2]*u[1]


def clip(vertices,p):
    a=vertices[-1]
    f=val(p,a)
    w=[]
    for b in vertices:
        g=val(p,b)
        if f*g<0:
            w.append(combine(-g/(f-g),f/(f-g),a,b))
            need(val(p,w[-1])==0)
        if g<=0:w.append(b)
        a,f=b,g
    need(len(w)>=3,'collapsed cut')
    return w


def shape(cuts):
    source,rows=flatten(cuts)
    n=F(1)
    vertices=[(-n,-n),(n,-n),(n,n),(-n,n)]
    for p in rows:vertices=clip(vertices,p)
    # Record one rational conic-combination proof per edge.
    edges=[]
    for a,b in zip(vertices,vertices[1:]+vertices[:1]):
        need(a!=b)
        p=next(h for h in rows if val(h,a)==0==val(h,b))
        need(all(val(p,t)<=0 for t in vertices))
        edges.append((p,rows[p]))
    return vertices,edges,source


def compare(cuts,box,answer):
    vertices,edges,source=shape(cuts)
    limits=[tuple(F(str(t)) for t in iv) for iv in box[:2]]
    real=[tuple(a+(b-a)*(x+1)/2 for x,(a,b) in zip(z,limits)) for z in vertices]
    old=[tuple(F(str(t)) for t in xy) for xy in answer]
    need(len(real)==len(old) and len(set(real))==len(real))
    i=real.index(old[0])
    need(real[i:]+real[:i]==old,'elimination disagrees')
    return real,edges,source


if __name__=='__main__':
    a=[[-1,-1,0,1,0],[0,0,-1,-1,0]]
    b=[[0]+[-int(i==j) for j in range(4)] for i in range(4)]+[[-1,1,1,1,1]]
    for C,q in [([],4),([[0,1,-1,0,0]],2),(a,F(7,2)),(b,F(1,2))]:
        V,edges,source=shape(C)
        twice=sum((x-z)*(y+w) for (x,y),(z,w) in zip(V,V[1:]+V[:1]))
        need(twice==2*q)
        print(len(edges),'conic combinations OK, area',q)
