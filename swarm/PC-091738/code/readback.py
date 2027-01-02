"""Audit the emitted --full-square example, separately from compile_grid.
The only common implementation is the coordinate layout from layout.py.
Use --no for the same four-spin weights with thresholds -1, -7/8.
Exact arithmetic for the source, shift and output checks. Arb enclosures
for the full untruncated tree Green functions and all physical hoppings.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import isqrt
from flint import arb,ctx
from layout import rectangle,short
import networkx as nx

if not __debug__:
    raise RuntimeError('Enable assertions')

weights=list(map(F,['-1/4','1/2','3/8','-1/8']))
eta=F(1,8)


def coupling_arrays():
    # Independent explicit path formula. Work backwards through the
    # ternary digits until the first middle division, or reach the old bond.
    q=[F(1,2**i) for i in (39,121,367,1105)]
    density=F(1)
    for r,t in enumerate(q):
        cap=density*eta/(2**30*(4*3**r)**3)
        assert t<=cap<2*t
        density*=2*t*t
    H=[]
    for j in weights:
        holes={18,54} if j>0 else {18}
        row=[]
        for i in range(81):
            v=F(1)
            for r in reversed(range(4)):
                digit=(i//3**(3-r))%3
                if digit==1:
                    break
                v*=2*q[r]
                if digit==0:
                    break
            else:
                v*=abs(j)
            row.append(-v if i in holes else v)
        H.append(row)
    def collapse(H):
        shift=F(0)
        mult=F(1)
        budget=F(0)
        for t in reversed(q):
            reduced=[]
            budget+=mult*12*(4*len(H)*len(H[0])//3*t)**3
            for row in H:
                new=[]
                for a,b,c in zip(row[::3],row[1::3],row[2::3]):
                    assert b==1
                    shift-=mult*F(3,16)*(4+a*a+c*c)
                    new.append(a*c/(4*t*t))
                reduced.append(new)
            H=reduced
            mult*=2*t*t
        assert mult==density
        assert budget<density*eta/10000
        return [line[0] for line in H],shift,budget
    old,full,err=collapse(H)
    zero,cut,_=collapse([[max(j,F(0)) for j in row] for row in H])
    assert old==weights and zero==[0]*4
    return H,density,full,cut,err


def thresholds(N,p,a,b,negative):
    H,density,full,cut,err=coupling_arrays()
    if negative:
        a0,b0=F(-1),F(-7,8)
        # Independent lower bound from the individual edge eigenvalues.
        assert sum(min(j/4,-3*j/4) for j in weights)>=b0
    else:
        a0,b0=F(-1,2),F(-3,8)
        # Independent upper bound from the two vertical singlets.
        assert -3*(weights[1]+weights[2])/4<=a0
    A=full+density*(a0+eta/16)
    B=full+density*(b0-eta/16)
    gap=B-A
    assert p%36==0
    x=F(1,1<<(p//36))
    assert (2**100*N*x)**2<=gap<(2**101*N*x)**2
    mu=x**20
    marked=-sum(j for row in H for j in row if j<0)
    # Center plus or minus a quarter width, computed before rounding.
    center=F(1,2)-x**8+4*x**16/(1+x**7)+mu*(F(3,4)*marked-cut+(A+B)/2)
    assert a==round((center-mu*gap/4)*(1<<p))
    assert b==round((center+mu*gap/4)*(1<<p))
    assert F(b-a,1<<p)>mu*gap/3
    budget=mu*(2**38*N**2*x*x+err)+F(16*N+1,1<<p)
    assert budget<mu*gap/10
    print('source', 'NO' if negative else 'YES','inverse subdivision and exact thresholds PASS')
    return H


def enclosures(H,p):
    ctx.prec=p+128
    g=rectangle(2,2,[-1,1,1,-1],short)
    tree=g.graph['tree']
    mate=g.graph['mate']
    root=g.graph['root']
    exterior=g.subgraph(set(g)-tree)
    assert nx.is_forest(exterior)
    x=arb(1)/(1<<(p//36))
    def edge(u,v):
        return (min(u,v),max(u,v))
    t={}
    for u,v,e in g.edges(data=True):
        if u in tree and v in tree:
            continue
        J=H[e['wire']][e['at']]
        s=arb(abs(J.numerator))/J.denominator
        kind=e['kind']
        if kind=='ordinary':
            h=x*x*s.sqrt()/2
        elif kind=='bridge':
            h=x*(s/2).sqrt().sqrt()/(1+x).sqrt()
        elif kind=='leaf':
            h=arb(1)/2
        elif kind=='bc':
            h=3*s*x**3/4
        else:
            assert kind in ('ab','da','cd')
            h=x
        t[edge(u,v)]=h

    # No cutoff or special treatment of terminal leaves. For unit injection
    # at b the response at d is found by forward substitution along the path.
    @cache
    def pivot(u,parent=None):
        value=arb(1)
        for v in exterior[u]:
            if v!=parent:
                value-=t[edge(u,v)]**2/pivot(v,u)
        assert value>0
        return value
    mass={}
    for a in tree:
        ports=[u for u in g[a] if u not in tree]
        sigma=arb(0)
        for b in ports:
            for d in ports:
                path=nx.shortest_path(exterior,b,d)
                response=1/pivot(b)
                for u,v in zip(path,path[1:]):
                    response*=t[edge(u,v)]/pivot(v,u)
                sigma+=t[edge(a,b)]*t[edge(a,d)]*response
        flow=arb(1) if root in (a,mate[a]) else x**6
        for v in g[a]:
            if v in tree and v!=mate[a]:
                flow+=x**7
        mass[a]=flow/(1-sigma)
    for u,v in g.subgraph(tree).edges:
        flow=(arb(1) if root in (u,v) else x**6) if v==mate[u] else x**7
        t[edge(u,v)]=flow/(mass[u]*mass[v]).sqrt()
    # Translate to the origin as specified for a full square.
    left=min(i for i,j in g)
    top=min(j for i,j in g)
    assert len(t)==g.number_of_edges()
    print('unique cavity pivots',pivot.cache_info().currsize,'active bonds',len(t))
    return {((i-left,j-top),(a-left,b-top)):val*(1<<(p*28//36))
            for ((i,j),(a,b)),val in t.items()}


def readback(path,negative=False):
    with open(path,'rt',encoding='ascii') as f:
        n,m,p,a,b=f.readline().split()
        N,m,p=map(int,(n,m,p))
        L=isqrt(N)
        assert L**2==N and L%2==0 and m==2*L*(L-1)
        H=thresholds(N,p,int(a,16),int(b,16),negative)
        wanted=enclosures(H,p)
        rows=defaultdict(int)
        seen=set()
        worst=arb(0)
        for line in f:
            i,j,r,s,w=line.split()
            i,j,r,s=map(int,(i,j,r,s))
            assert all(0<=k<L for k in (i,j,r,s)) and abs(i-r)+abs(j-s)==1
            e=((i,j),(r,s))
            assert e[0]<e[1] and e not in seen
            seen.add(e)
            y=int(w,16)
            assert y>0
            for u in e:
                rows[u]+=y
            if e in wanted:
                diff=abs(wanted.pop(e)-y)
                assert diff<2
                worst=worst.max(diff)
            else:
                assert y==1
        assert not wanted and len(seen)==m and len(rows)==N
        assert 6*max(rows.values())<=1<<p
        print('all',m,'positive hoppings PASS, worst error in mesh units',worst.str(12))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('file')
    parser.add_argument('--no',action='store_true')
    args=parser.parse_args()
    readback(args.file,args.no)
