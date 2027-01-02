"""Stress tests of signed layouts and many copies on the same spine.
Use --all for 1024 additional sign patterns on 2 by 4 and another 1024
on 4 by 2. Each copy uses the same signed source data.
"""
from layout import rectangle, audit, short, review
from itertools import product
from collections import Counter
from fractions import Fraction as F
import networkx as nx
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def singlet_sets(g):
    m=g.graph
    mate=dict(m['mate'])
    for a,b,c,d,e in m['anchors']:
        mate[d],mate[e]=e,d
    root=m['root']
    private={root,mate[root]}
    def dimer(u):
        if u not in mate or u in private:
            return None
        return min(u,mate[u])
    seen={}
    counts=Counter()
    for u,v,attr in g.edges(data=True):
        typ=attr['kind']
        if typ in ('matched','leaf','bc') or {u,v}&private:
            continue
        hit=frozenset({dimer(u),dimer(v)}-{None})
        if not hit:
            assert typ=='ordinary'
            continue
        if hit in seen:
            assert seen[hit]=='bridge' and typ=='bridge' and len(hit)==1
            counts['crossing']+=1
            seen[hit]='done'
        else:
            seen[hit]=typ
    assert 'bridge' not in set(seen.values())
    assert counts['crossing']==len(m['bridges'])


def stress(w,h):
    fail=Counter()
    for a in product((-1,1),repeat=2*w*h-w-h):
        g=rectangle(w,h,a,short)
        stat=audit(g,short)
        assert stat[1]==len(a)+a.count(1)
        singlet_sets(g)
        fail[stat[-1]]+=1
    print('nonreplicated',w,h,'signs',sum(fail.values()),'separation',dict(fail),flush=True)


def many(tile,repeat,config):
    v=tile*repeat
    p=[-1 if k%3 else 1 for k in range(2*tile*(tile-1))]
    g=rectangle(v,v,p,config,tile)
    n,marks,crossings,sep=audit(g,config)
    singlet_sets(g)
    assert marks==(len(p)+p.count(1))*repeat**2
    assert crossings==tile*(tile-1)*repeat**2
    B=g.graph['tree']
    C=g.subgraph(B)
    root=g.graph['root']
    def spine(u):
        return u[0]==root[0]
    # Check the resistance and mass estimates after dropping the common
    # powers of x, taking upper bounds on resistance and mass at each site.
    K=(1<<16)*config[0]
    assert v**2<=n<=K*v**2
    rows=Counter()
    spine_dist={root:0}
    row_dist={root:0}
    owner={root:root}
    pathsum={root:0}
    for u,w in nx.bfs_edges(C,root):
        spine_dist[w]=spine_dist[u]+int(spine(w))
        row_dist[w]=row_dist[u]+int(not spine(w))
        owner[w]=w if spine(w) else owner[u]
        pathsum[w]=pathsum[u]+int(g.graph['mate'][u]!=w)
        if not spine(w):
            rows[owner[w]]+=1
        assert spine_dist[w]<=K*v and row_dist[w]<=K*v
    assert max(rows.values())<=K*v
    assert sum(pathsum.values())%2==0
    print('tile',tile,'copies',repeat**2,'L',config[0],(n,marks,crossings,sep),
          'sum of contracted distances',sum(pathsum.values())//2,flush=True)


def scales():
    for beta in [F(1,100),F(1,2),F(1),F(3,2),F(2),F(9,4),F(70)]:
        for eps in [F(1,10),F(1,50),F(1)]:
            d=max(8,25*eps.denominator)
            r=max(2,beta)*(d+16)
            s=r/beta
            f=max(3*beta/2,2*beta-1)
            z=r-d-4
            assert s>=d+16 and s*eps>=25
            assert s*f==2*r-d-16
            assert z>=d+28 and 2*z-r-4>=20
            assert 2*r+6-d==s*f+22
    print('21 scale examples passed',flush=True)


if __name__=='__main__':
    scales()
    stress(2,3)
    stress(3,2)
    if '--all' in sys.argv:
        stress(2,4)
        stress(4,2)
    many(2,2,review)
    many(2,2,(729*3,607*3,(162*3,486*3),(24,12),64))
    for a,b in [(2,3),(2,5),(4,2)]:
        many(a,b,short)

