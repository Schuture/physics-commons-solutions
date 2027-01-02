"""Construct and test the full integer geometry. Independent from the input scripts.
The graph objects use coordinate pairs. Edges carry a role, a wire number and
a position when appropriate. Positive signs have both marks.
"""
import networkx as nx
from itertools import product, pairwise
from collections import Counter

if not __debug__:
    raise RuntimeError('Enable assertions')

# L, crossing site, mark predecessor indices, branch columns, left margin
review=(729,607,(162,486),(24,12),64)
design=(729,607,(242,486),(24,12),64)
short=(81,69,(18,54),(6,4),12)


def coords(a,b):
    x,y=a
    z,w=b
    assert x==z or y==w
    d=abs(z-x)+abs(w-y)
    return [(x+i*((z>x)-(z<x)),y+i*((w>y)-(w<y))) for i in range(d+1)]


def rectangle(w,h,pattern,config=review,tile=None):
    l,k,marks,offset,s=config
    g=nx.Graph()
    cut=nx.Graph()
    B=set()
    mate={}
    squares=[]
    bridges=[]
    assigned={}
    def add(v,kind):
        assert v not in assigned
        assigned[v]=kind
        g.add_node(v,kind=kind)
    def put(a,b,kind,**kw):
        assert a in assigned and b in assigned
        assert sum(abs(i-j) for i,j in zip(a,b))==1
        assert not g.has_edge(a,b)
        g.add_edge(a,b,kind=kind,**kw)
    def branch(*corners):
        p=[]
        for a,b in pairwise(corners):
            p.extend(coords(a,b)[:-1])
        p.append(corners[-1])
        new=p[1:] if B else p
        if B:
            assert p[0] in B
        assert len(new)%2==0
        for t in new:
            B.add(t)
            add(t,'tree')
        for i in range(0,len(new),2):
            u,v=new[i:i+2]
            mate[u],mate[v]=v,u
        for u,v in pairwise(p):
            put(u,v,'matched' if mate[u]==v else 'thin')
    bottom=(h-1)*l+k
    branch((-s,k-2),(-s,bottom+int(h%2==1)))
    right=(w-1)*l+s
    for j in range(h):
        y=j*l+k
        branch((-s,y),(right+right%2,y))
    old=nx.grid_2d_graph(h,w)
    for row,col in old:
        add((l*col,l*row),'spin')
    signs={}
    wires=[]
    # deterministic row-major order, right before down
    for row,col in sorted(old):
        for vr in (False,True):
            dst=(row+int(vr),col+int(not vr))
            if dst not in old:
                continue
            if tile and (dst[0]//tile != row//tile or dst[1]//tile != col//tile):
                continue
            x,y=col*l,row*l
            v=coords((x,y),(dst[1]*l,dst[0]*l))
            idx=len(wires)
            wires.append(v)
            if tile:
                # Index this bond inside its own copy of the tile.
                rr,cc=row%tile,col%tile
                local=rr*(2*tile-1)+cc*(2 if rr<tile-1 else 1)+int(vr and cc<tile-1)
                sg=pattern[local%len(pattern)]
            else:
                sg=pattern[idx%len(pattern)]
            assert sg in (-1,1)
            signs[idx]=sg
            if vr:
                u=v[k]
                t=mate[u]
                v[k]=(t[0],t[1]+1)
                bridges.append((v[k-1],u,t,v[k]))
            for p in v[1:-1]:
                add(p,'spin')
            for i,(b,c) in enumerate(pairwise(v)):
                props=dict(wire=idx,at=i)
                if i==marks[0] or (i==marks[1] and sg>0):
                    norm=(1,0) if vr else (0,1)
                    def off(p,a):
                        return (p[0]+a*norm[0],p[1]+a*norm[1])
                    a,d,e=off(b,1),off(c,1),off(c,2)
                    if vr:
                        xx=x+offset[marks.index(i)]
                        branch((xx,y+k),(xx,y+i),a)
                    else:
                        branch((a[0],y+k),a)
                    add(d,'aux')
                    add(e,'aux')
                    squares.append((a,b,c,d,e))
                    for role,(p,q) in zip(['ab','bc','cd','da','leaf'],[(a,b),(b,c),(c,d),(d,a),(d,e)]):
                        put(p,q,role,**props)
                else:
                    cut.add_edge(b,c)
                    if vr and i==k-1:
                        put(b,u,'bridge',**props)
                        put(t,c,'bridge',**props)
                    else:
                        put(b,c,'ordinary',**props)
    g.graph.update(anchors=squares,bridges=bridges,wires=wires,signs=signs,
                   tree=B,mate=mate,root=(-s,k-2),cut=cut)
    return g


def short_returns(G,B,limit=16):
    def visit(path):
        if len(path)-1>=limit:
            return
        if path[-1] in B:
            yield tuple(path)
            return
        for v in G[path[-1]]:
            if v!=path[-2]:
                yield from visit(path+[v])
    for a in B:
        for v in G[a]:
            if v not in B:
                yield from visit([a,v])


def audit(g,config):
    m=g.graph
    B=m['tree']
    root=m['root']
    assert nx.is_tree(g.subgraph(B))
    assert all(m['mate'][m['mate'][u]]==u and
               g[u][m['mate'][u]]['kind']=='matched' for u in B)
    assert len(g)%2==0 and nx.is_connected(g) and max(dict(g.degree).values())<=4
    assert g.degree(root)==1 and g.degree(m['mate'][root])==2
    assert all(v in B for u in [root,m['mate'][root]] for v in g[u])
    assert max(map(len,nx.connected_components(m['cut'])))<=4*config[0]+1
    y=g.subgraph(set(g)-B).copy()
    assert nx.is_forest(y)
    expected=[]
    for a,b,c,d,e in m['anchors']:
        expected.extend([(a,b,c,d,a),(a,d,c,b,a)])
        assert set(g[a])-B=={b,d} and g.degree(a)==3 and g.degree(e)==1
        assert g.degree(m['mate'][a])==2
    for b,u,v,c in m['bridges']:
        assert m['mate'][u]==v
        assert g.degree(u)==g.degree(v)==3 and v[1]==u[1]==b[1]+1==c[1]-1
        assert c[0]==v[0] and b[0]==u[0]
    assert sorted(short_returns(g,B))==sorted(expected)
    target={p:t for t in B for p in g[t] if p not in B}
    assert len(target)==2*(len(m['anchors'])+len(m['bridges']))
    best=len(g)
    # independent breadth-first distance query from every port
    for p,a in target.items():
        for z,d in nx.single_source_shortest_path_length(y,p,cutoff=best).items():
            if z in target and a!=target[z]:
                best=min(best,d)
    lower=14 if config==short else 100*(config[0]//729)
    assert best>=lower
    return len(g),len(m['anchors']),len(m['bridges']),best


def main():
    for config in [review,design,short]:
        for i in config[2]:
            assert all(i//(3**k)%3!=1 for k in range(6))
        results=Counter(audit(rectangle(2,2,p,config),config)[-1] for p in product((-1,1),repeat=4))
        print(config,'2x2, distance histogram',dict(results),flush=True)
        for w,h in [(3,4),(4,3)]:
            for p in [(1,),(-1,),(-1,1,1)]:
                print(w,h,p,audit(rectangle(w,h,p,config),config),flush=True)


if __name__=='__main__':
    main()
