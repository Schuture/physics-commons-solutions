"""Exact checks of rational radius adjustment on connected complete grids.
These are local algebra tests of the end of Section 17, not QMA instances.
Only the standard library is required.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Enable assertions')


def lattice(L):
    nodes=[(i,j) for j in range(L) for i in range(L)]
    bonds=[(a,b) for a in nodes for b in nodes if
           a<b and abs(a[0]-b[0])+abs(a[1]-b[1])==1]
    return nodes,bonds


def apply(links,z,nodes):
    out=dict.fromkeys(nodes,Q(0))
    for (a,b),w in links.items():
        out[a]+=w*z.get(b,0)
        out[b]+=w*z.get(a,0)
    return out


def solve(nodes,t,W,rhs):
    # Positive-definite M-matrix. Eliminate in natural order.
    n=len(nodes)
    A=[[W if u==v else -t.get(tuple(sorted([u,v])),Q(0)) for v in nodes]
       +[rhs[u]] for u in nodes]
    for i in range(n):
        b=A[i][i]
        assert b>0
        A[i]=[v/b for v in A[i]]
        for k in range(n):
            if k!=i and A[k][i]:
                A[k]=[x-A[k][i]*y for x,y in zip(A[k],A[i])]
    y={u:A[i][-1] for i,u in enumerate(nodes)}
    ty=apply(t,y,nodes)
    assert all(W*y[u]-ty[u]==rhs[u] for u in nodes)
    return y


def report(name,nodes,bonds,T,W,y):
    assert set(T)==set(bonds)
    assert min(T.values())>0 and min(y.values())>0
    rows=apply(T,dict.fromkeys(nodes,Q(1)),nodes)
    assert max(rows.values())<=Q(1,6)
    v=apply(T,y,nodes)
    assert all(v[i]==W*y[i] for i in nodes)
    print(name,"sites",len(nodes),"bonds",len(bonds),"radius",W,
          "maximum denominator bits",max(v.denominator.bit_length() for v in T.values()))


def instance(L,active,Z):
    nodes,edges=lattice(L)
    out=[p for p in nodes if p not in active]
    rest={e:Z*(1+(i%5)) for i,e in enumerate(edges)
          if not active.intersection(e)}
    ports={e:Q(1) for e in edges if len(active.intersection(e))==1}
    return nodes,edges,out,rest,ports


def dimer():
    p=[(0,0),(1,0)]
    W,d=Q(3,50),Q(1,2)-Q(29,64)
    assert W-Q(39,10)*W**2<d<W-Q(7,2)*W**2
    # At the rational trimer endpoint s=21/500 the strict inequalities
    # use the elementary lower and upper bounds 1.4142 < sqrt(2) < 1.4143.
    s=Q(21,500)
    a,b=Q(14142,10000),Q(14143,10000)
    assert a*a<2<b*b and b*s<W
    assert a*s-6*s*s/(1-2*b*s)>d
    Z=Q(1,2**22)
    nodes,edges,out,R,F=instance(4,set(p),Z)
    # Separate rational solution for each of the two columns of F^T.
    r=[solve(out,R,W,{i:Q(int(tuple(sorted([u,i])) in F)) for i in out}) for u in p]
    g=[[apply(F,r[j],nodes)[p[i]] for j in range(2)] for i in range(2)]
    assert g[0][1]==g[1][0]>0
    u=[W*g[i][i]*Z**2 for i in range(2)]
    q=[(1-t)/(1+t) for t in u]
    ell=[2*W*Z/(1+t) for t in u]
    h=W*q[0]*q[1]-g[0][1]*ell[0]*ell[1]
    assert W-Z<h<W
    T=R.copy()
    T[tuple(p)]=h
    for e in F:
        T[e]=ell[0] if p[0] in e else ell[1]
    y={p[0]:q[1],p[1]:q[0]}
    y.update({v:sum(r[i][v]*ell[i]*y[p[i]] for i in range(2)) for v in out})
    report('dimer',nodes,edges,T,W,y)


def square():
    n=4
    block={(i,j) for i in range(n) for j in range(n)}
    W,Z=Q(1,2**14),Q(1,2**60)
    nodes,edges,out,R,F=instance(6,block,Z)
    base={}
    for u,v in edges:
        if u in block and v in block:
            i,j=u
            extra=(i==v[0] and i in (0,n-1) and j%2==0) or (
                j==v[1] and j in (0,n-1) and i%2==0)
            base[u,v]=(1+int(extra))*W/4
    assert set(apply(base,dict.fromkeys(block,1),block).values())=={W}
    F={e:Z for e in F}
    rhs=apply(F,dict.fromkeys(block,Q(1)),nodes)
    y=solve(out,R,W,rhs)
    b=apply(F,y,nodes)
    a=sum((-1)**(i+j)*b[i,j] for i,j in block)
    assert a!=0
    y.update(dict.fromkeys(block,Q(1)))
    y[1,1]+=a/(4*W)
    y[1,2]-=a/(4*W)
    residual={v:W*y[v]**2-b[v]*y[v]-W for v in block}
    flow=base.copy()
    for i,j in sorted(block,reverse=True):
        if i or j:
            p=(i-1,j) if i else (i,j-1)
            flow[p,(i,j)]+=residual[i,j]
            residual[p]-=residual[i,j]
    assert residual[0,0]==0
    T=R|F
    for (u,v),value in flow.items():
        T[u,v]=value/(y[u]*y[v])
        assert abs(T[u,v]-base[u,v])<Z
    report('square',nodes,edges,T,W,y)


def short_bits():
    # Corollary 22 on a small asymmetric instance. Use deliberately
    # shorter dyadic grids, then check every final inequality exactly.
    pairs=[((1,1),(0,1)),((2,2),(3,2))]
    active={u for pair in pairs for u in pair}
    W,Z=Q(3,50),Q(1,2**15)
    nodes,edges,out,R,F=instance(4,active,Z)
    F={e:Z for e in F}
    p=[v for pair in pairs for v in pair]
    assert all((-1)**sum(v)==(-1)**j for j,v in enumerate(p))
    cols={u:solve(out,R,W,{v:F.get(tuple(sorted((u,v))),Q(0)) for v in out}) for u in p}
    lift={u:apply(F,cols[u],nodes) for u in p}
    B={(u,v):lift[v][u] for u in p for v in p}
    assert all(B[u,v]==B[v,u]>=0 for u in p for v in p)
    assert all(sum(B[u,v] for v in p)<=W/100 for u in p)

    def dyadic(a,k):
        return Q(round(a*2**k),2**k)

    def inside(d):
        return {v:1+(-1)**j*d[i] for i,pair in enumerate(pairs) for j,v in enumerate(pair)}

    d=[Q(0)]*len(pairs)
    for _ in range(130):
        y=inside(d)
        b={u:sum(B[u,v]*y[v] for v in p) for u in p}
        step=[(b[u]-b[v])/(4*W-b[u]-b[v]) for u,v in pairs]
        if max(abs(x-z) for x,z in zip(step,d))<=Q(1,2**120):
            break
        d=[dyadic(x,120) for x in step]
    else:
        raise AssertionError('contraction')
    h={tuple(sorted([u,v])):dyadic(W-(b[u]+b[v])/2,96) for u,v in pairs}
    assert all(W-Z<w<W for w in h.values())
    z={v:dyadic(sum(cols[u][v]*y[u] for u in p),96) for v in out}
    d=[dyadic(x,96) for x in d]
    z.update(inside(d))
    def mass():
        return sum((-1)**sum(v)*z[v]**2 for v in nodes)
    assert mass()!=0
    d[0]-=mass()/4
    z.update(inside(d))
    assert mass()==0 and min(z.values())>0
    base=R|F|h
    flow={(u,v):w*z[u]*z[v] for (u,v),w in base.items()}
    r=apply(flow,dict.fromkeys(nodes,Q(1)),nodes)
    demand={v:W*z[v]**2-r[v] for v in nodes}
    for i,j in reversed(nodes):
        if i or j:
            u=(i,j-1) if j else (i-1,0)
            flow[u,(i,j)]+=demand[i,j]
            demand[u]-=demand[i,j]
    assert demand[0,0]==0
    T={(u,v):f/(z[u]*z[v]) for (u,v),f in flow.items()}
    assert 0<max(abs(T[e]-base[e]) for e in edges)<Z/4
    assert all(T[u,v]==base[u,v] for u,v in edges if u[1]==v[1]!=0)
    report('spaced dimers',nodes,edges,T,W,z)


if __name__=='__main__':
    dimer()
    square()
    short_bits()

