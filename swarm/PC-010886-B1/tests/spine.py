"""Ordered path cuts and tracking the first hitting prefix, exact in finite cases."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from random import Random
from collections import defaultdict

def md(a,b):
    return max(abs(i-j) for i,j in zip(a,b))

def spine(path,R):
    assert all(md(a,b)==1 for a,b in zip(path,path[1:]))
    cut=[len(path)-1]
    while md(path[0],path[cut[-1]])>R:
        i=next(i for i,z in enumerate(path) if md(path[cut[-1]],z)<=R)
        cut.append(i-1)
    if len(cut)>1:cut.pop()
    cut.append(0)
    cut.reverse()
    assert all(md(path[i],path[j])<=2*R+1 for i,j in zip(cut,cut[1:]))
    for index,k in enumerate(cut[1:],1):
        assert all(md(path[k],path[j])>R for j in range(cut[index-1]+1))
    return cut

def random_cases():
    rng=Random(305832)
    cnt=maxn=0
    for R in [4,7,10]:
        for _ in range(24):
            vec=[(0,0,0)]
            for j in range(8*R):
                delta=rng.choice([-1,1])
                axis=rng.randrange(3)
                run=rng.randint(1,R)
                for i in range(run):
                    u=list(vec[-1])
                    u[axis]+=delta
                    vec.append(tuple(u))
            x=tuple(rng.randrange(3*R,10*R)*rng.choice([-1,1]) for j in range(3))
            for j in range(3):
                while vec[-1][j]!=2*x[j]:
                    u=list(vec[-1])
                    u[j]+=1 if 2*x[j]>u[j] else -1
                    vec.append(tuple(u))
            ids=spine(vec,R)
            maxn=max(maxn,len(ids))
            pts=[vec[i] for i in ids]
            h=max(1,R//8)
            p=[tuple(h*(z//h) for z in v) for v in pts]
            # Search for three cuts, allowing coincident indices and endpoints.
            k=next((i,j,k) for i,j,k in combinations_with_replacement(range(len(p)),3)
                   if max(abs(a-b+c-d) for a,b,c,d in zip(p[i],p[j],p[k],x))<=R)
            assert 0<=k[0]<=k[1]<=k[2]
            cnt+=1
    print('lattice paths',cnt,'largest spine',maxn,'PASS')

# High-temperature expansion. For each chosen terminal and graph, enumerate every
# parity configuration with the prescribed two odd sites and every legal prefix.
# Hyperbolic tangents are rational, 1 = an infinite pin. The open external
# prefix must avoid all as-yet-unvisited, later targets.
def pathcheck():
    weights=[F(1,4),F(2,7),F(1,3)]
    core=[(i,i+1,weights[i%3]) for i in range(10)]
    core+= [(0,2,F(1,5)),(2,4,F(1,4)),(5,7,F(2,5)),(4,8,F(2,7)),(7,10,F(1,6)),(1,8,F(1,7))]
    targets=[{2,3},{5,6},{8,9}]
    ghosts=[11,12,13]
    all_edges=list(core)
    stars=[]
    for g,P in zip(ghosts,targets):
        code=0
        for j in sorted(P):
            code|=1<<len(all_edges)
            all_edges.append((g,j,F(1)))
        stars.append(code)
    base=(1<<len(core))-1
    nodes=range(14)
    incident={v:[(i,u if v==w else w) for i,(u,w,t) in enumerate(all_edges) if v==u or v==w] for v in nodes}
    # Enumerate configurations in a cycle basis (eliminate tree edges).
    @cache
    def configs(M,A):
        rep=list(nodes)
        adj=[[] for i in nodes]
        free=[]
        for i,(u,v,t) in enumerate(all_edges):
            if not (M>>i)&1:continue
            if rep[u]==rep[v]:
                free.append((i,u,v,t))
            else:
                a,b=rep[u],rep[v]
                rep=[a if r==b else r for r in rep]
                adj[u].append((v,i,t))
                adj[v].append((u,i,t))
        tree=[]
        seen=set()
        def scan(u):
            seen.add(u)
            for v,i,t in adj[u]:
                if v not in seen:
                    scan(v)
                    tree.append((i,u,v,t))
        for u in nodes:
            if u not in seen:scan(u)
        rows=[]
        for f in range(1<<len(free)):
            W=F(1);P=A;D=0
            for k,(i,u,v,t) in enumerate(free):
                if (f>>k)&1:
                    W*=t
                    D|=1<<i
                    P^=(1<<u)|(1<<v)
            for i,u,v,t in tree:
                if (P>>v)&1:
                    D|=1<<i
                    W*=t
                    P^=(1<<u)|(1<<v)
            if P==0:rows.append((D,W))
        return tuple(rows)
    @cache
    def Z(M,A=0):
        return sum((w for _,w in configs(M,A)),F(0))
    def G(M,u,v):
        return Z(M,(1<<u)^(1<<v))/Z(M)
    def valid(L,num):
        k=0
        for v in L:
            if k==num:return True
            if any(v in P for P in targets[k+1:num]):return False
            if v in targets[k]:k+=1
        return k==num
    M=base
    end=10
    prefix_count=0
    for cnt in (3,2,1):
        t=cnt-1
        g=ghosts[t]
        X=M|stars[t]
        mass=defaultdict(F)
        heading={}
        rest=defaultdict(F)
        good=F()
        total=F()
        for D,w in configs(M,1|(1<<end)):
            L=(0,)
            u=0
            U=M
            wt=F(1)
            pref=None
            while True:
                if pref is None and valid(L,t) and not any(v in targets[t] for v in L) and u!=end:
                    pref=L
                    heading[pref]=(U,u,wt)
                    mass[pref]+=w/Z(M)
                if u==end:break
                for i,v in incident[u]:
                    if not (U>>i)&1:continue
                    U^=1<<i
                    if (D>>i)&1:
                        wt*=all_edges[i][2]
                        L=L+(v,)
                        u=v
                        break
                else:raise AssertionError
            total+=w/Z(M)
            if valid(L,cnt):
                assert pref is not None
                good+=w/Z(M)
                rest[pref]+=w/Z(M)
        assert 0<good<=total==G(M,0,end)
        upper=0
        maxratio=1
        for L,(U,u,wt) in heading.items():
            H=U|stars[t]
            prefix=wt*Z(U)/Z(M)
            new=wt*Z(H)/Z(X)
            ratio=prefix/new
            assert F(1)<=ratio<=2  # pin of two sites
            assert mass[L]==prefix*G(U,u,end)
            assert rest[L]<=prefix*G(H,u,g)*G(X,end,g)
            upper+=new*G(H,u,g)
            maxratio=max(maxratio,ratio)
            prefix_count+=1
        nextmass=F(0)
        for D,w in configs(X,1|(1<<g)):
            U=X
            L=(0,)
            while L[-1]!=g:
                for i,v in incident[L[-1]]:
                    if (U>>i)&1:
                        U^=1<<i
                        if (D>>i)&1:
                            L=L+(v,)
                            break
                else:raise AssertionError
            if valid(L,t):nextmass+=w/Z(X)
        assert upper<=nextmass and good<=maxratio*nextmass*G(X,end,g)
        print('remaining cuts',cnt,'mass',good,'prefix factor at most',maxratio)
        M=X
        end=g
    print('exact first-hit prefix checks',prefix_count,'PASS')

if __name__=='__main__':
    pathcheck()
    random_cases()
