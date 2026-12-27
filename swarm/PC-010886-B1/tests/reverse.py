"""Exact summed version of C13 through C14 on small inhomogeneous graphs.
For each vertex subset the spin partition function yields the connected FK weight.
This tests the weighted restriction to the two shells and the reversal, with holes.
"""
from fractions import Fraction as F
from math import prod

def submasks(m):
    q=m
    while q:
        yield q
        q=(q-1)&m

def run(levels,index,inside,endcut):
    n=len(levels)
    V=(1<<n)-1
    one=[1<<i for i in range(n)]
    subsets=[[i for i in range(n) if (1<<i)&U] for U in range(V+1)]
    def levelmask(lo,hi):
        return sum(one[i] for i,x in enumerate(levels) if lo<=x<=hi)
    P=index
    # The origin patch lies on the lowest level. There may be several such sites.
    assert P&~levelmask(0,0)==0
    Q=levelmask(0,inside)
    Y=V^levelmask(0,0)
    shells=[(levelmask(h,h),V^levelmask(h,h)) for h in (inside+1,inside+2)]
    bonds=[(i,j,1+(i*j+2*i+j)%3) for i,j in edges]
    assert all(abs(levels[i]-levels[j])<=1 for i,j in edges)
    # Spin partition sums with plus-spin set S and arbitrary minus spins.
    same=[prod(1+v for i,j,v in bonds if (1<<i)&S and (1<<j)&S) for S in range(V+1)]
    z=[1]*(V+1)
    a=[0]*(V+1)
    for U in range(1,V+1):
        z[U]=same[U]+sum(same[S]*same[U^S] for S in submasks(U))
        root=U&-U
        a[U]=z[U]-sum(a[S]*z[U^S] for S in submasks(U) if S&root and S!=U)
        assert a[U]>=0
    connected=[U for U,x in enumerate(a) if x]
    cluster_mass=[a[C]*z[V^C] for C in range(V+1)]
    assert all(sum(cluster_mass[C] for C in connected if one[i]&C)==z[V] for i in range(n))
    # p_i with common denominator z[V]
    p=[sum(cluster_mass[C] for C in connected if one[i]&C and C&P) if Y&one[i] else 0 for i in range(n)]
    b=max(sum(cluster_mass[C]*len(subsets[C]) for C in connected if one[i]&C) for i in range(n))
    sq=sum(t*t for t in p)
    farpair=[[int(abs(r-s)>endcut) for r in levels] for s in levels]
    def cost(C):
        return sum(p[i]*sum(farpair[i][j] for j in subsets[C]) for i in subsets[C]) if C&Q else 0
    L=0
    L2=0
    rhs=0
    pairs=0
    use=[0]*2
    needs=[0]*2
    for C in connected:
        S=cost(C)
        if not S: continue
        L+=sum(a[C]*a[D]*z[V^(C|D)]*S*len(subsets[D&Y])
            for D in submasks(V^C) if D&P)
    # First reveal the cluster of y. Check the Schur bound for each possible deletion.
    for D in connected:
        if not D&P or not D&Y: continue
        M=V^D
        A=[0,0]
        B=[0,0]
        raw=0
        for C in submasks(M):
            if not a[C]: continue
            w=a[C]*z[M^C]
            raw+=w*cost(C)
            covered=0
            isolated=[0,0]
            for t,(S,I) in enumerate(shells):
                if not C&S: continue
                I0=subsets[C&I]
                A[t]+=w*sum(p[i] for i in I0)*len(I0)
                B[t]+=w*len(I0)
                isolated[t]=sum(p[i]*sum(farpair[i][j] for j in I0) for i in I0)
                covered+=isolated[t]
                use[t]+=cost(C)>0 and isolated[t]>0
            assert covered>=cost(C)
            for t in range(2): needs[t]+=isolated[t]<cost(C)
            pairs+=1
        L2+=a[D]*len(subsets[D&Y])*raw
        assert raw<=sum(A)
        for t in range(2):
            assert A[t]**2*z[V]<=4*b*sq*B[t]**2
        rhs+=a[D]*len(subsets[D&Y])*sum(B)
    assert L==L2>0 and L*L*z[V]<=4*b*sq*rhs**2
    print('vertices',n,'connected subsets',len(connected),'disjoint pairs',pairs,
          'shells',use,'one alone insufficient',needs,'weighted exchange',F(L,z[V]**2),'PASS')

edges=[(i,i+1) for i in range(11)]
run([1]+list(range(11)),2,1,6)
edges=[(i,i+1) for i in range(0,8,2)]+[(i,i+2) for i in range(7)]+[(7,8)]+[(i,i+1) for i in range(8,12)]
run([0,0,1,1,2,2,3,3,4,5,6,7,8],3,1,6)
edges=[(i,i+1) for i in range(12)]+[(0,12)]
run([min(i,13-i) for i in range(13)],1,1,4)

