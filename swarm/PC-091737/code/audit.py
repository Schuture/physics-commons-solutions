"""Independent exact replay for the finite checks. Python >= 3.10, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product, permutations
from math import factorial as fac, comb, prod, isqrt

def ports():
    # List the physical rails by edge first (different order from grouping at tritters).
    incident=[[] for _ in range(4)]
    endpoints=[]
    for e,(u,v) in enumerate(combinations(range(4),2)):
        endpoints.extend([u,v])
        incident[u].append(2*e)
        incident[v].append(2*e+1)
    return incident,endpoints

def opt():
    blocks,home=ports()
    source=[r for v,b in enumerate(blocks) for r in b[:2 if v<2 else 1]]
    n=len(source)
    # integer matrix after clearing denominator 15
    def A(i,j):
        return int(home[i]==home[j])*(3*int(i==j)-2)
    mat=[[ (3 if i%2==0 else -3)*A(i,j)+4*A(i^1,j) for j in range(12)] for i in range(12)]
    assert all(sum(a*b for a,b in zip(r,s))==225*int(i==j)
               for i,r in enumerate(mat) for j,s in enumerate(mat))
    assert all(sum(bool(c) for c in r)==6 for r in [*mat,*zip(*mat)])
    @cache
    def permanent(rows,mask):
        if mask==0: return 1
        return sum(mat[rows[-1]][source[j]]*permanent(rows[:-1],mask^(1<<j))
                   for j in range(n) if (mask>>j)&1 and mat[rows[-1]][source[j]])
    @cache
    def local(v,cols):
        out=[]
        for rows in combinations_with_replacement(blocks[v],len(cols)):
            per=sum(prod(A(i,j) for i,j in zip(rows,order)) for order in permutations(cols))
            den=prod(fac(k) for k in Counter(rows).values())
            assert per%den==0
            if per: out.append((rows,per//den))
        return out
    @cache
    def edge(a,b):
        # Exact binomial change of basis (3s+4t)^a (4s-3t)^b.
        return [(i,sum(comb(a,h)*comb(b,i-h)*3**h*4**(a-h+i-h)*(-3)**(b-i+h)
                       for h in range(max(0,i-b),min(i,a)+1))) for i in range(a+b+1)]
    def verify_sector(T,xs):
        coefs=Counter()
        for x,ax in xs:
            adj=[set() for _ in blocks]
            for r in x: adj[home[r]].add(home[r^1])
            reach=[]
            for u in range(4):
                visited=set()
                stack=[u]
                while stack:
                    v=stack.pop()
                    if v in visited: continue
                    visited.add(v)
                    stack.extend(adj[v])
                reach.append(visited)
            c=[min(j for j in reach[i] if i in reach[j]) for i in range(4)]
            for r in range(12):
                if c[home[r]]!=c[home[r^1]]:
                    assert all(z.count(r)==x.count(r) for z,_ in xs)
            factors=[{tuple(r for r in z if c[home[r]]==label) for z,_ in xs}
                     for label in sorted(set(c))]
            assert {tuple(sorted(sum(parts,()))) for parts in product(*factors)}=={z for z,_ in xs}
            for term in product(*(edge(x.count(r),x.count(r+1)) for r in range(0,12,2))):
                y=tuple(r for e,(i,_) in enumerate(term) for r in [2*e]*i+[2*e+1]*(T[e]-i))
                coefs[y]+=ax*prod(a for _,a in term)
        norm=lambda x: prod(fac(k) for k in Counter(x).values())
        assert sum(c*c*norm(y) for y,c in coefs.items())==25**sum(T)*sum(a*a*norm(x) for x,a in xs)
        return {y:c*norm(y) for y,c in coefs.items() if c}
    through_inputs=Counter()
    nw=nm=0
    for mask in range(1<<n):
        d=mask.bit_count()
        # Direct Laplace permanent recurrence, including forbidden and bunched counts
        ref={y:v for y in combinations_with_replacement(range(12),d) if (v:=permanent(y,mask))}
        w={}
        for y,v in ref.items():
            den=prod(fac(r) for r in Counter(y).values())
            assert v*v%den==0
            w[y]=v*v//den
            through_inputs[y]+=w[y]*(2*225)**(n-d)
        assert sum(w.values())==225**d
        cols=[r for i,r in enumerate(source) if mask&(1<<i)]
        sectors=defaultdict(list)
        for parts in product(*(local(v,tuple(c for c in cols if home[c]==v)) for v in range(4))):
            x=tuple(sorted(sum((r for r,_ in parts),())))
            T=tuple(x.count(r)+x.count(r+1) for r in range(0,12,2))
            sectors[T].append((x,prod(p for _,p in parts)))
            nw+=1
        test={}
        for T,xs in sectors.items():
            nm+=int(len(xs)>1)
            test.update(verify_sector(T,xs))
        assert test==ref
    # Iterated deletion at the output. Ordered deletions count each removed subset l! times.
    thinned=Counter()
    for l in range(n+1):
        prev=Counter()
        for y,v in w.items():
            assert v%fac(l)==0
            thinned[y]=v//fac(l)*2**l
            for j in range(len(y)): prev[y[:j]+y[j+1:]]+=v
        w=prev
    total=(225*3)**n
    assert thinned==through_inputs and sum(thinned.values())==total
    assert (nw,nm,len(thinned))==(2704,348,12639)
    for d in range(n+1):
        assert sum(p for y,p in thinned.items() if len(y)==d)==225**n*comb(n,d)*2**(n-d)
    print('K4 subsets',1<<n,'witnesses',nw,'ambiguous sectors',nm,'outcomes',len(thinned),'TV 0')
    for r in range(1,13):
        rails=sum(blocks,[])[:r]
        H=[[sum(mat[j][a]*mat[j][b] for j in rails) for a in source] for b in source]
        tr=sum(H[i][i] for i in range(n))
        # predicted second factorial moment, integer units 1/225^2
        M=tr**2+sum(x*x for row in H for x in row)-2*sum(H[i][i]**2 for i in range(n))
        vals=Counter()
        for y,wgt in thinned.items(): vals[sum(i in rails for i in y)]+=wgt
        mean=sum(x*u for x,u in vals.items())
        ff=sum(x*(x-1)*u for x,u in vals.items())
        assert mean*675==tr*total and ff*675**2==M*total
        assert 9*((ff+mean)*total-mean**2)<=4*r*total**2
    print('binomial marginal and all 12 variance tests passed')
def cubic():
    # Rational sign checks, including all intervals and both complementary rays.
    u=[6*Q(3,5)**j for j in range(9)]
    q=lambda t: Q(15,112)*(Q(7,5)-(t-3)**2/6)
    assert q(u[-1])<0 and q(u[0])<0 and u[-1]<3<u[0]
    weights=(3,3,3,2,2,1,1,1)
    assert sum(weights)==16
    for j,p in enumerate(weights):
        a,b=u[j+1],u[j]
        assert b*Q(3,4)==a*Q(5,4)
        assert max(q(x) for x in (a,b,Q(3)) if a<=x<=b)<=Q(p,16)
    assert Q(15,112)*(1-Q(1,2)-Q(1,10))==Q(3,56)>Q(1,24)
    # Fully rational bracket on erf(sqrt(2/3))-erf(sqrt(2/5)).
    # Machin's identity pi=16 atan(1/5)-4 atan(1/239), alternating series.
    def part(t,n,f=False):
        return sum((-t)**i/((2*i+1)*(fac(i) if f else 1)) for i in range(n))
    def atan(x,j):return part(Q(1,x*x),j)/x
    pi_lo=16*atan(5,20)-4*atan(239,21)
    pi_hi=16*atan(5,21)-4*atan(239,20)
    def sqrt_lo(x):
        return Q(isqrt(int(x*10**40)),10**20)
    def erf_range(t):
        return (2*sqrt_lo(t/pi_hi)*part(t,20,True),
                2*(sqrt_lo(t/pi_lo)+Q(1,10**20))*part(t,21,True))
    a,b=erf_range(Q(2,3))
    c,d=erf_range(Q(2,5))
    assert Q(12288028,10**8)<a-d<b-c<Q(12288030,10**8)
    print('finite lower bound 3/56, limit bracket (0.12288028,0.12288030)')
    for k in (3,4):
        N=1<<k
        # Bit-packed truth tables with one bit per argument. All linear shifts at once.
        word=lambda g: sum(int(g(z))<<z for z in range(N))
        mons=lambda s:[word(lambda z:z&u==u) for u in range(N) if u.bit_count()==s]
        def span(base):
            tables=[0]
            for b in base: tables.extend([t^b for t in tables])
            return tables
        count=promises=0
        for cub in span(mons(3)):
            moments=[0,0]
            for quad in span(mons(2)):
                h=quad^cub
                tot=0
                for y in range(N):
                    f=h^word(lambda z:(y&z).bit_count()%2)
                    gap=N-2*f.bit_count()
                    assert gap==sum((-1)**(((h>>z)&1)+(y&z).bit_count()) for z in range(N))
                    tot+=gap**2
                    moments[0]+=gap**2
                    moments[1]+=gap**4
                    count+=1
                    promises+=int(4*gap**2<=N or 2*gap**2>=N)
                assert tot==N*N
            r=2**comb(k,2)
            assert moments==[r*N**2,r*N*(3*N**2-2*N)]
        assert count==2**(k+comb(k,2)+comb(k,3)) and promises*5>=count
        print('k',k,'total cubics',count,'promise count',promises)
    assert 2*Q(11,10000)==Q(11,5000)<Q(1,192)
    error=2*Q(5,10000)
    assert error==Q(1,1000)<Q(1,720)
    assert error*60==Q(3,50)<Q(1,12)
    assert Q(5,8)*(Q(1,2)-Q(1,12))>=Q(1,4)
    assert Q(5,8)*(Q(1,4)+Q(1,12))==Q(5,24)
    print('both IQP budgets passed')
if __name__=='__main__':
    opt()
    cubic()
