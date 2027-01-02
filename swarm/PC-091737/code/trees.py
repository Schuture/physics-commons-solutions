"""Exact tests of the Gaussian forest, cycle and slot-allocation formulas.

For exact integrals we replace the bounded sampling function by a polynomial
of one complex standard normal with identical first K analytic moments. This
retains the forest identities through K but is NOT used for variance estimates.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from collections import defaultdict
from math import factorial, prod, comb

K=4
M=((1,-2,2),(3,1,1),(2,0,-1))
N=len(M)
def comps(n,l,minimum=1):
    if l==1:
        if n>=minimum: yield (n,)
        return
    for j in range(minimum,n-(l-1)*minimum+1):
        for tail in comps(n-j,l-1,minimum):yield (j,)+tail

# Polynomial in Z and Zbar. E Z^i Zbar^j = [i=j] i!.
def pmul(a,b):
    ans=defaultdict(F)
    for (i,j),x in a.items():
        for (p,q),y in b.items():ans[i+p,j+q]+=x*y
    return dict(ans)
def power(a,k):
    ans={(0,0):F(1)}
    for _ in range(k):ans=pmul(ans,a)
    return ans
def avg(a):
    return sum(factorial(i)*x for (i,j),x in a.items() if i==j)
def moments():
    a={(0,0):F(1),(1,0):F(1)}
    for h in range(2,K+1):
        a[0,h-1]=-avg(power(a,h))/factorial(h)
    assert [avg(power(a,h)) for h in range(K+1)]==[1,1]+[0]*(K-1)
    return a
fun=moments()

@cache
def integral(t,edges):
    # Edges give a fixed oriented Wick matching with loops deleted.
    # For each ordered choice of t-1 derivative pairs, integrate the remaining
    # covariance factors over 0 < s1 < ... < s_{t-1} < 1.
    if t==1: return F(1)
    value=F(0)
    for chosen in permutations(range(len(edges)),t-1):
        reach=[{i} for i in range(t)]
        exps=[0]*(t-1)
        for r in range(t-2,-1,-1):
            a,b=edges[chosen[r]]
            if b in reach[a]: break
            L,R=reach[a],reach[b]
            exps[r]=sum(int((c in L and d in R) or (d in L and c in R))
                         for j,(c,d) in enumerate(edges) if j not in chosen)
            for v in L|R:reach[v]=L|R
        else:
            value+=F(1,prod(j+1+sum(exps[:j+1]) for j in range(t-1)))
    # Independent connectivity check
    S={0}
    for _ in range(t):S|={i for p in edges if any(j in S for j in p) for i in p}
    assert value==int(len(S)==t)
    return value

@cache
def forest_moment(counts):
    t=len(counts)
    # One factor for each independent input index.
    options=[]
    for a in range(N):
        pols=[power(fun,v[a]) for v in counts]
        cumul=defaultdict(F)
        for sel in product(*(p.items() for p in pols)):
            ends=[[],[]]
            for v,((i,j),_) in enumerate(sel):
                ends[0].extend([v]*i)
                ends[1].extend([v]*j)
            if len(ends[0])!=len(ends[1]):continue
            c=prod(x for _,x in sel)
            for perm in permutations(ends[1]):
                graph=tuple(sorted(tuple(sorted((v,w))) for v,w in zip(ends[0],perm) if v!=w))
                cumul[graph]+=c
        options.append(cumul.items())
    return sum(prod(w for _,w in choices)*integral(t,tuple(sorted(sum((g for g,_ in choices),()))))
               for choices in product(*options))

@cache
def trace(l):
    terms=defaultdict(F)
    for indices in product(range(N),repeat=l):
        w=prod(M[indices[i-1]][indices[i]] for i in range(l))
        terms[tuple(indices.count(i) for i in range(N))]+=F(w,l)
    return {k:v for k,v in terms.items() if v}

def check_log():
    # Direct coefficients of permanent by principal minors, then logarithm.
    a=[F(1)]
    for k in range(1,K+1):
        a.append(F(sum(prod(M[i][j] for i,j in zip(S,P))
                     for S in combinations(range(N),k) for P in permutations(S))))
    log=[F(0)]
    for k in range(1,K+1):
        log.append(a[k]-sum((j*log[j]*a[k-j] for j in range(1,k)),F(0))/k)
        ans=F(0)
        for t in range(1,k+1):
            for lengths in comps(k,t):
                for sel in product(*(trace(l).items() for l in lengths)):
                    ans+=prod(x for _,x in sel)*forest_moment(tuple(c for c,_ in sel))/factorial(t)
        assert ans==log[k],(k,ans,log[k])
    print('log permanent coefficients',*[str(x) for x in log[1:]])
    print('integrated Wick multigraphs',integral.cache_info().currsize)

def prufer(code):
    deg=[1+code.count(i) for i in range(len(code)+2)]
    out=[]
    for i in code:
        leaf=deg.index(1)
        out.append((i,leaf))
        deg[leaf]-=1
        deg[i]-=1
    out.append(tuple(i for i,x in enumerate(deg) if x))
    return out

def checksums():
    for k in range(2,8):
        for t in range(2,k+1):
            hist=defaultdict(int)
            for code in product(range(t),repeat=t-2):
                edges=prufer(code)
                h=tuple(sum(v in e for e in edges) for v in range(t))
                hist[h]+=1
            for L in comps(k,t):
                def rise(l,d): return prod(range(l,l+d))
                count=sum(num*prod(rise(l,d) for l,d in zip(L,h)) for h,num in hist.items())
                assert F(count,factorial(t)*prod(L))==F(comb(k+2*t-3,t-2),t*(t-1))
    print('tree normalization up to k=7 passed')

def messages():
    import numpy as np
    rng=np.random.default_rng(327)
    tests=0
    for t,L in [(1,(3,)),(2,(2,2)),(3,(1,1,2)),(4,(1,2,1,1))]:
        for code in product(range(t),repeat=max(0,t-2)):
            edges=prufer(code) if t>=2 else []
            base=np.cumsum([0]+list(L))
            for slots in product(*(range(L[u]) for edge in edges for u in edge)):
                # A slot is constrained to have exactly its parent's index.
                inc=[[] for _ in range(t)]
                for j,(u,v) in enumerate(edges):
                    a,b=slots[2*j:2*j+2]
                    inc[u].append((a,v,b))
                    inc[v].append((b,u,a))
                values=rng.integers(-2,4,(sum(L),N))
                def solve(v,p=-1,anchor=0):
                    local=values[base[v]:base[v+1]].copy()
                    for a,w,b in inc[v]:
                        if w!=p:local[a]*=solve(w,v,b)
                    x=np.eye(N,dtype=np.int64)
                    for i in range(L[v]):x=x@np.diag(local[(anchor+i)%L[v]])@M
                    return np.trace(x) if p<0 else np.diag(x)
                direct=0
                for lab in product(range(N),repeat=sum(L)):
                    if any(lab[base[v]+a]!=lab[base[w]+b] for v in range(t) for a,w,b in inc[v]):
                        continue
                    direct+=prod(M[lab[base[v]+(i-1)%L[v]]][lab[base[v]+i]]*values[base[v]+i,lab[base[v]+i]]
                                  for v in range(t) for i in range(L[v]))
                assert direct==solve(0)
                tests+=1
    print('diagonal messages',tests,'passed')
if __name__=='__main__':
    check_log()
    checksums()
    messages()
