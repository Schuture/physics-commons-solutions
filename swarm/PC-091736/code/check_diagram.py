"""Check the contrasts on a full labelled grid without row reduction.
Run with plain Python 3. All identities use integer arithmetic.
"""
from itertools import permutations, product, combinations_with_replacement
from pathlib import Path
from collections import defaultdict
import json, math

def test(q,k,rows):
    # Vertices have coordinates (6*log_d r,6*log_d v). All integer arithmetic.
    corners={(3,4):[(12,6)],(3,5):[(18,6)],
             (4,4):[(0,0),(6,2),(9,3),(12,6)],
             (4,5):[(0,0),(9,3),(12,6)]}[q,k]
    grid=range(k+1)
    T=defaultdict(int)
    for a,b,*w,n in rows:
        assert a>b and len(w)==q-2 and all(t in grid for t in (a,b,*w))
        for u in permutations(w): # with multiplicity, including repeated labels
            T[(a,b)+u]+=n
            T[(b,a)+u]-=n
    T={x:z for x,z in T.items() if z}
    response=sum(z*x[0]**k for x,z in T.items())
    assert response!=0
    # Direct evaluation on every labelled monomial and station count product.
    checks=0
    for d in range(k):
        exps=[p for p in product(range(d+1),repeat=q) if sum(p)==d]
        for l in range(q+1):
            for t in range(3):
                if all(6*d+l*u+t*v>=min(6*k,6*((k+1)//2)+v,6+2*v)
                       for v,u in corners):continue
                for station in combinations_with_replacement(grid,l):
                    for pair in combinations_with_replacement(grid,t):
                        terms={}
                        for x,z in T.items():
                            val=z*math.prod(x.count(j) for j in station)
                            val*=math.prod(x[:2].count(j) for j in pair)
                            if val:terms[x]=val
                        for p in exps:
                            assert sum(z*math.prod(i**e for i,e in zip(x,p))
                                       for x,z in terms.items())==0
                            checks+=1
    print(q,k,len(rows),len(T),response,checks,flush=True)

if __name__=='__main__':
    cert=json.loads(Path(__file__).with_name('diagram.json').read_text())
    assert [(a['q'],a['k']) for a in cert]==[(3,4),(3,5),(4,4),(4,5)]
    print('q k orbits support response exact-zero-checks')
    for a in cert:test(**a)
