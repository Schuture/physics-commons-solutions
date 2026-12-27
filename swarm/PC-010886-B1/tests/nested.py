"""Rational checks for nested pairs and four-current tests on Ising cycles."""
from fractions import Fraction as F
from itertools import product
from math import prod
from functools import lru_cache

def run(n,t,marks):
    sites=range(n)
    def even(*xs):
        s=sorted(xs)
        d=sum(s[j+1]-s[j] for j in range(0,len(xs),2))
        return (t**d+t**(n-d))/(1+t**n)
    g=lru_cache(None)(even)
    def H(a,b,u,v):
        return g(a,u)*g(b,v)+g(a,v)*g(b,u)
    total=0
    largest=F(0)
    for x,y,a,b in marks:
        m=g(x,a)*g(y,b)
        cov=even(x,y,a,b)-g(x,y)*g(a,b)
        J=(m+g(x,b)*g(y,a)-cov)/2
        assert 0<=J<=min(m,g(x,b)*g(y,a),g(x,y)*g(a,b))
        assert cov>=0
        # The second grouping x y | a b must be included.
        weights=[list(map(F,range(1,n+1)))]
        groups=[]
        j=1
        while j<=n//2:
            P=[u for u in sites if j<=min((u-x)%n,(x-u)%n)<2*j]
            if P: groups.append(P)
            j*=4
        ds=[sum(g(x,u)**2 for u in q) for q in groups]
        weights.append([sum((F(int(u in q),len(groups))/d for q,d in zip(groups,ds)),F())
                        for u in sites])
        assert sum(weights[-1][u]*g(x,u)**2 for u in sites)==1
        for w in weights:
            lh=sum(w[u]*prod(g(z,u) for z in [x,y,a,b]) for u in sites)**2
            rh=J*sum(w[u]*w[v]*g(u,v)**2*
                   (H(x,a,u,v)*H(y,b,u,v)+H(x,y,u,v)*H(a,b,u,v))
                   for u,v in product(sites,repeat=2) if w[u] and w[v])
            assert 0<lh<=rh
            largest=max(largest,lh/rh)
            total+=1
    print("size",n,"tanh(K)",t,"weighted tests",total,"maximum fraction",round(float(largest),9))

if __name__=="__main__":
    run(6,F(1,3),[(0,y,a,b) for y,a,b in product(range(6),repeat=3)])
    for t in [F(1,2),F(9,10),F(99,100)]:
        run(40,t,[(19,21,0,39),(19,21,1,32),(16,24,3,38)])

