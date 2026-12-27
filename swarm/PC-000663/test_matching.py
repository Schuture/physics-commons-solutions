"""Perturbative order of the mixed energy and the common denominator.
Use exact rational series, computing by a recursion independent of the formula.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod,sqrt
import numpy as np
from scipy.stats import norm

def matching(s):
    prev=0; answer=0
    for a,b in zip(s,s[1:]):
        prev=int(not prev and a!=b)
        answer+=prev
    return answer

def all_matchings(s):
    if len(s)<2: return 0
    ret=all_matchings(s[1:])
    if s[0]!=s[1]: ret=max(ret,1+all_matchings(s[2:]))
    return ret

def leading(x,s):
    d=len(x)-1
    K=matching(s)
    ret=0
    full=range(d)
    # Terms without a sign change inside each middle interval vanish exactly.
    def alpha(a,i):
        return prod(F(1,x[i]-x[j])**2 for j in a if i!=j)
    def chi(a):
        return sum(-2*alpha(a,i)*sum(F(1,x[i]-x[j]) for j in a if i!=j)
                   for i in a if s[i-1]==1)
    for b in combinations(full,K+1):
        mid=[range(i+1,j+1) for i,j in zip(b,b[1:])]
        if not all(matching(s[I.start-1:I.stop-1]) for I in mid): continue
        for I in mid:
            assert matching(s[I.start-1:I.stop-1])==1
        z=alpha(range(b[0]+1),0)*alpha(range(b[-1]+1,d+1),d)
        z*=prod(chi(I) for I in mid)
        ret+=z
    D=prod((x[i]-x[j])**3 for i,j in combinations(range(d+1),2)
           if matching(s[max(0,i-1):j])<=1)
    if all(F(u).denominator==1 for u in x): assert F(ret*D).denominator==1
    return ret*F(1,4**(d-K-1))

def operators(n,m):
    states=[]
    for p in combinations(range(n),m):
        states.append(tuple(1 if i in p else -1 for i in range(n)))
    terms={}
    for s in states:
        terms[s]={s:F(sum(i*j for i,j in zip(s,s[1:])),4)}
        for r in range(n-1):
            if s[r]!=s[r+1]:
                u=(*s[:r],s[r+1],s[r],*s[r+2:])
                terms[s][u]=F(1,2)
    return terms

def recursion(terms,x,s,k):
    def energy(a): return F(sum(t*y for t,y in zip(a,x)),2)
    E=energy(s)
    inv={t:1/(E-energy(t)) for t in terms if t!=s}
    v=[{s:F(1)}]
    u=[E]
    for j in range(1,k+1):
        w={}
        for t,a in v[-1].items():
            for l,b in terms[t].items(): w[l]=w.get(l,0)+a*b
        u.append(w.pop(s,0))
        for i in range(1,j):
            if not u[i]: continue
            for t,a in v[j-i].items():
                if t!=s: w[t]=w.get(t,0)-a*u[i]
        v.append({t:a*inv[t] for t,a in w.items() if a})
    return u

def series():
    rng=np.random.default_rng(5582)
    checked=0
    for d in range(1,8):
        pos=list(map(int,rng.permutation(d+3)))
        x=[2**i for i in pos]
        tm={}
        ss=list(product([1,-1],repeat=d-1))
        if d>=6: ss=ss[:2]+[ss[-1],ss[len(ss)//3],ss[11]]
        for s in ss:
            K=matching(s)
            k=2*d-K-1
            m=2+s.count(1)
            if m not in tm: tm[m]=operators(d+3,m)
            z=[0]*(k+1)
            for a,b in product([1,-1],repeat=2):
                label=(-a,a,*s,b,-b)
                e=recursion(tm[m],x,label,k)
                z=[u+a*b*v for u,v in zip(z,e)]
            target=leading(x[1:-1],s)
            assert not any(z[:k]) and z[k]==target,(d,s,z,target)
            checked+=1
        print("mixed-series comparisons through distance %d, total %d"%(d,checked))

def coalesce():
    rng=np.random.default_rng(296)
    lower=10.
    for d in range(2,11):
        for s in list(product([-1,1],repeat=d-1))[:25]:
            P=[]
            for i in range(1,d-1):
                if (not P or P[-1]!=i-1) and s[i-1]!=s[i]:
                    P.append(i)
            K=len(P)
            vals=[]
            for n in [10**4,10**8]:
                x=list(map(F,range(d+1)))
                for i in P: x[i+1]=x[i]+F(1,n)
                v=leading(x,s)/n**(3*K)
                assert np.sign(float(v))==prod(s[i-1] for i in P)
                vals.append(float(v))
            assert min(map(abs,vals))>0 and abs(vals[0]/vals[1]-1)<.005
            lower=min(lower,abs(vals[1]))
    print("simultaneous pole sign and order through 10, min rescaled modulus %.6g"%lower)

def count():
    for l in range(1,13):
        for s in product([-1,1],repeat=l):
            assert matching(s)==all_matchings(s)
    for d in [20,100,500,2000]:
        v=np.zeros((2,d+1))
        v[0,0]=1
        for t in range(d-2):
            a,b=v
            v=np.array([.5*a+b,.5*np.roll(a,1)])
        p=v.sum(axis=0)
        z=np.arange(len(p))
        assert abs(p.sum()-1)<1.e-11
        m=z@p; var=(z-m)**2@p
        assert abs(m-(d-2)/3)<1 and abs(var-2*(d-2)/27)<1
        # Normal cdf compared at bin midpoints.
        F0=norm.cdf((z+.5-(d-2)/3)/sqrt(2*(d-2)/27))
        diff=max(abs(p.cumsum()-F0))
        assert diff<1/sqrt(d)
        print("distance %d, mean count %.7g variance %.7g normal cdf error %.6g"%(d,m,var,diff))

if __name__=='__main__':
    series()
    coalesce()
    count()
