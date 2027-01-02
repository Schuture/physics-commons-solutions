"""Impact of the H > 18 cutoff on full-mask mutual information.
Only C1,C2,C3 of the manuscript are inputs. Integer / rational computation up
to the displayed log bounds. The simulation inputs and reported decimals are
numerical. See the accompanying derivation in README.md.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import comb as C,factorial as F,prod,log,sqrt
from functools import lru_cache
import json

def rising(a,s):
    return prod(a+i for i in range(s))

def input_spin(K,n):
    N=n//2
    ans=[]
    for J in range(n+1):
        if J%2:
            ans.append(Q(0))
            continue
        l=J//2
        s=N-l
        num=F(N)**2*C(2*l,l)**2*rising(K-Q(1,2),s)*rising(K+N,l)
        den=F(J)*F(s)*C(2*J,J)*rising(J+Q(3,2),s)*rising(K,N)
        ans.append(Q(num,den))
    assert sum(ans)==1
    return ans

def ref_spin(m,n):
    D=lambda j:C(m+j-1,j) if j>=0 else 0
    out=[Q(D(n+J)*D(n-J)-D(n+J+1)*D(n-J-1),D(n)**2) for J in range(n+1)]
    assert sum(out)==1 and min(out)>0
    return out

@lru_cache(maxsize=1)
def basis(n):
    # (2J+1) * beta integral, times (n+J+1)!.
    fact=list(map(F,range(2*n+2)))
    out=[]
    for J in range(n+1):
        c=[(-1)**(J-u)*C(J,u)**2 for u in range(J+1)]
        out.append([(2*J+1)*(-1)**t*sum(a*fact[n-t+u]*fact[t+J-u]
                        for u,a in enumerate(c)) for t in range(n+1)])
    return out

def output_spin(n,h):
    d=C(n-1,h-1)**2
    v=[d]
    for t in range(1,n+1):
        v.append(sum(C(h,r)*C(t-1,r-1)*C(n+r-1,t+h-1)**2
                     for r in range(max(1,t+h-n),min(t,h)+1)))
    result=[Q(sum(a*b for a,b in zip(row,v)),d*F(n+J+1))
            for J,row in enumerate(basis(n))]
    assert min(result)>=0 and sum(result)==1
    if h==1: assert result[-1]==1
    if n==h:
        assert result[0]==Q(1,n+1)
        assert all(not result[j] for j in range(1,n+1,2))
    return result

def log_upper(q,d=10**16):
    # All q here are rational, q >= 1. Reduce to [1,2) by powers
    # of two. Bound each log with the positive series for 2 atanh.
    # Rounding the reduced rational up on a grid keeps integers small.
    assert q>=1
    t=max(0,q.numerator.bit_length()-q.denominator.bit_length())
    t-=int(Q(2)**t>q)
    r=q/2**t
    assert 1<=r<2
    ceil=lambda x:-((-x.numerator)//x.denominator)
    s=ceil(r*d)
    def series(x):
        y=x*x
        assert 0<=x<=Q(1,3)
        return 2*x*(sum(y**j/(2*j+1) for j in range(18))+y**18/37/(1-y))
    return Q(t*UPLOG2+ceil(d*series(Q(s-d,s+d))),d)

# 0.6931471805599454 > ln 2 (verified below from the same series).
UPLOG2=6931471805599454
assert log_upper(Q(2)-Q(1,10**20))<=Q(UPLOG2,10**16)
# This call rounds the reduced ratio up to two with t=0.

def row(m,k,cap,last=46):
    K=k//2
    assert 2*K==k and m>2*last and last>=cap
    bn=lambda i:Q(C(K+i-1,i))*Q(5,9)**K*Q(4,9)**i
    tail=1-sum(bn(i) for i in range(last+1))
    mass=cost=Q(0)
    for i in range(cap//2+1,last+1):
        n=2*i
        p=input_spin(K,n)
        ref=ref_spin(m,n)
        output_spin(n,1)
        for h in range(cap+1,n+1):
            w=bn(i)*Q(C(m,h)*C(n-1,h-1),C(m+n-1,n))
            t=output_spin(n,h)
            M=sum(a*b/c for a,b,c in zip(p,t,ref))
            mass+=w
            cost+=w*log_upper(M)/m
    return mass,tail,cost+tail*log_upper(Q(2))

def main():
    for n in range(2,12,2):
        assert input_spin(Q(1,2),n)[-1]==1
        for h in range(1,n+1):output_spin(n,h)
    for line in Path(__file__).with_name('high.jsonl').read_text().splitlines():
        sample=json.loads(line)
        a,nu,m,f,g,cap=sample['cfg']
        assert (a,nu,f,g,cap)==(.02,.8,1,0,18)
        assert set(sample['reasons'])=={'ok','cap'}
        k=round(m*a)
        mass,tail,bound=row(m,k,cap)
        r=sample['stats']['maskinfo']
        assert r['n']==sample['reasons']['ok']
        obs=sample['reasons']['cap']/sample['n']
        weight=float(1-mass)
        # Check coarse outward decimals by exact comparisons.
        assert bound<({200:Q(70,10**6),400:Q(377,10**6)})[m]
        print(f'm={m} k={k} cap={cap} retained={r["n"]} cap_observed={obs:.8g}')
        print(f'P_cap_truncated={float(mass):.10g} P_over_92={float(tail):.6g} upper_cost_per_mode={float(bound):.10g}')
        print(f'retained_contribution_est={weight*r["mean"]:.8g} SE={weight*r["se"]:.6g} plus_cost={weight*r["mean"]+float(bound):.8g}',flush=True)

if __name__=='__main__':main()
