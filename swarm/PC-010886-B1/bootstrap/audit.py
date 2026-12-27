"""Extra exact comparisons for the crossing polynomials, recurrence and box arithmetic."""
from pathlib import Path
from functools import cache
from fractions import Fraction as Q
from math import comb as binom,factorial as fact,lcm
import json
from itertools import product
import polys as P
import check_positive as V

if not __debug__:raise RuntimeError("use assertions")

def literal(row,B,S):
    # Test a unisolvent set of integer X=sqrt(2)*d, p, J=j(j+1).
    k=row['k']
    mn=[(m,s-m) for s in range(1,k+1,2) for m in range(s//2+1,s+1)]
    assert len(row['weights'])==1
    w=[Q(u,v*4**(m+n)*fact(m)*fact(n)) for (u,v),(m,n) in zip(row['weights'][0],mn)]
    L=lcm(*(a.denominator for a in w))
    W=[int(a*L) for a in w]
    def entry(X,p,b):
        # Real and irrational parts in Z[sqrt(2)] for f(X+b*sqrt(2)).
        r=[1]
        s=[0]
        for n in range(k):
            u=-2*(p+2*n)*r[n]
            v=-2*(p+2*n)*s[n]
            for a in range(n+1):
                h=2*fact(n)*binom(2*a,a)//fact(n-a)
                u+=h*(X*r[n-a]+2*b*s[n-a])
                v+=h*(X*s[n-a]+b*r[n-a])
            r.append(u);s.append(v)
        # The b<->-b symmetrization discards the irrational part.
        return sum(y*(r[m]*r[n]-2*s[m]*s[n]) for (m,n),y in zip(mn,W))
    count=0
    assert all(i+h+2*u<=k for i,h,u in B)
    for p in range(k+1):
        for X in range(k+1-p):
            m=(k-X-p)//2
            E=[entry(X,p,b) for b in range(m+1)]
            for j in range(m+1):
                LHS=sum(t*X**i*p**h*(j*(j+1))**u for (i,h,u),t in B.items())
                RHS=sum(binom(2*a,a)*binom(2*j-2*a,j-a)*E[abs(2*a-j)] for a in range(j+1))
                assert LHS*L*4**j==S*RHS
                count+=1
    return count

@cache
def leg(j):
    return {j-2*b: Q((-1)**b*binom(j,b)*binom(2*j-2*b,j),2**j) for b in range(j//2+1)}

def plus(r,i,x):
    if x:r[i]=r.get(i,0)+x

@cache
def verify_source(j,k):
    # Independent by expansion of (x + i sqrt(1-x^2))^(2k) and explicit Legendre polys.
    # Compare both parts directly in the monomial basis.
    A={};B={}
    for h,v in leg(j).items():
        plus(A,h,2*v)
        for b in range(2*k+1):
            odd=b%2
            for r in range((b+1)//2+1):
                c=4*(-1)**(b//2+r)*binom(2*k,b)*binom((b+1)//2,r)*v
                if odd:plus(B,h-1+2*k-b+2*r,-h*c)
                else:plus(A,h+2*k-b+2*r,c)
    for target,src in zip((A,B),P.source(j,k)):
        for i,c in enumerate(src):
            if c:
                assert abs(i-j)<=2*k and (i-j)%2==0
                for h,v in leg(i).items():plus(target,h,-v*c)
        assert not any(target.values())
    return True

@cache
def verify_family(l,M):
    N,D=P.numerators(l,M)
    assert D==N[0,l] and all(type(t)==int for t in D)
    # Check denominator positivity again by shifting to floor.
    lam=l+1 if l else 1
    assert all(sum(binom(i,h)*D[i]*lam**(i-h) for i in range(h,len(D)))>=0 for h in range(len(D)))
    assert sum(v*lam**i for i,v in enumerate(D))>0
    assert set(N)=={(t,j) for t in range(M+1) for j in range(max(0,l-2*t),l+2*t+1,2)}
    for (m,j),poly in N.items():
        if m==0:continue
        ops=[(poly,2*m*(2*m-3)+j*(j+1)-l*(l+1),4*m)]
        for (t,i),w in N.items():
            if t>=m or abs(i-j)>2*(m-t):continue
            assert verify_source(i,m-t)
            A,B=P.source(i,m-t)
            ops.append((w,-B[j]-2*t*A[j],-A[j]))
        S=lcm(*(c.denominator for _,a,b in ops for c in [a,b]))
        out=[0]*(len(D)+1)
        for q,a,b in ops:
            aa,bb=int(S*a),int(S*b)
            for h,v in enumerate(q):
                out[h]+=aa*v
                out[h+1]+=bb*v
        assert not any(out)
    return len(N)

def boxes():
    # Compare tensor conversion and both children against point values.
    box=[(Q(1,3),Q(2,3)),(Q(0),Q(1,55)),(Q(1),Q(1027,1000))]
    terms={(i,j,h):(-1)**j*(1+i**3+7*j-23*h) for i,j,h in product(range(4),range(5),range(3))}
    A,S=V.controls(terms,box)
    K=1
    for s,(a,b) in zip(S,box):
        K*=lcm(*(binom(s-1,j) for j in range(s)))*lcm(a.denominator,b.denominator)**(s-1)
    def confirm(A,box,K):
        for U in product((Q(0),Q(1,7),Q(1)),repeat=3):
            x=[a+(b-a)*u for (a,b),u in zip(box,U)]
            ref=sum(v*x[0]**i*x[1]**j*x[2]**h for (i,j,h),v in terms.items())
            value=0
            for v,J in zip(A,product(*(range(s) for s in S))):
                for j,u,s in zip(J,U,S):
                    v*=binom(s-1,j)*u**j*(1-u)**(s-1-j)
                value+=v
            assert value==K*ref
    confirm(A,box,K)
    for i,(a,b) in enumerate(box):
        for B,pair in zip(V.split(A,S,i),[(a,(a+b)/2),((a+b)/2,b)]):
            bb=box.copy();bb[i]=pair
            confirm(B,bb,K*(1<<(S[i]-1)))
    print("Tensor controls and 6 children checked at 27 points each")

if __name__=='__main__':
    boxes()
    for f in sorted((Path(__file__).parent/'rows').glob('*.json')):
        row=json.loads(f.read_text())
        B,S=P.crossing(row)
        n=literal(row,B,S)
        M=row['M']
        nf=sum(verify_family(l,M) for l in range(0,2*M+2,2))
        print(f.name,'crossing nodes',n,'block coefficients',nf,'OK',flush=True)
