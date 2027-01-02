"""Exact finite regression of Corollary 15 against the full split formula.

For fixed alpha = a/b and k, each exponent is a min/max of lines in
zeta/(a+b). Intercepts are in 0..k. Slopes are m*b+n*(a+b)
for 0<=m<=4, 0<=n<=2. Evaluate all intersections and one point of
each open interval up through zeta=k (larger zeta give the calibrated
order with q>=3). For the result independent of rate, a singleton
cannot suffice and its larger-rate behavior is immaterial.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations

def claimed(alpha,k):
    if k<=2:return k+1
    t=(k-1)//2
    odd=t if t%2 else t+1
    if k%2 and t%2==0:return 6
    return 6 if (odd//2)*(alpha-1)>1 else (4 if k%2 else 5)

def corners(alpha,top):
    a,b=alpha.numerator,alpha.denominator
    slopes={x*b+y*(a+b) for x in range(5) for y in range(3)}
    diffs={abs(x-y) for x,y in combinations(slopes,2)}
    ts={F(0)}
    for d in diffs:
        ts.update(F(i,d) for i in range(1,min(top,(top*d)//(a+b))+1))
    ts.update(F(i,a+b) for i in range(1,top+1))
    ordered=sorted(ts)
    return sorted(ts|{(x+y)/2 for x,y in zip(ordered,ordered[1:])})

def verify(alpha,top):
    a,b=alpha.numerator,alpha.denominator
    tests=0
    ts=corners(alpha,top)
    need=[0]+[2]*top
    for x in ts:
        den=x.denominator
        xi=b*x.numerator
        z=(a+b)*x.numerator
        t1=[min(xi,i*den) for i in range(top)]
        t2=[min(z,den+2*xi,i*den,den*((i+1)//2)+xi) for i in range(top)]
        t3=[min(z,i*den) for i in range(top)]
        for k in range(max(1,(z+den-1)//den),top+1):
            full=min(k*den,den*((k+1)//2)+z,den+2*z)
            vals=[den+max(left[j]+right[k-1-j] for j in range(k))
                  for left,right in ((t1,t1),(t1,t2),(t2,t2),(t2,t3),(t3,t3))]
            assert vals[-1]==full and vals==sorted(vals),(alpha,k,x,vals)
            need[k]=max(need[k],2+vals.index(full))
            assert need[k]<=claimed(alpha,k),(alpha,k,x,vals,need[k])
            tests+=1
    assert all(need[k]==claimed(alpha,k) for k in range(1,top+1))
    print(alpha,tests,''.join(map(str,need[1:])),flush=True)

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--through',type=int,default=64)
    arg.add_argument('--max-den',type=int,default=12)
    args=arg.parse_args()
    print('alpha cases least-all-rate-bound-for-each-k-in-order')
    for alpha in sorted({F(a,b) for b in range(2,args.max_den+1) for a in range(b+1,2*b)}):
        verify(alpha,args.through)
