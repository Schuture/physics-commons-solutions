"""Complete conformal block countertests for two candidate functionals.

A separate absolute tail bound in angular L^2, with no sign assumption on
the tail, certifies failures if the original gap assumptions are relaxed.
See FULL_TAIL.md. Run python3 -B -S full_tail.py.
"""
from fractions import Fraction as F
from math import ceil
from audit_exact import jet,dot,add
from paving import read,rectangle,within
from radial import require,indices

X,Y=F('.518148806'),F('1.41262528')
K=80
G=F(2)
CUT=8


def envelope(D,l,d):
    """Return C such that the angular L2 norm at level n is at most C*2^n."""
    require(D>=F(1,2) and (l==0 or (not d and l==2 and D>=3)),'spin range')
    h=[F(1),2*d*d/D if not l else F(0)]
    def den(n):return n*(2*D+n-3)-l*(l+1)
    for n in range(2,CUT):
        require(den(n)>0,'low denominator')
        s=F(0)
        for k in range(1,n+1):
            a=k*d*d
            if k%2==0:a+=F(3,2)*(D+n-k)+l+n-k+1
            s+=a*h[n-k]
        h.append(4*s/den(n))
    # 4 sum_{k>=1} k/2^k = 8,  4 sum_{k>=1, even} 1/2^k = 4/3.
    def slack(n):return den(n)-8*d*d-2*(D+n)-F(4,3)*(l+n+1)
    require(slack(CUT)>=0 and slack(CUT+1)>slack(CUT),'tail induction')
    return max(t/G**n for n,t in enumerate(h))


def remainder(L,cols,D,l,d,h,K):
    C=envelope(D,l,d)
    # rho(0.55) < 1/5 and rho(0.5) > 1/6 by the increasing inverse map.
    def z(r):return 4*r/(1+r)**2
    require(z(F(1,6))<F(1,2)<F(11,20)<z(F(1,5)),'Cauchy radii')
    M=sum(abs(a)*10**(i+j) for v in cols for a,(i,j) in zip(v,indices(L)))
    b=G/5
    tail=b**(K+1)*((l+K+2)/(1-b)+b/(1-b)**2)
    return M*C*F(6,5)**ceil(D)*F(11,10)**ceil(2*h)*tail


def value(row,D,l,odd,K):
    a,b,c,f=row[5]
    L=row[4][0]
    scale=max(abs(z) for v in row[5] for z in v)
    require(len(a)==len(b)==len(c)==len(f)==len(indices(L)) and scale>0,'normalization')
    h=(X+Y)/2 if odd else Y
    d=Y-X if odd else F(0)
    if odd:
        p=[v*(-1)**(i+j+1) for v,(i,j) in zip(c,indices(L))]
        lo,hi=add(dot(p,jet(L,h,D,l,K,d)),dot(f,jet(L,h,D,l,K,d,True)))
        cols=[p,f]
    else:
        lo,hi=dot(b,jet(L,h,D,l,K,d))
        cols=[b]
    e=remainder(L,cols,D,l,d,h,K)
    return (lo-e)/scale,(hi+e)/scale,e/scale


def main():
    tests=[(True,F('2.5'),0),(False,F(1),0),(False,F(4),2)]
    results=read('base_e.json')
    for mode in ('elo','eup'):
        row=results[mode]
        require(within((X,X,Y,Y),rectangle(row[:4])),'point coverage')
        for odd,D,l in tests:
            lo,hi,e=value(row,D,l,odd,K)
            require(lo<=hi<0 and 0<e<F(1,10**12),'full negative')
            den=10**12
            a=lo*den//1
            b=-((-hi*den)//1)
            require(b<0,'display sign')
            print(mode,'odd' if odd else 'epsilon',D,l,'between',a,b,'in units of 1e-12',
                  'tail <',-((-e*10**18)//1),'x 1e-18',flush=True)
    print('PASS six strictly negative complete-block evaluations, levels 0 through',K,'and a geometric tail')


if __name__=='__main__':main()
