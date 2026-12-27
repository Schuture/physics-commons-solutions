"""Full-block evaluations for a rejected derivative-order 47 candidate."""
from fractions import Fraction as F
from pathlib import Path
import json
from audit_exact import dot,add,jet,scale
from radial import indices,require

def angular_bound(l):
    # Only even levels, D=l+1. Use the minimum spin from angular support.
    D=l+1
    def lower(n):
        j=max(l-n,0)
        return n*(2*D+n-3)+j*(j+1)-l*(l+1)
    first=l+4
    require(l>0 and l%2==0,'even spin')
    z={0:F(1)}
    for n in range(2,first,2):
        require(lower(n)>0,'positive divisor')
        z[n]=sum((6*(D+p)+4*(l+p+1))*z[p] for p in z)/lower(n)
    # For n>=first the lower spin is zero. Check positive quadratic growth.
    def slack(n):return 3*lower(n)-6*(D+n)-4*(l+n+1)
    require(slack(first)>=0 and slack(first+1)>slack(first),'majorization')
    return max(v/(2**n) for n,v in z.items())

def remainder(L,terms,l,K):
    M=sum(w*sum(abs(a)*10**(i+j) for a,(i,j) in zip(v,indices(L))) for v,h,w in terms)
    b=F(2,5)
    tail=b**(K+1)*((l+K+2)/(1-b)+b/(1-b)**2)
    require(all(0<h<F(3,2) and w>=0 for v,h,w in terms),'external dimensions')
    return M*angular_bound(l)*F(6,5)**(l+1)*F(11,10)**3*tail

def signed(terms,L,l,K,unit):
    return add(*(scale(w/unit,dot(v,jet(L,h,F(l+1),l,K,F(0)))) for v,h,w in terms if w))

def check(row,l,w):
    x,y=F(row[0]),F(row[2])
    a,b,c,z=row[5]
    L=row[4][0]
    require((x,y,L)==(F('.518144'),F('1.41257'),47),'point')
    unit=max(abs(a) for v in row[5] for a in v)
    require(unit>0 and all(len(a)==len(indices(L)) for a in row[5]),'shape')
    terms=[(a,x,F(1)),(c,(x+y)/2,w),(b,y,w*w)]
    k=72
    while (e:=remainder(L,terms,l,k)/unit)>F(1,10**25):k+=4
    require(k<240,'cutoff')
    print('spin',l,'ratio',w,'K',k,'tail * 1e30 <=',-((-e*10**30)//1),flush=True)
    lo,hi=signed(terms,L,l,k,unit)
    lo,hi=lo-e,hi+e
    require(lo<=hi,'interval')
    den=10**20
    a,b=lo*den//1,-((-hi*den)//1)
    print('infinite sum in [',a,',',b,'] * 1e-20',flush=True)
    require(b<0,'not negative')
    print('PASS full negative block',l,flush=True)

def main():
    f=Path(__file__).resolve().parent/'diagnostics'/'rejected47.json'
    b,mode,o,row=json.loads(f.read_text())
    require(row[:4]==b and mode=='box','candidate')
    def z(r):return 4*r/(1+r)**2
    require(z(F(1,6))<F(1,2)<F(11,20)<z(F(1,5)),'disk bounds')
    for ell,w in [(16,F(27,4)),(20,F(1)),(24,F(0))]:check(row,ell,w)
if __name__=='__main__':main()
