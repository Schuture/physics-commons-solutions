"""Path comparison across a receding cut. Integers and fractions only."""
from fractions import Fraction as Q
from functools import cache

def example(width):
    # Two columns transversely. Remove all combinations of three back edges.
    E=[(i,i+2) for i in range(2*width-2)]+[(2*i,2*i+1) for i in range(width)]
    # Each edge weight = 1/4. Denominator for the parity expansion.
    N=len(E)
    V=range(2*width)
    full=(1<<N)-1
    i0=2
    cut=3
    left=(1<<(2*width-2))|1|2
    @cache
    def options(src):
        out=[]
        for b in range(1<<N):
            A=0
            for i,(u,v) in enumerate(E):
                if b>>i&1:A^=(1<<u)|(1<<v)
            if A==src:out.append((b,Q(1,4**b.bit_count())))
        return out
    @cache
    def Z(M):
        return sum(w for b,w in options(0) if not b&~M)
    def cross(M,z,terminal):
        return sum(w for b,w in options((1<<z)^(1<<terminal)) if not b&~M)/Z(M)
    def paths(M,y):
        out={}
        for b,w in options((1<<i0)^(1<<y)):
            if b&~M:continue
            x=i0; a=M; p=0; s=(x,)
            h={1:(s,a,p)}
            while x!=y:
                for i,(u,v) in enumerate(E):
                    if (u!=x and v!=x) or not a>>i&1:continue
                    a^=1<<i
                    if b>>i&1:
                        p+=1;x=u+v-x;s+=x,
                        h.setdefault(x//2,(s,a,p))
                        break
                else:raise AssertionError
            for j,(s,a,p) in h.items():
                if j>cut:continue
                out.setdefault((j,s),[a,Q(1,4**p)*Z(a)/Z(M),Q(0)])[2]+=w/Z(M)
        for (_,s),(a,q,r) in out.items():
            assert q*cross(a,s[-1],y)==r
        return out
    checks=0; examples=0
    for mask in range(1,8):
        J=full
        for t,r in enumerate((1,2,1<<(2*width-2))):
            if mask>>t&1:J^=r
        assert (J^full)&~left==0
        for y in [2*width-2,2*width-1]:
            A,B=paths(full,y),paths(J,y)
            # Stop *before* querying any edge from the back half.
            Delta=cross(full,i0,y)-cross(J,i0,y)
            positive=Q(0);negative=Q(0)
            for j in range(2,cut+1):
                old=Delta
                fplus=fminus=goodneg=rem=Q(0)
                for (i,s),(a,q,m) in A.items():
                    if i!=j:continue
                    first=next((l for l,v in enumerate(s) if v//2>=j-1))
                    if min(s[:first+1])<2:continue
                    if min(s)<2:
                        fplus+=m;continue
                    assert (i,s) in B
                    b,q1,m1=B[i,s]
                    # A query from column 1 can reach column zero. Such a
                    # tested *absent* edge might itself be missing in J.
                    # Compare Z after extending by zeros. At the previous cut
                    # the coefficient multiplying the remaining loss was q_full.
                    assert b==a&J and q1>=q
                    assert cross(a,s[-1],y)>=cross(b,s[-1],y)
                    coeff=A[i-1,s[:first+1]][1]/B[i-1,s[:first+1]][1]
                    assert q1*coeff>=q
                    goodneg+=(q1*coeff-q)*cross(b,s[-1],y)
                    rem+=q*(cross(a,s[-1],y)-cross(b,s[-1],y))
                    checks+=1
                for (i,s),(a,q,m) in B.items():
                    if i!=j:continue
                    first=next(l for l,v in enumerate(s) if v//2>=j-1)
                    if min(s[:first+1])>=2 and min(s)<2:
                        fminus+=m*A[i-1,s[:first+1]][1]/B[i-1,s[:first+1]][1]
                assert old==fplus-fminus-goodneg+rem
                assert 0<=old<=fplus+rem and fminus+goodneg<=fplus+rem
                positive+=fplus;negative+=fminus+goodneg
                Delta=rem
            assert positive-negative+Delta==cross(full,i0,y)-cross(J,i0,y)
            examples+=1
    print('vertices, cases, good prefixes',2*width,examples,checks,'PASS')

if __name__=='__main__':example(5)
