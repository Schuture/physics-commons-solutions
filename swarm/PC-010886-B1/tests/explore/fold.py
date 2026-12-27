"""Compare the two counts on small fixed folded totals."""
from itertools import product,combinations_with_replacement
from functools import cache
def sub(mask):
    s=mask
    while s:
        yield s
        s=(s-1)&mask
    yield 0
def counts(n,k,E):
    V=(1<<n)-1;P=(1<<k)-1
    k0=1<<k
    M=(1<<len(E))-1
    @cache
    def bd(U):
        if not U:return 0
        return bd(U^(U&-U))^E[(U&-U).bit_length()-1]
    if bd(M):return None
    @cache
    def hit(U):
        z=k0
        while True:
            w=z
            for i,e in enumerate(E):
                if (U>>i)&1 and e&z:w|=e
            if w==z:return bool(w&P)
            z=w
    L=H=R=0
    for A in sub(M):
        if bd(A):continue
        B=A^M
        for x in sub(A):
            if bd(x)&~P not in [0,k0]:continue
            for z in sub(B):
                if bd(z)&~P:continue
                if bd(x)&~P:R+=1
                else:
                    L+=1
                    H+=hit(x|z)
    return L,H,R
if __name__=="__main__":
 for n,k in ((3,2),(4,2),(5,3)):
    es=[(1<<u)|(1<<v) for u in range(k,n) for v in range(u)]
    for m in range(2,9):
        num=0;best=0
        for E in combinations_with_replacement(es,m):
            p=counts(n,k,E)
            if p is None or not p[1]:continue
            l,h,r=p
            if h>best*r:best=h/r;arg=(E,p)
            num+=1
            if h*h>2*r*r:print('fixed-total failure',n,k,E,p,flush=True);raise SystemExit
        print(n,k,m,num,best,arg,flush=True)
