"""Optional reduction of the size of the mixed spinning block tables.
Keep the low Taylor coefficients of the squared dimension difference at
a common rational point. Bound every remaining *coefficient* for each
power of D before using the table. No precomputed special functions.
"""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from radial import levels,require,indices
from separable import triangular,combo,series,mom
from compact import packed,reduced_jets,mixed_digits
from positive import UNIT
from reduce import inner_change

CENTER=F(75,94)
RADIUS=F(1,256)
ORDER=12

@lru_cache(None)
def matrix(K,n):
    a,b=CENTER.numerator,CENTER.denominator
    den=RADIUS.denominator
    require(a>0 and RADIUS==F(1,den),'focus parameters')
    W=[[comb(q,r)*a**(q-r)*b**(K-q+r) if q>=r else 0 for q in range(K+1)]
       for r in range(K+1)]
    # Sum W[r,q] w^r for omitted r, at the upper endpoint, scaled by den^K.
    H=[sum(W[r][q]*den**(K-r) for r in range(n+1,K+1)) for q in range(K+1)]
    return W[:n+1],H,den**K,b**K


def centered(T,K,n):
    """Return shifted low polynomials, tails in absolute value, common scale."""
    W,H,p,s=matrix(K,n)
    low,err={},{}
    for m,row in T.items():
        A=low[m]={}
        B=err[m]={}
        for j,v in row.items():
            require(len(v)==m+1 and m<=K,'series order')
            A[j]=packed([r[:m+1] for r in W[:m+1]],v)
            if m>n:
                B[j]=[sum(h*abs(u) for h,u in zip(H,col)) for col in zip(*v)]
    return low,err,p,s


def radii(L,ell,K,E):
    """Bound 4^J e^2 2^s times the jets made from the nonnegative
    coefficient error E, multiplied by 64^K. E includes the z radius scale.
    Size is per power of D, common to both spin signs and all jet indices.
    """
    J=ell+K
    e,G=triangular(L)
    s=(L+1)//2
    v=max(sum(map(abs,r)) for r in G)
    u=sum(sum(x) for row in E.values() for x in row.values())
    cap=u*64**K*4**J*max(K+1,J)**L*2**(1+s+L)*v*v
    width=max(1,(cap.bit_length()+7)//8)
    shift=8*width
    def encode(a):
        return int.from_bytes(b''.join(x.to_bytes(width,'little') for x in a),'little')
    M={(a,k):0 for k in range(0,L+1,2) for a in range(L+1-k)}
    require(2*(128**2)>(3*64-11)**2,'rho upper bound')
    for m,row in E.items():
        if not row:continue
        t={j:encode(w) for j,w in row.items()}
        for k in range(0,L+1,2):
            h=sum((mom(j,k)<<(2*(J-j)))*w for j,w in t.items())
            h*=11**m*64**(K-m)
            for a in range(L-k+1):
                M[a,k]+=h<<(a%2)
                if a<L-k:h=(h<<shift)+h*m
    H={}
    for i,j in indices(L):
        d=i+j
        w=sum(abs(combo(i,j,k))*M[d-k,k] for k in range(0,d+1,2))
        H[i,j]=H[j,i]=w<<(s-(d+1)//2)
    result=inner_change(L,[list(map(abs,r)) for r in G],H,indices(L))
    P=L+len(next(v for row in E.values() for v in row.values()))
    def unpack(x):
        word=x.to_bytes(width*P,'little')
        return [int.from_bytes(word[i:i+width],'little') for i in range(0,len(word),width)]
    return [max(x) for x in zip(*map(unpack,result))]


def shortened(L,K,ell,n):
    require(0<=n<K and ell>0,'mixed shortening')
    C,fac,T=levels(ell,K,True)
    A,B,p,s=centered(T,K,n)
    err=radii(L,ell,K,B)
    # The positive common denominator factor s is retained in all columns.
    scale,f,blocks=series(L,ell,K,True,C*s,fac,A,n+1)
    W=[x+y for x,y in zip(*blocks)]
    X,Y,k,r=reduced_jets(W,digits=mixed_digits(L,ell))
    q=64**K*p
    require(len(err)==L+len(fac)+1 and len(r)==len(err)*(n+1),'error length')
    # Error independent of w on the allowed interval. Add it to w^0.
    e=list(r)
    for i,v in enumerate(err):
        e[i]+=(v*UNIT+q-1)//q
    return fac,(X,Y,k,tuple(e)),n

def focused(L,K,ell):
    return L>=31 and ell>0 and K>=ORDER+4

def zcontrols(L,K,ell,x,y,d):
    from paired import local_controls
    if not focused(L,K,ell):
        return local_controls(K,x,y,d)
    require(CENTER<=x<=y<=CENTER+RADIUS,'outside Taylor bound')
    return local_controls(ORDER,x-CENTER,y-CENTER,d)
