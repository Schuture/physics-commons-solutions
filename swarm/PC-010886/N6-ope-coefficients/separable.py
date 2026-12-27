"""Obtain both mixed block jet matrices using direct Fourier moments and
two triangular transforms. All polynomial evaluations are packed in integers.
"""
from radial import require,levels,rpow,indices
from functools import lru_cache
from math import comb,lcm
from fractions import Fraction as F

@lru_cache(None)
def triangular(L):
    f=[F(0)]
    g=[[F(1)]]
    for m in range(1,L+1):
        f.append(F(comb(2*m-2,m-1),4**(m-1))-f[-1])
        g.append([F(0)]+[sum(f[k]*g[m-k][p-1] for k in range(1,m-p+2))/m
                         for p in range(1,m+1)])
    e=lcm(*(x.denominator for row in g for x in row))
    return e,[[int(x*e) for x in row] for row in g]

@lru_cache(None)
def mom(j,k):
    return sum(comb(2*i,i)*comb(2*j-2*i,j-i)*(j-2*i)**k for i in range(j+1))

@lru_cache(None)
def combo(i,j,k):
    return sum(comb(i,k-t)*comb(j,t)*(-1)**t for t in range(max(0,k-i),min(k,j)+1))

def change(L,G,Z,s):
    # Jet before the two triangular substitutions.
    H={}
    for i,j in indices(L):
        d=i+j
        w=sum(combo(i,j,k)*Z[d-k,k] for k in range(0,d+1,2))
        H[i,j]=H[j,i]=w<<(s-(d+1)//2)
    from reduce import inner_change
    return inner_change(L,G,H,indices(L))

@lru_cache(1)
def both(L,ell,K,mix=True):
    C,fac,T=levels(ell,K,mix)
    return series(L,ell,K,mix,C,fac,T,K+1 if mix else 1)

def series(L,ell,K,mix,C,fac,T,Q):
    e,G=triangular(L)
    require(C>0 and 1<=Q<=K+1 and all(0<=m<=K and 0<=j<=ell+m and
            1<=len(w)<=Q and all(len(v)==len(fac)+1 for v in w)
            for m,row in T.items() for j,w in row.items()), 'packed jet bounds')
    # A D-polynomial at each z-power has P slots. No carries are
    # assumed for intermediate values. The final signed digit bound
    # follows from the total l1 norm estimate below.
    P=L+len(fac)+1
    J=ell+K
    s=(L+1)//2
    # Bound on each final coefficient, from l1 norms.
    t=sum(abs(v) for row in T.values() for q in row.values() for w in q for v in w)
    a=max(sum(map(abs,r)) for r in G)
    b=t*2*6**K*4**J*max(K+1,J)**L*2**(s+L)*a*a
    d=(b.bit_length()+8)//8
    shift=8*d
    offset=1<<(shift-1)
    digit=offset.to_bytes(d,'little')
    pad=digit*L
    bias=[int.from_bytes(digit*(P*q),'little') for q in range(Q+1)]
    def encode(H):
        packed=b''.join(b''.join((v+offset).to_bytes(d,'little') for v in w)+pad for w in H)
        require(len(packed)==len(H)*P*d,'encoding length')
        return int.from_bytes(packed,'little')-bias[len(H)]
    def read(x):
        v=(x+bias[-1]).to_bytes(d*P*Q,'little')
        return [int.from_bytes(v[i:i+d],'little')-offset for i in range(0,len(v),d)]
    R=[{(a,k):0 for k in range(0,L+1,2) for a in range(L+1-k)} for _ in range(4 if mix else 2)]
    for m,row in T.items():
        v0,v1=rpow(m)
        parity=(ell+m)%2 if mix else 0
        X,Y=R[2*parity:2*parity+2]
        t={j:encode(w) for j,w in row.items()}
        for k in range(0,L+1,2):
            h=sum((mom(j,k)<<(2*(J-j)))*w for j,w in t.items())
            for a in range(L-k+1):
                u0,u1=(2*v1,v0) if a%2 else (v0,v1)
                X[a,k]+=h*u0
                Y[a,k]+=h*u1
                if a<L-k:h=(h<<shift)+h*m
    out=[]
    for Z in R:
        out.append(change(L,G,Z,s))
        Z.clear()
    if mix:
        data=[[[read(a+sg*b) for a,b in zip(x,y)] for x,y in zip(out[:2],out[2:])] for sg in (1,-1)]
    else:
        data=[[[read(a) for a in x] for x in out]]
    return C*e**2*4**J*2**s,fac,data

