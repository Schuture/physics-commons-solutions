"""A finite-memory version of the level recurrence (same rational functions)."""
from functools import lru_cache
from fractions import Fraction as F
from math import lcm,gcd
from radial import (scale_add,times_eta,kernel,factors,spins,require,divide_primitive,times_linear)


@lru_cache(None)
def multiplier(mix):
    # Q=(1-r^2)(1+2 eta r+r^2)(1-2 eta r+r^2)^(1+int(mix))
    v={(0,0):1}
    for f in (((0,0,1),(2,0,-1)),((0,0,1),(1,1,2),(2,0,1)),
              *([((0,0,1),(1,1,-2),(2,0,1))]*(1+int(mix)))):
        w={}
        for m,i,c in f:
            for (n,j),u in v.items():
                k=(m+n,i+j)
                w[k]=w.get(k,0)+c*u
        v={k:a for k,a in w.items() if a}
    return v


@lru_cache(None)
def apply_Q(j,k,mix):
    u=multiplier(mix)
    require(all(t<=3 and a<=(8 if mix else 6) for a,t in u),'clearing polynomial')
    out={}
    p={j:F(1)}
    for t in range(4):
        if (k,t) in u:scale_add(out,u[k,t],p)
        if t<3:p=times_eta(p)
    return out


@lru_cache(None)
def transition(j,k,mix):
    # Angular expansions of Q_k P_j and (Q times the radial forcing)_k.
    p=apply_Q(j,k,mix)
    a,b,c={},{},{}
    for t in range(1,k+1):
        for h,A,B,C in kernel(j,t,mix):
            v=apply_Q(h,k-t,mix)
            for coeff,poly in ((A,a),(B,b),(C,c)):
                if coeff:scale_add(poly,coeff,v)
    return [(h,*[v.get(h,F(0)) for v in (p,a,b,c)])
        for h in sorted(p.keys()|a.keys()|b.keys()|c.keys())
        if any(v.get(h,0) for v in (p,a,b,c))]


def combine(entries,tab,S,scale,mat):
    for m,j,h,a,b,c in entries:
        f=S//scale[m]
        require(all(f%u.denominator==0 for u in (a,b,c)),'kernel scaling')
        A,B,Z=int(a*f),int(b*f),int(c*f)
        for q,p in enumerate(tab[m][j]):
            w=mat[h][q]
            if A:
                for i,v in enumerate(p):w[i+1]+=v*A
            if B:
                for i,v in enumerate(p):w[i]+=v*B
            if Z:
                w=mat[h][q+1]
                for i,v in enumerate(p):w[i]+=v*Z


def packed_sum(entries,tab,S,scale,mat):
    """Integer polynomial evaluations for sums of a linear polynomial times B."""
    norm={}
    M=0
    ops=[]
    for m,j,h,a,b,c in entries:
        f=S//scale[m]
        require(all(f%u.denominator==0 for u in (a,b,c)),'kernel scaling')
        A,B,Z=int(a*f),int(b*f),int(c*f)
        ops.append((m,j,h,A,B,Z))
        if (m,j) not in norm:
            norm[m,j]=max(max(map(abs,p)) for p in tab[m][j])
        M+=norm[m,j]*(abs(A)+abs(B)+abs(Z))
    M=max([M]+list(norm.values()))
    # Every input and output coefficient lies in [-M,M].
    d=(M.bit_length()+8)//8
    s=8*d
    row=next(iter(mat.values()))
    P,Q=len(row[0]),len(row)
    R=1<<(s-1)
    pad=R.to_bytes(d,'little')
    bias=[int.from_bytes(pad*(q*P),'little') for q in range(Q+1)]
    def pack(rows):
        w=b''.join(b''.join((R+v).to_bytes(d,'little') for v in p)+pad for p in rows)
        require(len(w)==len(rows)*P*d,'level packing')
        return int.from_bytes(w,'little')-bias[len(rows)]
    prev={key:pack(tab[key[0]][key[1]]) for key in norm}
    out=dict.fromkeys(mat,0)
    for m,j,h,A,B,Z in ops:
        u=prev[m,j]
        if A:out[h]+=(A*u)<<s
        if B:out[h]+=B*u
        if Z:out[h]+=(Z*u)<<(s*P)
    for h,w in out.items():
        z=(w+bias[Q]).to_bytes(P*Q*d,'little')
        flat=[int.from_bytes(z[i:i+d],'little')-R for i in range(0,len(z),d)]
        mat[h]=[flat[i:i+P] for i in range(0,len(flat),P)]


def shorter(ell,K,mix,pack=True):
    fac=[c for n in range(1,K+1) for c in factors(ell,n,mix)]
    W=[1]
    for c in fac:W=times_linear(W,c,2)
    d=len(fac)
    tab={0:{ell:[W]}}
    scale={0:1}
    step=1 if mix else 2
    r=8 if mix else 6
    for n in range(step,K+1,step):
        Q=n+1 if mix else 1
        mat={j:[[0]*(d+2) for _ in range(Q)] for j in spins(ell,n)}
        entries=[]
        S=1
        for m in range(max(0,n-r),n,step):
            for j in tab[m]:
                w=m*(m-3)+(j-ell)*(j+ell+1)
                for h,u,a,b,c in transition(j,n-m,mix):
                    if h not in mat:continue
                    A=a-2*m*u
                    B=b+m*a-w*u
                    if A or B or c:
                        S=lcm(S,scale[m]*lcm(A.denominator,B.denominator,c.denominator))
                        entries.append((m,j,h,A,B,c))
        (packed_sum if pack else combine)(entries,tab,S,scale,mat)
        for h,rows in mat.items():
            a,b=2*n,n*(n-3)+(h-ell)*(h+ell+1)
            g=gcd(a,b)
            for q,w in enumerate(rows):
                v=divide_primitive(w,a//g,b//g)
                rows[q]=[x*(2*n//g) for x in v]
        S*=2*n
        G=gcd(S,*(x for w in mat.values() for v in w for x in v))
        if G>1:
            for w in mat.values():
                for q,v in enumerate(w):
                    w[q]=[x//G for x in v]
        tab[n]=mat
        scale[n]=S//G
    C=lcm(*scale.values())
    for m,row in tab.items():
        f=C//scale[m]
        for w in row.values():
            for q,p in enumerate(w):
                w[q]=[x*f for x in p]
    return C,fac,tab
