#!/usr/bin/env python3
"""Independent Shapovalov-matrix calculation of low radial levels.

This test uses special conformal transformations on a pair of scalar
insertions. Only the final comparison uses radial.levels. Arithmetic in
the test is exact. See the discussion in section 7 of NOTES.md.
"""
from functools import lru_cache
from math import factorial, prod
from itertools import product
from flint import fmpq as Q, fmpq_mat as Mat
from radial import require, levels

ZERO=(0,0,0)
one={ZERO:Q(1)}
XYZ=tuple(range(3))


def delta(a,i,k=1):
    return tuple(v+(k if j==i else 0) for j,v in enumerate(a))


def add(*args):
    """Linear combination of sparse polynomials."""
    ans={}
    for coeff,p in args:
        if not coeff:continue
        for mon,z in p.items():
            ans[mon]=ans.get(mon,0)+coeff*z
    return {k:v for k,v in ans.items() if v}


def mul(f,g,N):
    ans={}
    for a,x in f.items():
        for b,y in g.items():
            if sum(a)+sum(b)<=N:
                z=tuple(i+j for i,j in zip(a,b))
                ans[z]=ans.get(z,0)+x*y
    return {k:v for k,v in ans.items() if v}


def power(f,k,N):
    """(1+f)^k through total degree N."""
    require(ZERO not in f)
    terms=[(1,one)]
    z=one
    for m in range(1,N+1):
        z=mul(z,f,N)
        terms.append((terms[-1][0]*(k-m+1)/m,z))
    return add(*terms)


def mass(a):
    return prod(factorial(k) for k in a)


@lru_cache(None)
def mons(n):
    return tuple((i,j,n-i-j) for i in range(n+1) for j in range(n-i+1))


def harmonic(a):
    """Harmonic extension from the first two powers of y_3."""
    l=sum(a)
    require(a[2]<=1)
    H={a:Q(1)}
    for k in range(a[2],l-1,2):
        for b in mons(l):
            if b[2]!=k or not H.get(b):continue
            for i in (0,1):
                if b[i]<2:continue
                v=delta(delta(b,i,-2),2,2)
                H[v]=H.get(v,0)-H[b]*Q(b[i]*(b[i]-1),(k+1)*(k+2))
    for b in mons(l-2) if l>=2 else ():
        require(not sum((b[i]+1)*(b[i]+2)*H.get(delta(b,i,2),0) for i in XYZ))
    return H


def rotation(H,i,j):
    """(y_i partial_j - y_j partial_i) H."""
    out={}
    for a,v in H.items():
        for h,k,sign in ((i,j,1),(j,i,-1)):
            if a[k]:
                z=delta(delta(a,h),k,-1)
                out[z]=out.get(z,0)+sign*v*a[k]
    return {k:v for k,v in out.items() if v}


@lru_cache(None)
def spin(l):
    leading=[a for a in mons(l) if a[2]<2]
    H=[harmonic(a) for a in leading]
    require(len(H)==2*l+1)
    M={}
    for i,j in product(XYZ,repeat=2):
        cols=[rotation(h,i,j) for h in H]
        M[i,j]=Mat([[h.get(a,0) for h in cols] for a in leading])
        for k,col in enumerate(cols):
            require(col==add(*[(M[i,j][a,k],h) for a,h in enumerate(H)]))
    G=Mat([[sum(u*J.get(a,0)*mass(a) for a,u in I.items())/factorial(l) for J in H] for I in H])
    for m in M.values():require(G*m+m.transpose()*G==Mat(len(H),len(H)))
    return H,M,G


def lower(level,D,l,i):
    """Matrix of K_i on degree-level formal translation descendants."""
    H,M,_=spin(l)
    A=mons(level)
    C={b:k for k,b in enumerate(mons(level-1))}
    size=len(H)
    T=Mat(size*len(C),size*len(A))
    for col,a in enumerate(A):
        def term(b,v,S=None):
            r=size*C[b]
            p=size*col
            for k in range(size):
                if S is None:
                    T[r+k,p+k]+=v
                else:
                    for h in range(size):T[r+h,p+k]+=v*S[h,k]
        if a[i]:term(delta(a,i,-1),2*a[i]*(D+level-1))
        for j in XYZ:
            if a[j]>=2:term(delta(delta(a,j,-2),i),-a[j]*(a[j]-1))
            if a[j] and i!=j:term(delta(a,j,-1),-2*a[j],M[i,j])
    return T


def forms(D,l,N):
    H,M,G=spin(l)
    yield G
    m=len(H)
    for n in range(1,N+1):
        # P_i is adjoint to K_i. All ways of removing a P_i must agree.
        blocks=[(G*lower(n,D,l,i)).tolist() for i in XYZ]
        C={b:k for k,b in enumerate(mons(n-1))}
        out=[]
        for a in mons(n):
            candidates=[]
            for i in XYZ:
                if a[i]:
                    k=C[delta(a,i,-1)]*m
                    candidates.append(blocks[i][k:k+m])
            require(candidates and all(w==candidates[0] for w in candidates),'commuting translations')
            out+=candidates[0]
        G=Mat(out)
        require(G==G.transpose(),'symmetric Gram matrix')
        yield G


def pair(D,l,d,n,N):
    """Generating series for the pair matrix elements, divided by
    the leading radial power. d is second minus first external dimension.
    """
    H,_,_=spin(l)
    require(sum(x*x for x in n)==1)
    v2={delta(ZERO,i,2):Q(1) for i in XYZ}
    t={delta(ZERO,i):x for i,x in enumerate(n) if x}
    dx=add((1,v2),(2,t))
    dy=add((1,v2),(-2,t))
    common=mul(power(dx,-(D+l-d)/2,N),power(dy,-(D+l+d)/2,N),N)
    vec=[]
    for i in XYZ:
        vi={delta(ZERO,i):Q(1)}
        g=add((n[i],one),(n[i],v2),(-2,mul(t,vi,N)))
        seq=[one]
        for _ in range(l):seq.append(mul(g,seq[-1],N))
        vec.append(seq)
    raw={}
    for a in mons(l):
        val=common
        for i in XYZ:val=mul(val,vec[i][a[i]],N)
        raw[a]=val
    B=[add(*[(h,raw[a]) for a,h in p.items()]) for p in H]
    return [[mass(a)*h.get(a,0) for a in mons(level) for h in B] for level in range(N+1)]


def independent(G):
    """Indices of a nonsingular principal submatrix on the quotient."""
    R,r=G.rref()
    piv=[next(j for j in range(G.nrows()) if R[i,j]) for i in range(r)]
    require(len(set(piv))==r and r>0)
    W=Mat([[G[i,j] for j in piv] for i in piv])
    require(W.det()!=0)
    return piv,W


def solve(G,U,expect=True):
    piv,W=independent(G)
    V=Mat([U.tolist()[i] for i in piv])
    Y=W.solve(V)
    C=Mat([[G[i,j] for j in piv] for i in range(G.nrows())])
    require((C*Y==U)==expect,'null test')
    if not expect:return
    return V.transpose()*Y,len(piv)


def legendre(x,k):
    a,b=Q(1),x
    for j in range(1,k+1):
        a,b=b,((2*j+1)*x*b-j*a)/(j+1)
    return a


def directions(m):
    v=[Q(k,m) for k in range(m)]
    return [(2*x/(1+x*x),Q(0),(1-x*x)/(1+x*x)) for x in v]


def test(D,l,d,N):
    angles=directions(l+N+1)
    A=[pair(D,l,d,n,N) for n in angles]
    B=[pair(D,l,-d,n,N) for n in angles]
    flipped=[pair(D,l,d,tuple(-x for x in n),N) for n in angles]
    base=l+1 if l else Q(1,2)
    den,coeff=levels(l,base,N)
    x=D-base
    pos=1 if not x else 0
    def value(p):return p(x) if not pos else p[1]
    z=value(den)
    require(z>0)
    ranks=[]
    for level,G in enumerate(forms(D,l,N)):
        for i in range(len(A)):
            require(flipped[i][level]==[(-1)**(level+l)*c for c in A[i][level]],'state spin')
            require(flipped[i][level]==[(-1)**l*c for c in B[i][level]],'external reversal')
        U=Mat([h[level] for h in A]).transpose()
        C,rank=solve(G,U)
        ranks.append(rank)
        if not level:
            norm=C[0,0]
            require(norm>0 and norm==Q(2**l*factorial(l)**2,factorial(2*l)))
        terms={}
        for j,arr in coeff[level].items():
            if pos:require(sum(p[0]*d**(2*i) for i,p in enumerate(arr))==0)
            terms[j]=sum(value(p)*d**(2*i) for i,p in enumerate(arr))/z
            require(terms[j]>=0,'negative partial wave')
        for i,n in enumerate(angles):
            for k,w in enumerate(angles):
                t=sum(a*b for a,b in zip(n,w))
                y=sum(v*legendre(t,j) for j,v in terms.items())
                require(C[i,k]==norm*y,'overlap',D,l,d,level,i,k,C[i,k]/norm,y)
    print('PASS Delta',D,'spin',l,'difference',d,'levels through',N,
          'pairs of directions',len(A)**2,'ranks',ranks,flush=True)


def forbidden(D,l,d,n):
    G=list(forms(D,l,n))[-1]
    A=Mat([pair(D,l,d,dir,n)[n] for dir in directions(l+2)]).transpose()
    solve(G,A,expect=False)
    print('PASS absent coupling',D,l,d,'at level',n,flush=True)


if __name__=='__main__':
    for z in [(Q(13,17),0,Q(4,5),6),(Q(4),0,Q(0),5),(Q(7,3),1,Q(-7,9),5),
              (Q(319,100),2,Q(13,14),4),(Q(11,2),3,Q(0),4),(Q(7),4,Q(9,10),3),
              (Q(1,2),0,Q(1,2),6),(Q(2),1,Q(0),5),(Q(3),2,Q(0),5)]:
        test(*z)
    for z in [(Q(1,2),0,Q(0),2),(Q(1,2),0,Q(2,3),2),
              (Q(2),1,Q(3,5),1),(Q(3),2,Q(13,14),1)]:
        forbidden(*z)
    print('GRAM AUDIT PASSED')
