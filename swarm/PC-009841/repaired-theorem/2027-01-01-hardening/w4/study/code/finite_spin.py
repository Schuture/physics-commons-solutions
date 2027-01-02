"""Independent exact finite checks in a two-color monomial basis.
No numerical linear algebra. Assertions include a two-output-row Haar integral
computed from uniform sphere moments, without Schur or Legendre inversion.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import prod,factorial as fac,comb
from functools import cache
from itertools import product
import sympy as s
assert __debug__

def up(x,n): return prod(x+j for j in range(n))
def dim(n,h): return comb(n+h-1,n) if n>=0 else 0
def fact(a): return prod(map(fac,a))
def plus(a,b): return tuple(i+j for i,j in zip(a,b))
def occ(n,h):
    if h==1:
        yield (n,)
    else:
        for i in range(n+1):
            for t in occ(n-i,h-1): yield (i,)+t
def flat(n,h,J):
    return F(dim(n+J,h)*dim(n-J,h)-dim(n+J+1,h)*dim(n-J-1,h),dim(n,h)**2)
def isp(n,h,J):
    if J%2: return 0
    N=n//2; K=F(h,2); l=J//2; d=N-l
    return F(fac(N)**2*comb(2*l,l)**2*up(K-F(1,2),d)*up(K+N,l),
             fac(J)*fac(d)*comb(2*J,J)*up(J+F(3,2),d)*up(K,N))
def normal(n,h): return 4**(n//2)*fac(n//2)*up(F(h,2),n//2)

def blocks(n,h):
    # Ordered monomial pairs in blocks of fixed combined spatial occupation.
    a=list(occ(n,h))
    blocks=defaultdict(list)
    for x in a:
        for y in a: blocks[plus(x,y)].append((x,y))
    for c,B in blocks.items():
        idx={x:r for r,(x,y) in enumerate(B)}
        A=s.zeros(len(B))
        for j,(x,y) in enumerate(B):
            for t,u in enumerate(y):
                if u==0: continue
                z=list(x)
                z[t]+=1
                for i,v in enumerate(z):
                    if v==0: continue
                    z[i]-=1
                    A[idx[tuple(z)],j]+=u*v
                    z[i]+=1
        I=s.eye(len(B))
        W=s.diag(*(fact(x)*fact(y) for x,y in B))
        assert W*A==A.T*W
        Y=[j*(j+1) for j in range(n+1)]
        # Each P_J via Lagrange interpolation directly on J_- J_+.
        P=[]
        for j,lam in enumerate(Y):
            R=I
            for k,mu in enumerate(Y):
                if k!=j:
                    R=(A*R-mu*R)/(lam-mu)
            assert A*R==lam*R and R.T*W==W*R
            P.append(R)
        assert sum(P,s.zeros(len(B)))==I
        yield B,W,P

def legendre(n,h):
    # A separate f_M by explicit positive occupation pairs and local transfers.
    a=[x for x in occ(n,h) if min(x)]
    w=s.Symbol('w')
    f=s.S.Zero
    for x,y in product(a,repeat=2):
        r=1
        for i,k in zip(x,y):
            r*=sum(comb(i,l)*comb(k,l)*w**l for l in range(min(i,k)+1))
        f+=r
    f=s.Poly(f,w)
    return sum(f.nth(l)*w**l*(1+w)**(n-l) for l in range(n+1))/len(a)**2

def projection(n,h):
    a=list(occ(n,h))
    p=s.Matrix([int(min(x)>0) for x in a])/comb(n-1,h-1)
    poly=[{k:x for k,x in zip(a,p)}]
    for j in range(n+1):
        # Full independent lift basis at fixed j. Hypergeometric denominator
        # does not affect its image.
        A=s.Matrix([[prod(comb(u,i) for u,i in zip(x,t)) for t in occ(j,h)] for x in a])
        v=A*(A.T*A).inv()*(A.T*p)
        poly.append(dict(zip(a,v)))
    assert poly[-1]==poly[0]
    return poly

@cache
def check_casimir(n,h):
    ph=[s.S.Zero]*(n+1)
    pi=ph.copy()
    poly=projection(n,h) if 1<h<=n else []
    u=[[s.S.Zero]*(n+1) for _ in poly]
    cross=[[s.S.Zero]*(n+1) for _ in poly]
    def coef(z):
        return 0 if any(i%2 for i in z) else fac(n//2)//fact(i//2 for i in z)
    count=0
    for B,W,P in blocks(n,h):
        count+=1
        v=s.Matrix([coef(x)*coef(y) for x,y in B])
        for j,Q in enumerate(P):
            ph[j]+=s.trace(Q)
            pi[j]+=(v.T*W*Q*v)[0]
            for i,weights in enumerate(poly):
                for l,(x,y) in enumerate(B):
                    u[i][j]+=weights[x]*weights[y]*Q[l,l]
                    cross[i][j]+=weights[x]*(poly[0][y]-weights[y])*Q[l,l]
    ph=[v/dim(n,h)**2 for v in ph]
    pi=[v/normal(n,h)**2 for v in pi]
    assert all(ph[j]==flat(n,h,j) and pi[j]==isp(n,h,j) for j in range(n+1))
    assert sum(ph)==sum(pi)==1
    if poly:
        assert all(x==0 for a in cross for x in a)
        assert u[1]==ph and u[-1]==u[0] and u[2]==ph
        w=s.Symbol('w')
        assert s.expand(legendre(n,h)-sum(q*s.legendre(j,1+2*w) for j,q in enumerate(u[0])))==0
        for j in range(n+1):
            Y=s.Matrix([[s.Integer(J*(J+1))**l for l in range(j+1)] for J in range(n+1)])
            p=s.diag(*ph)
            qp=p*Y*(Y.T*p*Y).inv()*(Y.T*s.Matrix(u[0]))
            assert list(qp)==u[j+1]
        assert sum((j*(j+1))**2*(u[0][j]-ph[j]) for j in range(n+1))==F(4*n*n*(h-1),h*(h+1))
    print("Casimir n h dim blocks projected",n,h,dim(n,h),count,max(len(poly)-1,0),flush=True)
    return pi,ph,u

@cache
def rowmoment(m,b,d,c):
    # E[u^(c-b) v^b conjugate(u^(c-d) v^d)] for first two rows.
    # Conditional on u, expand the v-moment permanent of I-u u*, by how
    # many Kronecker deltas at each site are retained. Residual matrix rank 1.
    t=sum(b); assert sum(d)==t
    val=F()
    for e in product(*(range(min(x,y)+1) for x,y in zip(b,d))):
        l=sum(e)
        num=(-1)**(t-l)*fac(t-l)*prod(comb(x,i)*comb(y,i)*fac(i)*fac(z-i) for x,y,z,i in zip(b,d,c,e))
        val+=F(num,up(m,sum(c)-l))
    return val/up(m-1,t)

def amp(n,k,r):
    # Coefficient of X^r Y^(n-r) in (sum_i (u_i X + v_i Y)^2)^(n/2)
    for alpha in occ(n//2,k):
        c=tuple(2*x for x in alpha)
        for b in occ(n-r,k):
            coeff=fac(n//2)//fact(alpha)*prod(comb(x,i) for x,i in zip(c,b))
            if coeff: yield c,b,coeff

@cache
def pairamp(n,k,r,t):
    res=defaultdict(lambda:defaultdict(int))
    for (u,b,x),(v,d,y) in product(amp(n,k,r),amp(n,k,t)):
        res[plus(u,v)][plus(b,d)]+=x*y
    return {c:dict(poly) for c,poly in res.items()}

def gram(m,A,B):
    return sum(a*r*rowmoment(m,b,d,c) for c,terms in A.items() if c in B
               for b,a in terms.items() for d,r in B[c].items())

def check_haar(n,m,k):
    pI=[isp(n,k,J) for J in range(n+1)]
    pm=[flat(n,m,J) for J in range(n+1)]
    _,ph,proj=check_casimir(n,2)
    Y=projection(n,2)
    D=dim(n,m); N0=normal(n,k)
    # Test every entry of the compressed twirl in the two-output-row space.
    second=s.zeros(n+1)
    entries=0
    for B,W,P in blocks(n,2):
        A=[pairamp(n,k,x[0],y[0]) for x,y in B]
        cov=s.Matrix([[gram(m,a,b) for b in A] for a in A])/N0**2
        direct=cov*W
        predicted=sum((P[j]*s.Rational(pI[j]/pm[j]) for j in range(n+1)),s.zeros(len(B)))/D**2
        assert direct==predicted
        entries+=len(B)**2
        for i,(x,y) in enumerate(B):
            second[x[0],y[0]]=direct[i,i]*D**2
    def vector(w):
        return s.Matrix([w[x,n-x] for x in range(n+1)])
    M,T=map(vector,Y[:2])
    assert (M.T*second*T)[0]==(T.T*second*T)[0]
    variances=[]
    for j in range(n+1):
        delta=M-vector(Y[j+1])
        var=(delta.T*second*delta)[0]
        assert var==sum(pI[J]*(proj[0][J]-proj[j+1][J])/pm[J] for J in range(n+1))
        assert var>=0
        variances.append(var)
    assert variances==sorted(variances,reverse=True)
    print("Haar n m k entries var0 var2",n,m,k,entries,variances[0],variances[2],flush=True)
    rowmoment.cache_clear()
    pairamp.cache_clear()

if __name__=='__main__':
    for n in (2,4,6,8):
        for h in range(1,{2:6,4:4,6:3,8:2}[n]+1):
            check_casimir(n,h)
    for n in (2,4,6,8):
        for m in range(2,{2:5,4:4,6:3,8:3}[n]+1):
            for k in range(1,min(m,2 if n==8 else m)+1):
                check_haar(n,m,k)
    print("All exact equalities passed.")
