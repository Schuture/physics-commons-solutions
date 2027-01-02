"""Exact finite tests of the conditioned group, marked marginals, harmonic
projector, overlap and inverse determinant in section 31. No random draws.
"""
from itertools import product,combinations,permutations
from math import prod,factorial as fac,comb
import sympy as s
from functools import lru_cache

@lru_cache(None)
def occ(m,k):
    if m==1:return [(k,)]
    return [(i,*r) for i in range(k+1) for r in occ(m-1,k-i)]

def fact(r):return prod(fac(j) for j in r)
def unit(m,i):return tuple(int(a==i) for a in range(m))
def add(p,q):return tuple(a+b for a,b in zip(p,q))
def sub(p,q):return tuple(a-b for a,b in zip(p,q))
def simp(x):return s.expand(x)
def matrix(m,k,F):
    return s.Matrix([[simp(F(r,t)) for t in occ(m,k)] for r in occ(m,k)])
def symaction(U,k):
    m=U.rows
    w=s.symbols('w:'+str(m))
    T=U.T*s.Matrix(w)
    polys={t:s.Poly(prod(z**v for z,v in zip(T,t)),*w) for t in occ(U.cols,k)}
    return s.Matrix([[simp(polys[t].coeff_monomial(r)*s.sqrt(s.Rational(fact(r),fact(t))))
                      for t in occ(U.cols,k)] for r in occ(m,k)])

def marginal(amp,m,n,k):
    def f(r,t):
        return sum(amp.get(add(r,y),0)*s.conjugate(amp.get(add(t,y),0))
                   *s.sqrt(s.Rational(fact(add(r,y))*fact(add(t,y)),fact(r)*fact(t)))/fact(y)
                   for y in occ(m,n-k))
    return matrix(m,k,f)

def group():
    d,b=4,2
    I=s.I
    U=(s.Matrix([[1,1,1,1],[1,I,-1,-I],[1,-1,1,-1],[1,-I,-1,I]])/2
        *s.diag(1,I,1,-1))
    assert U.H*U==s.eye(d)
    A=symaction(U,d)
    out=A[:,occ(d,d).index((1,)*d)]
    w=s.symbols('w:4')
    z=s.symbols('z:2')
    Y=s.symbols('Y:2')
    T=s.symbols('T:2')
    raw=prod(w[i]+sum((z[j]-1)*U[j,i]*Y[j] for j in range(b)) for i in range(d))
    F=[sum(s.conjugate(U[j,i])*w[i] for i in range(d)) for j in range(b)]
    # Auxiliary contraction, with independent powers for each collective form.
    poly=s.Poly(raw,*Y)
    kernel=sum(coef*prod(F[i]**r[i] for i in range(b)) for r,coef in poly.terms())
    symbolic=s.Poly(kernel,*z,*w)
    counters=[0,0,0,0]
    for x in (r for k in range(d+1) for r in occ(b,k)):
        lamp=s.Matrix([symbolic.coeff_monomial(x+r)*s.sqrt(fact(r)) for r in occ(d,d)])
        direct=s.Matrix([v if t[:b]==x else 0 for t,v in zip(occ(d,d),out)])
        assert (A.H*direct-lamp).applyfunc(simp).is_zero_matrix
        counters[0]+=1
        p=simp(lamp.dot(lamp,hermitian=True))
        if not p:continue
        counters[1]+=1
        inp=dict(zip(occ(d,d),lamp))
        rem={r[b:]:v for r,v in zip(occ(d,d),direct) if v}
        N=d-sum(x)
        @lru_cache(None)
        def mark(r,t):
            val=0
            for y,amp in inp.items():
                if not amp:continue
                h=add(sub(y,r),t)
                if not inp.get(h,0):continue
                c=prod(s.sqrt(comb(a,k)*comb(l,j))-(k==j==1)*1
                       for a,l,k,j in zip(y,h,r,t))
                val+=amp*s.conjugate(inp[h])*c
            return simp(val)
        def rebuild(r,t):
            indices=[j for j in range(d) if r[j]==t[j]==1]
            ans=0
            for bits in product([0,1],repeat=len(indices)):
                indices1={i for i,c in zip(indices,bits) if c}
                y=tuple(int(i in indices1) for i in range(d))
                ans+=mark(sub(r,y),sub(t,y))
            return ans
        for k in range(1,3):
            mat=marginal(inp,d,d,k)
            assert (matrix(d,k,rebuild)-mat).applyfunc(simp).is_zero_matrix
            counters[2]+=mat.rows**2
            if N<k:continue
            R=symaction(U[b:,:],k)
            assert (R*mat*R.H-marginal(rem,d-b,N,k)).applyfunc(simp).is_zero_matrix
            counters[3]+=(k+1)**2
    print('group projections, nonzero, marked and compressed entries',*counters)

def lower(m,k):
    # Matrix for D on flattened row-major operators.
    return sum((s.kronecker_product(A,A) for a in range(m) if
        (A:=s.Matrix([[s.sqrt(y[a]) if add(x,unit(m,a))==y else 0
                for y in occ(m,k)] for x in occ(m,k-1)])) is not None),
               s.zeros(len(occ(m,k-1))**2,len(occ(m,k))**2))
def harmonic(m,k):
    N=len(occ(m,k))**2
    T=s.eye(N)
    P=s.eye(N)
    for j in range(1,k+1):
        T=lower(m,k-j+1)*T
        P+=s.Rational((-1)**j,fac(j)*fac(m+2*k-2)//fac(m+2*k-2-j))*(T.T*T)
    assert lower(m,k)*P==s.zeros(len(occ(m,k-1))**2,N)
    assert P*P==P and P.trace()==N-len(occ(m,k-1))**2
    return P
def determinant():
    # Test the full coefficient formula on arbitrary (nonsymmetric) input matrices.
    w,t=s.symbols('w t')
    m=3
    I=s.eye(m)
    B0=[s.Matrix([[2,0,1],[-1,3,0],[0,1,1]]),s.Matrix([[0,1,2],[1,1,2],[4,0,1]]),
        s.Matrix([[1,2,3],[2,2,1],[0,2,-1]])]
    S0=[s.diag(1,0,2),s.diag(0,3,1),s.diag(-1,2,4)]
    for k in range(1,4):
        def polar(L):
            return sum(((-1)**(k-sum(bits))*symaction(sum((j*H for j,H in zip(bits,L)),s.zeros(m)),k)
                        for bits in product([0,1],repeat=k)),s.zeros(len(occ(m,k))))
        P=harmonic(m,k)
        A=polar(B0); O=polar(S0); n=A.rows
        ideal=s.expand((O*(P*A.reshape(n*n,1)).reshape(n,n)).trace())
        z=s.symbols('z:'+str(k))
        x=s.symbols('x:'+str(k))
        B=sum((r*G for r,G in zip(z,B0)),s.zeros(m))
        S=sum((r*G for r,G in zip(x,S0)),s.zeros(m))
        # Algebra of square-zero variables indexed by bit masks.
        Q=s.Poly(1-(I-w*B-S*B-t*S*(I-w*B)).det(),*z,*x,w,t)
        terms=[(sum(a<<i for i,a in enumerate(e[:-2])),e[-2],e[-1],v)
               for e,v in Q.terms() if max(e[:-2])==1]
        full=(1<<(2*k))-1
        @lru_cache(None)
        def inv(mask,a,b):
            if mask==0:return int(a==b==0)
            return sum(v*inv(mask^c,a-u,b-j) for c,u,j,v in terms if (mask&c)==c and a>=u and b>=j)
        detval=sum((-1)**j*inv(full,j,j)*s.Rational(fac(j)*fac(m+2*k-2-j),fac(m+2*k-2)) for j in range(k+1))
        assert detval==ideal
        print('harmonic determinant',m,k,ideal)

def haar():
    # Haar U(2). For a matrix unit input and diagonal measurement the phases
    # have modulus one and the squared rotation parameter is uniform.
    r,q=s.symbols('r q',real=True)
    for k in range(1,4):
        P=harmonic(2,k)
        W=symaction(s.Matrix([[r,q],[-q,r]]),k)
        n=k+1
        total=0
        for i,j in product(range(n),repeat=2):
            A=P[:,i*n+j].reshape(n,n)
            val=s.Poly((W*A*W.T)[0,0]**2,r,q)
            assert all(not(a%2 or b%2) for (a,b),z in val.terms())
            avg=sum(z*s.Rational(fac(a//2)*fac(b//2),fac((a+b)//2+1)) for (a,b),z in val.terms())
            assert avg==P[0,0]*P[i*n+j,i*n+j]/P.trace()
            total+=1
        print('Haar two-mode matrix units',k,total)
if __name__=='__main__':
    group()
    determinant()
    haar()
