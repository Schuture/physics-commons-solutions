#!/usr/bin/env python3
"""Exact complex contraction and directed finite-precision experiments.

The reference uses Gaussian rational coefficients and solves a DP Gram
system in a basis of the subspace. The determinant route stores sparse
matrix entries with Gaussian integer numerators. In exact mode common
denominators are known for every matrix power and for the two scalar
series. In fixed-point mode all products and quotients use rounding to
nearest. The displayed errors are coordinates on the complex plane.
"""
from math import factorial, lcm
from random import Random
from fractions import Fraction
from functools import lru_cache
from itertools import product
from time import perf_counter
from sympy.polys.domains import QQ_I as K
from check_identities import occ, fact, shift
import argparse

ZERO=K(0)
ONE=K(1)
II=K(0,1)


def bar(x):
    return K(x.x,-x.y)


def fraction(x):
    return Fraction(int(x.numerator),int(x.denominator))


def coordinates(z):
    return fraction(z.x),fraction(z.y)


def absmax(z):
    return max(map(abs,coordinates(z)))


def trans(A):
    return list(map(list,zip(*A)))


def dot(A,B):
    return [[sum((x*y for x,y in zip(row,col)),ZERO)
             for col in trans(B)] for row in A]


def example(m,B,stress=False):
    rng=Random(1841+m+B+stress)
    # A non-real isometry with Gaussian dyadic entries.
    d=ONE/K(2) if m==4 else K(1,1)/K(4)
    assert m in (4,8) and B<=m
    E=[[II**((3*j+j//2)%4)*d*(-1)**((j&i).bit_count())
        for i in range(B)] for j in range(m)]
    Eb=[[bar(x) for x in row] for row in E]
    assert dot(trans(Eb),E)==[[K(int(i==j)) for j in range(B)] for i in range(B)]
    P=dot(E,trans(Eb))
    def draw():
        return K(rng.randrange(-3,4),rng.randrange(-3,4))/K(16)
    T=[[ZERO]*B for _ in range(B)]
    for i in range(B):
        for j in range(i+1):
            T[i][j]=T[j][i]=draw()
    S=dot(dot(E,T),trans(E))
    G=[[ZERO]*(2*m) for _ in range(2*m)]
    b=[draw()*(8 if stress else 1) for _ in range(2*m)]
    for i in range(m):
        G[i][i]=draw()*(64 if stress else 1)
        G[i+m][i+m]=draw()*(64 if stress else 1)
        G[i][i+m]=G[i+m][i]=draw()*(64 if stress else 1)
    U=[v+[ZERO]*B for v in E]+[[ZERO]*B+v for v in Eb]
    R=dot(dot(trans(U),G),U)
    t=[z[0] for z in dot(trans(U),[[x] for x in b])]
    return (P,S,G,b,B),(T,R,t)


def coeff(G,b):
    @lru_cache(None)
    def at(alpha):
        if sum(alpha)==0:
            return ONE
        i=next(i for i,x in enumerate(alpha) if x)
        a=shift(alpha,i,-1)
        val=b[i]*at(a)
        for j,n in enumerate(a):
            if n:
                val+=G[i][j]*at(shift(a,j,-1))
        return val/K(alpha[i])
    return at


def orthogonal(meas, B, i, j):
    """Subtract P(DP)^(-1)D, by an independent row solve."""
    if min(i,j)==0:
        return meas
    low=list(product(occ(B,i-1),occ(B,j-1)))
    pos={a:l for l,a in enumerate(low)}
    edges={}
    size=len(low)
    A=[[ZERO]*(size+1) for _ in low]
    for (x,y),v in meas.items():
        down=[]
        for a in range(B):
            if x[a]*y[a]:
                down.append((pos[shift(x,a,-1),shift(y,a,-1)],x[a]*y[a]))
        edges[x,y]=down
        for row,w in down:
            A[row][-1]+=w*v
            for col,_ in down:
                A[row][col]+=K(w)
    # DP is positive definite for the factorial inner product.
    for k in range(size):
        pivot=A[k][k]
        assert pivot
        A[k]=[v/pivot for v in A[k]]
        for q in range(size):
            if q!=k and A[q][k]:
                A[q]=[v-A[q][k]*u for v,u in zip(A[q],A[k])]
    out={key:v-sum((A[p][-1] for p,_ in edges[key]),ZERO)
         for key,v in meas.items()}
    norm=[ZERO]*size
    for key,v in out.items():
        for p,w in edges[key]:
            norm[p]+=w*v
    assert not any(norm)
    return out


def reference(data,r,s,degree):
    T,R,t=data
    B=len(T)
    inp=coeff(T,[ZERO]*B)
    meas=coeff(R,t)
    out={}
    for l in range(min(r,s)+1):
        i,j=r-l,s-l
        if i+j>degree:
            continue
        fp=orthogonal({(a,c):meas(a+c)
                       for a,c in product(occ(B,i),occ(B,j))},B,i,j)
        total=ZERO
        for (a,c),v in fp.items():
            for h in occ(B,l):
                high=tuple(x+y for x,y in zip(a,h))
                low=tuple(x+y for x,y in zip(c,h))
                total+=inp(high)*bar(inp(low))*v*fact(high)*fact(low)/K(fact(h))
        out[i,j]=total
    return out


def nearest(x,den):
    return (2*x+den)//(2*den)


class Arithmetic:
    def __init__(self,scale,fix):
        self.scale=scale
        self.fix=fix
        self.products=0
        self.max_bits=0
        self.raw_bits=0
        self.max_entries=0

    def measure(self,p):
        self.max_bits=max(self.max_bits,p[0].bit_length(),p[1].bit_length())
        return p

    def divide(self,v,d):
        return self.measure((nearest(v[0],d),nearest(v[1],d)))

    def prod(self,p,q):
        self.products+=1
        x,y=p
        u,v=q
        a,b,c,d=x*u,y*v,x*v,y*u
        z=(a-b,c+d)
        self.raw_bits=max(self.raw_bits,a.bit_length(),b.bit_length(),
                          c.bit_length(),d.bit_length(),z[0].bit_length(),z[1].bit_length())
        if self.fix:
            return self.divide(z,self.scale)
        return self.measure(z)

    def add(self,D,k,p,mul=1):
        x,y=D.get(k,(0,0))
        a,b=p[0]*mul,p[1]*mul
        self.raw_bits=max(self.raw_bits,a.bit_length(),b.bit_length())
        u=self.measure((x+a,y+b))
        if all(i==0 for i in u):
            D.pop(k,None)
        else:
            D[k]=u


def formal(data,r,s,d,fold=True,bits=None):
    P,S,G,b,B=data
    m=len(P)
    targets=[(r-l,s-l) for l in range(min(r,s)+1) if r+s-2*l<=d]
    i0,j0=targets[0]
    l0=min(i0,j0)
    lim=(i0,j0,i0,j0,l0,l0,s//2,r//2)
    if fold:
        lim=(2*i0,2*j0,l0,l0,(s+r)//2)
    R=2*i0+2*j0+(s+r)//2
    radix=[1]
    for n in lim:
        radix.append(radix[-1]*(2*n+1))
    def code(v):
        if fold:
            i,j,u,w,p,q,c,e=v
            v=(i+u,j+w,p,q,c+e)
        if any(x>y for x,y in zip(v,lim)):
            return None
        return sum(a*t for a,t in zip(v,radix))
    @lru_cache(None)
    def allowed(key):
        return all(key//p%(2*x+1)<=x for p,x in zip(radix,lim))
    fix=bits is not None
    scale=1<<(bits if fix else 12)
    alg=Arithmetic(scale,fix)
    def convert(c):
        q=coordinates(c*scale)
        assert all(a.denominator==1 for a in q)
        return alg.measure(tuple(a.numerator for a in q))
    V,H,vec={},{},{}
    # Store each monomial of each nonzero matrix entry.
    def put(mat,i,j,v,orders):
        key=code(tuple(orders.count(a) for a in range(8)))
        if key is None or not v:
            return
        value=convert(v)
        alg.add(mat,(i,j,key),value)
        if mat is not vec and i!=j:
            alg.add(mat,(j,i,key),value)
    for i in range(m):
        put(V,4*m+i,5*m+i,ONE,[])
        put(H,2*m+i,4*m+i,ONE,[2])
        for j in range(m):
            put(V,i,2*m+j,P[i][j],[])
            put(V,m+i,3*m+j,bar(P[i][j]),[])
            put(V,i,m+j,P[i][j],[4])
            put(V,2*m+i,3*m+j,bar(P[i][j]),[5])
            put(H,4*m+i,3*m+j,bar(S[i][j]),[6,3])
            if j<=i:
                put(H,4*m+i,4*m+j,bar(S[i][j]),[6])
                put(H,3*m+i,3*m+j,bar(S[i][j]),[6,3,3])
                put(H,5*m+i,5*m+j,S[i][j],[7])
    for i in range(2*m):
        put(vec,i,0,b[i],[i//m])
        for j in range(i+1):
            put(H,i,j,G[i][j],[i//m,j//m])
    vecT={(0,i,k):v for (i,_,k),v in vec.items()}
    def product_matrix(X,Y):
        rows={}
        for (i,j,k),val in Y.items():
            rows.setdefault(i,[]).append((j,k,val))
        out={}
        for (i,h,k),a in X.items():
            for j,t,c in rows.get(h,()):
                if allowed(k+t):
                    alg.add(out,(i,j,k+t),alg.prod(a,c))
        alg.max_entries=max(alg.max_entries,len(out))
        return out
    A=product_matrix(V,H)
    col=product_matrix(V,vec)
    Lcm=lcm(*range(1,R+1)) if R else 1
    # In exact mode A has denominator scale^2, col likewise.
    # Power P_k uses scale^(2k). Clear the log to a common denominator.
    Fden=scale if fix else 2*Lcm*scale**(2*R+1)
    unit=scale if fix else 1
    matrix={(i,i,0):(unit,0) for i in range(6*m)}
    F={}
    for l in range(1,R+1):
        linear=product_matrix(vecT,product_matrix(matrix,col))
        for (_,_,k),v in linear.items():
            if fix:
                alg.add(F,(0,0,k),alg.divide(v,2))
            else:
                alg.add(F,(0,0,k),v,Fden//(2*scale**(2*l+1)))
        matrix=product_matrix(matrix,A)
        trace={}
        for (i,j,k),v in matrix.items():
            if i==j:
                alg.add(trace,k,v)
        for k,v in trace.items():
            if fix:
                alg.add(F,(0,0,k),alg.divide(v,2*l))
            else:
                alg.add(F,(0,0,k),v,Fden//(2*l*scale**(2*l)))
    assert (0,0,0) not in F
    power={(0,0,0):(unit,0)}
    Zden=scale if fix else Fden**R*factorial(R)
    Z={(0,0,0):(Zden,0)}
    for l in range(1,R+1):
        power=product_matrix(power,F)
        if not power:
            break
        if fix:
            power={k:alg.divide(v,l) for k,v in power.items()}
        weight=1 if fix else Zden//(Fden**l*factorial(l))
        for key,v in power.items():
            alg.add(Z,key,v,weight)
    out={}
    for i,j in targets:
        val=ZERO
        w=ONE
        for l in range(min(i,j)+1):
            key=(0,0,code((i,j,i,j,l,l,s//2,r//2)))
            num=K(*Z.get(key,(0,0)))
            term=num*w
            if fix:
                term=K(*(nearest(t.numerator,t.denominator) for t in coordinates(term)))
            val+=term
            if l<min(i,j):
                w=-w*(l+1)/K(B+i+j-l-2)
        out[i,j]=val/K(Zden)
    return out,(alg.products,alg.max_entries,alg.max_bits,alg.raw_bits,Zden.bit_length())


def run(m,B,r,s,d,stress,powers):
    inputs,small=example(m,B,stress)
    start=perf_counter()
    ref=reference(small,r,s,d)
    ref_s=perf_counter()-start
    size=max(absmax(v) for v in ref.values())
    assert size
    for fold,bits in [(False,None),(True,None)]+[(True,p) for p in powers]:
        start=perf_counter()
        vals,stats=formal(inputs,r,s,d,fold,bits)
        seconds=perf_counter()-start
        err=max(absmax(v-ref[k]) for k,v in vals.items())
        assert vals.keys()==ref.keys()
        if bits is None:
            assert err==0,(ref,vals)
        elif bits>=128:
            assert err<Fraction(1,2**(m*m))
        print(m,B,r,s,d,int(stress),5 if fold else 8,bits or 'exact',*stats,
              f'{float(size):.4g}',f'{float(err):.4g}',int(err<Fraction(1,2**(m*m))),
              f'{ref_s:.4f}',f'{seconds:.4f}',sep=',',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    args=ap.parse_args()
    print('m,B,r,s,d,stress,markers,fractional_bits,products,max_sparse_entries,stored_numerator_bits,raw_bits,Z_denom_bits,reference_size,abs_error,below_target,ref_s,marker_s')
    tests=[(4,2,2,0,2,False),(4,2,0,4,4,False),(4,2,2,4,4,True)]
    if args.full:
        tests.extend([(4,3,4,4,6,False),(4,2,6,4,6,True),
                      (8,3,4,4,4,False),(8,3,6,4,6,True)])
    for t in tests:
        run(*t,powers=(16,32,64,128,256))

