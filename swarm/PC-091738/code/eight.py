"""Exact small-x test including motion of the vacancy off the private dimer.
Requires python-flint.  All matrix entries and series operations are rational.
Run with assertions enabled.  See the proof accompanying this certificate.
"""
from flint import fmpq as Q, fmpq_mat as Mat
from itertools import product, combinations
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")


# Tuple arithmetic for truncated scalar Taylor series.
order=11
def v(c,k=0):
    return tuple(Q(c) if j==k else Q(0) for j in range(order+1))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(r,a):
    return tuple(r*x for x in a)


def sub(a,b):
    return add(a,scale(-1,b))


@lru_cache(maxsize=None)
def mul(a,b):
    return tuple(sum(a[j]*b[k-j] for j in range(k+1)) for k in range(order+1))


def inv(a):
    b=[]
    for k in range(order+1):
        b.append(((k==0)-sum(a[j]*b[k-j] for j in range(1,k+1)))/a[0])
    assert mul(a,tuple(b))==v(1)
    return tuple(b)


def root(a):
    assert a[0]==1
    b=[Q(1)]
    for k in range(1,order+1):
        b.append((a[k]-sum(b[j]*b[k-j] for j in range(1,k)))/2)
    b=tuple(b)
    assert mul(b,b)==a
    return b


def weights():
    # The potential from b,c,d,e is computed by eliminating e, then b and d.
    # Site order f0,f1,mate,a,b,c,d,e.  Edges to the tree from b,d have hop x.
    one,x=v(1),v(1,1)
    bc=v(Q(3,4),3)
    diag_c=sub(sub(one,mul(bc,bc)),v(Q(4,3),2))
    source_c=mul(x,add(bc,scale(Q(4,3),x)))
    zeta=sub(v(Q(-7,3),2),mul(mul(source_c,source_c),inv(diag_c)))
    H0=inv(add(one,v(1,5)))
    H1=mul(add(one,zeta),inv(add(one,x)))
    return {(0,1):root(H0), (1,2):mul(v(1,3),root(mul(H0,inv(add(one,x))))),
            (2,3):root(H1), (3,4):x, (4,5):bc, (5,6):x, (3,6):x, (6,7):v(Q(1,2))}


def hops(bits,links):
    for (i,j),a in links.items():
        for spin in range(2):
            p,q=2*i+spin,2*j+spin
            if (bits>>p&1)==(bits>>q&1):
                continue
            inside=bits & ((1<<q)-(1<<(p+1)))
            # Kinetic minus and the parity of the intervening occupations.
            sign=1 if inside.bit_count()%2 else -1
            yield bits ^ ((1<<p)|(1<<q)),scale(sign,a)


def projected(hole,links=None,r=6):
    if links is None:
        links=weights()
    # Fixed minimal nonnegative magnetization. Every multiplet occurs here.
    states=[sum(1<<(2*u) for u in U)+sum(1<<(2*d+1) for d in D)
            for U in combinations(range(8),4)
            for D in combinations(range(8),4-hole) if set(U).isdisjoint(D)]
    size=len(states)
    assert size==(280 if hole else 70)
    index={s:i for i,s in enumerate(states)}
    p=r+5 if hole else 5
    assert order>=p
    A=[Mat(size,size) for k in range(p+1)]
    # Include A+x^r K at one vacancy.  Use just K in the neutral block.
    offset=r*hole
    for j,s in enumerate(states):
        for t,a in hops(s,links):
            if t in index:
                assert hole
                i=index[t]
                for k in range(p+1):
                    A[k][i,j]+=a[k]
                continue
            assert (t & (t>>1) & 0x5555).bit_count()==1
            for u,b in hops(t,links):
                if u not in index:
                    continue
                i=index[u]
                w=mul(a,b)
                for k in range(6):
                    A[k+offset][i,j]-=w[k]
    for a in A:
        assert a==a.transpose()
    return A


def certify(A,goal):
    # Certify that the minimum agrees with the full polynomial "goal",
    # including all coefficients through the last listed order.
    assert len(A)==len(goal)
    for a,c in zip(A,goal):
        for i in range(a.nrows()):
            a[i,i]-=c
    table=[]
    for deg in range(len(goal)):
        n=A[0].nrows()
        assert n>0
        L=A[0]
        if not any(L.entries()):
            A=A[1:]
            table.append((deg,n,0,n))
            continue
        R,r=L.rref()
        assert all(c>=0 for c in (-L).charpoly()),'negative leading eigenvalue'
        assert 0<r<n,'all remaining levels strictly higher'
        piv=[next(j for j in range(n) if R[i,j]) for i in range(r)]
        free=sorted(set(range(n))-set(piv))
        m=n-r
        U=Mat(n,m)
        for j,f in enumerate(free):
            U[f,j]=1
            for i,k in enumerate(piv):
                U[k,j]=-R[i,f]
        assert L*U==Mat(n,m)
        # Use columns at piv as a complement and columns of U as kernel basis.
        def block(a):
            return Mat(r,r,[a[i,j] for i in piv for j in piv])
        Ai=block(L).inv()
        # Cache zero coefficients to skip the sparse powers at long scale.
        nz={i for i,a in enumerate(A[1:],1) if a!=Mat(n,n)}
        P={i:block(A[i]) for i in nz}
        B=[None]
        Y=[None]
        out=[]
        for k,a in enumerate(A[1:],1):
            if k in nz:
                b=a*U
                c=U.transpose()*b
                b=Mat(r,m,[b[i,j] for i in piv for j in range(m)])
                rhs=b
            else:
                c,b,rhs=Mat(m,m),None,Mat(r,m)
            B.append(b)
            for j in range(1,k):
                if j not in nz or Y[k-j] is None:
                    continue
                c-=B[j].transpose()*Y[k-j]
                rhs-=P[j]*Y[k-j]
            Y.append(Ai*rhs if rhs!=Mat(r,m) else None)
            assert c==c.transpose()
            out.append(c)
        table.append((deg,n,r,m))
        A=out
    return table


def predictions():
    one=v(1)
    links=weights()
    g=scale(4,mul(links[2,3],links[2,3]))
    # Candidate e_k in units T^2 after subtracting atomic and -k*T.
    com=sub(sub(scale(-1,g),one),v(3,2))
    com=sub(com,mul(v(3,4),add(one,add(inv(g),inv(add(one,g))))))
    e0=sub(com,scale(4,mul(links[0,1],links[0,1])))
    e1=sub(add(com,v(Q(7,2),4)),v(5,5))
    return e0[:6],e1[:6]


if __name__=='__main__':
    e0,e1=predictions()
    for k,target in enumerate([e0,(-1,0,0,0,0,0)+e1]):
        print('hole count',k,'coefficients',target,flush=True)
        table=certify(projected(k),target)
        print('degree, size, rank, nullity',table,flush=True)
    difference=tuple(y-x for x,y in zip(e0,e1))
    assert difference==(4,0,0,0,Q(7,2),-9)
    print('D = 1/2 - x^6 + x^12 *',difference,'+ O(x^18)')

