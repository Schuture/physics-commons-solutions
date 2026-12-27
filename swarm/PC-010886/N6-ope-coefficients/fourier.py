"""A compact independent proof of N6 with no prior data on Delta_epsilon.

Run in a fresh directory with only this file, level2.py, level2.json and
certificates/outer.json. See FOURIER.md for the derivations. Use --all-odd
with all_odd.py and all_odd.json to drop the restriction on odd scalars.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, gcd, lcm, prod
from pathlib import Path
import json
import time
import level2 as two
from level2 import need, mul, multiply, dot, interpolation, control, dyadic

ROOT=Path(__file__).resolve().parent
L=13
K=20
GRID=range(L+1)
ORDERS=[(i-j,j) for i in range(1,L+1,2) for j in range(i//2+1)]
EVEN=range(0,K,2)
XWIN=F('.5005'),F('1.1')


def quotient(a,b):
    need(b>0,'positive integer divisor')
    q,r=divmod(a,b)
    need(r==0,('nonexact division',b,r))
    return q


@lru_cache(None)
def angular(j):
    """Fourier coefficients of 4^j P_j."""
    return [comb(2*k,k)*comb(2*j-2*k,j-k) for k in range(j+1)]


def factors(ell):
    """Trial common denominator, checked by polynomial identities."""
    for n in range(2,K+1,2):
        yield 2*(ell+n-1)
        yield n-3
        if n<=ell:yield 2*(n-ell-2)


def denominator(D,ell):
    # Constant factors make the triangular Fourier solution integral at the
    # interpolation nodes. Every such division is checked.
    return (4**(ell+2*K)*fac(2*(ell+K)+2)**2*
            prod(2*D+c for c in factors(ell)))


def solution(D,ell):
    """Solve at one integer D. R stores the residual of the Fourier PDE
    multiplied by 4. All terms of the PDE are added, including the mirror half.
    """
    m0=ell+K
    R=[[0]*(m0+2) for i in range(m0+2)]
    result=[]
    for m in range(ell,m0+1,2):
        n=m-ell
        v=[]
        for j in range(m+1):
            i=m-j
            p=D-ell+2*i
            q=D-ell+2*j
            g=p*(p-2)+q*(q-2)-2*(D*(D-3)+ell*(ell+1))
            if n==0:z=quotient(denominator(D,ell)*angular(ell)[j],4**ell)
            elif j<=i:z=quotient(-R[i+1][j],g-2*q)
            else:z=v[i]
            v.append(z)
            R[i+1][j]+=(g-2*q)*z
            R[i][j+1]+=(2*p-g)*z
            if n+2<=K:
                R[i+2][j+1]-=(g+2*p)*z
                R[i+1][j+2]+=(g+2*q)*z
            for k in range(2,K-n+1,2):
                for a,b,t in ((i+k,j,-4*p*z),(i,j+k,-4*q*z)):
                    R[a+1][b]+=t
                    R[a][b+1]-=t
                    if n+k+2<=K:
                        R[a+2][b+1]-=t
                        R[a+1][b+2]+=t
        need(all(R[m+1-j][j]==0 for j in range(m+2)),'Casimir residual')
        # Resolve the Fourier series into allowed Legendre spins by subtraction.
        for h in range(m,max(0,ell-n)-1,-2):
            offset=(m-h)//2
            r=quotient(v[offset],angular(h)[0])
            result.append(r*4**h)
            for a,u in enumerate(angular(h)):v[offset+a]-=r*u
        need(not any(v),'spin support')
    return result


@lru_cache(None)
def block(ell):
    """Q(D) times each angular weight. Interpolate in D. Checking d+2
    distinct nodes suffices for the cleared Casimir identity of degree d+1.
    """
    d=len(list(factors(ell)))
    a=200
    values=[solution(x,ell) for x in range(a,a+d+2)]
    pairs=[(n,h) for n in range(0,K+1,2) for h in range(ell+n,max(0,ell-n)-1,-2)]
    need(all(len(row)==len(pairs) for row in values),'angular sizes')
    P=multiply(interpolation(d,a),values[:-1])
    need(all(sum(z*(a+d+1)**i for i,z in enumerate(col))==fac(d)*v
             for col,v in zip(zip(*P),values[-1])),'extra interpolation node')
    common=gcd(*(gcd(*row) for row in P))
    need(common>0,'empty block')
    return common,{key:tuple(z//common for z in c) for key,c in zip(pairs,zip(*P))}


def moments(ell):
    """Each row represents sum B_(n,h) r_*^n (D+n)^a h^b up to
    the same strictly positive factor, with both parts in Q(sqrt 2)."""
    common,T=block(ell)
    d=len(T[0,ell])-1
    M={(a,b):[[0]*(d+L+1) for _ in range(2)] for a in GRID for b in range(L+1-a)}
    for n in range(0,K+1,2):
        y=two.radius(n)
        items=[(h,p) for (m,h),p in T.items() if n==m]
        for b in GRID:
            v=[sum(h**b*p[i] for h,p in items) for i in range(d+1)]
            for a in range(L-b+1):
                for k,r in enumerate(y):
                    u=M[a,b][k]
                    for i,z in enumerate(v):u[i]+=z*r
                v=two.conv(v,[n,1])
    return M


@lru_cache(None)
def leg(t,h):
    """Taylor series of (1-a)^h (rho/rho_*)^(t/2).
    Keep 8^i i! in term i, then convert to one common scale."""
    v=[(1,0)]
    for i in range(L):
        # 8^j [a^j] sqrt(1-a)
        r=[-(2**j*comb(2*j,j))//(2*j-1) for j in range(i+1)]
        g=[sum(r[j]*(fac(i)//fac(i-j))*v[i-j][k] for j in range(i+1)) for k in range(2)]
        v.append(tuple(64*i*(i-1-h)*v[i-1][k]-8*h*v[i][k]+(8 if k==0 else 4)*t*g[1-k]
                       for k in range(2)))
    return [tuple(8**(L-i)*(fac(L)//fac(i))*a for a in v[i]) for i in GRID]


def state(E,J,h):
    result=[[0,0] for _ in ORDERS]
    for j,w in enumerate(angular(J)):
        left=leg(E+J-2*j,h)
        right=leg(E-J+2*j,h)
        for (i,k),r in zip(ORDERS,result):
            a,b=mul(left[i],right[k])
            r[0]+=a*w*4**(L-J)
            r[1]+=b*w*4**(L-J)
    return [x for z in result for x in z]


@lru_cache(None)
def taylor():
    """Interpolate the state functional in energy, spin and external dimension."""
    v={p:state(*p) for p in product(GRID,repeat=3)}
    for _ in range(3):
        v={(i,j,k):r for i,j in product(GRID,repeat=2)
           for k,r in enumerate(multiply(interpolation(L,0),[v[h,i,j] for h in GRID]))}
    need(all(not any(row) for p,row in v.items() if sum(p)>L),'total degree')
    return {p:(r[::2],r[1::2]) for p,r in v.items() if sum(p)<=L}


def weights(col):
    need(len(col)==len(ORDERS) and all(type(a)==int for a in col),'vector')
    return {p:(dot(col,u),dot(col,v)) for p,(u,v) in taylor().items()}


def interval(n,a,b):
    return control(n,F(a),F(b),lcm(F(a).denominator,F(b).denominator))


def curve(rows,strict=False,depth=0):
    """Prove sign on a closed parameter range by exact Bernstein subdivision."""
    def good(row):return min(row)>0 if strict else min(row)>=0
    if all(map(good,rows)):return 1
    need(depth<24 and good(rows[0]) and good(rows[-1]),'failed Bernstein sign')
    a,b=[],[]
    while rows:
        d=len(rows)-1
        a.append([z<<d for z in rows[0]])
        b.append([z<<d for z in rows[-1]])
        rows=[[x+y for x,y in zip(u,v)] for u,v in zip(rows,rows[1:])]
    return curve(a,strict,depth+1)+curve(b[::-1],strict,depth+1)


def high(W,X):
    """All states with E >= 20 and E >= J+1/2."""
    P={}
    for a in GRID:
        for b in range(L+1-a):
            t=multiply(X,[W.get((a,b,i),(0,0)) for i in GRID])
            P[a,b]=[dyadic(*s)[0] for s in t]
    count=curve([[v] for v in P[0,0]],True) # identity
    values=list(P.values())
    for j in EVEN:
        proj=[[j**b if a==k else 0 for a,b in P] for k in GRID]
        count+=curve(multiply(control(L,K,None,1),multiply(proj,values)))
    for k in GRID:
        def power(a,b,i):
            if i>b or k-i>a:return 0
            return (comb(a,k-i)*(2*K+1)**(a-k+i)*2**(L-a+k-i)*
                    comb(b,i)*K**(b-i))
        T=[[power(a,b,i) for a,b in P] for i in range(k+1)]
        count+=curve(multiply(control(k,0,1,1),multiply(T,values)))
    return count


@lru_cache(None)
def fixed(ell):
    """Turn every Taylor basis vector into the corresponding cleared
    block polynomial, grouped by external power and D power."""
    M=moments(ell)
    n=len(M[0,0][0])
    out=[[[[0,0] for _ in ORDERS] for _ in range(n)] for _ in GRID]
    for (a,b,c),(ap,bp) in taylor().items():
        U,V=M[a,b]
        for p,u,v in zip(out[c],U,V):
            if not (u or v):continue
            for s,r,t in zip(p,ap,bp):
                if r or t:
                    s[0]+=r*u+2*t*v
                    s[1]+=r*v+t*u
    return out


def cleared(ell,col,X):
    """Lower limits on the coefficients of D^i at each x control."""
    H=fixed(ell)
    def apply(A):
        s=sum(u*x for (u,v),x in zip(A,col))
        t=sum(v*x for (u,v),x in zip(A,col))
        return [s,t]
    V=[[z for A in row for z in apply(A)] for row in H]
    P=multiply(X,V)
    return list(zip(*[[dyadic(a,b)[0] for a,b in zip(q[::2],q[1::2])] for q in P]))


def signs(data):
    a,b,c,d=box=tuple(map(F,data[:4]))
    need(0<a<=b and F(1,2)<=c<=d<=3,'external box')
    need(data[4]==[L,K,0,K,0,K],'orders')
    X=interval(L,a,b)
    col=data[5]
    count=high(weights(col),X)
    for j in EVEN:
        P=cleared(j,col,X)
        ranges=[(3 if j==0 else F(11,2) if j==2 else j+1,K)]
        if j==0:ranges.append((c,d))
        if j==2:ranges.append((3,3))
        for u,v in ranges:
            need(all(2*u+h>0 or (j==0 and u==F(1,2) and h==-1)
                     for h in factors(j)),'denominator')
            count+=curve(multiply(interval(len(P)-1,u,v),P))
    return box,count


def cover(boxes):
    """Check each closed cell in an exact common grid. The top edge
    simultaneously covers the case of no appearing scalar."""
    start=(*XWIN,F(1,2),F(3))
    def segments(i):
        a,b=start[i:i+2]
        nodes={w for s in boxes for w in s[i:i+2] if a<w<b}
        z=sorted(nodes|{a,b})
        return list(zip(z,z[1:]))
    def covers(a,b,c,d,S):
        return any(p<=a and b<=q and u<=c and d<=v for p,q,u,v in S)
    U,V=segments(0),segments(2)
    for a,b in U:
        need(covers(a,b,3,3,boxes),'no-scalar case')
        for c,d in V:
            need(covers(a,b,c,d,boxes+[two.BOX]),('missed cell',a,b,c,d))
    return len(U),len(V)


def localize():
    rows=json.loads((ROOT/'certificates'/'outer.json').read_text())
    boxes=[]
    for i,data in enumerate(rows):
        box,n=signs(data)
        boxes.append(box)
        print('PASS',i,'spin 0 through 18, energy and spin tails, leaves',n,flush=True)
    print('PASS covering',len(rows),'tiles, grid shape',cover(boxes),'including the no-scalar case')
    print('PASS dimensions in [0.5095,0.526] x [1.26,1.48]')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-odd',action='store_true')
    args=parser.parse_args()
    t=time.monotonic()
    localize()
    if args.all_odd:
        import all_odd
        all_odd.verify()
    else:
        two.verify(json.loads((ROOT/'level2.json').read_text()))
        print('PASS .963 < lambda_sse < 1.197 and .395 < lambda_eee < 2.82')
    print('PASS full proof from 0.5005 through 1.1, seconds',round(time.monotonic()-t,2))

if __name__=='__main__':main()
