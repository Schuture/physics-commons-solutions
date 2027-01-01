"""Exact finite camera matrix (Z33)-(Z36) in RINGS.md.
Usage: python3 -B submission/ring_gram.py 20 0 1/1048576
Arguments m, h, rho. The returned minimization is exact. The theorem
using it to predict statistical cost allows polynomial count factors.
"""
from fractions import Fraction as Q
from math import comb, factorial as fact
from functools import lru_cache
import sys


def add(v,w,scale=1,start=0):
    for i,x in enumerate(w):
        v[start+i]+=scale*x


@lru_cache(None)
def jets(m):
    """Third-order ODE for the squared amplitude."""
    g=[[],[],[Q(1,2)]]
    for n in range(m-2):
        u=[Q(0)]*((n+1)//2+1)
        add(u,g[n+2],-2*n-6)
        add(u,g[n+1],-(n+2)*(n+3))
        add(u,g[n+1],-1,1)
        add(u,g[n],-Q(2*n+3,2),1)
        g.append(u)
    return g


@lru_cache(None)
def lommel(m):
    L=[[1],[0,4]]
    for n in range(1,m-2):
        v=[0]+[(2*n+4)*x for x in L[-1]]
        add(v,L[-2],-1)
        L.append(v)
    return L


def column(j,h,G,L):
    """Expand T_(j,h) in the unnormalized basis L_l."""
    if j<2:
        return []
    n=(j-h)//2
    p=j-n
    coef=[Q(0) for _ in range(j-1)]
    for a in range(n+1):
        s=(-1)**n*comb(p,a)*comb(n,a)*fact(a)
        for b,x in enumerate(G[j-a]):
            coef[j-2-2*b]+=s*x
    assert coef[-1]==Q((-1)**(n+j)*fact(p)*fact(n)*((p+1)*(n+1)-2),4)
    if j==h:
        if j%2==0:
            assert abs(coef[0])==Q(1,2)
        else:
            assert abs(coef[1])==3+sum(Q(4*k+5,4) for k in range(2,j//2+1))
    v=[Q(0)]*(j-1)
    for i in reversed(range(j%2,j-1,2)):
        v[i]=coef[i]/L[i][i]
        add(coef,L[i],-v[i])
    assert not any(coef)
    assert v[-1]*comb(j,n)==Q((-1)**(n+j)*j*((p+1)*(n+1)-2),2**j)
    return v


def discrete(c,d):
    return sum(x*y/(k+2) for k,(x,y) in enumerate(zip(c,d)))


def gram(m,h):
    if m<2 or h<0 or h>m or (m-h)%2:
        raise ValueError("Need m>=2 and h=m,m-2,... nonnegative")
    G=jets(m)
    L=lommel(m)
    degrees=list(range(h or 2,m+1,2))
    C=[column(j,h,G,L) for j in degrees]
    bulk=[[Q(2,i+j+2) for j in degrees] for i in degrees]
    rings=[[discrete(c,d) for d in C] for c in C]
    return degrees,bulk,rings


def minimize(M,last):
    """Unpivoted elimination of a positive definite matrix."""
    a=[row[:] for row in M]
    for i,row in enumerate(a):
        assert row[i]>0
        for r in a[i+1:]:
            if r[i]:
                add(r,row,-r[i]/row[i])
    x=[Q(0)]*(len(a)-1)+[Q(last)]
    for i in reversed(range(len(a)-1)):
        x[i]=-sum(y*z for y,z in zip(x,a[i]))/a[i][i]
    val=last*last*a[-1][-1]
    assert [sum(y*z for y,z in zip(x,row)) for row in M]==[0]*(len(a)-1)+[val/last]
    return val,x


def solve(m,h,rho):
    if not isinstance(rho,(Q,int)) or rho<=0:
        raise ValueError("rho must be a positive fraction")
    degrees,A,B=gram(m,h)
    M=[[x+y/rho for x,y in zip(row,s)] for row,s in zip(A,B)]
    I,x=minimize(M,comb(m,(m-h)//2))
    return I,dict(zip(degrees,x))


def independent_jets(m):
    # Ordinary second-order equation for A(X), not for A(X)^2.
    # a[j] = X^j A^(j)(X) / (sqrt(X)*f'(sqrt(X))).
    a=[[Q(0)],[Q(1,2)]]
    for n in range(m-1):
        u=[Q(0)]*(n+2)
        add(u,a[n+1],-n-2)
        add(u,a[n],-Q(1,4),1)
        a.append(u)
    g=jets(m)
    for k in range(m+1):
        u=[Q(0)]*(2*m+1)
        for i in range(k+1):
            for r,x in enumerate(a[i]):
                if x:
                    add(u,a[k-i],comb(k,i)*x,r)
        add(u,g[k],-1)
        assert not any(u)


def rayleigh(m):
    # F(z)=2J_1(sqrt(z))/sqrt(z).  Coefficients of -F'/F are
    # sum_{j>0} r_j^{-2k-2}. Here they are used as a second formula
    # for computing the moments of the Jacobi matrix at entry (0,0).
    f=[Q((-1)**k,4**k*fact(k)*fact(k+1)) for k in range(m+2)]
    mu=[]
    for i in range(m+1):
        mu.append(-(i+1)*f[i+1]-sum(f[i-j]*v for j,v in enumerate(mu)))
    L=lommel(m)
    for j in range(m-1):
        for p in range(j%2,j+1,2):
            # 4 sum r^-2 L_j(1/r) / r^p, p<=j
            v=sum(4*x*mu[(k+p)//2] for k,x in enumerate(L[j]) if x)
            assert v==(Q(1,(j+2)*L[j][j]) if p==j else 0)


def check():
    independent_jets(42)
    rayleigh(52)
    cases=sharp=0
    for m in range(2,23):
        for h in range(m%2,m+1,2):
            degrees,A,B=gram(m,h)
            q=(m-h)//2
            top=comb(m,q)
            rho=Q(1,2**(m+3))
            value,x=solve(m,h,rho)
            term=Q(m*((m-q+1)*(q+1)-2),2**m)**2/m
            assert x[m]==top and value>=Q(1,m+1)+term/rho
            assert value<=(A[-1][-1]+B[-1][-1]/rho)*top**2
            if h<=3:
                # T_11 is zero. Delete it before a ring-only solve.
                u=int(h==1)
                assert minimize([row[u:] for row in B[u:]],top)[0]==term
                sharp+=1
            cases+=1
    print("Airy squared jets through 42, Lommel moments through 50,",
          cases,"Gram solves,",sharp,"exact ring minima")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    if len(sys.argv)==1:
        check()
    elif len(sys.argv)==4:
        value,x=solve(int(sys.argv[1]),int(sys.argv[2]),Q(sys.argv[3]))
        print("I =",value)
        for j,z in x.items():
            print("a",j,z)
    else:
        raise SystemExit(__doc__)

