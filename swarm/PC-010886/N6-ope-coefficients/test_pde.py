"""Rational substitution into the quadratic Casimir, independent of the
Chebyshev kernel. Uses HOR arXiv:1305.1321, (2.3)-(2.7) in the original
G convention, in BOTH unequal-scalar orderings. Tests only, no certificates.
"""
from fractions import Fraction as F
from math import comb
from radial import require
from test_blocks import evaluated


def ratio(d,n):
    # Coefficients of ((1-a)/(1+a))^d by its first-order ODE.
    p=[F(1)]
    for k in range(n):
        p.append((((k-1)*p[k-1] if k else 0)-2*d*p[k])/(k+1))
    return p


def reduced(D,ell,d,K,rev):
    # Return G/(4^D*(a*b)^((D-ell)/2)) to total degree K+ell.
    # a,b are the two rho's. In reflected order G = V^(d/2) H,
    # while G = H in alternating order and every spin j has sign (-1)^j.
    W=evaluated(D,ell,K,d,bool(d))
    r=ratio(d if not rev else F(0),K)
    h={}
    for (n,j),w in W.items():
        require(w>=0,'negative squared overlap')
        h0=(n+ell-j)//2
        for s in range(j+1):
            amp=w*(-1)**(rev*j)*F(comb(2*s,s)*comb(2*j-2*s,j-s),4**j)
            for i in range(K-n+1):
                for k in range(K-n-i+1):
                    u=(h0+s+i,h0+j-s+k)
                    h[u]=h.get(u,0)+amp*r[i]*r[k]
    return h


def residual(D,ell,d,K,rev):
    H=reduced(D,ell,d,K,rev)
    # z=4a/(1+a)^2. Pulling back their Dz on a^p gives
    # p(p-1) - p*(2a^2+4a(A+B))/(1-a^2) - 4AB a/(1+a)^2,
    # after stripping a^p. Clear (a-b)(1-ab) in the full equation.
    A,B=(d/2,-d/2) if rev else (-d/2,-d/2)
    c=(D*(D-3)+ell*(ell+1))/2
    R={}
    def add(pair,value):
        if sum(pair)<=K+ell+1:
            R[pair]=R.get(pair,0)+value
    for (i,j),v in H.items():
        p=i+(D-ell)/2
        q=j+(D-ell)/2
        if not v:continue
        # Cross derivative contribution.
        add((i,j+1),p*v)
        add((i+2,j+1),-p*v)
        add((i+1,j),-q*v)
        add((i+1,j+2),q*v)
        def basic(i,j,w):
            add((i+1,j),w)
            add((i,j+1),-w)
            add((i+2,j+1),-w)
            add((i+1,j+2),w)
        basic(i,j,(p*(p-1)+q*(q-1)-c)*v)
        for k in range(1,K+ell-i-j+1):
            u=4*(A+B) if k%2 else F(2)
            t=4*A*B*k*(-1)**(k-1)
            basic(i+k,j,-(u*p+t)*v)
            basic(i,j+k,-(u*q+t)*v)
    require(all(w==0 for w in R.values()),('Casimir mismatch',D,ell,d,rev))
    return len(R)


def test():
    n=m=0
    for ell in (0,1,2,3,4,7):
        for D,d in [(F(ell+8,1),F(7,6)),(ell+F(51,50),F(4,5)),
                    (F(ell+1),F(0)),(F(ell+11,1),F(0))]:
            for rev in (False,True) if d else (False,):
                m+=residual(D,ell,d,9,rev)
                n+=1
    for rev in (False,True):
        m+=residual(F(518149,10**6),0,F(894476,10**6),10,rev)
        n+=1
    print('PASS quadratic Casimir on',n,'rational test cases and',m,'coefficients')


if __name__=='__main__':
    test()
