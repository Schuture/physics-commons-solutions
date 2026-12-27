#!/usr/bin/env python3
"""Exact small tests of the analytic inequalities used in the certificate.

The general proofs are elementary. No claim relies on extrapolating a test.
"""
from itertools import product
from flint import fmpq as Q, fmpq_mat as Mat
from radial import require


def energies():
    count=zeros=equal=omitted=0
    for ell in range(21):
        base=ell+1 if ell else Q(1,2)
        for eps in (Q(0),Q(1,1000),Q(7,13),Q(5,2)):
            D=base+eps
            for n in range(21):
                E=D+n
                for j in range(ell+n,max(-1,ell-n-1),-2):
                    count+=1
                    J=j*(j+1)
                    require(0<=J<=(E-Q(1,2))*(E+Q(1,2))<E**2)
                    equal+=int(J==E**2-Q(1,4))
                    if n:
                        chi=n*(2*D+n-3)+J-ell*(ell+1)
                        if 0<n<=ell: require(chi>=2*n*(D-ell+n-2))
                        if 0<ell<n: require(chi>=n*(2*ell+n-1)-ell*(ell+1)>0)
                        zero=(eps==0 and ((ell==0 and n==2 and j==0) or
                                         (ell>0 and n==1 and j==ell-1)))
                        require(chi==0 if zero else chi>0)
                        zeros+=int(zero)
                for K in range(4,20):
                    N=max(1,K-2-ell) if ell else K-1
                    if ell>K-2 or n>N:
                        require(E>=K,'omitted state',E,ell,n,K)
                        omitted+=1
                    den=Q(1)
                    for k in range(1,N+1):
                        den*=D+ell+k-1
                        if k%2==0:den*=2*D-3+k
                        if k<=ell:den*=D-ell-2+k
                    require(den>0 if eps else den==0)
    require(equal==21 and zeros==21)
    # A short-scalar spin-one descendant would be missed by J<=E(E-1).
    E=Q(3,2)
    require(E*(E-1)<2<E*E)
    print(count,'state tests,',zeros,'shortening zeros,',equal,'sharp J bounds,',omitted,'tail cases OK')


def gram():
    # Store twice the real off-diagonal, even for a complex Gram contribution.
    n=0
    for a,h,c in product(range(4),range(-6,7),range(4)):
        if 4*a*c<h*h:continue
        for u,v,w,y in product(range(-2,3),repeat=4):
            x,z=u*u+v*v,w*w+y*y
            xy=u*w+v*y
            require(x*z>=xy**2 and a*x+h*xy+c*z>=0)
            n+=1
    print(n,'matrix contractions OK')


def projective():
    pts=[x for x in product(range(-2,3),repeat=2) if x!=(0,0)]
    n=0
    for (a,b),(c,d) in product(pts,repeat=2):
        if a*d==b*c:continue
        T=Mat([[a,c],[b,d]])
        for x,y in pts:
            u,v=T.solve(Mat([[x],[y]])).entries()
            same=(u>=0 and v>=0) or (u<=0 and v<=0)
            require(((d*x-c*y)*(a*y-b*x)>=0)==same)
            if not x:require(same==(-c*a>=0))
            n+=1
    print(n,'projective comparisons including vertical OK')


def shift():
    n=0
    for c in (Q(1,2),Q(7,6),Q(9,4)):
        for a,b in product((-2*c,-c,0,c,2*c),repeat=2):
            if not a and not b:continue
            for i,w in enumerate([a,b]):
                for I in (-17,-1,1,17):
                    for h in (-5,0,1,3):
                        H=h*(a*a+b*b)
                        F=H+I*w*w/(c*c)
                        require(I+H==I*(1-w*w/(c*c))+F)
                        forbidden=(I>0 and abs(w)<=c) or (I<0 and abs(w)>=c)
                        if F>0 and forbidden:require(I+H>0)
                        n+=1
    print(n,'OPE threshold identities and strict implications OK')


if __name__=='__main__':
    energies()
    gram()
    projective()
    shift()
    print('BOUND CHECKS PASSED')
