#!/usr/bin/env python3
"""Small independent cross-checks. Not part of the trusted verifier.

Compare exact coefficients with a z-coordinate computation for both mixed
orders and with the free scalar. Compare Taylor kernels with a Fourier
expansion in spin and direct composition of elementary functions.
"""
from math import comb
from flint import ctx, fmpq as Q, fmpq_poly as P, arb as A, arb_series as AS, arb_mat as Mat
from radial import levels,require
from basis import basis,kernels,radius,derivatives,state_tail


def legendre(j,z):
    a,b=1,z
    for k in range(1,j+1):
        a,b=b,((2*k+1)*z*b-k*a)*Q(1,k+1)
    return a


def z_series(Delta,ell,a,b,N):
    """HR (2.26)-(2.28) with extra terms of HOR (2.7).
    The sign of the primary in this routine is always positive.
    """
    u=[{ell:Q(1)}]
    for n in range(1,N+1):
        F=Delta+n-1
        v={}
        for j,x in u[-1].items():
            for m,t,wt in ((j+1,F+j,j+1),(j-1,F-j-1,j)):
                if not wt:
                    continue
                gamma=(t+2*a)*(t+2*b)*wt/(2*j+1)
                div=n*(2*Delta+n-3)+m*(m+1)-ell*(ell+1)
                if not div:
                    # In these specializations the numerator has a double
                    # zero at the endpoint at fixed external differences.
                    require((ell and n==1 and m==ell-1 and a==b==0)
                            or (ell==0 and n==2 and m==0 and
                                abs(a)==abs(b)==Q(1,4) and b==-Q(1,4)),
                            'short z block')
                    require(not x*gamma,'short z source')
                    continue
                v[m]=v.get(m,0)+x*gamma/div
        u.append(v)
    return u


def series_power(V,p,N):
    """V**p through degree N for V(0)=1."""
    require(V[0]==1)
    acc=term=P([1])
    for k in range(1,N+1):
        term=(term*(V-1)).truncate(N+1)*((p+1-k)*Q(1,k))
        acc+=term
    return acc


def compare(zcoef,rcoef,Delta,ell,d,N,alternate):
    # At fixed eta use |z|=4r/V, xi=U/V. After dividing out
    # (4r)^Delta, the reflected G still needs a factor (V/W)^d.
    for h in range(N+ell+1):
        eta=Q(2*h,N+ell)-1
        V=P([1,2*eta,1])
        W=P([1,-2*eta,1])
        U=P([eta,2,eta])
        xi=(U*series_power(V,-1,N)).truncate(N+1)
        leg=[P([1]),xi]
        for j in range(1,N+ell):
            leg.append((((2*j+1)*xi*leg[-1]-j*leg[-2])*Q(1,j+1)).truncate(N+1))
        H=P()
        for n,layer in enumerate(zcoef):
            L=sum((leg[j]*w for j,w in layer.items()),P())
            H+=(L*series_power(V,-Delta-n,N-n)).truncate(N+1-n).left_shift(n)*(4**n)
        if not alternate:
            H=(H*series_power(V,d,N)*series_power(W,-d,N)).truncate(N+1)
        for n,layer in enumerate(rcoef):
            expected=sum((x*legendre(j,eta) for j,x in layer.items()),Q(0))
            if alternate and n%2:
                expected=-expected
            require(H[n]==expected,'z mismatch',ell,Delta,d,alternate,eta,n,H[n],expected)


def evaluate_levels(ell,Delta,d,N):
    base=Q(1,2) if ell==0 else Q(ell+1)
    den,layers=levels(ell,base,N)
    z=Delta-base
    def evalp(p):
        if z==0:
            require(p[0]==0 and den[0]==0,'endpoint')
            return p[1]/den[1]
        return p(z)/den(z)
    return [{j:evalp(sum((c*(d**(2*k)) for k,c in enumerate(row)),P()))
              for j,row in layer.items()} for layer in layers]


def compare_orders():
    N=10
    for ell,Delta,d in [(0,Q(518149,10**6),Q(894477,10**6)),
                        (0,Q(57,40),Q(0)),(1,Q(23,10),Q(3,4)),
                        (2,Q(300001,100000),Q(4,5)),(4,Q(8),Q(0)),
                        (5,Q(25,4),Q(13,12))]:
        coef=evaluate_levels(ell,Delta,d,N)
        for layer in coef:
            require(all(v>=0 for v in layer.values()),'negative reflected weight')
        if ell==0:
            q=d*d
            require(coef[1][1]==2*q/Delta,'level one')
            require(coef[2][0]==(Delta-2*q)**2/(3*Delta*(2*Delta-1)),'level two')
        else:
            require(coef[1][ell-1]==2*d*d*ell/((2*ell+1)*(Delta-ell-1)),'spinning')
        for alt in (False,True):
            zs=z_series(Delta,ell,d/2 if alt else -d/2,-d/2,N)
            compare(zs,coef,Delta,ell,d,N,alt)
        print('exact z vs rho through',N,'ell',ell,'Delta',Delta,'d',d,'both orders OK')


def free():
    # The short odd multiplet is proportional to
    # sum r^j P_j(eta) = 1/sqrt(1-2 r eta+r^2).
    N=14
    b=evaluate_levels(0,Q(1,2),Q(1,2),N)
    for k,layer in enumerate(b):
        require(layer.get(k)==1 and all(j==k or not x for j,x in layer.items()),'short',k)
    print('short scalar propagator through',N,'OK')
    # For four fundamental scalars Wick gives H-1=4r*(1/V+1/W).
    # Determine weights using just the collinear coefficient at
    # the first energy of each multiplet. Test all angular coefficients.
    groups=[(l,evaluate_levels(l,Q(l+1),Q(0),N-l)) for l in range(0,N-1,2)]
    weights={}
    for j in range(0,N-1,2):
        prior=sum(w*4**l*sum(b[j-l].values()) for l,b in groups if l<j for w in [weights[l]])
        # (1-r)^(-2)+(1+r)^(-2)
        weights[j]=(Q(2*(j+1))-prior)/(4**j)
        require(weights[j]>0,'free norm',j)
    require(weights[0]==2,'free OPE a')
    for h in range(N):
        eta=Q(h,N-1)
        F=series_power(P([1,2*eta,1]),-1,N-1)+series_power(P([1,-2*eta,1]),-1,N-1)
        for n in range(N):
            est=sum(weights[l]*4**l*c*legendre(j,eta) for l,b in groups if l<=n for j,c in b[n-l].items())
            require(est==F[n],'free 4pt',n,h,est,F[n])
    print('free scalar even multiplets through energy',N,'weights',list(map(str,weights.values())),'OK')


def direct(L,E,j,p):
    # Separate the Legendre angular dependence by the Fourier weights
    # of (1-X exp(y))^(-1/2)*(1-X exp(-y))^(-1/2) at order X^j.
    x=AS([0,1],L+1)
    z=(1+x)/2
    rho=z/(1+(1-z).sqrt())**2
    series={}
    for m in range(-j,j+1,2):
        series[m]=((1-x)**A(p))*((rho/rho[0])**A((E+m)/2))
    out=[]
    for parity in (0,1):
        vals=[]
        for a,b in derivatives(L,parity):
            w=sum(A(Q(comb(2*i,i)*comb(2*(j-i),j-i),4**j))*series[2*i-j][a]*series[j-2*i][b]
                  for i in range(j+1))
            vals.append(w)
        out.append(vals)
    return out


def kernel_tests(L):
    ctx.cap=L+2
    mat=kernels(L)
    count=0
    for j,E,p in [(0,Q(0),Q(11,20)),(0,Q(1,2),Q(3,4)),
                  (2,Q(3),Q(1)),(5,Q(56,10),Q(141,100)),(11,Q(23,2),Q(4,5))]:
        J=j*(j+1)
        vec=Mat([[E**a*J**b*p**i for a,b in basis(L) for i in range(L+1)]])
        ref=direct(L,E,j,p)
        for parity,table in enumerate(mat):
            out=(vec*table).entries()
            require(len(out)==len(ref[parity]),'shape')
            for u,v in zip(out,ref[parity]):
                require(u.overlaps(v) and abs(u-v)<A('1e-27'),'kernel',L,E,j,p,u,v)
                count+=1
    print('direct Taylor series vs kernels',count,'entries at L',L,'OK')


def tail_tests(L,K):
    # Independent evaluation of Bernstein control points.
    h=L//2
    tail=state_tail(L,K)
    def bs(x,n):
        return [comb(n,i)*x**i*(1-x)**(n-i) for i in range(n+1)]
    for E in [Q(K),Q(11*K,10),Q(53*K,2),Q(10**5)]:
        for j in [0,int(E/2),int(E-Q(1,2))]:
            J=j*(j+1)
            require(0<=J<=E*E-Q(1,4)<E*E,'spin majorant')
            u=K/E
            t=J/E**2
            vs=Mat([[x*y for x in bs(u,L) for y in bs(t,h)]])*tail
            for (a,b),v in zip(basis(L),vs.entries()):
                require(abs(v.mid().fmpq()-u**L*E**a*J**b)<=v.rad().fmpq(),'tail',L,K,E,j,a,b)
    print('tail monomials vs Bernstein polynomial L',L,'K',K,'OK')


def main():
    ctx.prec=192
    compare_orders()
    free()
    kernel_tests(11)
    tail_tests(11,23)
    print('BLOCK AUDIT PASSED')


if __name__=='__main__':
    main()
