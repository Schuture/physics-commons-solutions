#!/usr/bin/env python3
"""Apply saved functionals to full, explicit Wick crossing solutions.

Retain contributions of the extra scalar primaries of the Wick theory
and check cancellation with an independent absolute bound on its tail.
The checks use small derivative orders. See section 7 in NOTES.md.
"""
from math import comb
from flint import ctx, fmpq as Q, fmpq_poly as P, arb as A, arb_mat as Mat
from basis import radius, basis, kernels
from radial import require
from audit_blocks import evaluate_levels
from audit_wick import legendre, extract
import verify as main

X=P([0,1])
Z=2-4*X**2


def graph(s,a,b,N):
    """Coefficients of V^(-as) W^(-bs) by its log derivative."""
    g=[P([1])]
    for n in range(1,N+1):
        v=-2*(a-b)*s*X*(g[n-1]-(g[n-3] if n>=3 else 0))
        if n>=2:v-=((a+b)*s+n-2)*Z*g[n-2]
        if n>=4:v-=(2*(a+b)*s+n-4)*g[n-4]
        g.append(v/n)
        require(g[n].degree()<=n and all(not g[n][i] for i in range((n+1)%2,n+1,2)))
    return g


def graphs(s,N):
    """Common factors (4r)^(p*s) excluded, p=1,2,3,4."""
    M=graph(s,0,2,N)
    H=graph(s,0,4,N)
    B=graph(s,2,2,N)
    V=graph(s,0,3,N)
    U=graph(s,2,1,N)
    return [[x*2 for x in graph(s,0,1,N)],
            [x*(1+(-1)**n) for n,x in enumerate(M)],
            [x+2*y for x,y in zip(V,U)],
            [x*(1+(-1)**n)+4*B[n] for n,x in enumerate(H)]]


def moments(v,b):
    for i in range(b+1):
        yield v(1)
        v=(X**2-1)*v.derivative().derivative()+2*X*v.derivative()


def small():
    # Compare all five Wick expressions at s=1/2 against graph enumeration.
    from audit_wick import wick
    n=11
    f,g,h,k=graphs(Q(1,2),n)
    for order in ((1,1,1,1),(1,1,2,2),(2,2,2,2),(2,1,1,2),(1,2,1,2)):
        direct=wick(order,n)
        for i in range(n+1):
            if order in ((2,1,1,2),(1,2,1,2)):
                v=f[i]*2+(h[i-1]*8 if i else 0)
                if order[0]==1:v=v(-X)
            else:
                v=P([1]) if not i else 4*g[i-1]*2**(order.count(2)//2)
                if i>=2 and order.count(2)==4:v+=16*k[i-2]
            require(direct[i]==v,'graph form',order,i)
    for s in [Q(1,2),Q(27,50),Q(47,80)]:
        for series in graphs(s,15):
            for i,v in enumerate(series):
                terms=extract(v)
                require(all(x>=0 and 0<=j<=i and j%2==i%2 for j,x in terms.items()))
                require(all(sum(x*(j*(j+1))**b for j,x in terms.items())==z
                            for b,z in enumerate(moments(v,7))))
    print('Five analytic forms through degree 11 and angular moments through 15 OK',flush=True)


def tail(N,L,alpha):
    t=N+1
    r=Q(7,40)
    require(0<radius()<r and 0<4*radius()<1)
    ratio=r*Q(t+5,t+1)*(1+Q(2,2*t+8+L))**L
    require(0<ratio<1,'ratio')
    term=lambda k:r**k*comb(k+4,4)*(2*k+8+L)**L
    require(all(term(k+1)<=ratio*term(k) for k in range(t,t+9)))
    return 14*sum(abs(x) for x in alpha)*term(t)/(1-ratio)


def weights(row,s):
    L=row['L']
    alpha=row['alpha']
    m=len(alpha)//5
    require(len(alpha)==5*m)
    Even,Odd=kernels(L)
    def rule(i,p):
        kernel=Even if i==4 else Odd
        u=kernel*Mat(m,1,alpha[m*i:m*i+m])
        v=Mat(len(basis(L)),L+1,u.entries())
        return v*Mat([[p**n] for n in range(L+1)])
    a,b,c,d,f=[rule(i,p) for i,p in enumerate((s,2*s,3*s/2,3*s/2,3*s/2))]
    I=(a+b+c+f)[0,0]
    require(I>0)
    return I,[(c+d-f).entries(),(c-d-f).entries()],(a+2*(c+f)+4*b).entries(),b.entries()


def evaluate(row,s,N=120):
    lo,hi,b,c=row['box']
    require(lo<=s*main.D<=hi and b<=2*s*main.D<=c and Q(1,2)<=s<=Q(59,100))
    L,K=row['L'],row['K']
    require(K<N)
    I,odd,pair,quad=weights(row,s)
    keys=basis(L)
    R=radius()
    short=total=wrong=I
    def at(p,n,v,reversed_pair=True):
        E=p*s+n
        ang=list(moments(v,L//2))
        w=odd[n%2 if reversed_pair else 0] if p%2 else pair if p==2 else quad
        y=sum((E**a*ang[b]*z for (a,b),z in zip(keys,w)),A(0))
        return R**n*y
    for p,g in enumerate(graphs(s,N),1):
        y=(4*R)**(p*s)
        for n,v in enumerate(g):
            if not v:continue
            contribution=y*at(p,n,v)
            if n>=K:
                require(contribution>0,'state tail',p,n)
            else:short+=contribution
            total+=contribution
            wrong+=y*at(p,n,v,False) if p%2 and n%2 else contribution
    bound=tail(N,L,row['alpha'])
    require(abs(total)<bound<I*Q(1,10**24),'Wick tail',total,bound/I)
    require(abs(wrong)>bound,'missed alternating sign')
    require(short<0,'individual-state tail')
    extra=[]
    for p,w in ((3,3),(4,6)):
        series=evaluate_levels(0,p*s,s if p==3 else Q(0),K-1)
        z=sum(at(p,n,sum((legendre(j)*v for j,v in layer.items()),P()))
              for n,layer in enumerate(series))
        extra.append(w*(4*R)**(p*s)*z)
    require(max(extra)<0 and sum(extra)+I<0,'omitted scalar primaries',extra,I)
    return [z/I for z in [short,*extra,bound,wrong]]


def maincheck():
    small()
    records=dict(main.readfiles(['edge','outer','wide','extend','far']))
    cases=[('edge#2',Q(1,2)),('outer#20',Q(518149,10**6)),
           ('wide#7',Q(11,20)),('extend#7',Q(23,40)),('far#11',Q(47,80))]
    print('Rows, s, retained Wick sum, extra p=3, extra p=4, absolute tail bound at n>120, wrong-sign partial sum')
    print('Values after s divided by the strictly positive identity. Exact comparisons before display.')
    for tag,s in cases:
        x=evaluate(records[tag],s)
        print(tag,s,*[v.str(10) for v in x],flush=True)
    print('GENERALIZED WICK CHECK PASSED')


if __name__=='__main__':
    ctx.threads=1
    ctx.prec=448
    maincheck()
