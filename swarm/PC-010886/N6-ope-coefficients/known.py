"""Polynomial enclosures for the identity, epsilon, sigma and stress tensor terms."""
from fractions import Fraction as F
from local import lowgrid
from functools import lru_cache
from math import comb, factorial
from positive import (UNIT,SQ,lows,highs,bern,psd,pd,Reject,contract)
from radial import (leg, require, times_linear, product, zero_matrix, mul, transpose,
                    block_jets, indices)

# Ordinary integer products throughout.
multiply=mul


@lru_cache(maxsize=1)
def exponential():
    """Integer polynomials bracketing (4r*)^x throughout [0,3].

    Bound u=-log(4r*)=2 atanh((1-c)/(1+c)), c=12-8sqrt(2).
    Round down an approximation to u, then Taylor expand exp(-u*x).
    """
    c0=F(12*UNIT-8*(SQ+1),UNIT)
    c1=F(12*UNIT-8*SQ,UNIT)
    v0=(1-c1)/(1+c1)
    v1=(1-c0)/(1+c0)
    require(0<v0<v1<F(1,4),'log argument')
    def partial(v):
        return 2*sum(v**j/j for j in range(1,50,2))
    M=10**32
    q=F(int(partial(v0)*M),M)
    require(0<q and partial(v1)+2*v1**51/(51*(1-v1*v1))<q+F(2,M)<F(1,2),
            'log enclosure')
    # |exp(-u*x) - exp(-q*x)| <= 3*2/M. Degree 20 Taylor about 0.
    p=20
    T=10**38
    u=[int(T*(-q)**j/factorial(j)) for j in range(p+1)]
    err=1+int(T*(F(6,M)+(3*q)**(p+1)/factorial(p+1)))+sum(3**j for j in range(p+1))
    return T,[[u[0]+e]+u[1:] for e in (-err,err)]


def denominator(S,fac,lo):
    a=[S]
    for b in fac:
        require(2*lo+b>=0,'bad block denominator')
        a=times_linear(a,b,2)
    return a


@lru_cache(maxsize=None)
def homogeneous(L,k,q,where):
    """2^L * h^k *(y-x)^(2q), indexed by power of y."""
    if where=='x':
        h=[1<<L]+[0]*k
    elif where=='y':
        h=[0]*k+[1<<L]
    else:
        require(where=='h','unknown leg')
        h=[comb(k,j)<<(L-k) for j in range(k+1)]
    return product(h,[comb(2*q,i)*(-1)**i for i in range(2*q+1)])


def expand(L,T,P,where,dim):
    """Substitute D=x or y, z=(y-x)^2 in a contracted jet.
    The first matrix index is the power of x, the second the power of y.
    """
    Q=len(T[0])//P
    require(len(T[0])==P*Q,'shape')
    nx=(L if where!='y' else 0)+2*(Q-1)+(P-1 if dim=='x' else 0)
    ny=(L if where!='x' else 0)+2*(Q-1)+(P-1 if dim=='y' else 0)
    W=zero_matrix(nx+1,ny+1)
    for k,row in enumerate(T):
        for q in range(Q):
            v=row[q*P:(q+1)*P]
            if not any(v):
                continue
            for j,f in enumerate(homogeneous(L,k,q,where)):
                if not f:
                    continue
                i=k+2*q-j
                if dim=='x':
                    for m,a in enumerate(v):
                        W[i+m][j]+=a*f
                else:
                    r=W[i]
                    for m,a in enumerate(v):
                        r[j+m]+=a*f
    return W


def addbiv(dest,src,dx=0,dy=0):
    for i,row in enumerate(src):
        d=dest[i+dx]
        for j,u in enumerate(row):
            d[j+dy]+=u


def stress_identity(L,ev,K,single):
    """Return rational part of identity and two parts of Ward-contracted T."""
    I=zero_matrix(L+1,L+1)
    T=[zero_matrix(L+3,L+3) for _ in range(2)]
    S,f,R=block_jets(L,2,K,False)
    for c in f:
        require(6+c>0,'stress denominator')
    d=L+len(f)
    jets=[[[sum(t*3**j for j,t in enumerate(row))] for row in A] for A in R]
    for i,(V,where) in enumerate(zip(ev,['x','h','y'])):
        if single and i:
            break
        p=expand(L,[[row[0]] for row in V],1,where,'y')
        addbiv(I,p)
        for s,A in enumerate(jets):
            t=expand(L,mul(V,A),1,where,'y')
            addbiv(T[s],t,2-i,i)
    return I,T


def lift_matrix(d,a,b,r,f):
    """Control numbers after multiplying by f then degree elevating to d."""
    require(d+1>=r+len(f)-1,'insufficient degree')
    B,_=bern(d,a,b)
    if len(f)==1:
        return [[f[0]*x for x in row[:r]] for row in B]
    return [[sum(x*y for x,y in zip(row[k:],f)) for k in range(r)] for row in B]


def tensor_grid(box,degs,U,fx,fy):
    """Bivariate Bernstein coefficients, with common positive box scale."""
    x0,x1,y0,y1=box
    dx,dy=degs
    X=lift_matrix(dx,x0,x1,len(U),fx)
    Y=lift_matrix(dy,y0,y1,len(U[0]),fy)
    return multiply(multiply(X,U),transpose(Y))


def bounds(box,degs,U,fx,fy):
    A,B=[tensor_grid(box,degs,u,fx,fy) for u in U]
    return [(lows(a,b),highs(a,b)) for row1,row2 in zip(A,B) for a,b in zip(row1,row2)]


def enclosure(box,degs,U,rx,ry,degree):
    if degree:
        views=[lowgrid(box,degs,U,x,y,degree) for x in rx for y in ry]
    else:
        views=[bounds(box,degs,U,x,y) for x in rx for y in ry]
    return [(min(v[0] for v in row),max(v[1] for v in row)) for row in zip(*views)]


def low_values(L,box,ev,od,ke,ko,single,stats=None,degree=0,ward=False):
    """Joint Bernstein enclosures. For degree>0, X may be replaced by a
    smaller value (see oddscalar.py). Y and Z need both bounds.
    """
    x0,x1,y0,y1=box
    require(F(1,2)<=x0<=x1<3 and F(1,2)<=y0<=y1<=3, 'outside low range')
    I,T=stress_identity(L,ev,ke,single)
    ta=bounds(box,(L+2,L+2),T,[1],[1])
    if not ward and min(v[0] for v in ta)<0:
        raise Reject('T')
    te,eapprox=exponential()
    # First three terms are epsilon in the even channel.
    S,F0,R=block_jets(L,0,ke,False)
    fe=denominator(S,F0,y0)
    e0=contract(R,ev[:1] if single else ev)
    e=[]
    for term,where in zip(e0,('x','h','y')):
        e.append([expand(L,v,L+len(fe),where,'y') for v in term])
    fs=[1]
    if not single:
        require(y0>F(1,2),'mixed scalar pole')
        S,F0,A=block_jets(L,0,ko,True)
        fs=denominator(S,F0,x0)
        require(all(2*x0+c>0 for c in F0),'sigma pole')
        if degree and L>=17:
            # Replace X by a lower polynomial. This only lowers the low sum,
            # because its multiplier t^2 is nonnegative in every test.
            from oddscalar import lower_sigma
            f,W=lower_sigma(L,ko,od)
            require(f==F0,'known odd factors')
            c=expand(L,W,L+len(fs),'h','x')
            Z=[c,zero_matrix(len(c),len(c[0]))]
        else:
            S1,F1,B=block_jets(L,0,ko,True,True)
            require(S==S1 and F0==F1,'different alternating scale')
            # od[0],od[1] evaluate even,odd j respectively.
            # Half-sum contracts with A and half-difference with B.
            Z=[]
            for a,b in zip(A,B):
                c=[[r+s for r,s in zip(u,v)] for u,v in zip(a,b)]
                d=[[r-s for r,s in zip(u,v)] for u,v in zip(a,b)]
                from compact import packed
                dot=packed if L>=11 else mul
                t=dot(od[0],c)
                q=dot(od[1],d)
                v=[[(r+s)//2 for r,s in zip(u,w)] for u,w in zip(t,q)]
                require(all((r+s)%2==0 for u,w in zip(t,q) for r,s in zip(u,w)),
                        'alternating part not divisible')
                Z.append(expand(L,v,L+len(fs),'h','x'))
    dims=[(L+len(fs)-1,L+len(fe)-1)]
    dims.extend((len(u[0])+len(fs)-2,len(u[0][0])+len(eapprox[0])-2) for u in e)
    if not single:
        dims.append((len(Z[0])+len(eapprox[0])-2,len(Z[0][0])+len(fe)-2))
    if ward:dims.append((L+1+len(fs),L+1+len(fe)))
    degs=tuple(max(c) for c in zip(*dims))
    # Common denominator of true values, before taking signs, is
    # positive and proportional to fs(x) fe(y) te.
    if degree:
        i=lowgrid(box,degs,[I,zero_matrix(len(I),len(I[0]))],fs,fe,degree)
        idv=[q*te for q,z in i]
    else:
        i=tensor_grid(box,degs,I,fs,fe)
        idv=[q*UNIT*te for row in i for q in row]
    E=[enclosure(box,degs,U,[fs],eapprox,degree) for U in e]
    if not single:
        O=enclosure(box,degs,Z,eapprox,[fe],degree)
        E[0]=[(a+c,b+d) for (a,b),(c,d) in zip(E[0],O)]
    if stats is not None:
        stats[2]+=len(idv)
    if ward:
        from stress import ward_controls
        return idv,E,ward_controls(L,ke,T,box,degs,fs,fe,te,degree)
    return idv,E
