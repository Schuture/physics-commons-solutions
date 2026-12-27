"""Second path from an integer functional to sign inequalities.

Uses the ordinary angular-power recurrence. Does not import Arb or any
module belonging to the main check or to the search.
"""
from functools import lru_cache
from math import comb
from equations import ensure,moments,monomials,derivatives,table
from dyadic import Q,Matrix,Approx,Forms,scale,quad,constant,linear,horner,light_factor
from control import Check

GRID=10**9


@lru_cache(None)
def shift(n):
    """Nonnegative change x=5/2+z, scaled by 2^n."""
    return Matrix([[(comb(j,i)*5**(j-i))<<(n-j+i) if j>=i else 0
                    for j in range(n+1)] for i in range(n+1)])


def between(n,a,b):
    """Homogeneous change x=((a-1/2)+(b-1/2)z)/(1+z). Inputs on grid."""
    lo=a-GRID//2
    hi=b-GRID//2
    ensure(0<=lo<hi)
    # x^i (1+z)^n GRID^n.
    return Matrix([[GRID**(n-i)*sum(comb(i,j)*comb(n-i,k-j)*lo**(i-j)*hi**j
                    for j in range(min(k,i)+1)) for i in range(n+1)] for k in range(n+1)])


def tail(L,K):
    """Direct homogeneous expansion in u,1-u and v,1-v. The positive
    binomial weights are incorporated in each row, with no division."""
    h=L//2
    return Approx(Matrix([[scale(K**(a+2*b)*comb(a+2*b,i)*comb(h-b,j))
                           for a,b in monomials(L)] for i in range(L+1) for j in range(h+1)]),0)


def prepare(ell,L,K):
    """Tables indexed by x power, then q power, then E^a J^b."""
    den,V=moments(ell,L,K)
    n=den.degree()+L+1
    N=len(V[0][0])
    def block(sign):
        u=2*sign
        return Approx(Matrix([[quad(r[u][p][i],r[u+1][p][i]) for r in V]
                              for i in range(n) for p in range(N)]))
    X,Y=block(0),block(1)
    even=None
    if ell%2==0:
        even=Approx(Matrix(X.Z.tolist()[N if ell else 0::N]))
        ensure(even.Z.nrows()==n-int(ell>0))
    return den,even,(n,X,Y)


class Model:
    def __init__(self,L,K):
        self.L=L
        self.K=K
        self.terms=monomials(L)
        ensure(len(table(L,0))==len(table(L,1)))
        self.n=len(table(L,1))
        self.tail=tail(L,K)
        self.even={}
        self.odd={}
        for j in range(K-1):
            den,E,O=prepare(j,L,K)
            if j==0:self.den=den
            if j%2==0:self.even[j]=E
            self.odd[j]=O


def weights(M,index,alpha):
    h=M.n
    pol=derivatives(M.L,alpha[h*index:h*(index+1)],int(index!=4))
    return Approx(Matrix([[quad(0,w[k]) if a%2 else scale(w[k])
                           for k in range(M.L+1)] for (a,b),w in zip(M.terms,pol)]))


def restrict(test,vec,rays):
    if not rays:
        test.sign([[x] for x in vec],'unrestricted light')
        return
    def integer_pair(a,b):
        x,y=Q(a),Q(b)
        s=x.denominator*y.denominator
        return int(x*s),int(y*s)
    a,b=integer_pair(*rays[:2])
    c,d=integer_pair(*rays[2:])
    ensure(a*d-b*c!=0)
    x,w,z=vec
    test.sign([[x*a*a+w*a*b+z*b*b]],'first ray')
    test.sign([[x*c*c+w*c*d+z*d*d]],'second ray')
    test.sign([[x*(2*a*c)+w*(a*d+b*c)+z*(2*b*d)]],'between rays')


def pole_forms(K,q,h):
    """Polynomial parts of q^i/(q-1/4)^2, i=0,...,K-1."""
    t=q.t
    parts=[constant(t,0),constant(t,0)]
    for i in range(2,K):
        parts.append(parts[-1]*q+constant(t,Q(i-1,4**(i-2))))
    return Forms([p*v for p in parts for v in h])


def magnitude_shift(vec,unit,coord,target):
    """Return c^2 times a light form with diagonal shift unit/c^2.
    unit has already been brought to the same units as vec.  Multiply
    through by the squared denominator, doing only integer scalings.
    """
    c=Q(target)
    ensure(c>0 and coord in (0,1))
    ret=[v*int(c.numerator)**2 for v in vec]
    ret[2*coord]+=unit*int(c.denominator)**2
    return ret


def run(M,row,extra=1,detail=False,extra_scalars=None):
    L,K=M.L,M.K
    t=row['t']+extra
    a,b,c,d=row['box']
    u,v,w,z=[Q(x,GRID) for x in row['box']]
    s=linear(t,(u+v)/2,(v-u)/2,0)
    e=linear(t,(w+z)/2,0,(z-w)/2)
    h=linear(t,(u+v+w+z)/4,(v-u)/4,(z-w)/4)
    q=(e-s)*(e-s)
    x=s-constant(t,Q(1,2))
    y=e-constant(t,Q(1,2))
    alpha=row['alpha']
    mixed=len(alpha)==5*M.n
    ensure(mixed or len(alpha)==M.n,'size')
    test=Check(t)
    A=weights(M,0,alpha)
    F=[A]
    V=[Forms(s.power_list(L))]
    if mixed:
        B,C,D,H=(weights(M,i,alpha) for i in range(1,5))
        F.extend([C+H,B])
        G=C-H
        hp=h.power_list(L)
        V.extend([Forms(hp),Forms(e.power_list(L))])
        QH=Forms([u*v for u in q.power_list(K-1) for v in hp])

    def even(R):
        return [(R@f).apply(r) for f,r in zip(F,V)]
    def odd(R):
        n,P,T=R
        return ((P@G)+(T@D)).repack(n)
    unit=sum(f.only(0).apply(r)[0] for f,r in zip(F,V))
    ope=row.get('ope')
    if ope is not None:
        ensure(mixed and 'wedge' in row and a>GRID//2 and ope[1] in (-1,1))
        test.sign([[unit*ope[1]]],'signed identity')
    else:test.sign([[unit]],'identity')
    test.sign(even(M.tail),'even state tail',slab=True)
    if mixed:
        for sign,f in enumerate((G+D,G-D)):
            test.sign([ (M.tail@f).apply(V[1]) ],('odd state tail',sign),slab=True)
    E=even(M.even[0])
    if mixed:
        bracket=[horner(vals,y) for vals in E]
        den=[constant(t,p) for p in M.den.coeffs()]
        raw=odd(M.odd[0])
        part=raw.apply(QH)
        if a==GRID//2:
            residue=raw.only(0).apply(pole_forms(K,q,hp))
            test.sign([residue],'pole quotient')
            mult=horner(den[1:],x)
            part=part[1:]
        else:mult=horner(den,x)
        Z=[v*mult for v in bracket]
        Z[0]+=horner(part,x)*horner(den,y)*light_factor(e-s)
        if ope is not None:
            cleared=unit*mult*horner(den,y)*light_factor(e)
            Z=magnitude_shift(Z,cleared,ope[0],ope[2])
        restrict(test,Z,row.get('wedge'))
    else:
        test.sign(E,'single light',change=between(len(E[0])-1,c,d))
    if detail:print('light and tails done',test.count,test.splits,flush=True)
    test.sign(E,('even',0),change=shift(len(E[0])-1))
    for ell in range(2,K-1,2):
        test.sign(even(M.even[ell]),('even',ell))
    if detail:print('even done',test.count,test.splits,flush=True)
    if mixed:
        for ell in range(K-1):
            data=odd(M.odd[ell]).apply(QH)
            test.sign([data],('odd',ell),change=None if ell else shift(len(data)-1))
    ensure(test.count==K//2+(4+(K-1)+(3 if 'wedge' in row else 1)+int(a==GRID//2)
                          if mixed else 3),'group count')
    if extra_scalars is not None:
        # Optional additional checks for Section 16. Use the unmodified
        # scalar arrays, also on tiles meeting the shortening point.
        low=raw.apply(QH) if mixed else None
        pole=raw.only(0).apply(pole_forms(K,q,hp)) if mixed else None
        extra_scalars(test,M,row,unit,E,low,pole)
    return test.count,test.splits,test.deepest
