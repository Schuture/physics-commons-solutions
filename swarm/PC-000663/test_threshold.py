"""Exact rational identities and floating-point checks of the threshold law."""
from itertools import product
import numpy as np
import sympy as s
from scipy.linalg import eigh
from test_bulk import d4,quotient
from test_chain import spins,hamiltonian,exchange

def numer(a,b):
    end=(8*a*a*b*b+8*a*a-16*a*b**3-12*a*b+8*b**4+6*b*b+5)
    mid=2*(4*a**4-8*a**3*b+8*a*a*b*b+5*a*a-8*a*b**3-10*a*b+4*b**4+5*b*b+2)
    disc=(a-b)**2*((4*a*b+5)**2+16*(a-b)**2-12)+4*a*b+8
    return end,mid,disc

def single(x):
    return .25*(1/(1+x*x)+(x*x+2)/(x**4+4))

def pair3(x,y,j):
    v=0.
    for c,d in product([0,1],repeat=2):
        for sig in (1,-1):
            e,m,D=numer(c+sig*x,d+sig*y)
            v+=(e if j==0 else m)/(D*8.)
    return v

def pair4(x,y):
    v=single(x)
    for c,d in product([.5,-.5],repeat=2):
        v+=quotient(d4,x+c,y+d)/16
    return v

def symbolic():
    a,b,z=s.symbols("a b z")
    r=s.Rational(1,2)
    H=s.Matrix([[a,r,0],[r,0,r],[0,r,b]])
    v=[H**k for k in range(5)]
    g=s.Matrix(3,3,lambda i,j:s.expand(s.trace(v[i+j])))
    f=numer(a,b)
    assert s.expand(16*g.det()-f[2])==0
    for j in (0,1):
        q=s.Matrix([v[i][j,j] for i in range(3)])
        t=s.Matrix.vstack(s.Matrix.hstack(g,q),s.Matrix.hstack(q.T,s.Matrix([[1]])))
        assert s.expand(16*t.det(method="domain-ge")-f[j])==0

    # Expand rational function with a=c+z/y,b=d+y in 1/y.
    def tail(top,bot,c,d):
        D=s.degree(bot,b)
        def cf(T):
            T=s.Poly(T,b)
            p=T.nth(D); q=T.nth(D-1); t=T.nth(D-2)
            return [u.subs(a,c) for u in [p,s.diff(p,a)*z+q,
                s.diff(p,a,2)*z*z/2+s.diff(q,a)*z+t-d*q]]
        t=cf(top); k=cf(bot)
        out=[0]*3
        for i in range(3):
            out[i]=s.expand((t[i]-sum(out[l]*k[i-l] for l in range(i)))/k[0])
        return s.Matrix(out)
    polys=[-3*(4*z+1)**2/256,-(48*z*z+24*z-77)/256,-(12*z*z-1)/64]
    for j in [0,1]:
        u=sum((tail(f[j],f[2],c,d) for c,d in product([0,1],repeat=2)),s.zeros(3,1))/4
        u[1]=0      # one-up and one-down contributions symmetrize
        assert (u-s.Matrix([s.Rational(3,8),0,polys[j]])).applyfunc(s.expand)==s.zeros(3,1)
        value=sum(s.Rational(numer(c,d)[j],4*numer(c,d)[2])
                  for c,d in product([0,1],repeat=2))
        print("adjacent j",j,"zero offsets",value,"quadratic",s.factor(u[2]))
    E=d4(a,b)
    u=sum((tail(s.expand(E[0]),s.expand(E[1]*E[2]),c,d)
           for c,d in product([-r,r],repeat=2)),s.zeros(3,1))/16
    assert (u-s.Matrix([0,0,s.Rational(1,64)])).applyfunc(s.expand)==s.zeros(3,1)
    D=quotient(d4,r,r)/4+s.Rational(3,8)
    print("separated zero offsets",D,"quadratic",s.factor(u[2]-3*z*z/16))
    F=(1/(1+z)+(z+2)/(z*z+4))/4
    deriv=s.cancel(s.diff(F,z))
    assert s.cancel(deriv+(2*z**4+6*z**3+13*z*z-4*z+12)/(4*(z+1)**2*(z*z+4)**2))==0
    assert deriv.subs(z,0)==s.Rational(-3,16)
    print("log threshold coefficient",float(2*(s.sqrt(15)+s.sqrt(3))/3))
    for t in [0.,-.25,.23,-1.65,1.9]:
        for y in [-300.,500.]:
            q=[pair3(t/y,y,0),pair3(t/y,y,1),pair4(t/y,y)]
            jerr=max(abs((u-3./8)*y*y-float(p.subs(z,t))) for u,p in zip(q,polys))
            assert jerr<.002

def plateau(H,j):
    n=int(np.log2(len(H))); x=spins(n)
    M=x.sum(axis=1)
    p=0.
    for mag in np.unique(M):
        mask=np.flatnonzero(M==mag)
        E,Q=eigh(H[np.ix_(mask,mask)])
        p+=np.sum(1-((Q*Q).T@x[mask,j])**2)
    return p/len(H)

def compare():
    # One direct exchange and two other field combinations on different scales.
    # Compare the order-1/R^2 deviations including their signs.
    for j,edge,expect in [(1,2,lambda z:-3*(4*z+1)**2/256),
            (2,2,lambda z:-(48*z*z+24*z-77)/256),
            (2,3,lambda z:-(12*z*z-1)/64),(1,None,lambda z:-3*z*z/16)]:
        mx=0.
        for r in [12.,24.,48.,96.]:
            errs=[]
            for z in [-.6,.33,1.3]:
                W=r**2
                h=W*np.array([2.3,.0,.0,-.91,1.75,-2.4])
                h[1]=z/r
                if edge==2: h[3]=r
                if edge==3: h[3]=h[4]+r
                if edge is None: h[4]=r
                H,D,B=hamiltonian(h)
                ideal=np.diag(D)+B[1]+(0 if edge is None else B[edge])
                val=plateau(ideal,j)
                pred=(pair3(z/r,r,j-1) if edge==2 else
                     pair4(z/r,r) if edge==3 else single(z/r))
                assert abs(pred-val)<1.e-8
                err=abs(r*r*(plateau(H,j)-.375)-expect(z))
                errs.append(err)
            mx=max(mx,r*max(errs))
        print("six sites, tag",j,"other bond",edge,
              "max scaled deviation %.7g; final deviation %.7g"%(mx,max(errs)))
        assert mx<12 and max(errs)<.05
    # Rank-one correction order and tests of nonadjacent swaps.
    for n in [5,6,7]:
        for g in [20.,40.,80.]:
            h=g*2.**np.arange(n)
            h[2]=h[1]+.22
            H=hamiltonian(h)[0]
            x=h[:-1]-h[1:]
            shift=-.25/x[0]-.25/x[2]
            assert abs(plateau(H,1)-single(x[1]+shift))<3./g**2
            h=g*2.**np.arange(n)
            h[3]=h[1]
            assert plateau(hamiltonian(h)[0],1)<.25+1/g
    print("adjacent detuning correction and nonadjacent swap losses passed")

if __name__=='__main__':
    symbolic()
    compare()
