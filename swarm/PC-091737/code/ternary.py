"""Exact structural and optical checks for the cubic tritter results."""
from itertools import product,combinations
from math import prod
from fractions import Fraction as Q
from collections import defaultdict
import sympy as sp

def constants():
    z=Q(1,10**6); l=Q(6,5); p=Q(2,9); a=Q(1,1000); b=Q(1,100)
    o0=l*p*((1+z)*(1+a)**2-1)
    o1=l*((1+z)*((1+a)**2+2*p*b*(1+a))-1)
    e=l/100*((1+z)*(1+a+b)**2-1)
    f=2*Q(5,6)**64
    assert l**64>100 and 18**32768*2**32768<2**200000
    assert Q(2,3)*l*(1+z)*(1+a+b)**3<Q(5,6)
    assert all(x<y/10**5 for x,y in zip((o0,o1,e,f),(54,780,27,2)))
    assert o0+e+f<a and o1+e+f<b
    assert Q(71,100)/(1-34*(Q(1,256)+Q(1,1024)))<Q(9,10)
    print('tree and perturbation inequalities passed')

def residues():
    # K4. Check all sectors for all triple states, then sectors with two two-photon states.
    E=list(combinations(range(4),2))
    ports=[[e for e in E if i in e] for i in range(4)]
    triple=[(1,1,1),(3,0,0),(0,3,0),(0,0,3)]
    double=[(2,0,0),(0,1,1)]
    for data in [[triple]*4,[triple,triple,double,double]]:
        sectors=defaultdict(list)
        for y in product(*data):
            T=tuple(y[i][ports[i].index(e)]+y[j][ports[j].index(e)] for e in E for i,j in (e,))
            sectors[T].append(y)
        counter=[0]*3
        for T,ys in sectors.items():
            groups=defaultdict(list)
            for y in ys: groups[tuple(tuple(a%3 for a in x) for x in y)].append(y)
            assert len(groups)<=2
            used=set()
            for R,vs in groups.items():
                varying={i for i in range(4) if len({y[i] for y in vs})>1}
                assert not used.intersection(varying)
                used.update(varying)
                for k,e in enumerate(E):
                    i,j=e
                    if len({y[i][ports[i].index(e)] for y in vs})>1:
                        assert T[k]==3 and i in varying and j in varying
                        for y in vs:assert max(y[i][ports[i].index(e)],y[j][ports[j].index(e)])==3
                counter[2]+=len(vs)
            counter[len(groups)-1]+=1
        print('K4 rigid, flexible, assignments',*counter)
    # An even cycle with a fixed extra port at each vertex, free cases include both sign choices.
    for n in range(3,10):
        hits=0
        for x in product([0,1],repeat=n):
            if all(x[i]!=x[i-1] for i in range(n)):hits+=1
        assert hits==(2 if n%2==0 else 0)
    print('residue sign cycles',7)

def local():
    u,v,w=sp.symbols('u v w')
    x=sp.Matrix([u,v,w])
    I=sp.I
    root=(-1+I*sp.sqrt(3))/2
    F=sp.Matrix([[root**(i*j)/sp.sqrt(3) for i in range(3)] for j in range(3)])
    U=2*sp.ones(3)/3-sp.eye(3)
    def pg(M,columns):
        y=M.T*x
        return sp.Poly(sp.expand(prod(y[j] for j in columns)),u,v,w)
    def shifts(P):
        L=[sum(abs(a)*sp.sqrt(prod(sp.factorial(q) for q in r))
           for r,a in P.terms() if r[0]==l) for l in range(4)]
        return [sp.simplify(sum(L[j]*L[j+d] for j in range(4-d))) for d in range(1,4)]
    assert shifts(pg(F,range(3)))==[2*sp.sqrt(sp.Rational(2,27)),sp.sqrt(sp.Rational(2,27)),sp.Rational(4,9)]
    for cols in combinations(range(3),2):
        P=pg(F,cols)
        for i in range(3):
            assert sp.simplify(P.coeff_monomial(x[i]**2)+P.coeff_monomial(x[(i+1)%3]*x[(i+2)%3]))==0
    h=shifts(pg(U,range(3)))[0]
    assert h>sp.Rational(3,2) and h*sp.Rational(9,10)**3>1
    print('full reflection shift',h)
    # Two-site mask mean and final rejection identity with unequal draw norms.
    p=sp.Rational(1,4)
    f=sp.Matrix([1,0])
    target=sp.Matrix([sp.Rational(4,5),sp.Rational(3,5)*I])
    g=[sp.Rational(4,5)*f,4*f/5+(target-4*f/5)/p]
    weights=[1-p,p]
    gates=sp.Matrix([[I**(i*j) for j in range(4)] for i in range(4)])/2
    mean=sp.zeros(4,1)
    mix=sp.zeros(4,1)
    for i,j in product(range(2),repeat=2):
        v=gates*sp.kronecker_product(g[i],g[j])
        mean+=weights[i]*weights[j]*v
        mix+=weights[i]*weights[j]*v.multiply_elementwise(v.conjugate())
    assert mean==gates*sp.kronecker_product(target,target)
    mass=0
    for a,b in zip(mean,mix):
        q=sp.simplify(a*sp.conjugate(a)/b)
        assert 0<=q<=1
        mass+=q*b
    assert sp.simplify(mass)==1
    print('coherent mask acceptance passed')

if __name__=='__main__':
    constants()
    local()
    residues()
