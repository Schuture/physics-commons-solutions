"""Certify the six-site splittings with exact characteristic polynomials.
The decimal data are proposed interval centers from our mpmath calculation.
The proof uses rational endpoints and Hermitian real-rootedness only.
"""
import sys
from fractions import Fraction
import sympy as sy
from flint import fmpz_mat,fmpq,fmpq_poly
from fermion import sector

if not __debug__:
    raise RuntimeError('Enable assertions')


def rational(text):
    v=Fraction(text)
    return fmpq(v.numerator,v.denominator)


centers={'0.36':('0.996379997991','-0.0708734832976','0.911711198174'),
         '0.3':('1.01832186421','-0.0322046509847','0.941665056471'),
         '0.25':('1.02220791276','-0.0148330965112','0.959979003435'),
         '0.2':('1.01892442402','-0.00583529945518','0.974282988999'),
         '0.17':('1.01528600597','-0.00298337410594','0.981298711088'),
         '0.14':('1.01125963898','-0.00134793505852','0.987219901106'),
         '0.12':('1.00863191834','-0.000720232253014','0.990562615492'),
         '0.1':('1.0062028121','-0.000344331453582','0.993414973341'),
         '0.08':('1.00407768571','-0.000140031126637','0.99576784624'),
         '0.06':('1.00234045601','-0.0000440588066491','0.997611183146')}


def matrix(y,p):
    s=sy.Rational(y)
    links=[(0,4,1),(3,5,sy.Rational(1,2))]+[(i,(i+1)%4,s**3) for i in range(4)]
    A,D,_=sector(6,links,p,5-p)
    H=A+D/s**10
    d=2*int(s.p)**10*int(s.q)**3
    B=H*d
    assert B==B.T and all(v.is_Integer for v in B)
    C=fmpz_mat([[int(v) for v in row] for row in B.tolist()]).charpoly()
    # Restore the energy variable.
    return fmpq_poly(C)(fmpq_poly([0,d]))


def below(P,c):
    q=P(fmpq_poly([c,-1]))
    assert q[0]!=0
    signs=[v>0 for v in q if v]
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def lowest(P):
    # A trial lower endpoint found by Newton steps from below.
    # Only the final two sign counts are used to certify the bracket.
    L=fmpq(-8)
    k=1<<172
    D=P.derivative()
    for _ in range(500):
        d=-P(L)/D(L)
        assert d>0
        if d<=fmpq(2,k):
            break
        L+=fmpq((k*d).floor(),k)
    U=L+fmpq(1024,k)
    assert below(P,L)==0 and below(P,U)==1
    return L,U


def run(text):
    y=rational(text)
    P5=matrix(text,5)
    P4=matrix(text,4)
    L,U=lowest(P4)
    assert below(P5,U)==0
    P3=matrix(text,3)
    assert below(P3,L)==1 and below(P3,U)==2
    high,low,other=map(rational,centers[text])
    j=4*y**12/3
    error=fmpq(1,10**11)
    for z,unit,idx in [(low,j,0),(high,j,2),(other,y**10,3)]:
        # Shrink both ends so that any quartet level in [L,U] works.
        lo,hi=U+(z-error)*unit,L+(z+error)*unit
        assert lo<hi and below(P3,lo)==idx and below(P3,hi)==idx+1
        if idx<3:
            assert below(P4,lo)==below(P4,hi)==int(idx==2)
    print('PASS',text,'upper, lower, next',*centers[text],'each to 1e-11',flush=True)


if __name__=='__main__':
    for y in (sys.argv[1:] or centers):
        run(y)
