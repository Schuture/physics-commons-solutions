"""Exact square tests. Rational spectral filter, no trial eigenvectors."""
import sympy as s
from fermion import cycle
q = s.Rational
if not __debug__:
    raise RuntimeError("Enable assertions")


def neg(H):
    """Number of negative eigenvalues by Descartes, excluding zero pivots
    only for the determinant of H.  All coefficients exact."""
    assert H == H.T
    # Positive eigenvalues of -H are exactly the negative ones we want.
    _, Hz = H.to_DM().clear_denoms(convert=True)
    p = (-Hz).charpoly()
    assert p[-1] != 0
    signs = [bool(u>0) for u in p if u!=0]
    return sum(x!=y for x,y in zip(signs,signs[1:]))


def below(A,c):
    return neg(A-q(c)*s.eye(A.rows))


def check():
    T,D,Z = cycle(2,1)
    Tq,Dq,_ = cycle(3,0)
    assert Dq == s.zeros(4)
    lo, hi = q('28.01760'),q('28.01762')
    e1,e2 = '-1.78077642','-1.78077639'
    assert [below(Tq,c) for c in [e1,e2,'-1']] == [0,1,1]
    for t,pair in [(lo,[1,2]),(hi,[0,1])]:
        A=T+t*D
        assert [below(A,c) for c in ['-1.8',e1,e2,'-1.68','-1']] == [0,*pair,3,3]
    print('Bracket verified by characteristic polynomials.')
    # Filter R = [I + (5 H + 8.7 I)^16]^{-1}. Count eigenvalues
    # of R Z R above c by congruence, without inverting rational matrices.
    H=T+(lo+hi)*D/2
    I=s.eye(H.rows)
    B=(I+(5*H+q('8.7')*I)**16)**2
    assert q('.30')**16 < q('1e-8') and q('1')/q('3.7')**16 < q('1e-8')
    for i,z in enumerate(Z):
        def above(c):
            return neg(q(c)*B-z)
        if i in (0,3):
            # a negative eigenvalue of magnitude in (.38,.38521)
            c,d,m='-.38521','-.38','.40672'
        else:
            # a positive eigenvalue in (.19,.19461)
            c,d,m='.19','.19461','.33311'
        assert above(c)>above(d) and above(m)>0
        spread=q(m)-max(abs(q(c)),abs(q(d)))
        assert spread>q('.02150')
        print('site',i,'eigenvalue in',c,d,'and one above',m)
    assert 3*q('1e-5')**2/q('.68')**2 < (q('.000026')-q('1e-8'))**2
    assert q('.02150')/2-q('.000026') > q('.01072')
    print('Rational filter and perturbation inequalities passed.')
    for u,v,cs,counts in [
        (2,2,['-.4'],[1]), (3,1,['-.4'],[0]),
        (2,1,['-1.97'],[1]), (3,0,['-1.97'],[1])]:
        A,D,_=cycle(u,v,1)
        assert [below(A+24*D,c) for c in cs]==counts
    print('Uniform square at 24 verified by level counts.')
    # Failure of the written contacts.md size estimate for L=8r+2.
    L=8*(10**8)+2
    assert 24**2*L*16>10**12
    print('Path upper bound exceeds 1/4 for r=10^8.')


if __name__ == '__main__':
    check()
