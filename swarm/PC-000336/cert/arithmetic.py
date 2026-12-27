#!/usr/bin/env python3
"""Exact checks of quantitative margins in certificate.md and single.md.
No floating-point input is promoted to an exact physical coefficient.
The two witness integers and comparisons of the outputs are taken from
data/single.log and data/integrals.log, which are checked by replay.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import prod, factorial
import re
if not __debug__:raise RuntimeError("enable assertions")
here=Path(__file__).resolve().parent
data=here.parent/'data'
u=Q(1,2**53)
lo=Q(314159265358979323846,10**20)
hi=lo+Q(1,10**20)
def at(x,n):
    return sum((-1)**i*Q(1, (2*i+1)*x**(2*i+1)) for i in range(n))
assert lo<16*at(5,18)-4*at(239,19)<16*at(5,19)-4*at(239,18)<hi
def m(j):
    return Q(1,10**j)
def b(j):return 32*hi/prod(range(1,8+2*j,2))
def rounding(n):
    # Upper geometric majorant of (1+u)^n-1 (binomial coefficients <= n^j)
    assert n*u<1
    return n*u/(1-n*u)
def vertex():
    dot=Q(1,2**40)
    assert rounding(2049)<dot
    assert 432*(1+Q(17,2**21))+6+2<450
    assert 1400*8*u+13*rounding(5)<Q(1,2**38)
    assert dot*451*2<m(9)
    assert (2*46*m(9)+2*m(9))*3+Q(6,2**27)<Q(1,2**20)
    assert 1801+901+2048*dot<3000
    assert rounding(2)*(3000+901)+m(80)<dot
    assert 1024*rounding(2)<dot
    assert 2048*2050*dot<Q(1,2**17)
    assert Q(1,2**17)+Q(1,2**20)<Q(1,2**16)
    assert hi**48/factorial(48)+m(20)<Q(1,2*2**28)
    print('Vertex dot, operator error, Cholesky, margins verified.')
def source():
    # Differentiate trial polynomials by elementary single-term rules.
    rows=[list(map(int,s.split())) for s in (here/'trial.txt').read_text().splitlines()]
    P={tuple(r[:3]):tuple(map(lambda a:Q(a,1000),r[3:])) for r in rows}
    def part(d):return {e:a for e,a in P.items() if sum(e)==d}
    def size(H):return max(sum(map(abs,r)) for r in zip(*H.values()))
    def lap(H):
        out={}
        for e,a in H.items():
            for j,f in enumerate(e):
                if f<2:continue
                h=tuple(y-2*(i==j) for i,y in enumerate(e))
                d=out.setdefault(h,[Q(0)]*3)
                for i,x in enumerate(a):d[i]+=f*(f-1)*x
        return out
    sizes=[size(part(0)),size(lap(part(2)))/2,size(part(2)),
           size(lap(lap(part(4))))/8,size(lap(part(4)))/2,size(part(4))]
    assert size(P)<300 and all(q<k for q,k in zip(sizes,[8,7,51,58,438,231]))
    assert b(13)>m(18)
    assert (Q(52,10)+Q(55,80))<Q(59,10)
    mx=2*hi*Q(32,100)*Q(59,10)
    assert mx**2<146 and mx<13
    # rounding errors in sum of squared arguments, input through center
    assert (2*m(20)/lo+rounding(5))<6*u
    assert 146*((1+6*u)**2*(1+u)**3-1)<3*m(13)
    for i in range(5):
        assert b(i+10)/b(i)/2**10/factorial(10)<m(17)
        assert 32*m(20)/prod(range(1,8+2*i,2))+32*hi*m(50)<m(19)*b(i)
        assert 3*m(13)*b(i+1)/2+(4*rounding(22)+m(17))*b(i)<2*m(13)*b(i)
    assert all(b(j)<t for j,t in enumerate(map(Q,['1','.11','.01','.00075','.000051'])))
    bound=sum(x*b(j)*13**d for x,j,d in
        zip([8,7,51,58,438,231],[0,1,2,2,3,4],[0,0,2,0,2,4]))
    assert bound<600
    assert (1+6*u)**4*(1+u)**60-1<100*u
    assert 2000*Q('.022')*m(12)<5*m(11)
    assert 12*5*m(11)+2*6*2000*Q('.022')*rounding(4)<m(9)
    assert 480*m(9)**2<(3*m(8))**2
    print('l1 coefficient sums',*map(str,sizes),'majorant <',bound.numerator//bound.denominator+1)
def action():
    assert Q('1.001')*13*2*m(13)+127*rounding(162)+m(100)<m(11)
    assert 2*6*21*rounding(4)<2*m(13)
    assert 12*m(11)+12*128*rounding(4)<2*m(10)
    assert 3*6*6*21*rounding(20)<m(11)
    assert 22*2*m(9)+3*m(8)+Q(11,10)*m(7)<3*m(7)
    assert 21*3*m(8)+21**2*Q(1,2**40)+m(80)<m(6)
    assert m(6)+3*m(7)*21+100*(3*m(7))**2<Q(1,2**15)
    assert (400*2**24+513)*6*24*462088<2**127
    print('Maxwell action, source perturbation and directed residual padding verified.')
def quadrature():
    # exp(147.75) <= exp(148) < (2.719)^148
    assert sum(Q(1,factorial(j)) for j in range(10))+Q(2,factorial(10))<Q('2.719')
    assert Q('2.719')**148*2/2**300<m(25)
    assert 36**2*129**3<53000**2
    assert (2*hi*64)**2*sum(Q(j,100)**2 for j in [32,28,24])<197**2
    assert Q('3.16')**2<10
    xi=(11-2*Q('3.16'))/9
    assert xi**65*2/3/(1-xi)<m(17)
    assert 3*300**2*(m(20)*2+37*m(17))<m(8)
    assert hi**80/factorial(80)+m(20)+Q(1,2**81)<2*m(20)
    assert Q('3.2')**38/factorial(38)<m(20)
    assert sum(Q('3.2')**(2*i)/factorial(2*i) for i in range(19))<13
    assert 448*2*m(20)+2*u<m(14)
    assert Q('.35')/(4*448**2)>3*m(7)
    assert 6*m(16)/(3*m(7))<3*m(9)
    assert (1+3*m(9))**4*(1+6*m(16))**4*(1+u)**20-1<5*m(8)
    assert (1+2*m(10))**2*(1+5*m(8))**3*(1+m(14))**2*(1+u)**1700-1<m(6)
    assert 13*60*u+3*m(14)+m(20)<2*m(13)
    assert 5*32*4*m(13)+m(12)<2*m(10)
    assert 3*300**2*(1+u)*((1+2*m(14))**2-1)+m(9)<m(7)
    assert 2*m(6)/(1-m(6))+4*m(7)+2*m(9)<Q('.0002')
    print('Laurent tail, Chebyshev reciprocal, node, sum and quadrature margins verified.')
def end():
    a,b=map(int,re.search(r'contribution numerator (\d+) denominator (\d+)',
                           (data/'single.log').read_text()).groups())
    assert b==3*176**3*2**24 and 1000*a-962*b>0
    c,d=map(Q,re.search(r'maximum material \[([.0-9]+), ([.0-9]+),',
                          (data/'integrals.log').read_text()).groups())
    assert Q('.827')<c-Q('.0002') and c+Q('.0002')<Q('.828')
    assert Q('.999')<d-Q('.0002') and d+Q('.0002')<Q('1.001')
    assert Q('.094')/(2*lo)<Q('.015')
    for P,v in [(176,Q('.002')),(352,m(8))]:
        t=Q('.094')
        r=1/sum((t*P)**i/factorial(i) for i in range(120))
        z=612*(24*(1+r)/(1-r)**3+2/(1-r))*r/(1-t*Q('.64'))
        assert z<v
        print('P',P,'periodization upper <',str(v))
    assert 8*((Q('.962')-Q('.828'))/Q('1.001')-Q('.002')-m(6))>Q('1.05')
    assert 8*(1/Q('.015')+Q('.612')/Q('.015')**2)<25000
    assert Q('1.05')-25000*m(7)>Q('1.03')
    print('positive lower bound in (S1) verified from the witness outputs.')
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        data=Path(sys.argv[1])
    for fn in (vertex,source,action,quadrature,end):fn()
