"""Check the polar polynomial map and arithmetic on small examples."""
from polar import *
from math import comb,atan
from fractions import Fraction as F

def check(value,kind,domain,grid):
    d=e.degrees(domain)
    B=[]
    for p,n in zip(value,d):
        B.append([comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1)])
    v=grid
    for row in B[::-1]:
        v=[sum(a*b for a,b in zip(row,v[i:i+len(row)])) for i in range(0,len(v),len(row))]
    require(len(v)==1,'full collapse')
    a,b,c,d=domain[4:8]
    t=a+value[2]*(b-a);u=c+value[3]*(d-c)
    truth=t*t+u*u if kind is None else u-kind*t
    require(v[0]==truth,'Bernstein map')

def test():
    n=0
    for extra in ((),(F(9,10),F(19,20))):
        domain=tuple(map(F,['.51','.53','1.38','1.44','1.04','1.09','1.42','1.56']))+extra
        for kind in (None,F(3,2),F(7,5)):
            grid=controls(domain,kind)
            for i in range(11):
                value=[F((i*q)%11,10) for q in (2,5,7,8,9)][:len(domain)//2]
                check(value,kind,domain,grid)
                n+=1
        good={'a':[-e.SCALE]*len(grid)}
        certify(domain,'norm2',F(6),1,{'a':e.DEN},good)
        for w in (0,-1,3*e.DEN):
            try:certify(domain,'norm2',F(6),1,{'a':w},good)
            except ArithmeticError:pass
            else:raise ArithmeticError('incorrect multiplier accepted')
    print('PASS rational point reconstruction',n,'and 6 altered-weight checks')
    for v in (F(1,5),F(1,3),F(1,2)):
        a,b=atan_small(v)
        require(a<b and b-a==v**81/81,'atan error')
    for j in range(1,200):
        v=F(100+j,100)
        a,b=angle(v)
        require(0<b-a<F(1,10**24) and abs(float(a)-atan(float(v)))<1e-15,'angle')
    print('PASS numerical angle comparison at 199 slopes and rational remainder checks')

if __name__=='__main__':test()
