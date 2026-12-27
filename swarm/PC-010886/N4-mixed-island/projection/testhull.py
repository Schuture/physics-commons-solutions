import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hull import *
from itertools import product

def tests():
    c=[(Q(1,2),Q(5,8)),(Q(5,4),Q(33,20)),(Q(4,3),Q(3,2)),(Q(7,8),Q(5,4))]
    b=(Q(13,10),Q(8,5))
    p=magnitudes(c,b)
    cnt=0
    for i,j in product(range(21),repeat=2):
        r=sum(t*z for t,z in zip(c[2],(20-i,i)))/20
        w=sum(t*z for t,z in zip(b,(20-j,j)))/20
        base=(c[0][0],c[1][1],r,(r/w)**2)
        X=normalized(c,base)
        need(physical(c,X)==base and all(value(f,X)<=0 for f in p))
        cnt+=1
    print('Exact squared magnitude implications',cnt)
    z=points([])
    need(len(z)==16 and area(polygon(z))==4)
    z=points([[0,1,-1,0,0]])
    need(len(z)==12 and area(polygon(z))==2)
    # Extend the square with x>=z-1 and y>=-z. Eliminate z to
    # get x+y>=-1 on [-1,1]^2, hence area 7/2.
    z=points([[-1,-1,0,1,0],[0,0,-1,-1,0]])
    w=polygon(z)
    need(len(w)==5 and area(w)==Q(7,2))
    # The simplex x_i>=0, sum x_i <=1.
    z=points([[0]+[-int(j==i) for i in range(4)] for j in range(4)]+[[-1,1,1,1,1]])
    need(len(z)==5 and area(polygon(z))==Q(1,2))
    print('Four exact projected areas OK')
if __name__=='__main__': tests()


def test_reciprocal():
    from hull import reciprocal,need
    from fractions import Fraction
    from flint import fmpq as Q
    n=0
    for a in [Q(1),Q(2,3),Q(1,2),Q(17,11),Q(4,25),Q(12345678,10000000)]:
        for h in [Q(0),Q(1,17),Q(2)]:
            for d in [1,3,11]:
                l,r=[Q(str(Fraction(t))) for t in reciprocal(1/(a+h)**2,1/a**2,d)]
                need(l<=a<l+Q(1,10**d) and r-Q(1,10**d)<a+h<=r)
                n+=1
    print(n,'inverse square-root comparisons OK')


if __name__=='__main__':test_reciprocal()
