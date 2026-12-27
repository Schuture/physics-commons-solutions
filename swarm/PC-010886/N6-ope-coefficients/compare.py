"""Exact comparisons with decimal inputs for diagnostics. No numerical
estimate is read by the proof, and reported error bars are not enclosures."""
from fractions import Fraction as F
from math import isqrt
from radial import require
from verify import show,RJOINT,OJOINT,NGRJOINT,NGOJOINT
prior=(F(43,50),F(6,5))
estimates=[('lambda_sse',F('1.05185373'),F('0.00000011')),
           ('lambda_eee',F('1.53244304'),F('0.00000058'))]

def close(v,digits=5):
    scale=10**digits
    g=(v*scale).__floor__()
    return '['+show(F(g,scale))+', '+show(F(g+1,scale))+']'

def exact_new(name,rectangle,p):
    print(name)
    print('dimension widths',show(rectangle[1]-rectangle[0]),show(rectangle[3]-rectangle[2]))
    for (key,x,q),u,v in zip(estimates,p[::2],p[1::2]):
        require(u<x-q<x+q<v,'comparison')
        print(key,show(u),show(v),'width',show(v-u))
        print('center distances to lo, hi',show(x-u),show(v-x))
        print('width as percent of central estimate in',close(100*(v-u)/x))
        print('width divided by twice quoted uncertainty in',close((v-u)/(2*q),2))
    a,b=p[:2]
    x,y=prior
    require(x<a*a and b<y,'strict improvement over #4312')
    den=10**20
    r=isqrt((den*den*x.numerator)//x.denominator)
    require(F(r,den)**2<=x<F(r+1,den)**2,'prior radical')
    lo=(y-F(r+1,den))/(b-a)
    hi=(y-F(r,den))/(b-a)
    require(close(lo,3)==close(hi,3),'increase radical precision')
    print('ratio of old to new lambda_sse widths in',close(lo,3))
if __name__=='__main__':
    exact_new('with even spin-two gap',RJOINT,OJOINT)
    exact_new('without spin-two input',NGRJOINT,NGOJOINT)
