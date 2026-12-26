"""Rational disk tests for zeros of the twisted exponential in XXX.
Complex numbers as pairs of integers, Euclidean norms bounded by l-infinity and l-one."""
from helix_heat import heat,coefficients
from math import factorial
from helix_trace import traces

def translated(p,a,b,v): # v^degree P((a+ib+u)/v)
    m=len(p)-1
    re,im=[p[-1]],[0]
    for j in range(m-1,-1,-1):
        r=[a*x-b*y for x,y in zip(re,im)]+[0]
        i=[b*x+a*y for x,y in zip(re,im)]+[0]
        for h,x in enumerate(re):
            r[h+1]+=x
            i[h+1]+=im[h]
        r[0]+=p[j]*v**(m-j)
        re,im=r,i
    return list(zip(re,im))

def check(C,t,e,a,b,v,d,rho,mult=1):
    p,h=heat(C,(t,1),e)
    m=len(p)-1;k=len(C)-1
    # |x| <= (|a+ib|+d)/v, |z|,|z^-1| <= 2|x|+1 <=rho^4
    assert v>0 and d>0 and b>d and rho>=1
    w=(rho**4-1)*v-2*d
    assert w>0 and 4*(a*a+b*b)<=w*w
    M=t*8*(1+rho)
    assert k+2>=2*M
    # Tail <= 2*M^(k+1)/(k+1)! for *normalized* exponential.
    L=translated(p,a,b,v)
    main=max(map(abs,L[1]))*d
    others=sum((abs(x)+abs(y))*d**i for i,(x,y) in enumerate(L) if i!=1)
    tail=2*mult*M**(k+1)*h*v**m
    q=factorial(k+1)
    print('t',t,'endpoint',e,'center',a,b,'denominator',v,'radius numerator',d,'rho',rho,'steps',k,'multiplicity bound',mult)
    print('upper bounds on other / main and tail / main, in thousandths',
          (1000*others+main-1)//main,(1000*tail+main*q-1)//(main*q))
    assert (main-others)*q>tail

def verify():
    C=coefficients(4,2,336)
    check(C,1,1,-34,14,1,1,3)
    check(C,3,2,-20,7,2,2,3)
    T=traces(4,2,336)
    check(T,3,1,-29,11,10,3,2,19)
    check(T,4,2,-48,13,10,3,2,19)
    U=traces(4,2,336,True)
    check(U,3,1,-29,9,10,3,2,81)
if __name__=="__main__":
    verify()

