"""Rational proof of the two determinants. Only standard-library fractions."""
from fractions import Fraction as F
from math import comb
def add(f,g):
    h=[F(0)]*max(len(f),len(g))
    for r in (f,g):
        for j,v in enumerate(r): h[j]+=v
    return h
def mul(*polys):
    f=[F(1)]
    for g in polys:
        h=[F(0)]*(len(f)+len(g)-1)
        for i,v in enumerate(f):
            for j,w in enumerate(g): h[i+j]+=v*w
        f=h
    return f
def check(f,level=0):
    if all(v>=0 for v in f) and f[0]>0:
        return (1, level)
    if level>10:
        raise ArithmeticError('polynomial sign not certified')
    # Recursively map [0,1] by t/(1+t), [1,infty) by 1+t, t>=0.
    d=len(f)-1
    x=[sum(f[k]*comb(d-k,i-k) for k in range(i+1)) for i in range(d+1)]
    y=[sum(f[k]*comb(k,i) for k in range(i,d+1)) for i in range(d+1)]
    n1,d1=check(x,level+1)
    n2,d2=check(y,level+1)
    return (n1+n2,max(d1,d2))
def det(u,left,right,special):
    a=F(259,1000)-u
    p,n=F(3,10)+a,F(3,10)-a
    b2=[0,n,n/p]
    num=[0,F(999,1000)]
    den=[F(1)]
    r=add([a+right],num)
    for v in special:
        # b^2 / (n+v+b^2/(p+num/den))
        s=add(mul([p],den),num)
        num,den=mul(b2,s),add(mul([n+v],s),mul(b2,den))
    lnum=add(num,mul([a+left],den))
    poly=add(mul(lnum,r),mul([-1],b2,den))
    print('energy',u,'determinant coefficients',*[str(x) for x in poly])
    print('positive on R >= 0 by',check(poly),'(leaves, depth)')
if __name__=='__main__':
    det(F(23,100),F(3,10),0,[F(3,10)])
    det(F(22,100),0,F(15,100),[F(15,100),0])
