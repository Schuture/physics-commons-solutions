"""Rate-matched linear camera control. Python standard library.
No quadrature. The bin edges and the estimator are rational.
See PREDICTION.md for all bounds and the definition of the forecast.
"""
from fractions import Fraction as Q
from math import factorial, comb
from functools import lru_cache
from folds import (P, D2, scale, mix, inverse, add, sub, ev, mm,
                   transpose, bernstein, sup, sqrt_up, abscoef)

# contiguous bins on [-16,16], 16 samples per diffraction unit
WIDTH = 16
XMAX = 16
B = XMAX*WIDTH
M = 15                         # u Taylor degree
L = 171                        # antiderivative Taylor degree
GRID = 10**30


def ratround(x,den):
    assert isinstance(x,Q)
    return Q(round(x*den),den)


def pi_bounds():
    # Machin identity
    def bounds(x):
        n=36
        y=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
        return y,y+x**(2*n+1)/(2*n+1)
    a,b=bounds(Q(1,5))
    c,d=bounds(Q(1,239))
    return 16*a-4*d,16*b-4*c


pi_lo,pi_hi=pi_bounds()
assert 3 < pi_lo < pi_hi < 4 and pi_hi-pi_lo < Q(1,10**45)
assert WIDTH % 4 == 0
den = WIDTH**L*factorial(L)*factorial(L+1)
# pi times CDF relative to 0, evaluated at (i-WIDTH*u/4)/WIDTH
factor = [0 if not l%2 else (-1)**(l//2)*2**l*
          (den//(WIDTH**l*factorial(l+1)*l)) for l in range(L+1)]
xlim = Q(XMAX)+Q(1,4)
etail = 2*(2*xlim)**(L+2)/factorial(L+3)
assert 2*xlim < (L+3)/2 and etail < Q(1,10**40)
err = (2*etail+Q(1,WIDTH)*Q(1,2)**(M+1)/factorial(M+1))/pi_lo
err += (pi_hi-pi_lo)/pi_lo+Q(M+1,GRID)
# sup error of one bin probability polynomial


def edge(i):
    powers = [i**s for s in range(L+1)]
    return [(-WIDTH//4)**s * sum(comb(l,s)*factor[l]*powers[l-s]
                                for l in range(s,L+1) if l%2) for s in range(M+1)]


def cheb(p):
    out = [Q(0)]*len(p)
    for i,x in enumerate(p):
        for j in range(i//2+1):
            out[i-2*j] += x*Q(comb(i,j)*(1+(2*j<i)),2**i)
    return out


def bins():
    right=[]
    a=edge(0)
    for i in range(1,B+1):
        b=edge(i)
        right.append([ratround(Q(y-x,den)/pi_lo,GRID) for x,y in zip(a,b)])
        a=b
    return [[z*(-1)**j for j,z in enumerate(row)] for row in right[::-1]]+right


@lru_cache(maxsize=4)
def estimator(m=4):
    assert m in range(1,5)
    probs=bins()
    C = [cheb(p) for p in probs]
    # diagonal weighting by zero-order Chebyshev coefficient
    assert all(c[0]>err for c in C)
    small = [[ratround(x/c[0],10**24) for x in c[1:m+1]] for c in C]
    # choose the weights to be a left inverse on the retained coordinates
    H = mm(transpose([c[1:m+1] for c in C]),small)
    T = transpose([cheb(p+[Q(0)]*(m+1-len(p)))[1:] for p in P[1:m+1]])
    W=mm(small,mm(inverse(H),T))
    W=[[ratround(x,10**9) for x in row] for row in W]
    # constant term chosen after rounding
    offset=[cheb(P[j+1])[0]-sum(c[0]*w for c,w in zip(C,v))
            for j,v in enumerate(transpose(W))]
    lengths=[sum(d*z*z for d,z in zip(D2,row)) for row in W]
    v=mix(probs,lengths)
    ve=sum(lengths)*err
    b2=Q(0)
    for j,(w,z) in enumerate(zip(transpose(W),offset)):
        res=sub(add([z],mix(probs,w)),P[j+1])
        b2+=D2[j]*(sup(res,16)+abscoef(w)*err)**2
    vmax = bernstein(v,pieces=16)[1]+ve
    return probs, W, offset, lengths, v, ve, vmax,b2


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    probs,W,offset,lengths,v,ve,vmax,b2=estimator()
    print("bin approximation error <=",float(err))
    print("variance times n upper",float(vmax))
    print("sufficient incident count",int(vmax/(Q(1,100)-b2))+1)
    print("at u=0,1",float(v[0]),float(ev(v,1)))
    print("worst bias norm upper",float(sqrt_up(b2)))
    print("v err",float(ve),"max squared weight",float(max(lengths)))
