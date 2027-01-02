#!/usr/bin/env python3
"""Test W11a nodes and quadrature stability.

Exact rational interpolation checks for all degrees through d. Numerical
one-site Fourier integrations at high precision and in binary64. This
experiment has no role in proving the high-dimensional quadrature bound.
"""
import math
import cmath
import time
from fractions import Fraction
import mpmath as mp


def weights(d):
    f = math.factorial(d)
    fd = math.factorial(d+1)
    den = 2**d*f*fd
    weights = []
    for i in range(d+1):
        # Multiply by d*u + d - 2*l, ascending degree.
        c = [1]
        for l in range(d+1):
            if l != i:
                p = [0]*(len(c)+1)
                for k,v in enumerate(c):
                    p[k] += (d-2*l)*v
                    p[k+1] += d*v
                c = p
        num = sum(c[k]*(fd//(k+1)) for k in range(0,d+1,2))
        num *= (-1)**(d-i)*math.comb(d,i)
        weights.append(num)
    # Power moments at the nodes, checked before reducing any fractions.
    for k in range(d+1):
        moment = sum(w*(2*i-d)**k for i,w in enumerate(weights))
        assert moment*(k+1) == (d**k*den if k%2 == 0 else 0)
    assert sum(map(abs,weights))*f <= (2*d)**d * den
    return [Fraction(v,den) for v in weights]


def full_case(d,arcs,r):
    w = weights(d)
    a = mp.mpf(13)/32
    z1,z2 = mp.mpc(7,-5)/8,mp.mpc(-3,-1)/8
    h1,h2 = mp.mpc(5,4)/8,mp.mpc(2,-3)/8
    C = mp.exp(z1*mp.conj(z2))
    T = (mp.conj(z2)-mp.conj(h1))*(z1-h2)
    U = mp.conj(h1)*h2
    # Exact formula by expanding in exp(i*xi).
    exact = a**r*(C*sum(math.comb(r,l)*T**l/math.factorial(l) for l in range(r+1))
                      -U**r/math.factorial(r))
    assert a*mp.exp(8*mp.pi/arcs) < (1+a)/2
    result = mp.mpc(0)
    fresult = 0j
    for l in range(arcs):
        for i,v in enumerate(w):
            theta = 2*mp.pi*(l+mp.mpf(i)/d)/arcs
            e = mp.exp(1j*theta)
            b = 1-a*e
            t = e**(-r)*(C*mp.exp(a*e*T/b)/b - mp.exp(a*e*U))
            result += (mp.mpf(v.numerator)/v.denominator)*t/arcs
            # Independent binary64 arithmetic.
            e = cmath.exp(1j*2*math.pi*(l+i/d)/arcs)
            b = 1-float(a)*e
            t = e**(-r)*(complex(C)*cmath.exp(float(a)*e*complex(T)/b)/b
                         -cmath.exp(float(a)*e*complex(U)))
            fresult += float(v)*t/arcs
    return max(abs(v) for v in w),sum(map(abs,w)),abs(result-exact),abs(fresult-complex(exact))


if __name__ == "__main__":
    start = time.perf_counter()
    mp.mp.dps = 115
    print('degree,arcs,occupation,max_abs_weight,sum_abs_weights,mp_abs_error,binary64_abs_error,cumulative_s')
    for d in (4,8,12,16,24,32,48,64,80,96,112):
        n,r = 64,8
        ma,su,err,ferr = full_case(d,n,r)
        print(f'{d},{n},{r},{float(ma):.5e},{float(su):.5e},{float(err):.5e},{ferr:.5e},{time.perf_counter()-start:.3f}',flush=True)

