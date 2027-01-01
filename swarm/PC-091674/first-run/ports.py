#!/usr/bin/env python3
"""Exact design for m+1 count categories. See PORTS.md section 5.

The last mode can be tilted to control the simultaneous second moment.
A rational calibration and uniform remainder bound tolerate arbitrary objects.
"""
import argparse
import json
from math import ceil, factorial
from fractions import Fraction as F
from receiver import (ONE, ZERO, truncated_pupil, invert, norm_squared,
                      linear_combination as combine, chebyshev_product as product,
                      legendre_row, upper_sqrt, ceil_scaled)


def inner(f, g):
    return sum(x*y/(2*j+1) for j, (x, y) in enumerate(zip(f,g)))


def build(m, delta, tau=F(1, 10), fraction=F(1, 4), tilt=None,
          degree=None, alignment=ZERO, fixed_rotation=False):
    """The fraction is the downward intensity at the top for even orders."""
    delta, tau, fraction, alignment = map(F, (delta, tau, fraction, alignment))
    k = (m+1)//2
    if degree is None:
        degree = 2*k+10
    if not (m >= 1 and k <= degree and 0 < delta <= F(1, 4)
            and tau > 0 and 0 < fraction < 1 and alignment >= 0):
        raise ValueError("Invalid order, degree, width, tolerance, fraction or mode error.")
    even = m % 2 == 0
    tilt = (ONE-fraction)/(16*fraction) if tilt is None else F(tilt)
    if not even or k < 2:
        tilt = ZERO
    down = [ZERO]+[F(1,2)]*(k-1)+[fraction if even else ONE]
    up = [1-x for x in down]
    # The rational coordinates use chi_j=(-i)^j P_j on the pupil.
    pupil = [truncated_pupil(i, delta, degree) for i in range(k+1)]
    modes = invert([row[:k+1] for row in pupil])
    if tilt:
        modes[k] = combine([ONE, -tilt], [modes[k], modes[k-2]])
    for i in reversed(range(k)):
        for j in range(i+1,k+1):
            d = inner(modes[i],modes[j])/norm_squared(modes[j])
            if d:
                modes[i] = combine([ONE,-d],[modes[i],modes[j]])
    if fixed_rotation:
        if m != 4 or delta != F(1,4) or fraction != F(1,4):
            raise ValueError("Use the fixed rotation at order four, width and fraction 1/4.")
        modes = [[ONE,ZERO,F(1,81)],[ZERO,ONE,ZERO],[-ONE,ZERO,F(405)]]
    sq = [norm_squared(v) for v in modes]
    assert min(sq)>0 and all(inner(modes[i],modes[j]) == 0
                              for j in range(k+1) for i in range(j))
    f = [combine(v,pupil) for v in modes]
    eps = [upper_sqrt(t)*(delta**(degree+1)/factorial(degree+1)+alignment) for t in sq]
    cap = [sum(map(abs,v))+e for v,e in zip(f,eps)]
    f2 = [product(v,v) for v in f]
    err2 = [2*u*e for u,e in zip(cap,eps)]
    # Z_j is a scaled signed difference for odd j, a scaled sum for even j.
    # Observation multipliers are positive square roots of gain2.
    Z = [[ONE]+[ZERO]*(2*degree)]
    err, gain2 = [ZERO],[ONE]
    for j in range(1,k+1):
        Z.append(product(f[j-1],f[j]))
        err.append(cap[j-1]*eps[j]+cap[j]*eps[j-1])
        gain2.append(sq[j-1]*sq[j]/(4*up[j-1]*down[j]))
        if j < k:
            d = sq[j]*down[j+1]/(up[j]*sq[j+1])
            Z.append(combine([ONE,d],[f2[j],f2[j+1]]))
            err.append(err2[j]+d*err2[j+1])
        elif even:
            Z.append(f2[j])
            err.append(err2[j])
        else:
            break
        gain2.append((sq[j]/up[j])**2)
    inv = invert([row[:m+1] for row in Z])
    weights, bias = [], []
    for j in range(1,m+1):
        target = legendre_row(j,2*degree+1)
        w = combine(target[:m+1],inv)
        assert all(x == 0 for i,x in enumerate(w) if (j-i)%2)
        residual = [x-y for x,y in zip(combine(w,Z),target)]
        bias.append(sum(map(abs,residual))+sum(abs(x)*e for x,e in zip(w,err)))
        weights.append(w)
    bias_sq = sum((2*j+1)*x*x for j,x in enumerate(bias,1))
    if bias_sq >= tau*tau:
        raise ValueError("This bias certificate exceeds the tolerance.")
    # Second moments equal squared column norms times the event probabilities.
    cost = [ZERO]+[gain2[l]*sum((2*j+1)*row[l]**2
                                    for j,row in enumerate(weights,1)) for l in range(1,m+1)]
    event = [cost[2*j-1]+cost[2*j-2] for j in range(1,k+1)]
    if even:
        event.append(cost[m])
    # First pair carries unused complementary modes. Eliminate using total mass 1.
    coeff = [ZERO]*(k+1)
    for j in range(2,k+1):
        coeff[j-1] += (event[j-1]-event[0])*up[j-1]/sq[j-1]
        coeff[j] += (event[j-1]-event[0])*down[j]/sq[j]
    if even:
        coeff[k] += (event[-1]-event[0])*up[k]/sq[k]
    second_poly = combine(coeff,f2)
    second_poly[0] += event[0]
    tail = sum(abs(x)*e for x,e in zip(coeff,err2))
    # At even m add a nonnegative sine square to cancel the leading oscillations.
    slack = max(ZERO,coeff[k]) if even and k>=2 else ZERO
    if fixed_rotation:
        slack *= f[k][k]**2
    corrected = second_poly[:]
    if slack:
        for r,a in [(k,ONE),(k-2,tilt)]:
            for s,b in [(k,ONE),(k-2,tilt)]:
                corrected[abs(r-s)] += slack*a*b/2
                corrected[r+s] -= slack*a*b/2
    if sum(map(abs,corrected)) >= sum(map(abs,second_poly)):
        corrected,slack = second_poly,ZERO
    variance = sum(map(abs,corrected))+tail
    n = ceil(variance/(tau**2-bias_sq))
    assert n > 0 and bias_sq+variance/n <= tau**2
    return dict(m=m,delta=delta,tau=tau,degree=degree,alignment=alignment,
                tilt=tilt,down=down,modes=modes,norm_squared=sq,
                gains_squared=gain2,P_weights=weights,P_bias=bias,
                event_cost=event,sine_slack=slack,bias_squared=bias_sq,
                variance_numerator=variance,sufficient_n=n)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="?",default=4)
    p.add_argument("delta",type=F,nargs="?",default=F(1,4))
    p.add_argument("--tau", type=F,default=F(1,10))
    p.add_argument("--degree", type=int)
    p.add_argument("--fraction", type=F,default=F(1,4))
    p.add_argument("--tilt",type=F)
    p.add_argument("--alignment",type=F,default=ZERO)
    p.add_argument("--fixed-rotation",action="store_true",
                   help="use the simple order-four rotation at width 1/4")
    p.add_argument("--full", action="store_true")
    p.add_argument("--through", action="store_true")
    args=p.parse_args()
    if args.full and args.through:
        p.error("Choose one output mode.")
    if not args.full:
        print("m,Delta,tau,categories,bias_squared_at_most,variance_times_n_at_most,Q_upper")
    for m in range(1 if args.through else args.m,args.m+1):
        cert=build(m,args.delta,args.tau,args.fraction,args.tilt,args.degree,args.alignment,args.fixed_rotation)
        if args.full:
            print(json.dumps(cert,default=str,indent=2))
        else:
            print(m,args.delta,args.tau,m+1,ceil_scaled(cert["bias_squared"],10),
                  ceil_scaled(cert["variance_numerator"],4),cert["sufficient_n"],sep=",")


if __name__ == "__main__":
    main()

