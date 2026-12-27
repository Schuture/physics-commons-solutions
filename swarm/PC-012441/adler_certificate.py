#!/usr/bin/env python3
"""Independent check of the two finite-mass examples in Sec. 3.3.

Re-evaluate the equal-mass projection of GNP02 (B4),(B1),(B6) by
polynomial moments and a positive series with a bounded remainder.
Use only the standard library and the interval primitives of the
massless checker. Inputs are rounded candidate centers in 10^-10 MeV.
"""
import json
from math import isqrt
from pathlib import Path
from massless_certificate import (I,Q,PI,WEIGHT,LABELS,check,interval,rat,log_interval)

SCALE = 10**10
CENTERS = {
    20: [97155700017,97155915920,97156205602,97155989163,
         97156277440,97156060276,97155772534,97155989169],
    5:  [23630508836,23630508861,23630508894,23630508869,
         23630508902,23630508877,23630508845,23630508869]
}
L1,L2,L3,L4,L5,L6,L7,L8 = [16*PI*PI*rat(i,100000)
                              for i in (56,121,-279,-36,140,7,-44,78)]


def square(a):
    return a*a


def sqrt_positive(a):
    check(a.lo>0,"nonpositive square root argument")
    return I(isqrt(a.lo*Q),isqrt(a.hi*Q)+1)


def bubble(q,crossed):
    """Integrate the three quadratic Lagrange basis functions times
    16 pi^2 Jbar(q*v) (crossed) or 16 pi^2 Jbar(q) (direct), v in [0,1].
    Positive term ratio q*n/(4*n+6) is bounded by q/4.
    """
    check(0<q.lo<=q.hi<4*Q,"outside convergence disk")
    term = q/6
    moments = [interval(0)]*3
    for n in range(1,801):
        for j in range(3):
            moments[j] = moments[j]+term/((n if crossed else 0)+j+1)
        term = term*q*n/(4*n+6)
        if term.hi<1000:
            break
    tail = 4*term/(4-q)
    check(tail.hi<10**6,"insufficient series precision")
    a,b,c = [m+I(0,tail.hi) for m in moments]
    return [a-3*b+2*c,4*(b-c),2*c-b]


def projected(m,x):
    """NLO scalar waves in units u^2/(2 pi), u=M^2/(16 pi F^2).

    At each interpolation node, w,h,j,k are the integrated weights
    for 1, J(s), J(t), J(u). Exchange invariants and weights together.
    Each J here includes 16 pi^2. Remaining coefficients are quadratic.
    """
    ell = log_interval(rat(m*m,770**2))
    width = 4-x
    direct,cross = bubble(x,False),bubble(width,True)
    P = H = C = interval(0)
    for i in range(3):
        w = rat([1,4,1][i],6)
        s,t,u = x,width*i/2,width*(2-i)/2
        h,j,k = direct[i],cross[i],cross[2-i]

        def pion(a,b,c,A,B,D):
            p = -(4*a*a-4*b*c-4*a+9)/3-(a*a-b*c+2*a)/6-rat(1,9)
            ct = (4*((2*L1+L3)*square(a-2)+L2*(square(b-2)+square(c-2)))
                  +8*((2*L4+L5)*a+2*(2*L6+L8-2*L4-L5)))
            def side(r,v):
                return ((r-4)*(2*a+r-4)/4+r*(r-v)-2*(r-2*v+1))/6
            return (w*(p*ell/2+ct+(30*(1-a)*a+21*b*c-56)/36)
                    +A*(5*a*a/4-rat(8,9))/2+B*side(b,c)+D*side(c,b))

        P = P+3*pion(s,t,u,h,j,k)+pion(t,s,u,j,h,k)+pion(u,t,s,k,j,h)

        y = t*t-s*u-4*t
        log_h = -rat(41,9)-(81*y+344)/18-rat(17,3)
        ct_h = 4*(2*L1+2*L2+L3)*(s*s+t*t+u*u-4)-8*(12*L4+6*L5-36*L6-18*L8)/3
        H = H+w*(log_h*ell/2+ct_h-(27*y+176)/12)
        for a,A in ((s,h),(t,j),(u,k)):
            H = H+A*(4+square(9*a-8)/12)/6

        y = 3*(t*t+t*u+u*u)+8*s-9
        log_c = (-16-6*s)/9-(20*(s-3)-25+3*y)/6
        ct_c = (4*(2*(L1+L3/6)*square(s-2)+(L2+L3/3)*(square(t-2)+square(u-2)))
                +8*((2*s-4)*L4+2*(2*L6-L5/3)+2*L8))
        C = C+w*(log_c*ell/2-rat(2,9)+ct_c+(231-72*s-9*y)/36)
        C = C+h*3*s*s/8+j*(1+square(9*t-12)/24)/9+k*(1+square(9*u-12)/24)/9
    return [(3*P-H+8*C)/2,(3*P+H-10*C)/4,(-P+3*H)/2]


def determinant(m,E,bits):
    x = rat(E*E,(SCALE*m)**2)
    check(x.lo>rat(2,9).hi and x.hi<rat(8,9).lo,"singular leading matrix possible")
    a = [3*x/2-rat(1,3),3*x/4-rat(2,3),1-x/2]
    unit = interval(m*m)/(16*PI*80*80)
    f = [p-unit*b/(2*PI) for p,b in zip(a,projected(m,x))]
    sigma = sqrt_positive(interval(4)/x-1)
    q = [-2*sigma*unit*p*p for p in a]
    # det(D/u) in the flavor basis. One channel contributes a rank-one
    # update. Two flipped channels use the complement of a single update.
    count = bits.count('1')
    base = f if count<2 else [r+s for r,s in zip(f,q)]
    d = base[0]*base[1]*base[2]
    if count in (1,2):
        channel = bits.index("1" if count==1 else "0")
        for i in range(3):
            d = d+(3-2*count)*WEIGHT[channel][i]*q[i]*base[(i+1)%3]*base[(i+2)%3]
    return d


def log_coefficient():
    """Coefficient of log(M0^2/mu^2) in pi*t4_1/u^2.

    Simpson's rule is exact for these quadratic polynomials in v.
    Three x values determine the quadratic in x, with an extra check at x2.
    """
    from fractions import Fraction as R

    def pion(a,b,c):
        return -(4*a*a-4*b*c-4*a+9)/3-(a*a-b*c+2*a)/6-R(1,9)

    def coeff(x,v):
        y,z = (4-x)*v,(4-x)*(1-v)
        p = 3*pion(x,y,z)+pion(y,x,z)+pion(z,y,x)
        h = -R(41,9)-(81*(y*y-x*z-4*y)+344)/18-R(17,3)
        c = (-16-6*x)/9-(20*(x-3)-25+3*(3*(y*y+y*z+z*z)+8*x-9))/6
        return (3*p-h+8*c)/8

    for x in (R(0),R(1),R(2),R(2,9)):
        q = (coeff(x,R(0))+4*coeff(x,R(1,2))+coeff(x,R(1)))/6
        check(q==-25*x*x/8+17*x/4-R(61,9),"log coefficient mismatch")
    check(q==R(-485,81),"zero or incorrect log coefficient at x2")
    return str(q)


def main():
    results = {}
    for mass,centers in CENTERS.items():
        check(len(centers)==len(LABELS),"missing label")
        results[mass] = {}
        for bits,c in zip(LABELS,centers):
            lo,hi = c-1,c+1
            left,right = determinant(mass,lo,bits),determinant(mass,hi,bits)
            check(left.lo>0>right.hi,"bracket not certified")
            results[mass][bits] = dict(bracket=[lo,hi],left_det_scaled=[left.lo,left.hi],
                                        right_det_scaled=[right.lo,right.hi])
        print(f"M0={mass} MeV. Eight real poles bracketed to +/- 1e-10 MeV.")
    data = dict(log_coefficient_at_x2=log_coefficient(),energy_units_per_MeV=SCALE,determinant_scale=Q,
                convention="(det D)/u^3 times determinant_scale",brackets=results)
    Path(__file__).with_suffix(".json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
