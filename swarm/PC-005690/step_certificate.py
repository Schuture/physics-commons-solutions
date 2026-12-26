#!/usr/bin/env python3
"""Rational certificates for the step constraints in Sections 2.3-2.5.

The claim checked is about the two scalar relations (8) and (14) only.
No DMFE trajectories or sampling assumptions enter this calculation.

With x=C1, A=f'(1), B=f''(1), v=B/A-1 and d(x)=1+v(1-x),
m=v/sqrt(B), chi=d(x)/sqrt(B). The two equations require
   Q = q^2 = v*d(x)*x*f'(x)/B,
   T = chi [p*lam*q^(p-2) + s*(1-lam)*q^(s-2)].
Since chi>=1/sqrt(B), v>0 and x*f'(x) is strictly increasing from 0,
Q->0 implies x->0. This gives T->0 (p>=3) or 2*lam*chi_W (p=2).
In deriving this from an exact step, the fixed-time response must vanish.
The measure argument proving that implication is in solution.md Section 2.3.

Each certificate brackets the supremum of T over 0<x<1, 0<q<=x.
The lower endpoint is witnessed by one admissible x. For an interval [l,r],
d(x)<=d(l) and x*f'(x)<=r*f'(r), so replacing each by its upper bound
bounds Q and also both nonnegative summands of T. We bisect until every
closed interval in the resulting cover has T below the proposed upper
bound, even for x where the constraint q<=x may fail. All comparisons
are exact, using the squares a,b of the summands and rational arithmetic.
Any error or failure to finish the cover terminates with an exception.
Use --fractions for the direct but slower rational calculation. The default
clears denominators so the same exact checks take only integer operations.
"""

from fractions import Fraction as F
import json
import argparse

# p, s, lambda, interior witness x, strict lower bound (one unit of
# 10^-6 is added to it to get the strict upper bound).
CASES = (
    (2, 3, "0.30", "0.947038", "0.909764"),
    (2, 3, "0.50", "0.832696", "0.968895"),
    (2, 3, "0.70", "0.312571", "1.095077"),
    (2, 5, "0.20", "0.993238", "0.717333"),
    (2, 5, "0.50", "0.00000001", "0.947607"),
    (3, 4, "0.50", "0.990671", "0.798502"),
    (3, 4, "0.75", "0.987327", "0.825680"),
    (3, 5, "0.50", "0.985558", "0.746514"),
    (3, 6, "0.50", "0.986042", "0.705408"),
    (3, 9, "0.50", "0.993168", "0.623821"),
)


def certify(p, s, lam_text, witness_text, lower_text, fractions=False):
    lam, x, lower = map(F, (lam_text, witness_text, lower_text))
    upper = lower + F(1, 10**6)
    cp, cs = p * lam, s * (1 - lam)
    B = (p - 1) * cp + (s - 1) * cs
    v = B / (cp + cs) - 1

    def squares(l, r):
        d = 1 + v * (1 - l)
        Q = (v * d / B) * (cp * r**p + cs * r**s)
        chi2 = d * d / B
        return Q, chi2 * cp**2 * Q**(p - 2), chi2 * cs**2 * Q**(s - 2)

    Q, a, b = squares(x, x)
    diff = lower**2 - a - b
    if not (0 < Q <= x**2 < 1 and x > 0 and (diff < 0 or diff**2 < 4*a*b)):
        raise ArithmeticError("Invalid lower witness")
    def below_upper(i, n):
        # At this node l=i/n and r=(i+1)/n. A cell passes iff
        # upper^2 - a - b > 2*sqrt(a*b), using the upper a and b.
        if fractions:
            _, a, b = squares(F(i, n), F(i+1, n))
            diff = upper**2 - a - b
            return diff > 0 and diff**2 > 4*a*b

        # Same calculation with all denominators cleared. P,S,A0,B0
        # represent cp,cs,f'(1),f''(1) with common denominator den.
        j = i+1
        d_num = B0*n - (B0-A0)*i                 # d(l) = d_num/(A0*n)
        g_num = P*j**p*n**(s-p) + S*j**s         # r*f'(r) = g_num/(den*n^s)
        q_num = (B0-A0)*d_num*g_num
        q_den = A0**2 * B0 * n**(s+1)            # Q <= q_num/q_den
        common = den * B0 * (A0*n)**2 * q_den**(s-2)
        a_num = (P*d_num)**2 * q_num**(p-2) * q_den**(s-p)
        b_num = (S*d_num)**2 * q_num**(s-2)       # a,b use denominator common
        diff_num = upper.numerator**2 * common - upper.denominator**2 * (a_num+b_num)
        return diff_num > 0 and diff_num**2 > 4*a_num*b_num*upper.denominator**4

    den = lam.denominator
    P, S = p*lam.numerator, s*(den-lam.numerator)
    A0, B0 = P+S, (p-1)*P+(s-1)*S
    count, deepest = 0, 0
    stack = [(0, 0)]
    while stack:
        i, depth = stack.pop()
        n = 1 << depth
        if below_upper(i, n):
            count += 1
            deepest = max(deepest, depth)
        elif depth >= 50:
            raise ArithmeticError(f"Unresolved interval [{i}/{n}, {i+1}/{n}]")
        else:
            stack.extend(((2*i, depth+1), (2*i+1, depth+1)))
    return dict(p=p, s=s, lam=lam_text, witness_C1=witness_text,
                lower=lower_text, upper=f"{float(upper):.6f}",
                intervals=count, max_depth=deepest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?")
    parser.add_argument("--fractions", action="store_true")
    args = parser.parse_args()
    rows = []
    for case in CASES:
        row = certify(*case, fractions=args.fractions)
        rows.append(row)
        print("({p}+{s}, {lam})  {lower} < sup T_step < {upper}   "
              "({intervals} intervals)".format(**row))
    if args.output:
        with open(args.output, "w", encoding="utf-8") as out:
            json.dump(rows, out, indent=2)
            out.write("\n")


if __name__ == "__main__":
    main()
