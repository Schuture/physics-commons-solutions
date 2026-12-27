#!/usr/bin/env python3
"""One-dimensional evaluations for Corollary 2.1. Set omega_1=1."""
from math import log, pi
from scipy.optimize import brentq


def F(x):
    return -2/x - 2*x/(x*x-1) - 2*log(abs(x-1)/(x+1))


def dF(x):
    return 2*(x*x+1)/(x*x*(x*x-1)**2)


def maximum(beta):
    # f(t) = S(1/t;1,beta) is strictly concave for 1/beta < t < 1.
    def slope(t):
        return F(beta*t)-F(t) + t*(beta*dF(beta*t)-dF(t))
    t = brentq(slope, 1/beta + 1e-9, 1-1e-9, xtol=1.e-14)
    return 1/t, t*(F(beta*t)-F(t))


if __name__ == "__main__":
    y, s = maximum(2)
    beta_star = brentq(lambda b: maximum(b)[1], 2., 3., xtol=1.e-14)
    print(f"octave y={y:.10f}, S_max={s:.10f}, slope={-s/pi:.10f}")
    print(f"beta_star={beta_star:.10f}")
    print("S_max at 2.839749 and 2.839750:", maximum(2.839749)[1], maximum(2.839750)[1])
