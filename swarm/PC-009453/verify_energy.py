#!/usr/bin/env python3
"""Finite-pulse checks for the stored and late energy examples in §4.

Read the submitted multilayer designs as decimals and use Arb enclosures.
Only python-flint and Python's standard library are needed.
"""
from decimal import Decimal
from math import log, pi, tanh
import json
from pathlib import Path

from flint import arb, acb, ctx

HERE = Path(__file__).resolve().parent


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def transfer(design, s):
    """Propagate impedance from the PEC through the stack, in reverse order."""
    Z = acb(0)
    for layer in reversed(design['layers']):
        er = 1 + arb(layer['sig'])/s
        for f, gamma, om in layer['lor']:
            er += arb(f)/(s*s + 2*arb(gamma)*s + arb(om)**2)
        n = er.sqrt()
        th = (n*s*arb(design['d'])*arb(layer['frac'])).tanh()
        Z = (Z+th/n)/(1+n*th*Z)
    return (Z-1)/(Z+1)


def check_design_d(design):
    # The stored floating point fractions need not sum to exactly one
    # when read as decimals. The last layer fills the remaining thickness.
    design = dict(design, layers=[dict(L) for L in design["layers"]])
    last = 1-sum(Decimal(L["frac"]) for L in design["layers"][:-1])
    require(abs(last-Decimal(design["layers"][-1]["frac"])) < Decimal("1e-15"), "layer fractions")
    design["layers"][-1]["frac"] = str(last)
    design["d"] = arb('0.72')*arb(100).log()/(4*arb.pi())
    for L in design["layers"]:
        require(all(Decimal(v) >= 0 for v in [L["sig"], L["frac"]] +
                    [v for oscillator in L["lor"] for v in oscillator]), "passive parameters")
    sigma = arb(design["sigma"])
    n = 1000
    peak = arb(0)
    for j in range(n+1):
        z = acb(sigma, 1+arb(j)/n)
        peak = peak.max(abs(transfer(design, z)))
    # Schwarz–Pick on Re s = sigma gives |dr/domega| <= 1/(2*sigma).
    line = peak + 1/(4*n*sigma)
    eta = 1/((arb(16).exp()-1).sqrt())
    finite = (line+eta)**2
    require(sigma == 5 and peak < arb('0.099498744') and
            line < arb('0.099548744'), "incorrect line amplitude bound")
    require(finite < arb('0.009977'), "insufficient finite-pulse margin")
    return {"mesh_intervals": n, "sampled_amplitude": float(peak),
            "line_amplitude_bound": float(line), "finite_energy_bound": float(finite)}


def choose_multiplier(sigma, d):
    """Midpoint approximation used only to choose a positive test multiplier."""
    n = 512
    t = [(j+.5)/n for j in range(n)]
    a = sigma**2*tanh(4)/pi
    b = [a*sum(1/((sigma*(1-x))**2+(sigma*x+sign*(1-x))**2)
               for sign in [-1, 1]) for x in t]
    w = [1/(sigma*x*x) for x in t]
    lo, hi = 0., max(B/W for B, W in zip(b, w))
    for _ in range(48):
        m = (lo+hi)/2
        cost = sum(W*max(0., log(B/(m*W))) for B, W in zip(b, w))/n
        if cost > 2*pi*d:
            lo = m
        else:
            hi = m
    return round(hi, 10)


def late_lower(sigma, d, multiplier, n):
    """Lower Darboux sum for the all-time dual at carrier 1 and sigma*Tp=8.

    u=sigma*t/(1-t). On each cell each positive denominator is bounded
    above by the maximum at its endpoints. The multiplier weight decreases.
    """
    lam = arb(str(multiplier))
    require(lam > 0, "nonpositive multiplier")
    factor = sigma**2*arb(4).tanh()/arb.pi()
    def denominators(t):
        base = (sigma*(1-t))**2
        return (base+(sigma*t+1-t)**2, base+(sigma*t-1+t)**2)
    prev = denominators(arb(0))
    total = arb(0)
    for j in range(1, n+1):
        t = arb(j)/n
        cur = denominators(t)
        b = factor*sum(1/x.max(y) for x, y in zip(prev, cur))
        q = lam/(sigma*t*t)
        # Minimize b*R - q*log(R) over 0<R<=1 without an ambiguous comparison.
        z = (b/q).max(arb(1))
        total += b/z + q*z.log()
        prev = cur
    return total/n - 2*arb.pi()*d*lam - arb('0.01')


def main():
    ctx.prec = 128
    with (HERE/'results_pc009453.json').open() as src:
        designs = json.load(src, parse_float=str, parse_int=str)['multilayer_designs']
    output = {'design_D': check_design_d(designs['Design_D_fast_lossy_s5']),
              'late_return_if_tolerance_met': {}}
    for name, design in designs.items():
        if name.startswith('Design_A'):
            continue
        s = arb(design['sigma'])
        # Evaluate the vacuum and fixed-ratio examples at their analytic d.
        if name.startswith(('Design_C', 'Design_E')):
            d = arb(100).log()/(4*s)
        elif name.startswith('Design_D'):
            d = arb('0.72')*arb(100).log()/(4*arb.pi())
        else:
            d = arb(design['d'])
        # Round upward in d to cover both the formula and the stored decimal.
        budget = d.max(arb(design['d']))+arb('1e-14')
        m = choose_multiplier(float(s), float(budget))
        bounds = {}
        for n in (512, 2048, 8192):
            lb = late_lower(s, budget, m, n)
            down = int((lb*100000).lower().floor().unique_fmpz())
            require(lb > arb(down)/100000, "directed rounding")
            bounds[str(n)] = down/100000
        output['late_return_if_tolerance_met'][name] = dict(multiplier=m,
                                                            lower_by_cell_count=bounds)
    with (HERE/'energy_checks.json').open('w') as dest:
        json.dump(output, dest, indent=2, allow_nan=False)
        dest.write('\n')
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
