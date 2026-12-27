#!/usr/bin/env python3
"""Independent check of the PC-009453 scan (python-flint, no optimizer).

All JSON numbers are read as exact decimal inputs to ball arithmetic. The
checks cover the full frequency intervals for each *listed* growth rate.
The reported ratios are rounded separately from the positivity tests.
"""
import csv
from decimal import Decimal
import json
from math import factorial
from pathlib import Path
from flint import arb, acb, arb_poly, acb_poly, ctx

HERE = Path(__file__).resolve().parent
BANDS = {'octave_20dB': ('2', '0.01'), 'octave_10dB': ('2', '0.10'),
         'wide_20dB': ('5', '0.01'), 'narrow_20dB': ('1.2', '0.01')}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def positive(poly, depth=0):
    """Prove positivity on [-1,1] by Taylor bounds and dyadic subdivision."""
    c = poly.coeffs()
    if c and c[0] > sum(abs(z) for z in c[1:]):
        return
    check(depth < 48 and c and c[0] > 0, "failed polynomial positivity check")
    for shift in (-.5, .5):
        positive(poly(arb_poly([shift, .5])), depth+1)


def dual(terms, sigma, w2, eps):
    """Check Theorem 4, including the two ends of the compactified pole axis."""
    p, h = arb_poly([0]), arb_poly([1])
    alpha, beta, cg, cinf = [arb(0) for _ in range(4)]
    # t=(1+x)/2, x in [-1,1].  Re(conj(q)*s/((1-t)*s^2+t*w2))
    # has a positive quadratic denominator and an affine numerator.
    t = arb_poly([.5, .5])
    k = arb(w2)
    for freq, qr, qi in terms:
        check(1 <= Decimal(freq) <= Decimal(w2), "carrier out of band")
        f, a, b = arb(freq), arb(qr), arb(qi)
        u, v = sigma*a - f*b, sigma*a + f*b
        ss = sigma*sigma + f*f
        n = (1-t)*(ss*u) + t*(k*v)
        den = ((1-t)*(sigma*sigma-f*f) + t*k)**2 + ((1-t)*(2*sigma*f))**2
        p, h = p*den + h*n, h*den
        alpha += u/ss
        beta += ((1+eps)*a + 2*eps.sqrt()*(a*a+b*b).sqrt())/(1-eps)
        cg += a
        cinf += v
    check(alpha > 0 and beta > 0 and cg > 0 and cinf > 0, "bad dual signs")
    positive(p)
    return alpha/beta


def abs2(poly):
    a, b = [arb_poly([getattr(z, part) for z in poly.coeffs()]) for part in ('real', 'imag')]
    return a*a+b*b


def primal(terms, sigma, w2, eps, sheet_d=None):
    """Verify the upper construction by bounding eps*|D|^2-|N|^2 for r=N/D."""
    if sheet_d is not None and not terms:
        # Exact vacuum formula takes precedence over floating-point printing.
        d = -eps.log()/(4*sigma)
        check(abs(d-arb(sheet_d)) < arb("1e-12"), "incorrect vacuum formula")
        return d
    k = arb(w2)
    mid, half = (1+k)/2, (k-1)/2
    s0, s1 = acb(sigma, mid), acb(0, half)
    s = acb_poly([s0, s1])
    p, h = acb_poly([0]), acb_poly([1])
    for tval, weight in terms:
        check(0 <= Decimal(tval) <= 1 and Decimal(weight) > 0, "bad pole or weight")
        t, a = arb(tval), arb(weight)
        den = (s*s)*(1-t) + t*k
        p, h = p*den+h*s*a, h*den
    if sheet_d is None:
        check(Decimal(terms[0][0]) == 0, "no magnetic pole")
        d = 1/arb(terms[0][1])
        num, den = h-p, h+p
    else:
        d = arb(sheet_d)
        check(d > 0, "bad sheet thickness")
        # v = exp(-2*d*s0) exp(-2*d*s1*x) for |x|<=1. Taylor's integral
        # remainder for real x is at most (2*d*half)^(m+1)/(m+1)! since
        # the x-dependent exponent is purely imaginary.
        m = 24
        a = [(-2*d*s0).exp()]
        for j in range(1, m+1):
            a.append(a[-1]*(-2*d*s1)/j)
        rad = arb(0, (2*d*half)**(m+1)/factorial(m+1))
        a[0] += acb(rad, rad)
        v = acb_poly(a)
        num = 2*v*h + (1-v)*p
        den = 2*h + (1-v)*p
    positive(abs2(den)*eps-abs2(num))
    return d


def sheet_lower_check(terms, sigma, bw, eps, dr, lower, sheet_upper):
    """Exclude smaller spacers down to the relaxed lower bound.

    Feasibility with an arbitrary positive-real sheet requires
    ell(coth(d*s)) <= support of the disk, where ell is a positive
    functional as in (4.1). Check the opposite sign on a thickness interval.
    """
    dual(terms, sigma, bw, eps)  # positivity on all positive-real sheets
    test = sheet_upper-arb('0.00000025')
    d0 = test*dr
    check(test > lower, "bad sheet test interval")
    pairs = [(acb(sigma, arb(w)), acb(arb(a), -arb(b))) for w, a, b in terms]
    beta = sum(((1+eps)*qc.real+2*eps.sqrt()*abs(qc))/(1-eps) for s, qc in pairs)
    excess = sum((qc*(s*d0).coth()).real for s, qc in pairs)-beta
    check(excess > 0, "sheet separator has wrong sign")
    step = (d0-lower*dr)/16
    for j in range(16):
        mid = lower*dr+(j+.5)*step
        interval = mid + arb(0, step/2)
        derivative = -sum((qc*s/(s*interval).sinh()**2).real for s, qc in pairs)
        check(derivative < 0, "sheet separator slope inconclusive")
    return test


def verify_row(row, witness):
    name = row['benchmark']
    bw, tol = BANDS[name]
    check((name, Decimal(row["sigma"])) == (witness["benchmark"], Decimal(witness["sigma"])),
          "mismatched witness and CSV")
    check(Decimal(row["w1"]) == 1 and Decimal(row["w2"]) == Decimal(bw) and
          Decimal(row["eps"]) == Decimal(tol), "bad benchmark parameters")
    ctx.prec = max(192, 80+12*max(len(witness["primal"]), len(witness["dual"])))
    sigma, eps = arb(row["sigma"]), arb(tol)
    check(sigma > 0, "nonpositive growth")
    dr = -eps.log()*(1-1/arb(bw))/(2*arb.pi())
    lower = dual(witness['dual'], sigma, bw, eps)/dr
    upper = primal(witness['primal'], sigma, bw, eps)/dr
    check(0 < upper-lower < arb("4e-7"), "Faraday bracket out of range")
    values = {"d_roz": dr, "far_lower": lower, "far_upper": upper, "far_width": upper-lower}
    if name == "octave_20dB" and Decimal(row['sigma']) <= 3:
        u = primal(witness['sheet'], sigma, bw, eps, witness['sheet_d'])/dr
        check(u > lower, "inconsistent sheet and lower bound")
        values.update(sheet_upper=u, gap_pct=100*(u/lower-1))
        z = (sigma**2+1).sqrt()
        p = (sigma/z*(1-eps.sqrt())/(1+eps.sqrt())).atanh()/z/dr
        check(lower > p, "Poynting bound stronger on intermediate grid")
    else:
        check(not row["sheet_upper"] and not row["gap_pct"], "unexpected sheet data")
    for key, x in values.items():
        check(abs(x-arb(row[key])) < arb('1e-10'), 'incorrect '+key)
    if name == "octave_20dB" and Decimal(row["sigma"]) in map(Decimal, ("0.753", "0.8", "1")):
        l_sheet = sheet_lower_check(witness["sheet_dual"], sigma, bw, eps, dr,
                                    lower, values["sheet_upper"])
        values["gap_lower"] = 100*(l_sheet/upper-1)
    return values


def main():
    count = 0
    seen = {}
    with (HERE/'table_growth_scan.csv').open(newline='') as f, \
            (HERE/'growth_witnesses.jsonl').open() as g:
        for row, line in zip(csv.DictReader(f), g, strict=True):
            name, rate = row['benchmark'], Decimal(row['sigma'])
            try:
                values = verify_row(row, json.loads(line, parse_float=str, parse_int=str))
            except Exception as exc:
                raise ValueError(f"{name}, sigma={rate}: {exc}") from exc
            records = seen.setdefault(name, {})
            check(rate not in records, 'duplicate growth rate')
            records[rate] = values
            count += 1
    for name in BANDS:
        data = seen[name]
        start = 20 if name == "octave_20dB" else 40
        refinements, cross = {
            "octave_20dB": ([(730, 770), (780, 820)], (3029, 3030)),
            "octave_10dB": ([(660, 710)], (3130, 3131)),
            "wide_20dB": ([(605, 655)], (1932, 1933)),
            "narrow_20dB": ([(890, 930)], (7213, 7214))
        }[name]
        grid = set(range(10*start, 3001, 10)) | {5000, 10000} | set(cross)
        for a, b in refinements:
            grid.update(range(a, b+1))
        check(set(data) == {Decimal(j)/1000 for j in grid}, 'wrong growth grid')
        lo, hi = [Decimal(j)/1000 for j in cross]
        check(data[lo]["far_lower"] > 1 and data[hi]["far_upper"] < 1,
              'bad crossing samples')
        best = max(data, key=lambda s: float(data[s]["far_lower"]))
        check(all(data[best]["far_lower"] > d["far_upper"]
                  for s, d in data.items() if s != best), 'unresolved ordering of sampled highs')
        print(name, len(data), 'sampled high at', best, 'between',
              float(data[best]['far_lower']), 'and', float(data[best]['far_upper']))
    main_band = seen['octave_20dB']
    gaps = {s: v['gap_pct'] for s, v in main_band.items() if 'gap_pct' in v}
    s = max(gaps, key=lambda k: float(gaps[k]))
    check(s == Decimal('0.753'), "different largest sampled bracket")
    bound = main_band[s]["gap_lower"]
    check(all(bound > g for rate, g in gaps.items() if rate != s),
          "unresolved ordering of sampled sheet gaps")
    runner = max((k for k in gaps if k != s), key=lambda k: float(gaps[k]))
    check(runner == Decimal('0.752') and
          all(g < arb('7.344979') for k, g in gaps.items() if k != s)
          and bound > arb('7.344988') and gaps[s] < arb('7.345005'),
          'incorrect rounded gap enclosure')
    for factor in (10, 100):
        k = max((r for r in gaps if r*factor == int(r*factor)), key=lambda r: float(gaps[r]))
        print('step', 1/factor, 'widest at', k, 'gap %', float(gaps[k]))
    print('next largest at', runner, 'gap %', float(gaps[runner]))
    print(len(gaps), 'physical brackets, widest at', s, 'gap %', float(gaps[s]))
    for rate, row in main_band.items():
        if "gap_lower" in row:
            print("sheet vs relaxed, sigma", rate, "gap % between",
                  float(row["gap_lower"]), "and", float(row["gap_pct"]))
    print('Verified', count, 'growth samples.')


if __name__ == "__main__":
    main()
