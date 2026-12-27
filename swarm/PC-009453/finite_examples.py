#!/usr/bin/env python3
"""Finite duration check of the three main intermediate examples, §4.1.

Run without options to check finite_witnesses.json using only python-flint.
Use --generate to rebuild it with the optimizer from scan_growth.py first.
"""
import argparse
import json
from math import expm1, sqrt
from pathlib import Path

from flint import arb, ctx
from verify_growth import check, dual, primal

OUT = Path(__file__).with_name('finite_witnesses.json')
RATES = ('0.753', '0.8', '1')


def generate():
    from scan_growth import optimize, dual_ratio
    eta = 1/sqrt(expm1(16.))
    loose, tight = (.1+eta)**2, (.1-eta)**2
    witnesses = {}
    for v in RATES:
        sigma = float(v)
        lb = optimize(sigma, 2, loose)
        start = dual_ratio(lb, sigma, loose)
        ub = optimize(sigma, 2, tight, start_d=start)
        witnesses[v] = dict(dual=lb['w'], sheet=ub['poles'], sheet_d=ub['d'])
    return witnesses


def verify(witnesses):
    ctx.prec = 192
    eta = 1/(arb(16).exp()-1).sqrt()
    eps = arb(1)/100
    loose, tight = (eps.sqrt()+eta)**2, (eps.sqrt()-eta)**2
    # Use the same nominal d_Roz for both normalizations.
    dr = -eps.log()/(4*arb.pi())
    check(set(witnesses) == set(RATES), 'wrong samples')
    print('sigma, lower/d_Roz rounded down, upper/d_Roz rounded up')
    for v in RATES:
        w = witnesses[v]
        sigma = arb(v)
        lo = dual(w['dual'], sigma, '2', loose)/dr
        hi = primal(w['sheet'], sigma, '2', tight, w['sheet_d'])/dr
        check(1 < lo < hi, 'invalid finite bracket')
        a = int((lo*100000).lower().floor().unique_fmpz())
        b = int((hi*100000).upper().ceil().unique_fmpz())
        check(arb(a)/100000 < lo and hi < arb(b)/100000, 'directed rounding')
        print(f'{v}, {a/100000:.5f}, {b/100000:.5f}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    raw = (json.dumps(generate(), indent=2, allow_nan=False)+'\n'
           if args.generate else OUT.read_text())
    verify(json.loads(raw, parse_float=str, parse_int=str))
    if args.generate:
        OUT.write_text(raw)


if __name__ == '__main__':
    main()
