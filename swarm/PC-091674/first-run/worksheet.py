#!/usr/bin/env python3
"""Generate/verify the offline worksheet data, or enclose four estimates.

Examples from the run root
    python3 -B submission/worksheet.py --check
    python3 -B submission/worksheet.py --five 49829170 49824849 172351 172615 1015
    python3 -B submission/worksheet.py 120000000 4400 -265 546000 819
With --five supply A+, A-, B+, B-, D in PORTS.md. Otherwise supply
n, d_A, d_B, c_O, c_D in BENCH.md. No third-party modules.
"""
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path
import argparse
import csv
import json
import re

from bench import certificate
from five import rounded_design

ROOT = Path(__file__).resolve().parent
HTML = ROOT/'workbench.html'
DIGITS = 24
UNIT = 10**DIGITS


def enclose_root(q, sign):
    """Integers bounding sign times sqrt(q) times UNIT, no floating point."""
    assert q >= 0
    a = isqrt(int(q*UNIT**2))
    b = a + (a*a != q*UNIT**2)
    assert a*a <= q*UNIT**2 <= b*b
    return (-b, -a) if sign < 0 else (a, b)


def data():
    certs = [certificate(alignment=e) for e in [F(0), F(1, 100000)]]
    # Compute K_l^2 from the squared Hilbert lengths of the rational pupil rows.
    def squared_length(v):
        return sum(x*x/F(2*p+1) for p, x in enumerate(v))
    L, O, D = map(squared_length, certs[0]["modes"])
    p = certs[0]["probabilities"]
    k2 = [F(1), L*O/(2*p[0])**2, (2*O/p[1])**2, O*D/p[2]**2, (2*D/p[3])**2]
    coef = []
    for j, row in enumerate(certs[0]["P_weights"], 1):
        coef.append([[str(i) for i in enclose_root((2*j+1)*w*w*k, w)]
                     for w, k in zip(row, k2)])
    risk = []
    for c in certs:
        b = ceil(c['bias_squared']*UNIT)
        v = ceil(c['variance_numerator']*UNIT)
        n = c['sufficient_n']
        assert b*n+v <= (UNIT//100)*n
        assert b*(n-1)+v > (UNIT//100)*(n-1)
        risk.append(dict(b=str(b), v=str(v), n=str(n)))
    simple = [rounded_design(e) for e in (F(0), F(1,100000))]
    assert simple[0]['matrix']==simple[1]['matrix']
    five = dict(coef=[[[str(v*(UNIT//10**6))]*2 for v in row]
                      for row in simple[0]['matrix']], risk=[])
    for d in simple:
        b,v=ceil(d['bias_squared']*UNIT),ceil(d['variance_numerator']*UNIT)
        n=d['sufficient_n']
        assert b*n+v <= (UNIT//100)*n
        assert b*(n-1)+v > (UNIT//100)*(n-1)
        five['risk'].append(dict(b=str(b),v=str(v),n=str(n)))
    tables = []
    for name in ('quarter.csv', 'tenth.csv'):
        grid = []
        with (ROOT/('ports_'+name)).open() as handle:
            ports = list(csv.DictReader(handle))
        with (ROOT/name).open() as handle:
            for m, row in enumerate(csv.DictReader(handle), 1):
                assert m == int(row['m'])
                counts = [row[s] for s in ('Q_lower','Q_upper','D_lower','D_upper')]
                assert ports[m-1]['m']==str(m)
                counts[1] = ports[m-1]['Q_upper']
                # Log plot coordinates rounded outwards in hundredths.
                marks = [len(str(int(v)**100))-1+(i % 2) for i, v in enumerate(counts)]
                grid.append(dict(counts=counts, marks=marks))
        tables.append(grid)
    return dict(digits=DIGITS, coef=coef, risk=risk, tables=tables, five=five)


def fixed(i, places):
    n = abs(i)
    return ('-' if i < 0 else '')+str(n//10**places)+'.'+str(n % 10**places).zfill(places)


def reduce_five(counts, obj):
    if min(counts)<0 or sum(counts)==0:
        raise ValueError("Use nonnegative channel counts with a positive total.")
    ap,am,bp,bm,d=counts
    # The generic call expects five numbers including a signed B difference.
    return reduce_counts([sum(counts),ap-am,bp-bm,bp+bm,d],obj["five"],paired=True)


def reduce_counts(values, obj, paired=False):
    n, a, b, o, d = values
    if n <= 0 or min(o,d) < 0 or abs(a)+(0 if paired else abs(b))+o+d > n:
        raise ValueError("The five counts violate the disjoint-output constraint.")
    out = {'beta': [], 'risk_upper': []}
    for row in obj['coef']:
        lo = hi = 0
        for (l, h), x in zip(row, (n,a,o,b,d)):
            y, z = x*int(l), x*int(h)
            lo += min(y,z)
            hi += max(y,z)
        div = n*(UNIT//10**8)
        out['beta'].append([fixed(lo//div, 8), fixed(-(-hi//div), 8)])
    for mode in obj['risk']:
        top = n*int(mode['b'])+int(mode['v'])
        div = n*(UNIT//10**12)
        out['risk_upper'].append(fixed(-(-top//div), 12))
    return out


def self_test(obj):
    """Independent coefficient check using the displayed radical formulas."""
    l0 = F(129,128)**2 * F(46081,46080)
    l1 = F(193,16)**2 / 3
    l2 = F(46081)
    z = [F(1), l0*l1*50**2, (2*l1*F(100,66))**2, l1*l2*F(100,33)**2,
         (2*l2*F(100,67))**2]
    weights = [[0, 1, 0, 0, 0], [-F(1,2), 0, F(3,4), 0, 0],
               [0, -F(1,4), 0, F(5,8), 0], [-F(23,32), 0, F(5,16), 0, F(35,64)]]
    for j, (row, exact) in enumerate(zip(obj['coef'], weights), 1):
        for (l,h), a, z2 in zip(row, exact, z):
            lo, hi = F(int(l),UNIT), F(int(h),UNIT)
            assert 0 <= hi-lo <= F(1,UNIT)
            if a < 0:
                lo, hi = -hi, -lo
            assert 0 <= lo and lo**2 <= a*a*(2*j+1)*z2 <= hi**2
    for table in obj['tables']:
        assert len(table) == 10
        for row in table:
            for i, (s,p) in enumerate(zip(row['counts'],row['marks'])):
                q = p-(i % 2)
                assert 10**q <= int(s)**100 < 10**(q+1)
    print("All 20 radical coefficients, 4 risk thresholds and 80 log endpoints passed.")


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts', nargs='*', type=int)
    parser.add_argument('--five',action='store_true',
                        help='five-output receiver, enter raw A+ A- B+ B- D counts')
    parser.add_argument('--refresh', action='store_true',
                        help='regenerate the embedded data in workbench.html')
    parser.add_argument('--check', action='store_true',
                        help='recompute data and compare with the HTML')
    args = parser.parse_args()
    obj = data()
    if args.counts:
        if len(args.counts) != 5:
            parser.error("Supply A+ A- B+ B- D." if args.five else "Supply n d_A d_B c_O c_D.")
        try:
            print(json.dumps((reduce_five if args.five else reduce_counts)(args.counts, obj), indent=2))
        except ValueError as error:
            parser.error(str(error))
    if args.check or args.refresh:
        pattern = r'^const exact = .*?;$'
        content = HTML.read_text()
        s = 'const exact = '+json.dumps(obj,separators=(',',':'))+';'
        updated, n = re.subn(pattern, lambda m:s, content, flags=re.MULTILINE)
        assert n == 1
        if args.refresh:
            HTML.write_text(updated)
        assert HTML.read_text() == updated
        self_test(obj)
    if not args.counts and not args.check and not args.refresh:
        parser.print_help()


if __name__ == '__main__':
    main()

