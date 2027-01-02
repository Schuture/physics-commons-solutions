#!/usr/bin/env python3
"""Reproduce selected captured outputs on the supplied workstation.

Timings, process RSS and platform comments are ignored. Numerical fields
are matched as printed. Other BLAS builds can pass the numerical checks
in the individual scripts and still give different last digits here.
Each selected group runs sequentially and writes no files.
"""
from pathlib import Path
from time import perf_counter
import argparse
import csv
import os
import re
import subprocess
import sys

base=Path(__file__).resolve().parent
groups={
    'basic': [
        ('budget.py','budget.json'),
        ('check_identities.py --full','identities.txt'),
        ('closed_score.py --full','closed_score.txt'),
        ('bench.py','bench.csv'),
        ('exact_marker.py --max-m 256','exact_marker.csv'),
        ('markers.py','markers.csv'),
        ('site_check.py','site_check.txt'),
        ('matched.py','matched.csv'),
        ('quadrature.py','quadrature.csv'),
        ('complex_exact.py --full','complex_exact.csv'),
        ('compact.py','compact.csv'),
    ],
    'eight': [
        ('eight_scaling.py --sizes 4 8 12 16 24 32 40 48','eight_scaling.csv'),
        ('eight_scaling.py --sizes 64','eight64.csv')
    ],
    'spin': [('closed_grid.py --max-m 4096','closed_grid.csv')],
    'linear': [('compact.py --no-small --sizes 40 48 56 64 --delta 0','compact_big.csv')]
}


def canon(name,data):
    rows=data.strip().splitlines()
    if name.endswith('.csv'):
        rows=[row for row in rows if not row.startswith('#')]
        vals=list(csv.reader(rows))
        keep=[i for i,x in enumerate(vals[0]) if not x.endswith('_s') and not x.startswith('peak_rss')]
        return [tuple(row[i] for i in keep) for row in vals]
    if name=='closed_score.txt':
        return [x.rsplit(' | ',1)[0] for x in rows]
    return [re.sub(r'(?<=in )[\d.]+ s$|(?<=cumulative s=)[\d.]+$', '<elapsed>', row)
            for row in rows]


def run(spec,name):
    start=perf_counter()
    src,*args=spec.split()
    env=os.environ.copy()
    for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
        env[key]='1'
    raw=subprocess.run([sys.executable,'-B',str(base/src),*args],
                       check=True,text=True,stdout=subprocess.PIPE,env=env).stdout
    before=canon(name,(base/name).read_text())
    after=canon(name,raw)
    if before!=after:
        first=next(((a,b) for a,b in zip(before,after) if a!=b),None)
        raise ValueError((name,'mismatch',len(before),len(after),first))
    print(f'{name:20s} matched   {perf_counter()-start:.3f} s',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('groups',nargs='+',choices=list(groups))
    args=ap.parse_args()
    assert __debug__
    for group in args.groups:
        for spec,name in groups[group]:
            run(spec,name)

