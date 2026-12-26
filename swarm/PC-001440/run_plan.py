"""Enumerate every search in the revised benchmark, including partition tests.

Run after prepare_cells.py. Existing pools are resumed. A count of zero H
is handled analytically from the clean slab and needs no random starts.
"""
from __future__ import annotations

import argparse
import csv

from prepare_cells import DATA, POTS, FACETS, LARGE, STUDY_GBS
from search import coverage, keyname, POOLS, Engine, run_pool

with (DATA/'posted_energies.csv').open() as file:
    ORIGINAL = {(row['gb'],row['pot'],int(row['n_h'])):int(row['n_h_lower'])
                for row in csv.DictReader(file)}


def starts_for(label,pot,n):
    if label.startswith('F'):
        return 24
    if label.startswith('B'):
        return 8
    if pot in ('pace','nqc'):
        if (label,n) in [('G0',15),('G2',11),('G5',20)]:
            return 32
        if label=='G6':
            return 12
    return 16


def other_partitions(label,pot,n):
    """(k, reason) with k H on L. Use the union for PACE and NQC-PACE."""
    if label.startswith('B'):
        return []
    name=STUDY_GBS[int(label[1:])]['name']
    tests={}
    for model in (POTS[:2] if pot in POTS[:2] else [pot]):
        k=ORIGINAL[name,model,n]
        if k!=n//2:
            tests.setdefault(k,[]).append('posted_'+model)
    if label in ['G4','G6']:
        tests.setdefault(n//2+1,[]).append('transfer_one_to_L')
    return [(k,'+'.join(tests[k])) for k in sorted(tests)]


def inventory():
    primary, extra={},{}
    for pot in POTS:
        for f in FACETS:
            primary['F'+f,pot,'F',1]=starts_for('F'+f,pot,1)
        for label in [f'G{i}' for i in range(7)]+([f'B{i}' for i in LARGE] if pot in POTS[:2] else []):
            for n in coverage(label):
                m=starts_for(label,pot,n)
                for b,j in [('G',n),('L',n//2),('U',n-n//2)]:
                    primary[label,pot,b,j]=m
                for k,reason in other_partitions(label,pot,n):
                    for b,j in [('L',k),('U',n-k)]:
                        if j>0:
                            extra[label,pot,b,j]=8 if label=='G6' else 12
    for key in list(extra):
        if key in primary:
            del extra[key]
    return primary,extra


def records():
    return [dict(key=keyname(*k),label=k[0],pot=k[1],branch=k[2],n_h=k[3],
                 starts=m,role=role)
             for role,d in zip(['primary','partition_test'],inventory())
             for k,m in d.items()]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pots',nargs='+',default=POTS)
    ap.add_argument('--labels',nargs='+')
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--partition-only',action='store_true')
    group.add_argument('--primary-only',action='store_true')
    ap.add_argument('--list',action='store_true',help='print pool names and sample sizes only')
    args=ap.parse_args()
    POOLS.mkdir(exist_ok=True)
    rows=records()
    for pot in args.pots:
        engine=Engine(pot)
        for r in rows:
            if r['pot']!=pot or (args.labels and r['label'] not in args.labels):
                continue
            if args.primary_only and r['role']!='primary':
                continue
            if args.partition_only and r['role']=='primary':
                continue
            if args.list:
                print(r['role'],r['key'],r['starts'])
            else:
                run_pool(engine,r['label'],pot,r['branch'],r['n_h'],r['starts'])
        engine.close()


if __name__=='__main__':
    main()
