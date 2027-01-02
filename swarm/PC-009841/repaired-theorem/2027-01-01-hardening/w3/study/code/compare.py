#!/usr/bin/env python3
"""Recompute group statistics, verify hashes and compare the numerical claims in the reports."""
import re
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from audit import dyadic,require

def signed_stats(path):
    for line in (path/'signs.sha256').read_text().splitlines():
        h,filename=line.split()
        require(sha256((path/filename).read_bytes()).hexdigest()==h,filename)
    result=[]
    grid=[]
    for group in range(4):
        lines=(path/f'group{group}.tsv').read_text().splitlines()
        fields=[line.split() for line in lines]
        grid.append([row[:11] for row in fields])
        size=len(fields)
        depth=max(int(row[1]) for row in fields)
        used=sum(int(row[3]) for row in fields)
        u=max(dyadic(row[11]) for row in fields)
        other=max(dyadic(row[12]) for row in fields)
        keys=(path/f'group{group}.txt').read_text().split()
        summary=dict(zip(keys[::2],keys[1::2]))
        require([int(summary[k]) for k in ['leaves','depth','panels','failures']]==[size,depth,used,0], 'summary')
        require(int(summary['visits'])==2*size-int(summary['roots']),'binary tree visits')
        require((dyadic(summary['upper']),dyadic(summary['other']))==(u,other),'maxima')
        result.extend([u,other] if group==3 else [u])
        print(f'  {group}: {size} leaves, depth {depth}, {used} panels')
    return result,grid

def old_stats(path):
    log=(path/'legacy.txt').read_text()
    counts=[int(s) for s in re.findall(r'accepted leaves (\d+)',log)]
    attempts=[int(s) for s in re.findall(r'integration intervals (\d+)',log)]
    panels=[int(s) for s in re.findall(r'deepest \d+  panels (\d+)',log)]
    raw=re.findall(r'worst line \d+, (-0x[0-9a-f.]+p-\d+)', log)
    require(sum(counts)==124395 and sum(attempts)==42302941 and sum(panels[:3])==38655498,'legacy totals')
    require(len(raw)==5,'legacy extrema')
    return list(map(dyadic,raw))

def upward(x):
    with localcontext() as ctx:
        ctx.prec=8
        ctx.rounding=ROUND_CEILING
        return format(Decimal(x.numerator)/Decimal(x.denominator),'E')

def main():
    path=Path(__file__).resolve().parent/'outputs'
    print("Arb")
    a,grid=signed_stats(path)
    print("MPFR")
    b,other=signed_stats(path/'mpfr')
    require(grid==other,'grids or modes changed')
    n=0
    for g in range(4):
        name=f'group{g}.tsv'
        with (path/name).open() as left,(path/'mpfr'/name).open() as right:
            for arbrow,mpfrrow in zip(left,right,strict=True):
                for field in ([11,12] if g==3 else [11]):
                    require(dyadic(mpfrrow.split()[field])<dyadic(arbrow.split()[field]),
                            'MPFR endpoint is not tighter on this record')
                    n+=1
    print('MPFR strictly tighter on all',n,'recorded bounds')
    old=old_stats(path)
    print("group    legacy       Arb          MPFR     (8 significant figures rounded up)")
    for j,name in enumerate(['0','1','2','dK','dv']):
        print(name,'  ',*(upward(result[j]) for result in [old,a,b]))
        prove=F(['-8.67e-6','-1.41e-5','-3.95e-23','-.03947','-.02522'][j])
        require(max(a[j],b[j])<prove<old[j]<0,'weakened bounds or comparison')
    print("PASS same grids, modes and panel counts, comparison of strict upper bounds")

if __name__=='__main__':
    main()
