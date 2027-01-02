#!/usr/bin/env python3
"""Finite example of the rational macroscopic tilt search in D3.

The single limiting triple is a=b=1/2,r=1. The interval is [1/4,1].
Generation uses binary floating point to propose dyadic witnesses.
Verification uses only integer and rational arithmetic.
"""
import argparse
import csv
import math
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from time import perf_counter

HEADER='den,left,w_num,t_num,bits'
GOAL=1+Q(1,2**26)


def slope(w):
    # Evaluate derivative of the profile log partition at the minimizing
    # positive radius. These float operations influence proposals only.
    lo,hi=0.,1./w
    a=w+1./w
    for _ in range(50):
        t=(lo+hi)/2
        p=(1-t*w)*(1-t/w)
        u=1-t*a/2
        site=1/p-2/u+1
        h=t*((a-2*t)/p**2-a/u**2)
        if h>4*site:
            hi=t
        else:
            lo=t
    return t, t*(w-1/w)*(p**-2-u**-2)/(4*site)


def propose(x,bits=24):
    lo,hi=0.,10.
    for _ in range(54):
        mid=(lo+hi)/2
        w=math.exp(mid)
        t,u=slope(w)
        if u<x:
            lo=mid
        else:
            hi=mid
    return round(w*2**bits),round(t*2**bits),bits


@lru_cache(None)
def expD(c,r):
    # exp(M D(c/M,r/M)). Python evaluates 0**0 as 1.
    return Q((c+r)**(c+r),c**c*r**r)


def expI(c,M,j):
    return expD(c,M)**2/(expD(c,M+j)*expD(c,M-j))


def certify(M,j,numw,numt,bits):
    if M<2 or M%2 or not 0<=j< M or bits<=0:
        return False
    w,t=Q(numw,2**bits),Q(numt,2**bits)
    if w<1 or not 0<t<1/w:
        return False
    site=1/((1-t*w)*(1-t/w))-2/(1-t*(w+1/w)/2)+1
    if site<=0:
        return False
    # Test exp(2M times the gap) > GOAL^(2M) at both endpoints.
    # Concavity extends the same bound throughout the interval.
    constant=(2*t)**(4*M)/site**M
    threshold=GOAL**(2*M)
    for i in [j,j+1]:
        value=w**(4*i)*constant*expI(M//2,M,i)/expI(M,M,i)**2
        if value<=threshold:
            return False
    return True


def partition(M,j):
    proposal=propose((j+.5)/M)
    if certify(M,j,*proposal):
        yield (M,j,*proposal)
    else:
        if M>=8192:
            raise ArithmeticError((M,j))
        yield from partition(2*M,2*j)
        yield from partition(2*M,2*j+1)


def check(rows):
    pos=Q(1,4)
    size=0
    for row in rows:
        M,j,*rest=row
        if Q(j,M)!=pos or not certify(M,j,*rest):
            raise ValueError(row)
        pos=Q(j+1,M)
        size+=1
    if pos!=1:
        raise ValueError(('incomplete',pos))
    return size


def main():
    tic=perf_counter()
    ap=argparse.ArgumentParser()
    ap.add_argument('--generate',action='store_true')
    opts=ap.parse_args()
    if opts.generate:
        print(HEADER,flush=True)
        for j in range(1,4):
            for row in partition(4,j):
                print(*row,sep=',',flush=True)
    else:
        with Path(__file__).with_suffix('.csv').open() as f:
            if next(f).strip()!=HEADER:
                raise ValueError('header')
            data=[tuple(map(int,line)) for line in csv.reader(f)]
        n=check(data)
        print('Rational witnesses verified on [1/4,1] at a=b=1/2,r=1')
        print('Gap > log(1+2^-26) > 2^-27')
        print(f'Intervals {n}, largest denominator {max(r[0] for r in data)}, elapsed {perf_counter()-tic:.3f} s')


if __name__=='__main__':
    main()

