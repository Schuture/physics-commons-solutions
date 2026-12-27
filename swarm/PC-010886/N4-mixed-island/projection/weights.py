#!/usr/bin/env python3
"""Reproduce the small integer weights in the physical OPE inequalities.

This is optional discovery code for the corollaries. Uses the exact
polygon export and Python fractions, with no bootstrap search.
"""
import argparse
import ast
from itertools import combinations
from fractions import Fraction as Q
import json
from pathlib import Path
from corollaries import sources,from_polygon,need,aff,r0,a0,R,FINE_A,FINE_B
import volume

HERE=Path(__file__).resolve().parent


def goals():
    d=a0**3/2
    yield 'lower-a',[0,0,0,FINE_A[0]**2]
    yield 'upper-a',[0,0,0,-FINE_A[1]**2]
    yield 'upper-b',[0,0,sum(R),-FINE_B[1]**2]
    for label,g in [
        ('ratio',[Q('35.7'),Q('-5.57'),1,0]),
        ('a',[Q('-1.55'),Q('.472'),0,-d]),
        ('b',[Q('35.26'),Q('-5.1685'),a0,-d*r0]),
        ('b-1.457a',[Q('37.55'),Q('-5.858'),a0,0])]:
        yield label+'-band-lower',[-q for q in g]
        yield label+'-band-upper',g


def solve(rows,V,g):
    slope=aff(0,g)[1:]
    norm=max(map(abs,slope))
    y=[t/norm for t in slope]
    z=max(V,key=lambda q:sum(t*x for t,x in zip(y,q)))
    active=[k for k,row in rows.items() if volume.dot(row,z)==0]
    for keys in combinations(active,4):
        M=[[rows[k][i+1] for k in keys] for i in range(4)]
        den=volume.det(M)
        if not den:continue
        w=[volume.det([row[:j]+[t]+row[j+1:] for row,t in zip(M,y)])/den for j in range(4)]
        if min(w)<0:continue
        need([sum(t*q for t,q in zip(row,w)) for row in M]==y)
        vals=[int(q*10**7+Q(1,2)) for q in w]
        return {k:x for k,x in zip(keys,vals) if x}
    raise ArithmeticError('no optimum weights')


def run(source):
    cuts,_=from_polygon(json.loads(source.read_text()))
    rows=sources(cuts)
    V=volume.vertices(list(rows.values()))
    program=ast.parse((HERE/'corollaries.py').read_text())
    dictionaries=[ast.literal_eval(t) for t in ast.walk(program) if isinstance(t,ast.Dict) and t.keys]
    need(len(dictionaries)==11)
    for name,g in goals():
        ans=solve(rows,V,g)
        need(ans in dictionaries,name,ans)
        dictionaries.remove(ans)
        print(name,ans)
    need(not dictionaries)
    print('ALL 11 WEIGHT LISTS MATCH')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('polygon',type=Path,nargs='?',default=HERE/'polygon.json')
    args=parser.parse_args()
    run(args.polygon)
