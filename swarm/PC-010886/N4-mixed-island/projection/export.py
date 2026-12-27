#!/usr/bin/env python3
"""Write the exact projection of the recorded inequalities for inspection.

This script processes the output of the verifier. It does not establish
the signs of the functionals. Run verify.py --extras to establish them.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse
from itertools import combinations
import json
import re

from enclose import inputs,reference
from hull import magnitudes,points,polygon,area,physical,band,normalized,value
from eliminate import compare,need
from flint import fmpq as Q, fmpq_mat as Matrix

HERE=Path(__file__).resolve().parent


def read(path,short):
    text=path.read_text()
    region,limits,bc=inputs(short)
    name='quick' if short else 'full'
    n=len((HERE/(name+'.jsonl')).read_text().splitlines())
    need(str(region) in text and 'PROJECTED ENCLOSURE VERIFIED '+name in text)
    lines=re.findall(r'^Affine lower bound cut#(\d+) (\[.*\])$',text,re.M)
    if lines:
        need(text.splitlines()[-1].startswith('VERIFIED '))
        need({int(k) for k,_ in lines}==set(range(1,n+1)))
        rows=[json.loads(s) for k,s in sorted(lines,key=lambda t:int(t[0]))]
    else:
        rows=[json.loads(s) for s in re.findall(r'^PASS (\[.*\])$',text,re.M)]
    need(len(rows)==n and n>0)
    need(all(len(row)==5 and all(type(x) is int for x in row) for row in rows))
    return rows


def ranges(planes,limits,vertices):
    """Give a short upper and lower witness for each quoted linear form."""
    directions=[
        [1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],
        [-9,1,0,0],[1,Q(-156,1000),Q(28,1000),0],
    ]

    def proof(g):
        # Maximize g dot v on the box plus cuts. Find a conic combination
        # certifying that this particular vertex is optimal.
        vals=[sum(q*t for q,t in zip(g,v)) for v in vertices]
        maximum=max(vals)
        k=vals.index(maximum)
        y=normalized(limits,vertices[k])
        active=[i for i,f in enumerate(planes) if value(f,y)==0]
        slope=Matrix([[q*(h-l)/2] for q,(l,h) in zip(g,limits)])
        c=sum(q*(h+l)/2 for q,(l,h) in zip(g,limits))-maximum
        for ids in combinations(active,4):
            A=Matrix([planes[i][1:] for i in ids]).transpose()
            if not A.det():continue
            w=A.solve(slope)
            if min(w.entries())<0:continue
            need(A*w==slope and sum(planes[i][0]*z for i,z in zip(ids,w.entries()))==c)
            return dict(vertex=k,upper_bound=str(maximum),
                        weights={str(i):str(z) for i,z in zip(ids,w.entries()) if z})
        raise ValueError('no optimality witness')

    return [dict(direction=list(map(str,g)),positive=proof(g),negative=proof([-q for q in g]))
            for g in directions]


def make(rows,short=False):
    region,limits,bc=inputs(short)
    reference(limits,rows)
    cuts=rows+magnitudes(limits,bc)
    vertices=[physical(limits,x) for x in points(cuts)]
    projected=polygon(vertices)
    w,proofs,source=compare(cuts,limits,projected)
    planes=[list(x) for x in source]
    combos=[]
    for i,(edge,weights) in enumerate(proofs):
        w1={str(j):str(t) for j,t in enumerate(weights) if t}
        line=[sum(F(t)*planes[int(j)][k] for j,t in w1.items()) for k in range(5)]
        need(tuple(line)==edge+(0,0))
        combos.append(dict(from_vertex=i,edge=list(edge),weights=w1))
    # Write in physical coordinates for ease of use. The edge
    # coefficients, like the input planes, act on normalized X.
    fraction=area(projected)/((limits[0][1]-limits[0][0])*(limits[1][1]-limits[1][0]))
    print(len(planes),'inequalities',len(vertices),'vertices',len(combos),'projected edges')
    print('Area fraction',fraction,'approximately',float(fraction))
    return dict(axes=['s','e','b/a','1/a^2'],box=[list(map(str,r)) for r in limits],
                constraints=planes,vertices=[list(map(str,r)) for r in vertices],
                polygon=[list(map(str,r)) for r in w],relative_area=str(fraction),
                edge_proofs=combos,bands=ranges(planes,limits,vertices),
                b_interval=list(map(str,bc)))


def run(args):
    record=make(read(args.log,args.quick),args.quick)
    out=args.out
    data=json.dumps(record,indent=2,ensure_ascii=True)+'\n'
    if args.compare:
        need(out.read_text()==data,'different saved numbers')
        print('File matches',out)
    else:
        out.write_text(data)
        print('Wrote',out)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('log',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--compare',action='store_true')
    run(ap.parse_args())
