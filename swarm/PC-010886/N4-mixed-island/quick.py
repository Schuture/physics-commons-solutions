#!/usr/bin/env python3
"""An order-15 demonstration covering all N4 rungs, with OPE bounds.

Uses the same signs as verify.py, with direct Taylor evaluation and
no calls involving a previously proved magnitude bound.
"""
from fractions import Fraction as Q
import argparse
import json
import time
from flint import ctx
from radial import require
import verify as v

OUTER=(500000000,562500000,500000000,3000000000)
PLAIN=(517662500,519232500,1406000000,1421000000)
INNER=(517930000,518640000,1409000000,1417000000)
RATIO=Q('1.437'),Q('1.477')
TARGETS={(0,1):Q('1.049'),(0,-1):Q('1.055'),(1,1):Q('1.513'),(1,-1):Q('1.552')}


def data():
    # Reuse exact rows from four of the main files, and add the low order
    # substitutes for dimension, direction and two-sided magnitude tests.
    selected={'outer':range(1,40),'edge':range(1,5),'wide':range(3,35),
              'inner':[*range(1,11),12,13,*range(19,23),*range(30,47)]}
    needed={label+'#'+str(i) for label,ids in selected.items() for i in ids}
    tiles=[(tag,r) for tag,r in v.readfiles(selected) if tag in needed]
    require({tag for tag,r in tiles}==needed)
    aux=[]
    for i,line in enumerate((v.ROOT/'certificates'/'quick.jsonl').read_text().splitlines(),1):
        row=json.loads(line)
        tag='quick#'+str(i)
        v.validate({key:x for key,x in row.items() if key!='ope'})
        if 'ope' in row:
            k,sign,val=row['ope']
            require(type(k) is int and type(sign) is int and val==str(TARGETS[k,sign]))
            require('wedge' in row and row['box'][0]>v.D//2)
            aux.append((tag,row))
        else:tiles.append((tag,row))
    require(all('ope' not in r for tag,r in tiles))
    require(all('ends' not in r and r['L']<=15 and r['K']<=28 for _,r in tiles+aux))
    return tiles,aux


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=8,choices=range(1,9))
    args=ap.parse_args()
    ctx.prec=160
    ctx.threads=1
    t=time.perf_counter()
    tiles,aux=data()
    rows=[r for _,r in tiles]
    v.reference(INNER,RATIO,False)
    v.reference(PLAIN,RATIO,False)
    for i,value in enumerate([Q('1.05185373'),Q('1.53244304')]):
        require(TARGETS[i,1]<value<TARGETS[i,-1])
    print('Input',OUTER,'scale',v.D)
    print('Without scan',PLAIN,'cells',v.frame_coverage([r for r in rows if 'wedge' not in r],OUTER,PLAIN))
    print('With scan',INNER,'cells',v.frame_coverage(rows,OUTER,INNER))
    print('Directions',RATIO,'cells',v.cover(rows,INNER,lambda group:v.covers_angle(group,RATIO)))
    v.magnitude_cover(aux,INNER,RATIO,TARGETS)
    v.DIRECT=True
    v.verify(tiles+aux,workers=args.workers,partition=False)
    print('QUICK VERIFIED',len(tiles+aux),'rows in',v.perf_counter_ms(t),'ms',flush=True)


if __name__=='__main__':main()
