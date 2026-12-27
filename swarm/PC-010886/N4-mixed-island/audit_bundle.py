#!/usr/bin/env python3
"""Check consistency of the reader-facing numbers, job lists and proof output.

Does not check functional signs. Use verify_all.py to produce a fresh
proof run, then pass the run directory here. The default reads logs/.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
import re
import argparse
import json

import verify as v
import ward
from audit_cover import check_statement,need
import window_table
from projection import corollaries
HERE=Path(__file__).resolve().parent

def records(path):
    return [json.loads(s) for s in (HERE/path).read_text().splitlines()]

def listed(path):
    return [(Path(path).stem+'#'+str(i),r) for i,r in enumerate(records(path),1)]

def jobs(label,data):
    plans=records('search/'+label+'.jsonl')
    need(len(plans)==len(data),label,len(plans),len(data))
    for (key,rec),job in zip(data,plans):
        need('alpha' not in job,'weight vector in search plan')
        need(job.get('id',key)==key,key)
        for col,x in rec.items():
            if col!='alpha':
                need(job.get(col)==x,'plan mismatch',key,col)
        N=(rec['L']+1)*(rec['L']+3)//8
        need(len(rec['alpha']) in (N,5*N),key)
        if 'mixed' in job:need(job['mixed']==(len(rec['alpha'])==5*N),key)
    print('Search inputs',label,len(data),'OK')

def main_data():
    main=v.readfiles(v.FILES+v.MAGNITUDES)
    count=Counter(r['L'] for _,r in main)
    print('Main rows at each L',sorted(count.items()))
    ng=sum(v.expected_groups(r) for _,r in main)
    print('Main rows',len(main),'groups',ng,'arcs',sum('wedge' in r for _,r in main))
    print('Main rows, maximum energy threshold K',max(r['K'] for _,r in main))
    jobs('plan',main)
    for name,path in [('quick','certificates/quick'),('windows','certificates/windows'),
                      ('projection-quick','projection/quick'),('projection-full','projection/full'),
                      ('alternate','alternate/magnitudes'),('threshold','threshold/gap'),
                      ('lower','threshold/lower'),('threshold-magnitudes','threshold/threshold-magnitudes'),
                      ('lower-magnitudes','threshold/lower-magnitudes')]:
        jobs(name,listed(path+'.jsonl'))
    return main

def match(log,pairs,regular):
    found=re.findall(regular,log,re.M)
    expected=Counter((tag,str(v.expected_groups(r))) for tag,r in pairs)
    need(Counter(found)==expected,'missing, repeated or unexpected functional')
    return sum(int(k) for _,k in found)

def distinct(data):
    """Count forced multiplets without double-counting overlapping ranges."""
    need(set(data)==set(range(1,57)))
    chosen=list(range(1,29))
    need(all(data[i][0]=='open' and data[i][3]>3 and data[i][5]>0 for i in chosen))
    charge=Counter(data[i][1] for i in chosen)
    need(charge=={'even':13,'odd':15})
    need(len({data[i][1:3] for i in chosen})==23)
    for i,j in combinations(chosen,2):
        _,c,l,x,y,*_=data[i]
        _,d,m,z,w,*_=data[j]
        need((c,l)!=(d,m) or y<=z or w<=x)
    for i,j in [(17,53),(19,54),(21,55),(24,56)]:
        mode,c,l,x,y,*_=data[i]
        kind,d,m,z,w,*_=data[j]
        need(kind==mode and (c,l)==(d,m) and x<z<w<y and data[j][5]>0)
    print('Disjoint spectral windows for 13 even and 15 odd primaries, plus four nested intervals')

def check_main(main,log):
    arcs=sum('wedge' in r for _,r in main)
    expected=f'VERIFIED {len(main)} functionals; {arcs} projective wedges; '
    need(log.splitlines()[-1].startswith(expected),'final verification line')
    ng=match(log,main,r'^  PASS (\w+#[0-9]+) groups=(\d+) ')
    print('Main run matches',len(main),'records and',ng,'groups')
    for box in (v.OUTER,v.PLAIN,v.INNER,v.EARLY_BOX,v.MID_BOX,v.RATIO,v.EARLY_RATIO,v.MID_RATIO):
        need(str(box) in log,'geometry',box)
    for k,t in v.OPE.items():need(f'OPE bound {k} {t} cells ' in log,'OPE',k)
    need('MULTIPLICITY VERIFIED in ' in log)
    need('WARD VERIFIED c_T/c_B > '+str(ward.BOUND) in log)
    need('PROJECTED ENCLOSURE VERIFIED full' in log)
    curves=window_table.parse(log)
    window_table.check_stress(curves)
    distinct(curves)
    table='\n\n'.join(window_table.blocks(curves))
    print('Windows',len(curves),'rows, stress-weight implications OK')
    return table

def check_threshold(name,log):
    gap,tag={'threshold':('29/10','gap'),'lower':('11/4','lower')}[name]
    pairs=[]
    for file,key in [(tag,'gap'),(name+'-magnitudes','magnitude')]:
        for i,row in enumerate(records('threshold/'+file+'.jsonl'),1):
            pairs.append((key+'#'+str(i),row))
            if key=='magnitude':
                j,sgn,c=row['ope']
                need(f'OPE bound {(j,sgn)} {c} cells ' in log)
    n=match(log,pairs,r'^PASS ((?:gap|magnitude)#\d+) groups (\d+) ')
    need('EXTRA SCALAR MULTIPLICITIES VERIFIED' in log)
    need('MAGNITUDES VERIFIED '+gap in log)
    need(log.splitlines()[-1].startswith(f'GAP VERIFIED {gap} {len(pairs)-4} rows 4 magnitude rows {n} groups '))
    print('G =',gap,len(pairs),'rows',n,'groups OK')

def run(args):
    check_statement()
    rows=main_data()
    if args.data:return
    root=args.rundir or HERE/'logs'
    log=(root/'full.log').read_text()
    table=check_main(rows,log)
    need(table==(root/'window_table.md').read_text().strip(),'table export')
    need(table in (HERE/'NOTES.md').read_text(),'displayed table')
    poly=json.loads(((root if args.rundir else HERE/'projection')/'polygon.json').read_text())
    need(0<10*F(poly['relative_area'])<3,'area claim')
    if args.rundir:
        saved=json.loads((HERE/'projection'/'polygon.json').read_text())
        need(saved==poly,'saved projection and fresh projection differ')
    rows=re.findall(r'^Affine lower bound cut#(\d+) (\[.*\])$',log,re.M)
    n=len(records('projection/full.jsonl'))
    need(len(rows)==n and {int(i) for i,z in rows}==set(range(1,n+1)))
    need([json.loads(z) for i,z in sorted(rows,key=lambda r:int(r[0]))]==poly['constraints'][8:-2],
         'functional constraints do not match polygon')
    print('Projected edges',len(poly['polygon']),'cuts',n,'relative area below',
          (100000000*F(poly['relative_area'])//1+1),'/100000000')
    cuts,frac=corollaries.from_polygon(poly)
    cuts2,upper=corollaries.from_log(log)
    need(cuts==cuts2 and frac<=upper,'joint inequalities or area differ')
    corollaries.check(cuts,upper)
    for name in ['threshold','lower']:
        path=(name if args.rundir else name+'8')+'.log'
        check_threshold(name,(root/path).read_text())
    print('BUNDLE AUDIT PASSED')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',action='store_true',help='check statement and job lists only')
    parser.add_argument('rundir',nargs='?',type=Path,help='optional output of verify_all.py --out')
    run(parser.parse_args())
