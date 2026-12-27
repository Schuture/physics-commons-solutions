#!/usr/bin/env python3
"""Cross-check Section 16 output, job plans and proof inputs.

This is a consistency check only. A fresh complete check of signs and
coverage is performed by enclose.py and primaries.py or by the independent
alternate/stability.py. No proof program reads these log files.
"""
import argparse
import ast
from collections import Counter
import json
from pathlib import Path
import re
import enclose
import primaries
from radial import require
import verify as v
import quick

HOME=Path(__file__).resolve().parent.parent
LOG=HOME/'logs'


def lines(path):
    return [json.loads(s) for s in (HOME/path).read_text().splitlines()]


def text(name):
    return (LOG/(name+'.log')).read_text()


def proof(primary,integer):
    if primary:
        label,plan,log,physical='primary','primary','primaries','primary-audit'
        final='PRIMARY WEIGHT VERIFIED'
        records=primaries.read()
        box=primaries.OUTER
    else:
        label,plan,log,physical='additional','stability','stability','stability-audit'
        final='STABILITY VERIFIED'
        records=enclose.read()
        box=quick.OUTER
    jobs=lines('search/'+plan+'.jsonl')
    saved=lines('stability/'+label+'.jsonl')
    require(len(jobs)==len(saved)>0)
    for j,r in zip(jobs,saved):
        require('alpha' not in j and j['wedge']==r.get('wedge'))
        for col in ('L','K','box','t'):require(j[col]==r[col])
    search=text(plan+'-replay')
    require('Different rows []' in search and f'Reconstructed {len(jobs)} integer vectors' in search)
    want={}
    for k,r in records:
        require(k not in want)
        n=(r['L']+1)*(r['L']+3)//8
        mixed=len(r['alpha'])==5*n
        want[k]=v.expected_groups(r)+2+2*mixed
    signs=text(log)
    found=re.findall(r'^PASS ([\w#]+) groups (\d+) ',signs,re.M)
    require(Counter((name,int(g)) for name,g in found)==Counter(want.items()),'tasks')
    require(signs.splitlines()[-1].startswith(f'{final} {len(want)} rows {sum(want.values())} groups, weight at most 1/1000 in '))
    rows=[r for _,r in records]
    nc=v.frame_coverage([r for r in rows if 'wedge' not in r],box,quick.PLAIN)
    mc=v.frame_coverage(rows,box,quick.INNER)
    pc=v.cover(rows,quick.INNER,lambda g:v.covers_angle(g,quick.RATIO))
    require('Input '+str(box)+' scale '+str(v.D) in signs)
    for key,t,n in [('Without scan',quick.PLAIN,nc),('With scan',quick.INNER,mc),('Ratio',quick.RATIO,pc)]:
        require(f'{key} {t} cells {n}' in signs)
    ext=text(physical)
    checked=re.findall(r'^PASS ([\w#]+) (pure|mixed) (\d+) additional scalar dimensions (\d+)',ext,re.M)
    require(Counter(k for k,*_ in checked)==Counter(want.keys()))
    require(all(int(n)==5+int(primary) for k,m,n,t in checked) and sum(int(t) for k,m,n,t in checked)==1)
    require('PHYSICAL STABILITY AUDIT PASSED' in ext)
    if primary:
        neg=next(line for line in ext.splitlines() if line.startswith('Specimens where'))
        cases=ast.literal_eval(neg[neg.index('['):])
        require(len(cases)==len(set(cases))==48)
        require(all(k in want and d=='500001/1000000' for k,d in cases))
        print('Unweighted finite test rejected at 48 centers')
    if integer:
        more=text('alternate-stability')
        prefix='primary' if primary else 'weighted'
        pairs=re.findall(r'^PASS \d+ '+prefix+r' ([\w#]+) groups (\d+) ',more,re.M)
        require(Counter((name,int(g)) for name,g in pairs)==Counter(want.items()),'alternate tasks')
        require(more.splitlines()[-1].startswith('ALTERNATE STABILITY VERIFIED 271 records '))
    print(label,len(records),'including',len(jobs),'new vectors,',sum(want.values()),'groups, cells',nc,mc,pc)
    return {label+'#'+str(i):r for i,r in enumerate(saved,1)}


def main(integer):
    data={**proof(False,integer),**proof(True,integer)}
    tail=text('tail-stability')
    got=re.findall(r'^PASS stability/([\w#]+) controls (\d+) splits (\d+) depth (\d+) ',tail,re.M)
    require(Counter(k for k,*_ in got)==Counter(data.keys()))
    for k,c,s,d in got:
        r=data[k]
        L=r['L']
        mixed=len(r['alpha'])==5*(L+1)*(L+3)//8
        require(int(c)==(L+1)*(L//2+1)*(3 if mixed else 1))
    counts=len(data),sum(int(c) for k,c,s,d in got),sum(int(s) for k,c,s,d in got),max(int(d) for k,c,s,d in got)
    require(counts==(235,111714,201,13))
    require(tail.splitlines()[-1].startswith('INTEGER TAIL AUDIT PASSED'))
    spins=text('spins-stability')
    n=sum(r['K']//2 for r in data.values())
    m=sum(r['K']-1 for r in data.values() if len(r['alpha'])==5*(r['L']+1)*(r['L']+3)//8)
    require(spins.splitlines()[-1].startswith(f'ALL SPIN TESTS PASSED {2*(m+n)} finite tests {len(data)} rows '))
    print('Integer tail tests',counts,'spin comparisons',2*(m+n))
    print('STABILITY COMPARISON PASSED', 'including integer proof' if integer else 'for primary checks')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--integer',action='store_true')
    main(parser.parse_args().integer)
