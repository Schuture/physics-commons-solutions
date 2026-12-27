#!/usr/bin/env python3
"""Compare all auxiliary audit sets, record counts and logs.

A consistency check of delivered data. Run the proof commands for signs.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction
import argparse
import ast
import json
import re
from audit_spins import sets,groups,pure
from audit_tail import inputs
from verify import expected_groups
from audit_physical import ensure

P=Path(__file__).resolve().parent


def records(path):
    return list(map(json.loads,(P/(path+'.jsonl')).read_text().splitlines()))


def log(name):
    return (P/'logs'/(name+'.log')).read_text()


def canonical(r):
    return json.dumps(r,sort_keys=True,separators=(',',':'))


def all_spins():
    data=Counter()
    total=0
    for part in ('main','threshold','supplement','stability','strip'):
        expected=Counter()
        n=0
        for rows,gap in sets(part):
            data.update(canonical(r) for k,r in rows)
            for L,K,odd,d,rs in groups(rows):
                m=len(rs)
                z=2*m*(K-1 if odd else K//2)
                expected[(L,K,'odd' if odd else 'even',d,m,z)]+=1
                n+=z
        text=log('audit_spins' if part=='main' else 'spins-'+part)
        seen=Counter()
        for line in text.splitlines():
            if line.startswith('PASS '):
                _,l,k,c,_,d,_,m,_,z,_,t=line.split()
                seen[(int(l),int(k),c,Fraction(d),int(m),int(z))]+=1
        ensure(seen==expected and text.splitlines()[-1].startswith('ALL SPIN TESTS PASSED '+str(n)+' finite tests '))
        print('Regular spin tests',part,n)
        total+=n
    ensure(total==140892)
    print('Regular spin tests',total)
    return data


def all_tails():
    data=Counter()
    total=0
    for name,items in [('independent-tail',inputs()),('tail-stability',inputs(True)),('tail-strip',inputs(strip=True))]:
        expected=Counter()
        for tag,r in items:
            data[canonical(r)]+=1
            L=r['L']
            count=(L+1)*(L//2+1)*(1 if pure(r) else 3)
            expected[(tag,count)]+=1
            total+=count
        text=log(name)
        seen=Counter((k,int(n)) for k,n in re.findall(r'^PASS (\S+) controls (\d+) ',text,re.M))
        ensure(seen==expected)
        count=sum(n*v for (tag,n),v in seen.items())
        ensure(text.splitlines()[-1].startswith(f'INTEGER TAIL AUDIT PASSED {sum(seen.values())} rows {count} controls '))
        print('Tail tests',name,len(seen),count)
    ensure(total==1144584)
    print('Tail controls',total)
    return data


def spectral():
    limits={int(k):Fraction(v) for k,v in re.findall(r'^PASS window#(\d+) .*?squared-weight [<>]= (\S+) ',log('full'),re.M)}
    tested={}
    for k,v,m,n in re.findall(r'^PASS (\d+) limit (\S+) combined (\d+) regular (\d+)',log('spectrum'),re.M):
        r=records_windows[int(k)-1]
        ensure(int(n)=={'open':10,'initial':5,'orth':15,'cap':15}[r.get('mode','open')])
        ensure(int(m)==90 and int(k) not in tested)
        tested[int(k)]=Fraction(v)
    ensure(tested==limits and len(tested)==len(records_windows)==56)
    print('Spectral weight numbers matched',len(tested))


def clean():
    for old,new in [('stability','stability-clean'),('primaries','primaries-clean'),
                    ('strip','strip-clean'),('floors','floors-clean')]:
        def normalize(n):
            lines=log(n).splitlines()
            if n.startswith('floors'):lines[1:-1]=sorted(lines[1:-1])
            lines[-1]=re.sub(r'[\d.]+ (?:ms|s)$','TIME',lines[-1])
            return lines
        ensure(normalize(old)==normalize(new),old,new)
    print('All four isolated Section 16 runs match apart from order and time')


def extension(integer):
    rows=records('extension/strip')
    plan=records('search/strip')
    ensure(len(plan)==len(rows)==39)
    for j,r in zip(plan,rows):
        ensure('alpha' not in j and j['wedge'] is None)
        for f in ('L','K','box','t'):ensure(r[f]==j[f])
    pairs=[('strip#'+str(i),r) for i,r in enumerate(rows,1)]
    wide=records('certificates/wide')
    pairs+=[('wide#'+str(i),wide[i-1]) for i in (5,6,13,14,19,34)]
    expected=Counter((k,expected_groups(r)+2+2*(not pure(r))) for k,r in pairs)
    ensure(len(expected)==45 and sum(u for k,u in expected)==2250)
    for key in ['strip']+(['strip-integer'] if integer else []):
        text=log(key)
        seen=Counter((k,int(g)) for k,g in re.findall(r'^PASS (\S+) groups (\d+) ',text,re.M))
        ensure(seen==expected and 'STRIP VERIFIED 45 rows 2250 groups' in text.splitlines()[-1])
    ensure('Different rows []' in log('strip-replay') and 'Reconstructed 39 integer vectors' in log('strip-replay'))
    x=log('strip-points')
    sample=Counter(re.findall(r'^PASS (\S+) (?:pure|mixed) 6 additional scalar dimensions',x,re.M))
    ensure(sample==Counter(k for k,r in pairs))
    neg=next(line for line in x.splitlines() if line.startswith('Negative upper'))
    bad=ast.literal_eval(neg[neg.index('['):])
    ensure(len(set(bad))==len(bad)==26 and all(k in sample and d=='500001/1000000' for k,d in bad))
    old=Counter(a for a in re.findall(r'^PASS (\S+) groups ',log('stability'),re.M))
    tested=Counter(a for a in re.findall(r'^PASS (\S+) tests ',log('floors'),re.M))
    ensure(old==tested and len(old)==139 and 'FLOOR BOUNDS VERIFIED 139 rows 258 groups' in log('floors'))
    if integer:
        guard=Counter(re.findall(r'^PASS (\S+) tests ([12]) ',log('floors'),re.M))
        for name in ('floors-integer','floors-integer-clean'):
            text=log(name)
            ensure(guard==Counter(re.findall(r'^PASS (\S+) tests ([12]) ',text,re.M)))
            ensure('INTEGER FLOOR BOUNDS VERIFIED 139 rows 258 groups' in text)
    print('Upper strip identities and floor checks matched',len(expected),len(old))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--integer',action='store_true',help='also compare the independent integer strip log')
    opts=ap.parse_args()
    a=all_spins()
    b=all_tails()
    ensure(a==b and len(a)==sum(a.values())==1360)
    print('Identical sets of 1360 distinct records')
    records_windows=records('certificates/windows')
    spectral()
    extension(opts.integer)
    clean()
    print('INDEX AUDIT PASSED')
