"""Distribution-free checks of the direction of change on selected grid sizes.
Each response is a single independent unbiased summand of the estimator of g.
An exact binomial tail applies to its sign of change, not to its expectation.
"""
from pathlib import Path
import csv, math, argparse
import numpy as np
from statistics_mx import read, write, draw, BASE, DATA
from scan_stats import one

def sign_tail(k,n,t):
    if not k: return 1.
    return math.fsum(math.comb(n,j)*(t**j)*((1.-t)**(n-j)) for j in range(k,n+1))

def lower(k,n,alpha=.05):
    if not k:return 0.
    l,h=0.,1.
    for _ in range(60):
        mid=.5*(l+h)
        if sign_tail(k,n,mid)<alpha:l=mid
        else:h=mid
    return l

def tagged(dat,group,N,P,p):
    m,x=read(dat/group/('N%02dP%02d.jsonl'%(N,P)))
    val=[draw(z)[1] for pp,j,n,z in x if pp==p]
    return p*(P//m.get('A',1))**3*np.array(val)

def scan(dat,N,P,w):
    m,x=read(dat/'scan'/('S%02dP%02d.jsonl'%(N,P)))
    return np.array([one(z,m['kappa'])[1] for i,W,z,diag in x if W==w])

def phase(dat,N,P,clusters):
    files=sorted((dat/'phase').glob('T%02dP%02dJ*.jsonl'%(N,P)))
    out=[]
    for f in files[:clusters]:
        m,x=read(f)
        assert x[0][0]==0
        out.append(draw(x[0][1])[1]*m['L']**3)
    return np.array(out)

def report(dat,out):
    def get(stem):
        with open(out/(stem+'.csv')) as stream:
            return list(csv.DictReader(stream))
    tables={k:get(k) for k in ('random','scan','phase')}
    jobs=[]
    for name,nn in [('phase',[6]),('spaced3',[6,8,10,12,14]),('velocity',[6,8,10,12,14,16]),
                    ('scan',[6,8,10])]:
        tab=name if name in ['phase','scan'] else 'random'
        for N in nn:
            for w in ([.001,.035] if name=='scan' else [0.]):
                p=.006 if name=='velocity' else 1.
                r=[j for j in tables[tab] if j.get('group',tab)==name and int(j['N'])==N and
                      float(j.get('p',1.))==p and float(j.get('w',0.))==w and int(j['P'])>3]
                r=sorted(r,key=lambda t:int(t['P']))
                if len(r)<2:continue
                v=[]
                for t in [r[0],r[-1]]:
                    P=int(t['P'])
                    if name=='phase':
                        g=phase(dat,N,P,int(t['clusters']))
                        assert len(g)==int(t['clusters'])
                    else:
                        g=scan(dat,N,P,w) if name=='scan' else tagged(dat,name,N,P,p)
                        assert len(g)==int(t['draws']) and np.isclose(g.mean(),float(t['g']))
                    v.append(g)
                n=min(map(len,v))
                a,b=[s[:n] for s in v]
                for factor in ((1.,10.,100.) if name in ('phase','spaced3','velocity') else (1.,)):
                    rising=w==.001
                    good=(b>factor*a) if rising else (a>factor*b)
                    k=int(sum(good))
                    jobs.append(dict(group=name,N=N,Pmin=r[0]['P'],Pmax=r[-1]['P'],w=w,
                        direction=('up' if rising else 'down'),factor=factor,
                        n=n,k=k,fraction=k/n,median_first=np.median(a),median_last=np.median(b),
                        ties=int(sum(a==b)),lower05=lower(k,n),tail_half=sign_tail(k,n,.5)))
    print('group N width Pmin Pmax direction factor pairs wins fraction lower95 simultaneous95')
    for d in jobs:
        d['lower_family']=lower(d['k'],d['n'],.05/len(jobs))
        assert d['lower_family']<=d['lower05']
        if d['factor']==1 or d['N']==6:
            print(*(d[k] for k in ('group','N','w','Pmin','Pmax','direction','factor','n','k')),
                   *(round(d[k],6) for k in ('fraction','lower05','lower_family')))
    print('binomial family size',len(jobs))
    write(out,'signs',jobs)
    # Independent brute force check of the tail formula and coverage on a small case
    import itertools
    worst=0.
    for theta in np.arange(1,100)/100:
        for n in range(1,9):
            pr=np.zeros(n+1)
            for a in itertools.product([0,1],repeat=n):
                pr[sum(a)]+=math.prod(theta if b else 1-theta for b in a)
            tail=pr[::-1].cumsum()[::-1]
            assert abs(sum(pr)-1)<1e-12
            assert max(abs(p-sign_tail(k,n,theta)) for k,p in enumerate(tail))<1.e-12
            prob=sum(p for k,p in enumerate(pr) if lower(k,n)>theta)
            worst=max(worst,prob)
            assert prob<=.05+1.e-12
    print('small test worst false lower bound frequency',worst)
    # cross-grid sensitivity and influential observations
    for group in ['spaced3','velocity']:
        for n in [6,8,10]:
            a=[r for r in tables['random'] if r['group']==group and int(r['N'])==n and
               float(r['p']) in (1.,.006) and int(r['P'])>3]
            print(group,n,'P, samples, effective, full/leave-one, mean/typical')
            for j in a:
                print(j['P'],j['draws'],*[round(x,5) for x in
                    [float(j['eff_draws']),float(j['g'])/float(j['leave_largest']),float(j['g'])/float(j['typ'])]])
    for k,r in tables.items():
        print(k,'samples',sum(int(t['draws']) for t in r),'roots',sum(int(t['roots']) for t in r))
    print('total crossing evaluations',sum(int(t['roots']) for r in tables.values() for t in r))
    print('empirical range of D for each set, ignoring the P=3 singleton')
    for r in [tables['phase']]+[[v for v in tables['random'] if v['group']=='spaced3'
               and int(v['N'])==n and int(v['P'])>3] for n in [6,8,10,12,14]]:
        y=[float(v['dos']) for v in r]
        print(r[0].get('group','phase'),r[0]['N'],min(y),max(y))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',type=Path,default=DATA)
    ap.add_argument('--output',type=Path,default=BASE/'results')
    args=ap.parse_args()
    report(args.input,args.output)

