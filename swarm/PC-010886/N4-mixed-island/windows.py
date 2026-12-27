#!/usr/bin/env python3
"""Additional consequences of the certified island. Run after verify.py.

Each functional bounds the total coupling of primaries of one spin and
charge on one interval. This makes no gap assumption on the theory.
"""
import argparse,json,time
from fractions import Fraction as F
from math import comb
from pathlib import Path
from collections import defaultdict
import multiprocessing as mp
from flint import fmpq as Q, arb_mat as Mat,ctx
from positive import Positive
from radial import require
from certify import Model,Proof,Box
import verify as v
import mass

def origin(ell):
    return ell+1 if ell else 3

def maps(n,a,b):
    """For z=Delta-base, use z=a*t/(1+t) and z=b+t."""
    require(n>=0 and 0<=a<b)
    left=Mat([[comb(n-j,i-j)*a**j if j<=i else 0 for j in range(n+1)] for i in range(n+1)])
    right=Mat([[comb(j,i)*b**(j-i) if i<=j else 0 for j in range(n+1)] for i in range(n+1)])
    return left,right

class Outside(Positive):
    def __init__(self,t,pair,a,b,first=False):
        super().__init__(t)
        self.pair=pair
        self.a=a
        self.b=b
        self.changed=0
        self.first=first
        require(not first or a==0)
    def check(self,data,label,poly=True):
        if label!=self.pair:
            super().check(data,label,poly)
            return
        require(poly and not self.changed and len(data)==(3 if label[0]=='even' else 1))
        self.changed+=1
        for i,S in enumerate(maps(data[0].nrows()-1,self.a,self.b)):
            if not self.first or i:super().check([S*A for A in data],(label,'outside',i),True)


class Cap(Proof):
    """All regular and tail tests. The finite light part may be negative."""
    def base(self):
        M=self.mod
        pos=self.pos
        pos.check(self.even(M.tail),'tail-even',poly=False)
        a,b,c,d,f=self.weights
        for sg in (-1,1):
            pos.check([M.tail*(c+sg*d-f)*self.box.axes(M.L,'h')],('tail-odd',sg),poly=False)


def expected(r):
    return v.expected_groups(r)+{None:1,'initial':0,'cap':-6,'orth':-6}[r.get('mode')]


def validate(row):
    window=row['window']
    require(len(window)==4)
    charge,ell,u,w=window
    require(charge in ('even','odd') and type(ell) is int and 0<=ell<=row['K']-2)
    require(charge=='odd' or ell%2==0)
    require(type(u) is str and type(w) is str and origin(ell)<=F(u)<F(w)<=row['K'])
    require('ope' not in row and 'ends' in row and 'wedge' in row)
    require(charge=='even' or not ell or origin(ell)<F(u))
    if 'mode' in row:
        require(row['mode'] in ('cap','initial','orth'))
        if row['mode']=='orth':require(charge=='even' and ell==2)
        if row['mode']=='initial':require(charge=='even' and ell==2 and F(u)==3)
    r={k:x for k,x in row.items() if k not in ('window','mode')}
    v.validate(r)
    require(len(r['alpha'])==5*(r['L']+1)*(r['L']+3)//8)
    require(r['box'][0]>v.D//2)
    v.cover([r],v.INNER,lambda g:v.covers_angle(g,v.RATIO,inside=True))
    if 'ends' in r:
        a,b=map(F,r['ends'])
        require(a<=v.OPE[0,1]<v.OPE[0,-1]<=b)


def prepare(model,r):
    validate(r)
    L,K,t=r['L'],r['K'],r['t']
    require(model.L==L and model.K==K)
    q,ell,lo,hi=r['window']
    a,b=Q(lo)-origin(ell),Q(hi)-origin(ell)
    box=Box(*[Q(x,v.D)for x in r['box']],t)
    wedge=list(map(Q,r['wedge'])) if 'wedge' in r else None
    ends=list(map(Q,r['ends'])) if 'ends' in r else None
    factored=L>=33
    if r.get('mode') in ('cap','orth'):return Cap(model,box,r['alpha'],wedge,ends=ends,factored=factored)
    trial=Proof(model,box,r['alpha'],wedge,ends=ends,factored=factored)
    trial.pos=Outside(t,(q,ell),a,b,r.get('mode')=='initial')
    return trial

def finish(x,y,r):
    if r.get('mode') in ('cap','orth'):
        require(x<0<y,'cap signs')
        return -x/y
    return mass.from_bounds(x,y,r['window'])

def format_result(w,r):
    upper=r.get('mode') in ('cap','orth')
    sign='<= ' if upper else '>= '
    val=mass.decimal(w,6,upper)
    require(F(val)>=F(str(w)) if upper else 0<F(val)<=F(str(w)),'rounding')
    return sign+val

def check(model,r,weight=False):
    trial=prepare(model,r)
    K=model.K
    require(sorted(model.odd)==list(range(K-1)) and sorted(model.even)==list(range(0,K-1,2)))
    result=trial.check()
    cap=r.get('mode') in ('cap','orth')
    require((cap or result.changed==1) and result.groups==expected(r))
    if weight:
        x=mass.light_margin(trial)
        y=mass.interval_bound(trial,r['window'],4,physical=cap,orth=r.get('mode')=='orth')
        result.weight=finish(x,y,r)
    return result

def one(r):
    t=time.perf_counter()
    z=check(table,r,weight=True)
    return r['window'],format_result(z.weight,r),z.groups,z.splits,z.full,v.perf_counter_ms(t)

class Batches:
    """Dispatch windows to the same spin batches as the main computation.

    Only the task with spin zero obtains the light margin. Only the task
    with the distinguished spin obtains the lower eigenvalue. They can
    be the same task.
    """
    def __init__(self,extra=None):
        self.extra=extra
        self.jobs=defaultdict(list)
        self.rows=defaultdict(list)
        self.output=defaultdict(list)
        self.ward_keys=set()
        if extra:
            self.ward_keys.update(extra.ward_keys)
            for key,jobs in extra.rows.items():self.rows[key].extend(jobs)
        self.tasks=read()
        for k,r in enumerate(self.tasks,1):
            key=r['L'],r['K']
            require(21<=r['L']<=49)
            item='window#'+str(k),r
            self.rows[key].append(item)
            self.jobs[key].append(item)

    def run(self,M):
        data=self.extra.run(M) if self.extra else []
        for name,r in self.jobs.get((M.L,M.K),[]):
            p=prepare(M,r)
            stats=p.check()
            target=r['window'][1] in M.odd
            cap=r.get('mode') in ('cap','orth')
            require(cap or stats.changed==int(target),'window assignment',name)
            x=str(mass.light_margin(p)) if 0 in M.odd else None
            y=str(mass.interval_bound(p,r['window'],4,physical=cap,orth=r.get('mode')=='orth')) if target else None
            data.append((name,sorted(M.odd),stats.groups,x,y))
        return data

    def collect(self,result):
        for r in result:
            if r[0].startswith('window#'):self.output[r[0]].append(r[1:])
            else:
                require(self.extra is not None)
                self.extra.collect([r])

    def finish(self):
        if self.extra:self.extra.finish()
        for k,r in enumerate(self.tasks,1):
            name='window#'+str(k)
            win=r['window']
            parts=self.output.pop(name)
            require(sorted(i for s,n,x,y in parts for i in s)==list(range(r['K']-1)))
            count=sum(n for s,n,x,y in parts)
            require(count==expected(r),'window group count',name)
            for s,n,x,y in parts:
                require((x is not None)==(0 in s) and (y is not None)==(win[1] in s))
            x,=[Q(x) for s,n,x,y in parts if x is not None]
            y,=[Q(y) for s,n,x,y in parts if y is not None]
            w=finish(x,y,r)
            print('PASS',name,*win,'squared-weight',format_result(w,r),'groups',count,r.get('mode','open'))
        require(not self.output)
        print('WINDOWS VERIFIED',len(self.tasks),flush=True)

def read():
    path=Path(__file__).resolve().parent/'certificates'/'windows.jsonl'
    data=list(map(json.loads,path.read_text().splitlines()))
    require(data)
    for row in data:validate(row)
    return data

def main():
    global table
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',default=4,type=int,choices=range(1,9))
    ap.add_argument('--shared',action='store_true',help='use the spin batch implementation')
    args=ap.parse_args()
    n=args.workers
    t=time.perf_counter()
    ctx.prec=160
    ctx.threads=1
    print('Uses the main enclosure',v.INNER,'with ratio',v.RATIO,'and magnitudes',v.OPE)
    if args.shared:
        require(n>=2)
        v.SUPPLEMENT=Batches()
        for lo,hi in [(21,27),(28,37),(38,49)]:
            jobs={k:[] for k in sorted(v.SUPPLEMENT.rows) if lo<=k[0]<=hi}
            if jobs:v.by_spin(jobs,n)
        v.SUPPLEMENT.finish()
        print('Time',v.perf_counter_ms(t),'ms')
        return
    groups=defaultdict(list)
    for r in read():groups[r['L'],r['K']].append(r)
    total=0
    for (L,K),tasks in sorted(groups.items()):
        print('Checking L',L,'K',K,'windows',len(tasks),flush=True)
        table=Model(L,K)
        if n==1:results=list(map(one,tasks))
        else:
            with mp.get_context('fork').Pool(min(len(tasks),n)) as pool:
                results=pool.map(one,tasks)
        require(len(results)==len(tasks))
        for r,(window,w,g,s,f,ms) in zip(tasks,results):
            require(window==r['window'])
            print('PASS',*window,'squared-weight',w,'groups',g,r.get('mode','open'),'splits',s,'refined',f,'ms',ms)
        total+=len(results)
        table=None
    print('WINDOWS VERIFIED',total,'in',v.perf_counter_ms(t),'ms')
if __name__=='__main__':main()
