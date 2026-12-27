"""Search and certify region tiles, keeping failures in the work log.

Run with the working directory's local TMPDIR and submission/ on PYTHONPATH.
Multiprocessing is local. This script is not loaded by the verifier.
"""
import os,sys
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[name]='1'
from pathlib import Path
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import multiprocessing as mp
import json,time,math
import numpy as np
from flint import fmpq as Q, ctx
import certify
import oracle
from tables import Tables
from positive import NotPositive
ctx.prec=160
D=10**9
models={}
tabs={}
settings={11:(23,11),13:(28,15),15:(28,15),17:(32,19),19:(32,19),21:(38,23),23:(38,23),25:(44,27),27:(44,27),29:(51,33),31:(51,33),33:(51,33),35:(55,37),37:(55,37),39:(63,43),41:(63,43),43:(63,43),45:(69,49),47:(69,49),49:(69,49)}


def init(L):
    K,Mx=settings[L]
    if L not in tabs:
        t=time.perf_counter()
        tabs[L]=Tables(L,K,sc=6,MXL=Mx)
        models[L]=certify.Model(L,K)
        print('prepared',L,K,'in',round(time.perf_counter()-t,3),flush=True)


def grid(b):
    return tuple(int(round(x*D)) for x in b)


def real(b):
    return tuple(i/D for i in b)


def centers(b):
    s,S,e,E=real(b)
    return (s+S)/2,(e+E)/2


def split(b,target=10):
    s,S,e,E=b
    if (S-s)*target>=E-e:
        m=(s+S)//2
        return [(s,m,e,E),(m,S,e,E)]
    m=(e+E)//2
    return [(s,S,e,m),(s,S,m,E)]


def tryone(b,L,mixed=True,t=7,ratio=None,verb=0,ope=None,ends=None,proposal=None,**opts):
    M,T=models[L],tabs[L]
    start=time.perf_counter()
    opts.setdefault('maxround',21)
    opts.setdefault('lights',4 if mixed else 0)
    opts.setdefault('cut',.1)
    direction=None if ratio is None else [Q(str(Fraction(str(x)))) for x in ratio]
    angle=None if ratio is None else [float(Fraction(str(x))) for x in ratio]
    bounds=None
    if ends is not None:
        bounds=[Q(str(Fraction(str(x)))) for x in ends]
        opts['ends']=[float(Fraction(str(x))) for x in ends]
    exact_ope=None
    if ope is not None:
        which,sgn,r=ope
        exact_ope=(which,sgn,Q(str(Fraction(str(r)))))
        opts['ope']=(which,sgn,float(Fraction(str(r))))
    if proposal is None:
        a,info=oracle.search(T,*real(b),mixed=mixed,ratio=angle,verb=verb,return_info=True,**opts)
    else:
        # Optimize on support points of a larger region. Only the
        # subsequent interval tests on b enter the exclusion proof.
        if not (mixed and bounds is not None and ope is None and angle):
            raise ValueError('expected a joint light functional')
        opts.pop('ends')
        a,info=oracle.search(T,*real(proposal['box']),supports=proposal['points'],
                             verb=verb,return_info=True,**opts)
    label='m' if mixed else 's'
    log=[label,L,*info]
    if a is None:
        return None,log+['search']
    # positive integer rescaling to a convenient size
    v=T.rounded(a) if hasattr(T,'rounded') else [int(round(float(x)*1.e28)) for x in a]
    for degree in [t]:
        pos=certify.Proof(M,certify.Box(*[Q(i,D) for i in b],degree),v,direction,verbose=verb,ope=exact_ope,ends=bounds)
        try:
            stats=pos.check()
        except NotPositive as exc:
            err=str(exc)
            continue
        data={'box':list(b),'L':L,'K':M.K,'t':degree,'alpha':v}
        if exact_ope:
            data['ope']=[exact_ope[0],exact_ope[1],str(exact_ope[2])]
        if bounds is not None:data['ends']=list(map(str,bounds))
        if ratio is not None:data['wedge']=[str(Fraction(str(x))) for x in ratio]
        return data,log+['PASS',stats.splits,stats.full,round(time.perf_counter()-start,3)]
    return None,log+[err,round(time.perf_counter()-start,3)]


def tryframe(b,depth,mode):
    # mode-dependent heuristics only
    s,S,e,E=real(b)
    log=[]
    def trial(*args,**kw):
        row,logs=tryone(b,*args,**kw)
        log.append(logs)
        return row
    if mode=='A':
        if e>=1.35 or E<=.98:
            r=trial(11,False,t=7)
            if r:return r,log
        if e<.84 or E>1.61:
            return None,log
        orders=[11,15] if (s<.519 or E<1.375) else [15]
        width=E-e
        for L in orders:
            t=9 if width>.078 else (7 if width>.025 else 6)
            r=trial(L,True,t,lights=5)
            if r:return r,log
        return None,log
    if mode=='B':
        if e>=1.410:
            r=trial(15,False,t=6)
            if r:return r,log
        for L in [15]:
            width=E-e
            t=7 if width>.009 else (6 if width>.004 else 5)
            r=trial(L,True,t,lights=4)
            if r:return r,log
        return None,log
    if mode=='C':
        r=trial(17,True,5,lights=3,cut=.04,maxround=24)
        return r,log
    if mode=='D':
        interval=(1,'1.43',1,'1.48')
        r=trial(17,True,5,ratio=interval,lights=3,cut=.08,maxround=25)
        return r,log
    if mode=='W':
        if E<=1.1 or e>=1.49:
            r=trial(11,False,t=7)
            if r:return r,log
            if E<=.9 or e>=1.54:
                r=trial(15,False,t=6)
                if r:return r,log
        if E>1.69 or e<=.75:
            return None,log
        width=E-e
        for L in ([11,15] if E<=1.43 else [15]):
            t=9 if width>.079 else (7 if width>.021 else 6)
            r=trial(L,True,t,lights=6,cut=.08)
            if r:return r,log
        return None,log
    if mode=='W2':
        return trial(17,True,t=7,lights=5,cut=.075,maxround=25),log
    raise ValueError(mode)


def run(out,regions,orders,mode,nworkers=10,limit=6,proportion=11):
    begin=time.perf_counter()
    for L in orders:init(L)
    frow=open(out+'.jsonl','w')
    frej=open(out+'.missing','w')
    todo=[(b,0) for b in regions]
    tasks={}
    total=[0,0,0]
    with ProcessPoolExecutor(nworkers,mp_context=mp.get_context('fork')) as pool:
        while todo or tasks:
            while todo and len(tasks)<2*nworkers:
                b,dep=todo.pop(0)
                tasks[pool.submit(tryframe,b,dep,mode)]=b,dep
            done,_=wait(tasks,return_when=FIRST_COMPLETED)
            for task in done:
                b,dep=tasks.pop(task)
                r,log=task.result()
                if r:
                    print(json.dumps(r,separators=(',',':')),file=frow,flush=True)
                    tag='OK'
                    total[0]+=1
                elif dep>=limit:
                    print(json.dumps(list(b)),file=frej,flush=True)
                    tag='FAIL'
                    total[2]+=1
                else:
                    todo.extend((c,dep+1) for c in split(b,proportion))
                    tag='split'
                    total[1]+=1
                print(tag,dep,*real(b),len(todo)+len(tasks),'to go',round(time.perf_counter()-begin,2),log,flush=True)
    frow.close();frej.close()
    print('TOTAL accepted split unfinished',*total,'wall',round(time.perf_counter()-begin,3),flush=True)


def regionsA():
    boxes=[(.5,.54,.5,.85),(.5,.54,1.58,3)]
    def gridlines(s,e):
        for a,b in zip(s,s[1:]):
            for c,d in zip(e,e[1:]):
                boxes.append((a,b,c,d))
    gridlines([.5005,.505,.515,.527,.54],[.85,.97,1.09,1.23,1.375])
    gridlines([.5005,.515,.524,.532,.54],[1.45,1.58])
    gridlines([.5005,.515],[1.375,1.45])
    gridlines([.524,.532,.54],[1.375,1.45])
    return list(map(grid,boxes))


def regionsB():
    boxes=[]
    def gridlines(s,e):
        for a,b in zip(s,s[1:]):
            for c,d in zip(e,e[1:]):
                boxes.append((a,b,c,d))
    gridlines([.515,.51784,.5205,.524],[1.375,1.406])
    gridlines([.515,.51881,.5205,.522,.524],[1.421,1.45])
    gridlines([.515,.51784],[1.406,1.421])
    gridlines([.51881,.5205,.524],[1.406,1.421])
    return list(map(grid,boxes))


def regionsD():
    boxes=[]
    def gridlines(s,e):
        for a,b in zip(s,s[1:]):
            for c,d in zip(e,e[1:]):
                boxes.append((a,b,c,d))
    gridlines([.51784,.518,.5184,.51881],[1.406,1.4105])
    gridlines([.51784,.518,.5184,.5186,.51881],[1.4152,1.421])
    gridlines([.51784,.518],[1.4105,1.4152])
    gridlines([.5184,.5186,.51881],[1.4105,1.4152])
    return list(map(grid,boxes))


def regionsW():
    boxes=[(.54,.57,.5,.85),(.54,.57,1.68,3)]
    def gridlines(s,e):
        for a,b in zip(s,s[1:]):
            for c,d in zip(e,e[1:]):
                boxes.append((a,b,c,d))
    gridlines([.54,.555,.57],[.85,1,1.16,1.305,1.43,1.49])
    gridlines([.54,.55,.56,.565,.57],[1.49,1.545,1.585,1.625,1.68])
    return list(map(grid,boxes))


if __name__=='__main__':
    mode,out=sys.argv[1:3]
    if mode=='W2':
        boxes=[tuple(json.loads(line)) for line in open(sys.argv[3])]
        run(out,boxes,[17],mode,8,limit=2,proportion=6)
    if mode=='W':
        run(out,regionsW(),[11,15],mode,10,limit=4,proportion=6)
    if mode=='D':
        run(out,regionsD(),[17],mode,10,limit=5,proportion=10)
    if mode=='C':
        boxes=[tuple(json.loads(line)) for line in open(sys.argv[3])]
        run(out,boxes,[17],mode,9,limit=2,proportion=9)
    if mode=='B':
        run(out,regionsB(),[15],mode,12,limit=7,proportion=9)
    if mode=='A':
        run(out,regionsA(),[11,15],mode,10,limit=5)
