"""Repeat mixed exclusions on a relaxed odd scalar spectrum."""
import no_odd_gap as s
from pathlib import Path
import json,sys
import multiprocessing as mp
def data(name):
    return json.loads((Path(__file__).resolve().parents[2]/'certificates'/(name+'.json')).read_text())
bounds={'reduce3':(1.05,1.064,1.4,1.7),'reduce4':(1.0514,1.057,1.49,1.6),
        'reduce4b':(1.0515,1.053,1.5,1.6),'reduce5':(1.0515,1.0528,1.5,1.6)}
def work(entry):
    p,box,b,modes=entry
    return p,tuple(s.run(p,box,b,modes))
def tasks(L,stage):
    for i,r in enumerate(data(stage)):
        if r[4][2]:
            yield f'{stage}_L{L}_{i}',r[:4],bounds[stage],('discard',)
    for i,(c,d) in enumerate([(1.49,1.565),(1.50,1.55),(1.51,1.54)]):
        if stage=='reduce3':
            yield f'r3_L{L}_{i}',s.frame3,(1.0514,1.057,c,d),('elo','eup')
        if stage=='reduce4':
            yield f'r4_L{L}_{i}',(.518,.518225,1.40945,1.4139),(1.0515,1.053,c,d),('elo','eup')
def batch(L,n,ts,**kw):
    s.setup(L,**kw)
    with mp.get_context('fork').Pool(n) as p:
        done=p.map(work,ts,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':
    L,n=map(int,sys.argv[1:3])
    ts=[t for stage in sys.argv[3:] for t in tasks(L,stage)]
    batch(L,n,ts)
