"""Tighter mixed rows in the two cases, with a small low-control polynomial."""
from trial_upper import *
from fractions import Fraction as F

def go(L,n,ward):
    if ward:
        setup(L,.5,'ward',5)
        prefix='loose_50'
        old=(1.0515,1.054,1.524,1.537)
    else:
        setup(L,1.37,'psd',3)
        prefix='solo_1370'
        old=(1.0515,1.0545,1.52,1.55)
    patch()
    jobs=[]
    def put(tag,b,q,m):
        jobs.append((f'{prefix}_{tag}_L{L}',b,q,m))
    for i in ((0,) if ward else (6,1,0)):
        box=list(map(F,data('reduce4')[i][:4]))
        a,b,c,d=box
        if ward:
            c=(c+d)/2
            m=(a+b)/2
            y=(c+d)/2
            boxes=[(a,b,c,d),(a,m,c,d),(m,b,c,d),(m,b,c,y),(m,b,y,d)]
        else:
            y=(c+d)/2
            boxes=[(a,b,c,d),(a,b,c,y),(a,b,y,d)]
        for j,z in enumerate(boxes):put(f'new{i}_{j}',z,old,('box',))
    b1=(.51795,.518225,1.40869,1.4139)
    b2=(.518,.518225,1.40945,1.4139)
    b0=(.5178,.518225,1.4061,1.4139)
    for j,b in enumerate([b1,b2] if ward else [b0,b1,b2]):
        for i,(u,v) in enumerate([(1.526,1.536),(1.527,1.5355),(1.528,1.535),(1.529,1.534)] if ward else
                                 [(1.52,1.545),(1.522,1.54),(1.524,1.539)]):
            t=1.053 if b==b2 else 1.054 if b==b1 else 1.0545
            put(f'fresh{j}_{i}',b,(1.0515,t,u,v),('elo','eup'))
    with mp.get_context('fork').Pool(n) as p:done=p.map(worker,jobs,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':go(*map(int,sys.argv[1:4]))
