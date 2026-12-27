"""Try more precise OPE endpoints with only the scalar hypothesis on sigma x sigma."""
from trial_box import *
def worker(job):
    tag,b,q,modes=job
    return tag,tuple(s.run(tag,b,q,modes,grid=-4))
def sweep2(L,n):
    setup(L,.5,'ward',5)
    patch()
    o=(1.0515,1.0545,1.52,1.54)
    candidates=[]
    for i in (6,1,0):
        from fractions import Fraction as F
        box=list(map(F,data('reduce4')[i][:4]))
        if i==6:box[2]=max(box[2],F('1.4061'))
        a,b,c,d=box
        m=(c+d)/2
        for j,(l,r) in enumerate(((c,d),(c,m),(m,d))):
            candidates.append((f'loose_50_tile_L{L}_{i}_{j}',(a,b,l,r),o,('box',)))
    area1=(.5178,.518225,1.4061,1.4139)
    area2=(.5179,.518225,1.4079,1.4139)
    for j,q in enumerate([area1,area2]):
        for i,(c,d) in enumerate([(1.524,1.537),(1.525,1.536),(1.526,1.535),(1.527,1.5345)]):
            candidates.append((f'loose_50_b{j}_L{L}_{i}',q,(1.0515,1.054 if j else 1.0545,c,d),('elo','eup')))
    with mp.get_context('fork').Pool(n) as p:done=p.map(worker,candidates,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':sweep2(*map(int,sys.argv[1:3]))
