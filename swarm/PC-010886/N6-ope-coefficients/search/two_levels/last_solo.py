"""Try improving the region in the branch with no Ward assumptions."""
from trial_upper import *
from fractions import Fraction as F
def go(L,n):
    setup(L,1.37,'psd',3)
    patch()
    jobs=[]
    def put(tag,b,q,m):
        jobs.append((f'solo_1370_final{tag}_L{L}',b,q,m))
    for i in (1,0):
        a,b,c,d=map(F,data('reduce4')[i][:4])
        y=(c+d)/2
        for j,z in enumerate([(a,b,c,d),(a,b,y,d),(a,b,c,y)]):
            put(f'x{i}_{j}',z,(1.0515,1.054,1.524,1.545),('box',))
    for j,b in enumerate([(.5179,.518225,1.4079,1.4139),(.51795,.518225,1.40869,1.4139),(.518,.518225,1.40945,1.4139)]):
        for i,(u,v) in enumerate([(1.526,1.54),(1.525,1.542),(1.527,1.539)]):
            put(f'o{j}_{i}',b,(1.0515,1.053 if j==2 else 1.054,u,v),('elo','eup'))
    with mp.get_context('fork').Pool(n) as p:done=p.map(worker,jobs,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
