"""Develop a proof without assumptions on other scalar couplings to epsilon."""
from ss_only import *
from tiles import tasks
from fractions import Fraction as F
def relax(L,n,spin=5):
    setup(L,.5,'ward',spin)
    jobs=[]
    for stage in ('reduce3','reduce4'):
        for tag,q,b,modes in tasks(L,stage):
            if tag.startswith('r3_') or stage=='reduce3' or tag[-1] in '06':
                jobs.append((f'loose_{int(spin*10)}_'+tag,q,b,modes))
    for i,(e,f) in enumerate([(1.50,1.56),(1.51,1.555),(1.515,1.545)]):
        jobs.append((f'loose_{int(spin*10)}_r3b_L{L}_{i}',s.frame3,(1.0514,1.057,e,f),('elo','eup')))
    for i,(e,f) in enumerate([(1.5,1.56),(1.51,1.555),(1.49,1.57)]):
        jobs.append((f'loose_{int(spin*10)}_r2_L{L}_{i}',s.frame,(1.05,1.064,e,f),('elo','eup')))
    batch(n,jobs)
if __name__=='__main__':
    L,n=map(int,sys.argv[1:3])
    relax(L,n,float(sys.argv[3]))
