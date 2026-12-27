"""Attempt more precise bounds from only a gap in sigma x sigma."""
from trial_box import *
def exported_solve(job):
    tag,b,q,modes=job
    return tag,tuple(s.run(tag,b,q,modes,grid=-3))

def try_larger(L,n):
    setup(L,1.37,'psd',3)
    patch()
    # If very close to the feasibility boundary, prefer low controls
    # from a small interpolating polynomial over isolated samples.
    todo=[]
    for i in [2,3,4,5,7,6]:
        todo.append((f'solo_1370_box_L{L}_{i}',data('reduce4')[i][:4],(1.0514,1.057,1.5,1.585),('box',)))
    for i,(c,d) in enumerate([(1.51,1.565),(1.515,1.56),(1.52,1.55),(1.5,1.57)]):
        todo.append((f'solo_1370_r3_L{L}_{i}',s.frame3,(1.0514,1.057,c,d),('elo','eup')))
    for i,(c,d) in enumerate([(1.51,1.56),(1.515,1.55),(1.52,1.545)]):
        todo.append((f'solo_1370_b0_L{L}_{i}',(.5178,.518225,1.4061,1.4139),(1.0515,1.0545,c,d),('elo','eup')))
    with mp.get_context('fork').Pool(n) as p:
        done=p.map(exported_solve,todo,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':try_larger(*map(int,sys.argv[1:3]))
