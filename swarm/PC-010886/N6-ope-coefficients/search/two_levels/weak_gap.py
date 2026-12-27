"""No Ward direction. Only sigma x sigma has a spin-two gap (3, 11/2)."""
from ss_only import *
from tiles import tasks
def relax(L,n,a):
    setup(L,a,'psd',3)
    # In discard mode both the stress and the isolated pair are PSD
    # constraints, so the linear low matrix needs an explicit width.
    fixed=s.M.fixed_constraints
    def padded(*args,**kw):
        U,V=fixed(*args,**kw)
        return U.reshape(-1,s.M.n),V
    s.M.fixed_constraints=padded
    jobs=[]
    for tag,q,b,modes in tasks(L,'reduce3'):
        jobs.append((f'solo_{int(a*1000)}_'+tag,q,b,modes))
    for i,(e,f) in enumerate([(1.49,1.585),(1.5,1.565),(1.48,1.61),(1.45,1.65)]):
        jobs.append((f'solo_{int(a*1000)}_r3b_L{L}_{i}',s.frame3,(1.0514,1.057,e,f),('elo','eup')))
    batch(n,jobs)
if __name__=='__main__':
    L,n=map(int,sys.argv[1:3])
    relax(L,n,float(sys.argv[3]))
