"""Target a tighter OPE bound when only sigma sigma has a relevant-scalar count."""
from ss_only import *
from tiles import data
from mixed import fall_grid
def patch():
    M=s.M
    old=M.fixed_constraints
    def fixed(box,mode,bounds,grid=0,bal=1.,tau=1):
        if mode!='box':return old(box,mode,bounds,grid,bal,tau)
        a,b,c,d=map(float,bounds)
        Al=[];Pl=[]
        for I,(X,Y,Z),ward,T in fall_grid(M,box,grid):
            if M.ward:Al.append(bal*ward)
            else:Pl.append(T)
            for t in (a,b):
                for u in (c,d):Al.append(I+t*t*X+t*u*Y+u*u*Z)
                Al.append(I+t*t*X+t*(c+d)/2*Y+c*d*Z)
            for u in (c,d):Al.append(I+a*b*X+u*(a+b)/2*Y+u*u*Z)
        return np.array(Al),np.array(Pl)
    M.fixed_constraints=fixed

def sweep(L,n):
    setup(L,.5,'ward',5)
    patch()
    o=(1.0514,1.057,1.515,1.545)
    candidates=[]
    for i,entry in enumerate(data('reduce4')[:8]):
        candidates.append((f'loose_50_box_L{L}_{i}',entry[:4],o,('box',)))
    area1=(.5178,.518225,1.4061,1.4139)
    area2=(.5179,.518225,1.4079,1.4139)
    for j,q in enumerate([area1,area2]):
        for i,(c,d) in enumerate([(1.52,1.54),(1.524,1.537),(1.526,1.536)]):
            candidates.append((f'loose_50_b{j}_L{L}_{i}',q,(1.0514,1.0545,c,d),('elo','eup')))
    for i,(c,d) in enumerate([(1.517,1.542),(1.52,1.54),(1.518,1.54)]):
        candidates.append((f'loose_50_r3_L{L}_{i}',s.frame3,(1.0514,1.057,c,d),('elo','eup')))
    batch(n,candidates)

if __name__=='__main__':sweep(*map(int,sys.argv[1:3]))
