"""Cross-check the finite recurrence against the original one."""
import sys,time
from radial import direct_levels,require
from fewlevels import shorter,transition
def check(ell,K,mix,packing=True):
    t=time.monotonic()
    C,f,t1=direct_levels(ell,K,mix)
    times=[round(time.monotonic()-t,3)]
    count=0
    for pack in ((False,True) if packing else (False,)):
        t=time.monotonic()
        S,g,t2=shorter(ell,K,mix,pack)
        times.append(round(time.monotonic()-t,3))
        require(f==g and t1.keys()==t2.keys(),'indices')
        for n,M in t1.items():
            require(M.keys()==t2[n].keys(),'spins')
            for j,row in M.items():
                other=t2[n][j]
                require(len(other)==len(row),'z dimension')
                for r,s in zip(row,other):
                    require(len(r)==len(s) and all(a*S==b*C for a,b in zip(r,s)),'coefficient')
                    if not pack:count+=len(r)
    print('PASS',ell,K,'mixed' if mix else 'equal',count,'entries',times,flush=True)
if __name__=='__main__':
    for mix in (True,False):
        for k in range(9,15):
            for j in range(7):require(not transition(j,k,mix),'extra term')
    for spec in sys.argv[1:] or ['0,1,1','0,9,1','4,14,1','14,15,1','7,22,1','0,23,0','22,30,0']:
        j,k,m=map(int,spec.split(','))
        check(j,k,bool(m))
