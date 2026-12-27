from angfast import fastangular
from radial import slow_angular as angular,require
import sys,time
if __name__=='__main__':
    for L in [1,2,5,8,11,16,25,39,47]+list(map(int,sys.argv[1:])):
        t=time.monotonic()
        r=fastangular(L)
        print('fast',L,round(time.monotonic()-t,3),flush=True)
        g=angular(L)
        require(r==g,'different angular moment tables')
        print('PASS all state jets',L,round(time.monotonic()-t,3),flush=True)
