"""Weakening either or both of the two assumptions in epsilon x epsilon."""
from ss_only import *
import ss_only
def sweep(n):
    real=s.setup
    real(13)
    s.setup=lambda *args:None
    default=s.M.state
    for a,c in ((.5,5.5),(1,3),(.75,5.5),(.75,3),(.6,4),(.625,3),(.5,4)):
        s.M.state=default
        setup(13,a,'ward',c)
        tasks=[]
        for i,(e,f) in enumerate([(.05,4.),(1.25,2.),(1.4,1.8),(1.45,1.65)]):
            tasks.append((f'weak{int(a*1000)}_{int(10*c)}_{i}',s.frame,(1.05,1.064,e,f),('elo','eup')))
        batch(n,tasks)
if __name__=='__main__':sweep(3)
