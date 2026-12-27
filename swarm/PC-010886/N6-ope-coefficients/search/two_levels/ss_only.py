"""Require the scalar and spin-two gaps only in sigma x sigma."""
import no_odd_gap as s
from mixed import Mixed
from stronger import even_tab
import numpy as np
from fractions import Fraction as F
import multiprocessing as mp
from tiles import work
import sys,time
def setup(L,start=.5,T='ward',spin=3):
    s.setup(L)
    M=s.M
    M.ward=(T=='ward')
    low=even_tab(L,L+5,0,F(str(start)),F(3),4)
    if spin<5.5:low=np.vstack([low,even_tab(L,L+5,2,F(str(spin)),F(11,2),3)])
    def state(box,ext=2,interval=2):
        A,P=Mixed.state(M,box,ext,interval)
        legs=M.we(box,ext)[1]
        out=np.zeros((len(legs),len(low),M.n))
        out[:,:,M.s.v[1]]=low@legs
        return np.vstack((out.reshape(-1,M.n),A)),P
    M.state=state
def go(L,n,T='ward',start=.5,spin=3):
    setup(L,start,T,spin)
    tasks=[]
    for i,(c,d) in enumerate([(.05,4.),(.75,2.5),(1.25,2.),(1.4,1.8),(1.45,1.65),(1.47,1.6),(1.48,1.58)]):
        tasks.append((f'only{L}_{T}_{int(start*100)}_{int(spin*10)}_{i}',s.frame,(1.05,1.064,c,d),('elo','eup')))
    batch(n,tasks)
def batch(n,tasks):
    with mp.get_context('fork').Pool(n) as p:
        done=p.map(work,tasks,chunksize=1)
    for k,m in done:print('result',k,*m)
if __name__=='__main__':go(*__import__('ast').literal_eval(sys.argv[1]))
