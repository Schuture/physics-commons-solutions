"""Supplementary numerical search relaxing the odd scalar count to unitarity."""
from light import active
import mixed
from mixed import Mixed, odd_tab
from hunt import as_ints,asbox
from fractions import Fraction as F
import numpy as np
from functools import lru_cache
import time,sys,json
from pathlib import Path

@lru_cache(None)
def any_odd(L,K,H,dep=2,scale=8):
    out=[]
    for j in range(H-1):
        lo=F(1,2) if j==0 else F(j+1)
        out.append(odd_tab(L,K,j,lo,F(H),dep+1 if j==0 else dep if j<=7 else max(0,dep-1),scale))
    return np.vstack(out)
mixed.ocont=any_odd
frame=(.5165,.518225,1.37,1.415)
frame3=(.5174,.518225,1.3987,1.415)
def setup(L,noT=False):
    global M
    if noT:mixed.min_even=lambda ell:F(ell+1 if ell else 3)
    t=time.monotonic()
    M=Mixed(L=L,He=L+3,Ho=L+3,ke=L+5,ko=L+5,Jo=max(L+5,18),dep=3,de=3,do=2,ward=not noT)
    print('setup',M.params,'seconds',round(time.monotonic()-t,2),flush=True)
def run(name,box,bounds,modes=('elo','eup'),grid=2):
    box=asbox(box)
    t=time.monotonic()
    print('trying',name,box,bounds,flush=True)
    S={}
    for mode in modes:
        A,P=M.problem(box,mode,bounds,grid=grid)
        v,info=active(A,P)
        print(name,mode,'OK' if v is not None else 'failed',info,'seconds',round(time.monotonic()-t,2),flush=True)
        if v is not None:S[mode]=[*map(str,box),M.params,as_ints(M.s,v,21)]
    out=dict(name=name,limits=list(map(str,bounds)),ward=M.ward,rows=S)
    Path(name+'.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    return S
def trial(L):
    setup(L)
    for i,(c,d) in enumerate(((1.42,1.6),(1.45,1.56),(1.46,1.585),(1.48,1.55),(1.4,1.65))):
        run(f'any{L}_{i}',frame,(1.05,1.064,c,d))
    for i,(c,d) in enumerate(((1.49,1.55),(1.5,1.545))):
        run(f'any{L}f3_{i}',frame3,(1.0514,1.057,c,d))
if __name__=='__main__':trial(int(sys.argv[1]))
