"""Tests supplementing state-based certificates, allowing any other odd scalars."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from positive import *
from paving import read,rectangle
def extra(box,L,od,H,start=0):
    M=common_bern(L,box)
    jets=state_jets(L)[2]
    for p in (0,1):
        V=merge(externalize(contract(jets,[od[p]]),[M[1]]))
        for j in range(p,H,2):
            lo=j+F(1,2)
            if lo<start:continue
            W=state_ray(V,L,j)
            S=bern(L,lo,None,6)[0]
            check_curve(mul(S,W),screen_one,('odd',j))
def test(name):
    rows=read(name+'.json')
    for i,row in enumerate(rows.values() if isinstance(rows,dict) else rows):
        L,ke,ko,He,Ho,J=row[4]
        if ko:
            box=rectangle(row[:4])
            ev,od=make_legs(L,row[5])
            try:extra(box,L,od,Ho)
            except Reject as r:print(name,i,'failed',repr(r),flush=True)
            else:print(name,i,'PASS',box,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:test(name)
