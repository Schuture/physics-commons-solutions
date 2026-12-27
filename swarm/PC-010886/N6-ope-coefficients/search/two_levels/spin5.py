"""Test changes to the single-channel spin-two threshold in the outer tiles."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from fourier import *
def trial(row):
    a,b,c,d=box=tuple(map(F,row[:4]))
    P=cleared(2,row[5],interval(L,a,b))
    def passes(lo):
        try:curve(multiply(interval(len(P)-1,F(lo,1000),K),P))
        except ArithmeticError:return False
        return True
    l,r=3000,5500
    need(passes(r),'original')
    if passes(l):return l
    while r-l>1:
        m=(r+l)//2
        if passes(m):r=m
        else:l=m
    return r
if __name__=='__main__':
    data=json.loads((ROOT/'certificates'/'outer.json').read_text())
    failed=[]
    for i,r in enumerate(data):
        z=trial(r)
        a,b,c,d=map(F,r[:4])
        use=b>=F('.505') and a<=F('.5405')
        if use and z>5000:failed.append(i)
        print(i,*map(float,(a,b,c,d)),'N1' if use else 'wide','trial',z,flush=True)
    print('unresolved',len(failed),failed)
