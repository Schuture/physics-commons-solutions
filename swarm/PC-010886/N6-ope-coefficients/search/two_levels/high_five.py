"""Stronger single-correlator tests on the high-x strip, with finite LP search time."""
import sys,json,time
import try_five as t
from pathlib import Path
import scipy.optimize as so
fn=so.linprog
def cap(*args,**kw):
    kw.setdefault('options',{})['time_limit']=12
    return fn(*args,**kw)
so.linprog=cap
P=Path(__file__).resolve().parent
def main():
    start=time.monotonic()
    L,H,gap,proc=map(int,sys.argv[1:5])
    q=t.F(gap,1000)
    t.setup(q)
    S=t.system(L,H)
    print('ready',L,H,q,'elapsed',time.monotonic()-start,flush=True)
    rows=json.loads((P.parents[1]/'certificates'/'outer.json').read_text())
    ids=[j for j in range(len(rows)) if t.F(rows[j][0])>=1]
    result={}
    for i in ids[proc::2]:
        box=tuple(map(t.F,rows[i][:4]))
        r=t.trybox(S,box)
        print(i,*map(float,box),'OK' if r else 'failed',round(time.monotonic()-start,2),flush=True)
        if r:result[str(i)]=r
        Path('high_%s_%s_%s.json'%(L,gap,proc)).write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':main()
