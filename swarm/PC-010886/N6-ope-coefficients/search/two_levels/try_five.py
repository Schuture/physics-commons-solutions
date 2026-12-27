"""Find order-13 replacements for the initial singles with a spin-two gap of 5."""
from fullleg import *
import stronger,continuum
from pathlib import Path
import time

def setup(gap):
    f=stronger.min_even
    stronger.min_even=continuum.min_even=lambda j,*args:F(gap) if j==2 else f(j)
    system.cache_clear()
    return system(13,20)

def trybox(S,box):
    for solver,pre in [('highs',1),('clarabel',2)]:
        try:
            v,info=S.generate(box,solver,pre)
            stats=S.check(box,v)
        except Exception as e:
            stats=repr(e)
        if isinstance(stats,list):
            coef=[n for n,odd in zip(as_ints(S.s,v,18)[0],parity(S.L)) if odd]
            return [*map(str,box),S.params,coef]
    return None

def main():
    p=Path(__file__).resolve().parent
    rows=json.loads((p.parents[1]/'certificates'/'outer.json').read_text())
    t=time.monotonic()
    S=setup(5)
    result={}
    for i,r in enumerate(rows):
        box=tuple(map(F,r[:4]))
        v=trybox(S,box)
        print(i,'OK' if v else 'failed',*map(float,box),'seconds',round(time.monotonic()-t,2),flush=True)
        if v:result[str(i)]=v
    Path('five_1.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':main()
