"""Validate each conjectured witness including the relaxed odd scalar threshold."""
from scalar_extra import *
from targets import verify_alpha
from atlas import FREE,GAP
import time,json

def check(p):
    d=json.loads(Path(p).read_text())
    b=tuple(map(F,d['limits']))
    for m,row in d['rows'].items():
        box=rectangle(row[:4])
        t=time.monotonic()
        try:
            a=odd_scalar(box,*row[4:])
            n=verify_alpha(box,m,b,*row[4:],GAP if d['ward'] else FREE)
        except Reject as e:print(p,m,'failed',repr(e),round(time.monotonic()-t,2),flush=True)
        else:print(p,m,'PASS',b,a,n,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    for x in sys.argv[1:]:check(x)
