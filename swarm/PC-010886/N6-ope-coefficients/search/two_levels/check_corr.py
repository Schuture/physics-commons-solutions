"""Test the extra sectors on candidates where epsilon need not be isolated in epsilon x epsilon."""
from scalar_extra import *
from relaxed import unobserved
from targets import verify_alpha
from atlas import GAP
from joint import even_screen
import json,time
def check(path):
    d=json.loads(Path(path).read_text())
    _,hyp,sc,sp,i=d['name'].split('_')
    b=tuple(map(F,d['limits']))
    for mode,row in d['rows'].items():
        box=rectangle(row[:4])
        try:
            extra=unobserved(box,*row[4:],F(sc)/1000,F(sp)/10)
            if hyp=='psd':
                from continuum import even_check
                from positive import common_bern
                L,ke=row[4][:2]
                even_check(L,ke,make_legs(L,row[5])[0],common_bern(L,box),False,2,F(3),F(3),[0]*4,'stress',even_screen(box))
            stats=verify_alpha(box,mode,b,*row[4:])
        except Reject as e:print(path,mode,'failed',repr(e),flush=True)
        else:print(path,mode,'PASS',b,extra,stats,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:check(p)
