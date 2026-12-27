"""Validate single-gap exclusions and bounds using no T-magnitude or direction."""
from scalar_extra import *
from relaxed import unobserved
from targets import verify_alpha
from positive import common_bern
from continuum import even_check
from joint import even_screen
import json

def tensor(box,L,ke,ev,depth=0):
    try:
        st=[0]*4
        even_check(L,ke,ev,common_bern(L,box),False,2,F(3),F(3),st,'tensor',even_screen(box))
        return st[3]
    except Reject:
        if depth==6:raise
        x,X,y,Y=box
        m=(x+X)/2
        n=(y+Y)/2
        parts=[(x,X,y,n),(x,X,n,Y)] if depth%3!=2 else [(x,m,y,Y),(m,X,y,Y)]
        return sum(tensor(b,L,ke,ev,depth+1) for b in parts)

def check(path):
    d=json.loads(Path(path).read_text())
    b=tuple(map(F,d['limits']))
    scalar=F('1.37')
    for mode,row in d['rows'].items():
        box=rectangle(row[:4])
        try:
            extra=unobserved(box,*row[4:],scalar,F(3))
            L,ke=row[4][:2]
            n=tensor(box,L,ke,make_legs(L,row[5])[0])
            stats=verify_alpha(box,mode,b,*row[4:])
        except Reject as e:print(path,mode,'failed',repr(e),flush=True)
        else:print(path,mode,'PASS',b,n,extra,stats,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:check(p)
