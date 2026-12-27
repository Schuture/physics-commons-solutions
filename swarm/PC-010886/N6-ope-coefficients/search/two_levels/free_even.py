"""Explore decoupling the input gaps for epsilon x epsilon from sigma x sigma."""
from scalar_extra import *
from continuum import even_check
from positive import common_bern
import json
def other(box,params,cols,J,a):
    L,ke,ko,He,Ho,cut=params
    ev,_=make_legs(L,cols)
    m=common_bern(L,box)
    stats=[0]*4
    even_check(L,ke,[ev[2]],[m[2]],True,J,F(a),F(3) if not J else F(11,2),stats,('epsilon',J))
    return stats[3]
def check(file):
    q=json.loads(Path(file).read_text())
    for k,r in q['rows'].items():
        if 'cuts' in q:
            r=[*q['box'],[q['order'],*q['cuts'],*q['H'],q['J']],r]
        for j,dims in [(0,['.5','.75','1','1.2','1.3','1.37','1.42','1.5','2','2.5','2.9','3']),(2,['3','3.5','4','4.5','5','5.5'])]:
            for a in dims:
                try:n=other(rectangle(r[:4]),*r[4:],j,a)
                except Reject:continue
                else:print(file,k,j,'PASS',a,n,flush=True);break
            else:print(file,k,j,'failed',flush=True)
if __name__=='__main__':
    for f in sys.argv[1:]:check(f)
