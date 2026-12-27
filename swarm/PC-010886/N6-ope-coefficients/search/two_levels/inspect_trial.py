"""Test a short odd scalar sum, treating remaining odd contributions state by state."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from positive import *
from continuum import continuum_check
from known import low_values
from targets import low_signs
def check(box,limits,L,J,H,ke,ko,mode,cols,gap=F(3)):
    single=mode in ('slo','sup')
    ev,od=make_legs(L,cols)
    stats=[0]*4
    P=common_bern(L,box)
    jets=state_jets(L)[2]
    even=merge(externalize(contract(jets,ev[:1] if single else ev),P))
    check_state_rays(even,L,0,True,H,J,stats,single)
    if not single:
        for p in (0,1):
            U=merge(externalize(contract(jets,[od[p]]),[P[1]]))
            for j in range(p,J,2):
                n=max(j,ko+1)
                n+=((n+j)%2)
                lo=min(3 if not j else j+1, F(1,2)+n,gap+j)
                W=state_ray(U,L,j)
                S=bern(L,lo,None,6)[0]
                stats[0]+=check_curve(mul(S,W),screen_one,('odd',j))
            for i,M in enumerate(infinity_basis(L,J)):
                stats[1]+=check_curve(mul(M,U),screen_one,('odd tail',i,p))
    continuum_check(box,L,ev,od,H,0,ke,ko,single,stats,F(3))
    data=low_values(L,box,ev,od,ke,ko,single,stats)
    low_signs(mode,limits,*data)
    return stats

def test(name):
    a=json.loads(Path(name+'.json').read_text())
    S=a['rows']
    print('file',name,flush=True)
    for mode,v in S.items():
        try:q=check(tuple(map(F,a['box'])),tuple(map(F,a['limits'])),a['order'],a['J'],a['H'][0],*a['cuts'],mode,v)
        except Reject as r:print(mode,'reject',repr(r),flush=True)
        else:print(mode,'PASS',q,flush=True)
if __name__=='__main__':
    for n in sys.argv[1:]:test(n)
