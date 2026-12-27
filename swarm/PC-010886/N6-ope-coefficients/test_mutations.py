"""Falsification attempts with altered copies of the data, never writing to the data directory."""
from fractions import Fraction as F
from copy import deepcopy
from pathlib import Path
import json
import atlas
from coarse import RECT,LIMITS
from targets import verify_alpha
from radial import require
from positive import Reject
from paving import cover,WIDE,read,rectangle
from verify import NG0, NX, NG2


def rejected(label,action,expected=''):
    try:
        action()
    except (ArithmeticError,Reject) as err:
        require(expected in str(err),('unrelated rejection',str(err)))
        print('PASS rejected',label,'  ',str(err),flush=True)
        return
    raise ArithmeticError(('accepted tampering',label))


def signs():
    data=json.loads(Path(__file__).with_name('coarse.json').read_text())
    p=data['params']
    row=data['certs']['elo']
    def check(v=row,params=p,goal=LIMITS,gap=atlas.GAP):
        return verify_alpha(RECT,'elo',goal,params,v,gap)
    check()
    print('PASS unmodified epsilon lower bound')
    neg=[[-x for x in col] for col in row]
    rejected('negate all weights',lambda:check(neg))
    zeros=[[0]*len(col) for col in row]
    rejected('zero functional',lambda:check(zeros))
    wrong=deepcopy(row)
    wrong[1][0]=7
    rejected('illegal derivative',lambda:check(wrong), 'even derivative')
    wrong=deepcopy(row)
    wrong[3].append(11)
    rejected('extra component',lambda:check(wrong),'functional vector lengths')
    wrong=deepcopy(row)
    wrong[2][1]=0.5
    rejected('float',lambda:check(wrong),'integer functional')
    rejected('bound changed',lambda:check(goal=LIMITS[:2]+(F(2),F(12,5))),'mixed low')
    rejected('remove gap',lambda:check(gap=atlas.FREE),'coarse state test')
    for j,goal,text in [(2,16,'sigma omitted'),(1,2,'epsilon levels'),(3,16,'even omitted'),(4,19,'order/cut')]:
        q=p[:]
        q[j]=goal
        rejected('bad cut '+str(j),lambda:check(params=q),text)


def areas():
    # Create very small but genuine untested strips using rational endpoints.
    a,b,c,d=RECT
    q=(a+b)/2
    delta=F(1,10**120)
    require(cover(RECT,[(a,q,c,d),(q,b,c,d)])==2,'abutting boxes')
    rejected('thin vertical hole',lambda:cover(RECT,[(a,q-delta,c,d),(q,b,c,d)]),'uncovered')
    rejected('thin corner hole',lambda:cover(RECT,[(a,q,c,d),(q,b,c,d-delta)]),'uncovered')
    rows=[rectangle(r[:4]) for r in read('outer.json')]
    cover(WIDE,[RECT,*rows])
    missing=next(i for i,v in enumerate(rows) if v[1]==WIDE[1] and v[3]==WIDE[3])
    rejected('deleted outer tile',lambda:cover(WIDE,[RECT,*rows[:missing],*rows[missing+1:]]),'uncovered')
    jobs=[]
    proof=atlas.Proof(jobs,NX,atlas.FREE)
    proof.shrink('expandng.json',(F(1,2),*NG0[1:]))
    proof.shrink('from_free.json',NG0)
    proof.shrink('ngframe.json',NG2)
    proof.need_scalar()
    jobs[:]=[(k,x) for k,x in jobs if F(x[0][3])!=3]
    rejected('missing no-scalar argument',proof.need_scalar,'one-correlator test')
    rejected('assume OPE bounds in advance',lambda:proof.shrink('unused',NG2,True),'no preceding')
    proof.bounds=LIMITS
    rejected('Ward use without T',lambda:proof.charge('unused',(F(1),F(2))),'missing hypotheses')
    rejected('skip charge proof',lambda:proof.refine('unused',LIMITS,True),'no preceding Ward bounds')


if __name__=='__main__':
    signs()
    areas()
