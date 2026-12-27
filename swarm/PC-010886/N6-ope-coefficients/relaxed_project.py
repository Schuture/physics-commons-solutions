"""Joint use of the mixed and single-correlator inequalities from relaxed.py.

Use --controls-only just for the last step, conditional on both proofs.
The default includes all their prerequisites.
"""
from fractions import Fraction as F
import argparse
import json
from pathlib import Path

import envelope as env
from known import low_values
from paving import rectangle,within,inflate
from positive import make_legs
from radial import require
from verify import show
import relaxed as r

ROOT=Path(__file__).resolve().parent


def plan():
    jobs=[]
    initial=r.single_frame(jobs)
    q=json.loads((ROOT/'relaxed.json').read_text())
    cases={}
    for key,ward in [('A',True),('B',False)]:
        p=r.Proof(jobs,initial.box,r.GAP)
        r.intermediate(p,q,ward)
        r.further(p,q,ward)
        r.refine_edge(p,q,ward)
        r.refine_final(p,q,ward)
        cases[key]=(p.box+p.bounds,available(p,ward))
    return cases,jobs


def available(p,ward):
    # Take only rows from *this case*, on the entire final dimension box.
    out={}
    for i,(label,(row,mode,limits,gap)) in enumerate(p.jobs[p.start:]):
        if mode not in ('elo','eup','slo','sup'):continue
        require(gap==r.GAP,'threshold')
        if not within(p.box,rectangle(row[:4])):continue
        if row[4][2]:
            require(label==('extra',mode,ward),'unverified supplement')
        else:require(label==('single',mode),'unexpected single row')
        out[str(i)+'_'+mode]=row
    return out


def grid(domain,row):
    require(len(domain)==8 and within(domain[:4],rectangle(row[:4])),'projection domain')
    L,ke,ko,He,Ho,J=row[4]
    require(He>=4 and ke>=He-1,'covered levels')
    if ko:return env.controls(row,domain)
    # In a single-correlator test only I and the even contribution to X
    # are nonzero, so the two missing coefficients are exactly zero.
    require(Ho==0,'single')
    legs=make_legs(L,inflate(L,row[5]))
    I,E=low_values(L,domain[:4],*legs,ke,ko,True,degree=env.DEGREE)
    require(len(E)==1,'single entry')
    zeros=[(0,0)]*len(I)
    return env.lower_controls(domain,I,E+[zeros,zeros])


def prove(domain,rows,document):
    require(domain==tuple(map(F,document['domain'])),'prerequisites')
    endpoint=tuple(map(F,document['limits']))
    env.axes(endpoint)
    require(len(endpoint)==8 and within(endpoint[:4],domain[:4])
            and within(endpoint[4:],domain[4:]),'claim nesting')
    changed={str(i) for i in range(8) if endpoint[i]!=domain[i]}
    w=document['weights']
    require(changed==set(w) and changed,'weight targets')
    keys=sorted({k for ws in w.values() for k in ws})
    require(set(keys)<=rows.keys(),'missing row')
    g={k:grid(domain,rows[k]) for k in keys}
    for k in sorted(w):
        j=int(k)
        env.prove(domain,env.direction(j,endpoint[j],domain),w[k],g)
    return endpoint,keys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--controls-only',action='store_true')
    args=parser.parse_args()
    cases,jobs=plan()
    if args.controls_only:
        print('Last step only, conditional on the earlier continuum and OPE tests.')
    else:r.replay(jobs,args.workers)
    data=json.loads((ROOT/'relaxed_project.json').read_text())
    require(data.keys()==cases.keys(),'branches')
    for key,(domain,rows) in cases.items():
        limits,used=prove(domain,rows,data[key])
        print('PASS',key,'joint bounds from',*used)
        print('dimensions',*map(show,limits[:4]))
        a,b,c,d=map(show,limits[4:])
        print(a,'< lambda_sse <',b,'   ',c,'< lambda_eee <',d,flush=True)
if __name__=='__main__':main()
