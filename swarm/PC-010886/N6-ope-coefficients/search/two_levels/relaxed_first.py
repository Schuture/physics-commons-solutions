"""Consequences of imposing scalar multiplicity only in sigma x sigma.

Separate supplement to verify.py. See ALL_ODD.md for the exact assumptions.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
from radial import require
from paving import WIDE, RECT, R1, R2, read, rectangle, within, cover
from atlas import Proof, GAP, replay
from positive import make_legs, Reject, common_bern
from continuum import even_check
from paired import table, short_legs, reduced_check
from joint import odd_screen
from focus import zcontrols

ROOT=Path(__file__).resolve().parent
HALF=F(1,2)
T2=(F('1.05'),F('1.064'))


def unobserved(box,params,cols,scalar=HALF,spin=GAP):
    """All odd scalar primaries from 1/2 to 3, plus low even primaries
    with zero sigma-sigma coupling. Endpoints at 1/2 are null cases.
    """
    L,ke,ko,He,Ho,J=params
    x,X,y,Y=box
    require(Ho>3 and ko>=Ho-1 and He>=GAP and ke>=He-1,'omitted levels')
    require(y-X>HALF,'null odd scalar')
    ev,od=make_legs(L,cols)
    fac,_=table(L,ko,0)
    require(all(1+c>=0 for c in fac),'mixed scalar denominator')
    for d,e in ((4,3),(8,8),(L,ko)):
        h=short_legs(L,((x+y)/2,(X+Y)/2),od,d)
        z=zcontrols(L,ko,0,(y-X)**2,(Y-x)**2,e)
        try:
            count=reduced_check(L,ko,0,HALF,F(3),h,z,odd_screen(box,d,e))
            break
        except Reject:
            if d==L:raise
    require(HALF<=scalar<=3 and 3<=spin<=GAP,'spectrum')
    stats=[0]*4
    for j,l,r in ((0,scalar,3),(2,spin,GAP)):
        if l<r:
            # For these operators the contribution is proportional to B alone.
            even_check(L,ke,[ev[2]],[common_bern(L,box)[2]],True,j,l,F(r),stats,('diagonal',j))
    return count,stats[3]


def single_frame(jobs,small=False):
    """The first 61 exclusions also establish the presence of the scalar."""
    p=Proof(jobs,WIDE,GAP)
    p.shrink('outer.json',RECT)
    p.need_scalar()
    if not small:
        p.shrink('frame1.json',R1)
        p.shrink('strips.json',R2)
    require(all(not row[4][2] for _,(row,_,_,_) in jobs),'single inputs')
    return p


def single_limits(p,rows,limits):
    require(len(rows)==2 and 0<limits[0]<limits[1],'single pair')
    for i,mode in enumerate(('slo','sup')):
        row=rows[i]
        require(not row[4][2] and within(p.box,rectangle(row[:4])),'single coverage')
        p.schedule(('single',mode),row,mode,limits)


def initial(p,limits):
    s=read('base_s.json')
    require(tuple(F(q) for q,v in s)==limits[:2]==T2,'sigma claim')
    single_limits(p,[v for q,v in s],limits)


def mixed(p,rows,limits,scalar=HALF,spin=GAP):
    require(len(limits)==4 and 0<limits[2]<limits[3],'mixed targets')
    for m in ('elo','eup'):
        r=rows[m]
        box=rectangle(r[:4])
        require(within(p.box,box),'mixed coverage')
        print('EXTRA',m,unobserved(box,*r[4:],scalar,spin),flush=True)
        p.schedule(('extra',m),r,m,limits)
    p.bounds=limits


def run(workers,small):
    jobs=[]
    p=single_frame(jobs,small)
    if small:
        import all_odd
        require(p.box==all_odd.BOX,'short rectangle')
        replay(jobs,workers)
        all_odd.verify()
        return
    q=json.loads((ROOT/'relaxed.json').read_text())
    limits=T2+(F('1.45'),F('1.65'))
    initial(p,limits)
    mixed(p,q,limits)
    replay(jobs,workers)
    print('PASS 1.05 < lambda_sse < 1.064    1.45 < lambda_eee < 1.65',flush=True)


if __name__=='__main__':
    s=argparse.ArgumentParser(description=__doc__)
    s.add_argument('--workers',type=int,default=4)
    s.add_argument('--short',action='store_true')
    opt=s.parse_args()
    run(opt.workers,opt.short)
