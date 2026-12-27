"""Consequences of imposing scalar multiplicity only in sigma x sigma.

Separate supplement to verify.py. See ALL_ODD.md for the exact assumptions.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
from radial import require
from verify import R3
from paving import WIDE, RECT, R1, R2, read, rectangle, within, cover
from atlas import Proof, GAP, replay
from positive import make_legs, Reject, common_bern
from continuum import even_check
from paired import table, short_legs, reduced_check
from joint import odd_screen, even_screen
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


def tensor(box,L,ke,ev,depth=0):
    """Arbitrary spin-two coupling pair at dimension 3, for the no-Ward branch."""
    st=[0]*4
    try:
        even_check(L,ke,ev,common_bern(L,box),False,2,F(3),F(3),st,'tensor',even_screen(box))
        return st[3]
    except Reject:
        if depth==6:raise
        x,X,y,Y=box
        m=(x+X)/2
        n=(y+Y)/2
        parts=[(x,X,y,n),(x,X,n,Y)] if depth%3!=2 else [(x,m,y,Y),(m,X,y,Y)]
        return sum(tensor(b,L,ke,ev,depth+1) for b in parts)


def supplement(r,ward):
    box=rectangle(r[:4])
    if ward:
        return unobserved(box,*r[4:],HALF,F(5))
    extra=unobserved(box,*r[4:],F('1.37'),F(3))
    L,ke=r[4][:2]
    return extra+(tensor(box,L,ke,make_legs(L,r[5])[0]),)


def mixed(p,rows,limits,ward):
    require(len(limits)==4 and 0<limits[2]<limits[3],'mixed targets')
    for m in ('elo','eup'):
        r=rows[m]
        require(within(p.box,rectangle(r[:4])),'mixed coverage')
        print('EXTRA',m,supplement(r,ward),flush=True)
        p.schedule(('extra',m,ward),r,m,limits)
    p.bounds=limits


def new_frame(p,stage,rows,small,ward,mode='discard',phase=None):
    """Cover by new mixed tiles plus any selected single-correlator ones."""
    require(within(small,p.box),'nesting')
    certs=[(j,r) for j,r in enumerate(read(stage+'.json')) if not r[4][2]]
    tiles=[small]
    for j,r in certs:
        tiles.append(rectangle(r[:4]))
        p.schedule((stage,j),r,'exclude',None)
    for j,r in enumerate(rows):
        tiles.append(rectangle(r[:4]))
        print('EXTRA',phase or stage,j,supplement(r,ward),flush=True)
        p.schedule((phase or stage,'new',j,ward),r,mode,p.bounds)
    print('COVER',phase or stage,len(certs),'single',len(rows),'mixed',cover(p.box,tiles),'strips',flush=True)
    p.box=small


def intermediate(p,q,ward,quick=False):
    # The 'discard' proof only uses the first two entries of bounds.
    # The final entries here are placeholders when no OPE bound on u is used.
    prior=T2+(F(1),F(2))
    initial(p,prior)
    p.bounds=prior
    if quick:
        require(ward,'quick proof with stress direction')
        mixed(p,q['quick'],T2+(F('1.49'),F('1.58')),True)
        return
    branch=q['ward' if ward else 'independent']
    new_frame(p,'reduce3',branch['tiles'],R3,ward)
    s=read('r3opes.json')
    end=('1.515','1.545') if ward else ('1.5','1.585')
    limits=tuple(map(F,('1.0514','1.057',*end)))
    single_limits(p,[s['slo'],s['sup']],limits)
    mixed(p,branch['end'],limits,ward)


def further(p,q,ward):
    branch=q['ward' if ward else 'independent']
    small=tuple(map(F,('.5178','.518225','1.4061','1.4139')))
    new_frame(p,'reduce4',branch['more'],small,ward,'box')
    end=('1.52','1.54') if ward else ('1.52','1.55')
    limits=tuple(map(F,('1.0515','1.0545',*end)))
    single_limits(p,q['sigma'],limits)
    mixed(p,branch['last'],limits,ward)


def refine_edge(p,q,ward):
    if ward:
        small=tuple(map(F,('.51795','.518225','1.40869','1.4139')))
        branch=q['ward']
        end=('1.526','1.537')
    else:
        small=tuple(map(F,('.5179','.518225','1.4079','1.4139')))
        branch=q['independent']
        end=('1.524','1.545')
    new_frame(p,'reduce4',branch['edge'],small,ward,'box','edge')
    limits=tuple(map(F,('1.0515','1.054',*end)))
    single_limits(p,q['sigma4'],limits)
    mixed(p,branch['four'],limits,ward)


def refine_final(p,q,ward):
    from verify import R4
    if ward:
        branch=q['ward']
        small=R4
        limits=tuple(map(F,('1.0515','1.053','1.527','1.5355')))
        s=read('op4.json')
        sigma=[s['slo'],s['sup']]
    else:
        branch=q['independent']
        small=tuple(map(F,('.51795','.518225','1.40945','1.4139')))
        limits=tuple(map(F,('1.0515','1.054','1.526','1.542')))
        sigma=q['sigma4']
    new_frame(p,'reduce4',branch['final'],small,ward,'box','final')
    single_limits(p,sigma,limits)
    mixed(p,branch['finish'],limits,ward)


def run(workers,part):
    jobs=[]
    p=single_frame(jobs,part=='short')
    if part=='short':
        import all_odd
        require(p.box==all_odd.BOX,'short rectangle')
        replay(jobs,workers)
        all_odd.verify()
        return
    q=json.loads((ROOT/'relaxed.json').read_text())
    if part=='quick':
        intermediate(p,q,True,True)
        replay(jobs,workers)
        print('PASS 1.05 < lambda_sse < 1.064    1.49 < lambda_eee < 1.58')
        return
    branches=[]
    for ward in (True,False):
        if part not in ('both','intermediate','pair','edge') and (part=='ward')!=ward:continue
        case=Proof(jobs,R2,GAP)
        intermediate(case,q,ward)
        if part!='intermediate':further(case,q,ward)
        if part not in ('intermediate','pair'):refine_edge(case,q,ward)
        if part in ('both','ward','independent'):refine_final(case,q,ward)
        branches.append(('with Ward direction' if ward else 'without Ward input',case))
    replay(jobs,workers)
    from verify import show
    for name,p in branches:
        a,b,c,d=map(show,p.bounds)
        print('PASS',name,*map(show,p.box))
        print('PASS',a,'< lambda_sse <',b,'   ',c,'< lambda_eee <',d,flush=True)


if __name__=='__main__':
    s=argparse.ArgumentParser(description=__doc__)
    s.add_argument('--workers',type=int,default=4)
    s.add_argument('--part',choices=['both','ward','independent','quick','short','intermediate','pair','edge'],default='both')
    opt=s.parse_args()
    run(opt.workers,opt.part)
