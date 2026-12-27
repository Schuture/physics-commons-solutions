"""Replay the exact N6 certificates. Run python3 -S -B verify.py from this directory."""
import argparse
from fractions import Fraction as F
from coarse import coarse, RECT, LIMITS
from paving import read, WIDE, R1, R2, cover, rectangle
from radial import require
from atlas import GAP, FREE, Proof, replay


def bounds(*values):
    return tuple(map(F,values))


BASE=bounds('1.05','1.064','1.4','1.58')
R3=bounds('.5174','.518225','1.3987','1.415')
O3=bounds('1.0514','1.057','1.49','1.545')
R4=bounds('.518','.518225','1.40945','1.4139')
O4=bounds('1.0515','1.053','1.525','1.535')
R4B=bounds('.51805','.518225','1.4105','1.41351')
O4B=bounds('1.0515','1.0528','1.529','1.534')
R5=bounds('.5181','.51819','1.41175','1.4133')
O5=bounds('1.05165','1.0521','1.5305','1.5335')
O5C=bounds('1.0517','1.05205','1.531','1.533')
R6=bounds('.51812','.518175','1.4121','1.41308')
O6=bounds('1.05175','1.052','1.53125','1.533')
O6B=bounds('1.05175','1.052','1.5315','1.533')
NX=bounds('.5','.58','.5','3')
NG0=bounds('.5005','.5405','.5','3')
NG2=bounds('.517','.520','1.39','1.427')
NGB=bounds('1.047','1.07','1.45','1.58')
NG4=bounds('.5178','.5188','1.409','1.418')
NGO4=bounds('1.0505','1.055','1.52','1.545')
NG5=bounds('.518','.5185','1.4106','1.41608')
NGO5=bounds('1.0508','1.053','1.527','1.538')
NG6=bounds('.51807','.518325','1.4113','1.41418')
NGO6=bounds('1.0515','1.0523','1.5305','1.534')


NG7=bounds('.518102','.5182','1.41175','1.41348')
NGO7V=bounds('1.05165','1.052','1.53175','1.533')
R7T=bounds('.518135','.5181675','1.41237','1.41289')
R7U=bounds('.518135','.518165','1.41237','1.41289')
O7U=bounds('1.05179','1.05192','1.532','1.53272')
PLANES7V=[bounds(13,-1,0,0,'5.32342'),bounds(-13,1,0,0,'-5.32321'),
          bounds(0,'-.3',-1,0,'-1.47561'),bounds(0,'.3',1,0,'1.47566')]
R8A=bounds('.518138','.518165','1.41243','1.41289')
R8B=bounds('.518138','.518165','1.41243','1.4128')
O8A=bounds('1.0518','1.0519','1.5321','1.5327')
NGO8A=bounds('1.05172','1.05197','1.53186','1.53293')
O9A=bounds('1.0518','1.05189','1.53217','1.53265')
NG9A=bounds('.518115','.51819','1.41218','1.41328')
NGO9A=bounds('1.05175','1.05194','1.53197','1.53285')
R10A=bounds('.518143','.518162','1.41255','1.41276')
O10A=bounds('1.0518','1.051885','1.53223','1.53265')
O10B=bounds('1.0518','1.051884','1.532245','1.53263')
O10C=bounds('1.051811','1.051884','1.532245','1.53263')
O11A=bounds('1.051811','1.051884','1.532257','1.53263')
O11B=bounds('1.051811','1.05188','1.532257','1.532613')
O11C=bounds('1.0518148','1.05188','1.532257','1.532613')
R11C=bounds('.518143','.5181591','1.41255','1.41276')
R9C=bounds('.518143','.518162','1.412515','1.41276')
NG10A=bounds('.518121','.51818','1.41222','1.41317')
NGO9B=bounds('1.05178','1.05193','1.53204','1.53281')
NGO11A=bounds('1.051795','1.05191','1.53214','1.532727')
NG11A=bounds('.518127','.518172','1.41232','1.41305')
C8B=bounds('.94651','.94656')
R9A=bounds('.518141','.518165','1.412515','1.4128')
R9B=bounds('.518141','.518162','1.412515','1.4128')
R8D=bounds('.518138','.518165','1.41247','1.4128')
R11D=bounds('.518144','.5181591','1.41255','1.41276')
R11E=bounds('.518144','.5181591','1.412564','1.41276')
R11F=bounds('.518144','.5181591','1.41257','1.41276')
O12A=bounds('1.05182199','1.05188','1.532257','1.532613')
NGO12A=bounds('1.051795','1.05189904','1.53214','1.532727')
NGO12B=bounds('1.051795','1.05189904','1.53214','1.53267021')
O12B=bounds('1.05182199','1.05187502','1.532257','1.532613')
NGO12C=bounds('1.051795','1.05189904','1.53219689','1.53267021')
O12C=bounds('1.05182199','1.05187502','1.53228886','1.532613')
RJOINT=bounds('0.518144','0.5181591','1.41257','1.4127355')
OJOINT=bounds('1.05182199','1.051875','1.53228886','1.5326117')
CJOINT=bounds('0.9465178','0.9465509')
BANDS=(bounds('0','0.3','1','0','0','1.4756322','1.4756569'),bounds('-13','1','0','0','0','-5.3234109','-5.3232641'),bounds('0','0','5','1','0','6.7914118','6.7919847'),bounds('0.43','0.255','1','0','0','1.6348694','1.6348925'),bounds('2.4','0','1','0','0','2.2954034','2.2954272'),)
NGRJOINT=bounds('0.51813092','0.51817193','1.4123796','1.413017')
NGOJOINT=bounds('1.0517952','1.05189903','1.5321969','1.53267021')


def original(jobs,short=False):
    p=Proof(jobs,(F(1,2),*WIDE[1:]),GAP)
    p.shrink('from_free.json',WIDE)
    p.shrink('outer.json',RECT)
    p.need_scalar()
    if short:
        # The separate coarse() call covers all of RECT by four functionals.
        p.bounds=LIMITS
        return p
    p.shrink('frame1.json',R1)
    p.shrink('strips.json',R2)
    rows=read('base_e.json')
    s=read('base_s.json')
    require(len(s)==2,'missing sigma certificates')
    for (endpoint,w),mode,j in zip(s,['slo','sup'],[0,1]):
        require(F(endpoint)==BASE[j],'sigma claim')
        rows[mode]=w
    p.ope('base',BASE,rows)
    p.shrink('reduce3.json',R3,True)
    p.ope('r3opes.json',O3)
    p.shrink('reduce4.json',R4,True)
    p.ope('op4.json',O4)
    p.shrink('reduce4b.json',R4B,True)
    p.ope('op4b.json',O4B)
    p.shrink('reduce5.json',R5,True)
    p.ope('op5.json',O5)
    p.ope('op5C.json',O5C)
    p.shrink('reduce6.json',R6,True)
    p.ope('op6b.json',O6B)
    p.shrink('reduce7t.json',R7T,True)
    p.ope('ope7u.json',O7U)
    p.shrink('reduce7u.json',R7U,True)
    p.planes('planes7v.json',PLANES7V)
    p.planes('angle8b.json',[bounds(0,0,'1.45657',-1,0)])
    p.dimensions('lines8a.json',R8A)
    p.shrink('reduce8a.json',R8B,'box')
    p.refine('narrow8a.json',O8A)
    p.shrink('reduce8b.json',R8D,'box')
    p.charge('ward8b.json',C8B)
    p.dimensions('lines9a.json',R9A)
    p.shrink('right8b.json',R9B,'box')
    p.refine('narrow9a.json',O9A)
    p.dimensions('lines9b.json',R9C)
    p.refine('narrow10a.json',O10A)
    p.dimensions('lines10a.json',R10A)
    p.refine('narrow10b.json',O10B)
    p.refine('narrow10c.json',O10C)
    p.refine('narrow11a.json',O11A)
    p.refine('narrow11b.json',O11B)
    p.refine('narrow11c.json',O11C)
    p.shrink('right11.json',R11C,'box')
    p.dimensions('left11.json',R11D)
    p.dimensions('bottom11.json',R11E)
    p.dimensions('floor11.json',R11F)
    p.refine('narrow12a.json',O12A)
    p.refine('narrow12b.json',O12B)
    p.refine('narrow12c.json',O12C)
    from envelope import Combination
    Combination(p,'chart12.json',RJOINT,OJOINT,CJOINT,bands=BANDS)
    return p


def no_gap(jobs,short=False):
    p=Proof(jobs,NX,FREE)
    p.shrink('expandng.json',(F(1,2),*NG0[1:]))
    p.shrink('from_free.json',NG0)
    p.shrink('ngframe.json',NG2)
    p.need_scalar()
    p.ope('ngopes.json',NGB)
    if short:return p
    p.shrink('ngreduce.json',NG4,True)
    p.ope('ngope4.json',NGO4)
    p.shrink('ngreduce5.json',NG5,True)
    p.ope('ngope5.json',NGO5)
    p.shrink('ngreduce6.json',NG6,True)
    p.ope('ngope6.json',NGO6)
    p.shrink('ngreduce7.json',NG7,True)
    p.ope('ngope7v.json',NGO7V)
    p.refine('ngnarrow8a.json',NGO8A)
    p.dimensions('nglines9a.json',NG9A)
    p.refine('ngnarrow9a.json',NGO9A)
    p.refine('ngnarrow9b.json',NGO9B)
    p.dimensions('nglines10a.json',NG10A)
    p.refine('ngnarrow11a.json',NGO11A)
    p.dimensions('nglines11a.json',NG11A)
    p.refine('ngnarrow12a.json',NGO12A)
    p.refine('ngnarrow12b.json',NGO12B)
    p.refine('ngnarrow12c.json',NGO12C)
    from envelope import Combination
    Combination(p,'ngchart12.json',NGRJOINT,NGOJOINT)
    return p


def one_channel_transition(jobs):
    """The no-gap conclusions extend to x <= 1.1 if just sigma x sigma
    has no spin-two primary in the open interval (3, 11/2).
    The selected old jobs check spin two at 3, with arbitrary amplitude.
    """
    rects=[rectangle(row[:4]) for (name,i),(row,mode,_,gap) in jobs
           if name=='outer.json' and mode=='exclude' and gap==GAP and row[4][2]==0]
    strips=cover((NX[1],WIDE[1],*NX[2:]),rects)
    print('COVER upper sigma strip by single-correlator tests',strips,'strips',flush=True)


def show(v):
    # Decimal formatter for terminating rational numbers only.
    n=0
    while v.denominator!=1 and n<28:
        v*=10
        n+=1
    require(v.denominator==1,'nonterminating decimal')
    k=str(abs(v.numerator)).rjust(n+1,'0')
    return ('-' if v<0 else '')+(k[:-n]+'.'+k[-n:] if n else k)

def report(p):
    a,b,c,d=map(show,p.bounds)
    x0,x1,y0,y1=map(show,p.box)
    print('PASS even spin-2 continuum from',show(p.threshold),flush=True)
    print('  dimensions in',f'[{x0},{x1}] x [{y0},{y1}]',flush=True)
    print(' ',a,'< lambda_sse <',b,'   ',c,'< lambda_eee <',d,flush=True)
    if p.stress_limits:
        lo,hi=map(show,p.stress_limits)
        print(' ',lo,'< c_T/c_B <',hi,flush=True)
    for v in getattr(p,'bands',()):
        names=('x','y','lambda_sse','lambda_eee','1/c')
        form=' + '.join('('+show(q)+')*'+z for q,z in zip(v[:-2],names) if q)
        print(' ',show(v[-2]),'<',form,'<',show(v[-1]),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--part',choices=('all','small','short','gap','nogap','nogap-short'),default='all')
    args=parser.parse_args()
    jobs=[]
    results=[]
    if args.part in ('small','short','gap','all'):
        coarse()
    if args.part in ('all','gap','short'):
        results.append(original(jobs,short=args.part=='short'))
    if args.part in ('all','nogap','nogap-short'):
        results.append(no_gap(jobs,short=args.part=='nogap-short'))
    if args.part=='all':
        one_channel_transition(jobs)
    if jobs:
        plans=[p.combination for p in results if hasattr(p,"combination")]
        replay(jobs,args.workers,plans)
    for p in results:
        report(p)


if __name__=='__main__':
    main()
