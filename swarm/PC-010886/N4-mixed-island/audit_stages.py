#!/usr/bin/env python3
"""Supplementary exact tests for the stages of the proof."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import product
from flint import fmpq as Q, ctx, arb_mat as Mat
import verify as v
from radial import require
from certify import Model, Box, Proof, wedge
from audit_cert import expect_rejection, contains


def geometry():
    tasks=v.readfiles(v.FILES)
    aux=v.readfiles(v.MAGNITUDES)
    early=[x for x in tasks if 'ends' not in x[1]]
    joined=[x for x in tasks if 'ends' in x[1]]
    print('Unconditioned',len(early),'combined',len(joined),'magnitude',len(aux))
    require(joined and early)
    v.prerequisites(tasks,aux,v.OUTER)
    for tag,r in joined:
        expect_rejection(lambda:v.validate(dict(r,ends=['10521/10000','3'])))
        expect_rejection(lambda:v.validate(dict(r,ends=['1','21/20'])))
        expect_rejection(lambda:v.validate(dict(r,ends=['0','2'])))
        expect_rejection(lambda:v.validate(dict(r,ope=[0,1,str(v.OPE[(0,1)])])))
    with redirect_stdout(StringIO()):
        # A missing preliminary direction bound, or a missing magnitude cut.
        # Even the entire collection of conditional rows must not repair it.
        for k,value in zip([1,-1],v.EARLY_A):
            damaged=[(t,r) for t,r in aux if r['ope']!=[0,k,str(value)]]
            expect_rejection(lambda:v.prerequisites(tasks,damaged,v.OUTER))
        for k,value in zip([1,-1],v.MID_A):
            damaged=[(t,r) for t,r in aux if r['ope']!=[0,k,str(value)]]
            expect_rejection(lambda:v.prerequisites(tasks,damaged,v.OUTER))
        # Replace every early interval by an interval valid only later.
        # Although legal as records these cannot prove their prerequisites.
        late=[(t,dict(r,ends=list(map(str,v.MID_A))) if 'ends' in r else r)
              for t,r in tasks]
        expect_rejection(lambda:v.prerequisites(late,aux,v.OUTER))
        damaged=[(t,r) for t,r in tasks if 'ends' in r or 'wedge' not in r]
        expect_rejection(lambda:v.prerequisites(damaged,aux,v.OUTER))
    print('Invalid intervals, conflicting conditions and missing prerequisites rejected')


def test_affine():
    # I+v^tHv = a^2 times an affine interpolation in 1/a^2.
    # Use integer and rational matrices of both signs.
    lo,hi=v.EARLY_A
    count=0
    for u,i,j,k in product([-3,0,7],repeat=4):
        for a,r in product([lo,(lo+hi)/2,hi],[F(0),F(-2,7),*v.EARLY_RATIO]):
            t=(1/a**2-1/hi**2)/(1/lo**2-1/hi**2)
            require(0<=t<=1)
            H=lambda x:i+j*r+k*r*r+u/x**2
            require(a*a*(t*H(lo)+(1-t)*H(hi))==u+a*a*(i+j*r+k*r*r))
            count+=1
    print(count,'exact affine identities OK')


def sign_test():
    # A small mixed example with favorable signs. Also check that dropping
    # two endpoint controls from the expected test count would be detected.
    ctx.prec=160
    ctx.threads=1
    name,r=next((tag,r) for tag,r in v.readfiles(['outer'])
                if r['L']==11 and len(r['alpha'])==5*21 and r['box'][0]>v.D//2)
    M=Model(r['L'],r['K'])
    box=Box(*[Q(x,v.D) for x in r['box']],r['t'])
    direction=[Q(1),Q(0),Q(1),Q(1,3)]
    ends=[Q(1),Q(2)]
    z=Proof(M,box,r['alpha'],direction,ends=ends)
    stats=z.check()
    target=dict(r,wedge=list(map(str,direction)),ends=list(map(str,ends)))
    v.validate(target)
    require(v.expected_groups(target)==stats.groups)
    expect_rejection(lambda:Proof(M,box,r['alpha'],direction,ends=list(reversed(ends))))
    expect_rejection(lambda:Proof(M,box,r['alpha'],None,ends=ends))
    for c in ends:
        q=Proof(M,box,r['alpha'],direction,ope=(0,1,c))
        q.identity=z.identity
        direct=q.light()
        shifted=z.light(shift=(0,c))
        require(all(a.overlaps(b) for a,b in zip(direct,shifted)))
    print(name,'two shifted matrix tests on rectangle OK,',stats.groups,'groups')


if __name__=='__main__':
    test_affine()
    geometry()
    sign_test()
    print('STAGE AUDIT PASSED')
