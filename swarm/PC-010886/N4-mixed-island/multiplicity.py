#!/usr/bin/env python3
"""Extra low-order certificates to allow a common relevant dimension per charge.

Use after verify.py. This checks the additional implications in the
unrestricted-direction enclosure, before any scanning is used.
"""
from pathlib import Path
import json,time
from flint import ctx,fmpq as Q,arb as A,arb_mat as Mat
from radial import require
from basis import radius
from certify import Proof,Box,Model,add
import verify as v

TARGET=(518130000,518180000,1412370000,1412970000)
DATA=Path(__file__).resolve().parent/'multiplicity.jsonl'


class Coupling(Proof):
    """Pure sigma. Test I > 0 and I + finite U_e > 0."""
    def base(self):
        require(not self.mixed)
        M,p,d=self.mod,self.pos,self.box
        self.identity=self.even(M.unit)[0]
        self.check_identity()
        L=d.substitute(self.even(M.epsilon)[0],'e')
        J=d.mul(d.den(M.den,'e'),d.mul(d.exponent(4*radius(),0,-1),self.identity.entries()))
        p.check([Mat([add(L,J)])],'total scalar coupling')
        p.check(self.even(M.tail),'state tail',poly=False)


class Absent(Proof):
    """Mixed. Allow arbitrary even couplings at e. No odd exchange at s."""
    def light(self,shift=None):
        require(self.mixed and shift is None)
        return [Mat([self.box.substitute(row,'e')]) for row in self.even(self.mod.epsilon)]


def rational_checks():
    # Simpler outward bounds used in the printed inequalities.
    D=v.D
    u,U=Q(14142,10000),Q(1414214,10**6)
    require(u*u<2<U*U)
    f=Q(587,1000)
    require(Q(TARGET[3],D)<Q(1413,1000) and (12-8*U)**1413>f**1000 and 12-8*u<1)
    H=Q(1037,1000)
    require(2*Q(TARGET[1],D)<H and u*Q(TARGET[2],D)-H>Q(96,100))
    require(3*u-H>Q(32,10) and 2*u-H>Q(179,100))
    require(H-f*Q(96,100)<Q(474,1000) and Q(474,1000)/Q(32,10)<Q(149,1000))
    require(H<4*f*Q(96,100) and 1+Q(149,1000)<2*f)
    require(Q(179,100)*(1+f-Q(149,1000))>2*Q(474,1000))
    print('Printed rational constants OK')


def constants():
    lo,hi,a,b=(A(Q(x,v.D)) for x in TARGET)
    f=(4*radius())**b
    H=2*hi
    l=A(2).sqrt()*a-H
    p=A(2).sqrt()*3-H
    q=A(2).sqrt()*2-H
    D=H-l*f
    # Use only directed lower bounds on f, h_e, h_3 and h_2.
    require(0<4*radius()<1 and 0<f<1 and l>0 and p>0 and q>0 and D>0)
    require(4*l*f>H,'norm upper bound')
    require(1+D/p<2*f,'antipodal pair')
    require(q*(1+f-D/p)>2*D,'orthogonal pair')
    print('Upper bound on antipodal difference',1+D/p-2*f)
    print('Lower bound on orthogonal derivative',q*(1+f-D/p)-2*D)


def run():
    t=time.perf_counter()
    ctx.prec=160
    ctx.threads=1
    x,y,z,w=TARGET
    a,b,c,d=v.PLAIN
    require(x<=a<b<=y and z<=c<d<=w and v.D//2<x<y<z<w<3*v.D)
    # First remove low e using pure sigma rows. Above this cut
    # each nonidentity contribution to the diagonal derivative is positive.
    rows=[r for _,r in v.readfiles(v.FILES)
          if len(r['alpha'])==(r['L']+1)*(r['L']+3)//8]
    cut=850000000
    require(14142*cut>2*v.OUTER[1]*10000)
    n=v.cover(rows,(v.OUTER[0],v.OUTER[1],v.D//2,cut))
    print('Pure sigma rows exclude e <= 0.85 in',n,'cells')
    rational_checks()
    constants()
    M=Model(7,28)
    require(sorted(M.odd)==list(range(27)) and sorted(M.even)==list(range(0,27,2)))
    data=[json.loads(s) for s in DATA.read_text().splitlines()]
    require(len(data)==2)
    for proof,r in zip((Coupling,Absent),data):
        require(set(r)=={'L','K','t','box','alpha'})
        v.validate(r)
        require(tuple(r['box'])==TARGET and (r['L'],r['K'])==(M.L,M.K))
        params=Box(*[Q(j,v.D) for j in TARGET],r['t'])
        z=proof(M,params,r['alpha'],factored=False).check()
        require(z.groups==v.expected_groups(r))
        print('PASS',proof.__name__,z.groups,'groups',z.splits,'splits',z.full,'refined')
    print('MULTIPLICITY VERIFIED in',v.perf_counter_ms(t),'ms')


if __name__=='__main__':run()
