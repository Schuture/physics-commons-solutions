"""Simplicity test in the unrestricted extra-scalar enclosure."""
import json
from pathlib import Path

from flint import fmpq as Q
import multiplicity as mu
import verify as v
from radial import require


B=(517900000,518790000,1409000000,1418500000)

def diagonal(G,outer,plain):
    x,y,z,w=B
    a,b,c,d=plain
    require(x<=a<b<=y and z<=c<d<=w and v.D//2<x<y<z<w<G*v.D)
    # In the identical-odd correlator, the even scalar has no level-one
    # term. Its next state is already above the new threshold.
    require(Q(z,v.D)+2>=G>=2)
    u,U=Q(14142,10000),Q(1414214,10**6)
    require(u*u<2<U*U and 0<12-8*U<12-8*u<1)
    f=Q(585,1000)
    H=Q(1038,1000)
    e0=Q(953,1000)
    require(G in (Q(29,10),Q(11,4)))
    p=Q(3063 if G==Q(29,10) else 2850,1000)
    q=Q(179,100)
    require(2*Q(y,v.D)<H)
    require(Q(w,v.D)<Q(1419,1000) and (12-8*U)**1419>f**1000)
    require(u*Q(z,v.D)-H>e0 and u*G-H>p and u*2-H>q)
    A=Q(481,1000)
    C=Q(158 if G==Q(29,10) else 169,1000)
    require(H-e0*f<A and A/p<C)
    require(H<4*e0*f and 1+C<2*f and q*(1+f-C)>2*A)
    require(u*Q(85,100)>2*Q(outer[1],v.D))
    print('Additional diagonal inequalities passed')


def extras(G,outer,plain,records,translate):
    diagonal(G,outer,plain)
    singles=[r for r in records if len(r['alpha'])==(r['L']+1)*(r['L']+3)//8]
    cells=v.cover(singles,(outer[0],outer[1],v.D//2,850000000))
    print('Pure rows exclude e through 0.85 on',cells,'cells')
    file='extra.jsonl' if G==Q(29,10) else 'lower-extra.jsonl'
    data=(Path(__file__).resolve().parent/file).read_text().splitlines()
    require(len(data)==2)
    for L,proof,line in zip((7,9),(mu.Coupling,mu.Absent),data):
        r=json.loads(line)
        v.validate(r)
        require(set(r)=={'alpha','box','L','K','t'} and tuple(r['box'])==B)
        require((r['L'],r['K'])==(L,28) and r['t']==6)
        model=mu.Model(L,28)
        require(sorted(model.odd)==list(range(27)) and sorted(model.even)==list(range(0,27,2)))
        translate(model)
        box=mu.Box(*[Q(i,v.D) for i in B],r['t'])
        z=proof(model,box,r['alpha'],factored=False).check()
        require(z.groups==v.expected_groups(r))
        print('PASS',proof.__name__,'L',L,z.groups,'groups',z.splits,'splits',z.full,'refined',flush=True)
    print('EXTRA SCALAR MULTIPLICITIES VERIFIED')
