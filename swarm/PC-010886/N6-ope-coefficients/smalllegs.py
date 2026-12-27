"""Enclosures for single state and equal-pair block tests on narrow boxes."""
from functools import lru_cache
from math import lcm
from fractions import Fraction as F
from compact import both_bounds, reduced_jets
from paired import local_controls, abs_matrix
from positive import check_curve,screen,screen_one, check_state_rays
from joint import even_screen
from radial import require,state_jets,block_jets,transpose,mul

@lru_cache(maxsize=72)
def compressed(L,ell,K):
    if ell is None:
        jets=state_jets(L)[2]
    else:
        S,fac,jets=block_jets(L,ell,K,False)
    return reduced_jets(jets)


def steps(L,box,legs,even=True,degree=5):
    a,b,c,d=box
    slots=[(a,b),((a+c)/2,(b+d)/2),(c,d)]
    if not even:slots=[slots[1]]*len(legs)
    scales=[local_controls(L,u,v,degree) for u,v in slots[:len(legs)]]
    den=lcm(*(s for A,R,s in scales))
    out=[]
    for G,(A,R,s) in zip(legs,scales):
        T=mul(A,G)
        E=mul([R],abs_matrix(G))
        if s!=den:
            T,E=[[[x*(den//s) for x in row] for row in U] for U in (T,E)]
        out.append((T,E))
    return out


def controls(L,tab,terms):
    # The only needed signs are those for nonnegative monomials E^a J^b or D^a.
    # Restore common scales before any sum over powers.
    B=[]
    for v in terms:
        B.extend(both_bounds(v,tab))
    return transpose(B)


def high(L,box,ev,od,H,Jo,stats,single):
    tab=compressed(L,None,None)
    u=steps(L,box,ev[:1] if single else ev)
    P=controls(L,tab,u)
    check_state_rays(P,L,0,True,H[0],Jo,stats,single,even_screen(box))
    if not single:
        for p,v in enumerate(steps(L,box,od,even=False)):
            P=controls(L,tab,[v])
            check_state_rays(P,L,p,False,H[1],Jo,stats)


def primary(L,K,ell,terms,a,b,stats,label,box):
    from continuum import as_curve
    S,fac,jets=block_jets(L,ell,K,False)
    require(all(2*a+c>0 for c in fac),'bad denominator')
    require(a>=F(1,2) and (ell==0 or a>=ell+1),'below unitarity')
    tab=compressed(L,ell,K)
    P=controls(L,tab,terms)
    stats[3]+=check_curve(as_curve(P,a,b),screen_one if len(terms)==1 else even_screen(box),label)
