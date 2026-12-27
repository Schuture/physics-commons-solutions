"""Sign tests for finite primary ranges, with all omitted levels handled by state tests."""
from focus import zcontrols
from joint import even_screen,odd_screen
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from radial import (block_jets, leg, indices, require, mul, transpose)
from positive import (bern, common_bern, contract, merge, externalize, screen, screen_one,
                      check_curve, Reject, lows)


FAST_PAIRS=True


def primitive_rows(A):
    """Divide each Bernstein control by a common positive factor within that vector.
    Only used for sign checking, never change individual scales before subdivision.
    """
    return [[x//g for x in row] for row in A for g in [gcd(*row) or 1]]


def as_curve(P,a,b):
    """Power rows to control rows for D in [a,b]."""
    matrix,_=bern(len(P)-1,a,b)
    from compact import packed
    return packed(matrix,P) if len(P)>=40 else mul(matrix,P)


def min_even(ell,spin2=F(11,2)):
    return F(3) if ell==0 else F(spin2) if ell==2 else F(ell+1)


def even_check(L,ke,ev,ext,single,ell,a,b,stats,label,test=screen):
    S,fac,jets=block_jets(L,ell,ke,False)
    require(all(2*a+c>=0 for c in fac),'bad denominator')
    require(a>=F(1,2) and (ell==0 or a>=ell+1),'below unitarity')
    # open scalar pole at 1/2 treated by the null-state argument.
    require(all(2*a+c>0 or (ell==0 and a==F(1,2)) for c in fac),
            'unexpected zero denominator')
    V=contract(jets,ev[:1] if single else ev)
    P=merge(externalize(V,ext))
    stats[3]+=check_curve(as_curve(P,a,b),screen_one if single else test,label)


def continuum_check(box,L,ev,od,He,Ho,ke,ko,single,stats,spin2):
    E=common_bern(L,box)
    terms=None
    if L>=17:
        from smalllegs import primary,steps
        terms=steps(L,box,ev[:1] if single else ev)
    for ell in range(0,He,2):
        a=min_even(ell,spin2)
        if a<He:
            if terms:
                try:
                    primary(L,ke,ell,terms,a,He,stats,('even primary',ell),box)
                    continue
                except Reject:
                    pass
            even_check(L,ke,ev,E,single,ell,a,He,stats,('even-block',ell),even_screen(box))
    if Ho and not single:
        odd_sector(box,L,od,Ho,ko,stats)


def single_exclusion(box,L,ke,ev,stats):
    x0,x1,y0,y1=box
    require(F(1,2)<=x0<=x1<3 and F(1,2)<=y0<=y1<=3,'external interval')
    E=common_bern(L,box)
    identity=mul(E[0],[[v[0]] for v in ev[0]])
    stats[3]+=check_curve(identity,lambda u:min(u)>0,'identity')
    even_check(L,ke,ev,E,True,0,y0,y1,stats,'epsilon')
    even_check(L,ke,ev,E,True,2,3,3,stats,'T')


def odd_combination(jets,alt,od):
    """(C' + (-1)^J F) applied to mixed jets. Unscaled factor 2 is positive."""
    c=[[x+y for x,y in zip(a,b)] for a,b in zip(*od)]
    f=[[x-y for x,y in zip(a,b)] for a,b in zip(*od)]
    V=[]
    for A,B in zip(jets,alt):
        u=mul(c,A)
        v=mul(f,B)
        V.append([[x+y for x,y in zip(a,b)] for a,b in zip(u,v)])
    return V


def odd_check(L,ko,od,h,z,ell,a,b,stats,quick):
    from paired import table,reduced_check
    fac,_=table(L,ko,ell)
    # A saturating spinning primary has zero coupling for unequal dimensions.
    require(all(2*a+c>0 or (ell>0 and a==ell+1 and 2*a+c==0) for c in fac),
            'unphysical mixed pole')
    if quick is not None:
        for args in quick:
            try:
                stats[3]+=reduced_check(L,ko,ell,a,b,*args)
                return
            except Reject:
                pass  # Inconclusive. Retry with more controls.
    S,fac,jets=block_jets(L,ell,ko,True)
    S1,fac1,alt=block_jets(L,ell,ko,True,True)
    require(S==S1 and fac==fac1,'alternating normalization')
    P=L+len(fac)+1
    Q=ko+1
    sets=[]
    for W in odd_combination(jets,alt,od):
        t=mul(h,W)
        views=[]
        for row in t:
            require(len(row)==P*Q,'mixed polynomial size')
            views.extend(mul(z,[row[q*P:(q+1)*P] for q in range(Q)]))
        sets.append(views)
    U=merge([sets])
    stats[3]+=check_curve(as_curve(U,a,b),screen_one,('odd-block',ell))


def odd_levels(Ho,ko,ell):
    """For a primary D >= a only levels with a+n < Ho require grouping.

    We add a few more levels for strength. The check below is the only
    property of this schedule needed for soundness.
    """
    a=3 if ell==0 else ell+1
    # Some orders use more than the minimum to retain useful positive terms.
    buffer={20:7,22:7,24:11,26:11}.get(Ho,5)
    # One additional level helps the reduced interval tests at orders 43
    # and 47. The omission check is the same for all spin and level cuts.
    if (Ho,ell) in ((46,14),(50,32),(50,33)):
        buffer+=1
    k=min(ko,Ho+buffer-ell)
    require(0<=k<=ko and a+k+1>=Ho,'ungrouped low mixed level')
    return k


def odd_sector(box,L,od,Ho,ko,stats):
    x0,x1,y0,y1=box
    require(y0>x1,'unequal external dimensions required')
    h,_=bern(L,(x0+y0)/2,(x1+y1)/2)
    if FAST_PAIRS:
        from paired import local_controls, short_legs
        @lru_cache(None)
        def q(d):
            return short_legs(L,((x0+y0)/2,(x1+y1)/2),od,d)
        def attempts(k,ell):
            # Coefficientwise errors in z can be larger at high spin.
            if L<29 or ell<12:
                orders=((4,3),(8,8))
            else:
                orders=((6,5),(9,8))
            for d,e in orders:
                r=zcontrols(L,k,ell,(y0-x1)**2,(y1-x0)**2,e)
                yield q(d),r,odd_screen(box,d,e)
    for ell in range(Ho):
        a=3 if ell==0 else ell+1
        if a<Ho:
            if FAST_PAIRS:
                from share import use
                if use(L,ell,a,Ho,box,q,stats):
                    continue
            def test(k):
                z,_=bern(k,(y0-x1)**2,(y1-x0)**2)
                quick=attempts(k,ell) if FAST_PAIRS else None
                odd_check(L,k,od,h,z,ell,a,Ho,stats,quick)
            k=odd_levels(Ho,ko,ell)
            try:
                test(k)
            except Reject:
                if k==ko:
                    raise
                test(ko)
