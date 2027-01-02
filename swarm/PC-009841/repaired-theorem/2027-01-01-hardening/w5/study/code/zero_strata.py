"""Retained contribution from strata without any observed retained trial.
This supplements directmask.py. See the bounds in the code guide.
"""
from directmask import keep,prob,m,cap
from fractions import Fraction as Q
from math import comb,log
total=1-sum(prob(n) for n in range(0,121,2))
for cut in (20,24):
    x=total+sum(prob(n)*keep(n) for n in range(cut+2,121,2))
    assert x < {20:Q(89,10**6),24:Q(5,10**8)}[cut]
    p=float(x)
    mask_floor=prob(cap)/comb(m+cap-1,cap)
    print('n >',cut,'mass <= %.10g lower %.10g upper %.10g'%(p,p*log(p)/m,-p*log(float(mask_floor))/m))
