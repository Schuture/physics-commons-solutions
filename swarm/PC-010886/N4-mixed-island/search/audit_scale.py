#!/usr/bin/env python3
"""Numerical regression test for large floating-point Bernstein coefficients.
The interval proof does not use this search code or its decisions.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import oracle


class Sample:
    L=43
    ell=[[0]]
    bound=[[0,3]]
    def __init__(self,weight):
        self.W=[[np.full(3,weight)]]
    def weights(self,od,ell,z):
        h=np.array(z)[:,None]**np.arange(3)
        return h/h.sum(axis=1)[:,None]


def test():
    # The sign of the input matrix for z>=0 is the sign of 1-w z+z^2.
    # The normalizations by a positive scalar do not affect that sign.
    with np.errstate(over='ignore',invalid='ignore'):
        a,b,d=np.array([1.,1.,1.])*1.e220
        old=bool(4*a*d<=b*b)
        if not old:raise ArithmeticError('expected an overflow in the old comparison')
    print('Old unscaled floating comparison flags a positive matrix',old)
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        for h in (1.,1.e-230,1.e220,1.e305):
            T=Sample(h)
            for w in (1.9,2.1):
                V=(np.array([1.,-w,1.])[:,None]*np.array([1.,1.,1.]))[:,:,None]
                a,b=oracle.more_cuts(T,[([V],[])],np.ones(1),0,0)
                if a or bool(b)!=(w>2):raise ArithmeticError((h,w,len(b)))
                print('scale',h,'coefficient',w,'extra matrix cuts',len(b))
    print('SEARCH SCALE TEST PASSED')


if __name__=='__main__':test()
