"""Numerical tests on infinite cylinders with finite cross sections.
Requires numpy. No assumption about the value of the critical temperature.
"""
import os
for nm in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[nm] = '1'
import numpy as np
from itertools import product

def run(width, beta):
    area=width**2
    states=np.array(list(product((-1.,1.), repeat=area)))
    # Simple periodic transverse graph, no multiple edges for width two.
    bonds={(min(i,j),max(i,j)) for i in range(area)
           for j in [(i+width)%area,(i//width)*width+(i+1)%width] if i!=j}
    potential=sum((states[:,i]*states[:,j] for i,j in bonds),np.zeros(len(states)))
    matrix=np.exp(beta*(states@states.T+.5*(potential[:,None]+potential[None,:])))
    eigen,U=np.linalg.eigh(matrix)
    assert eigen.min() > -1.e-9
    q=eigen/eigen[-1]
    mag=states.sum(1)
    weights=((U[:,-1]*mag)@U)**2/area
    # Numerical noise at even or orthogonal eigenvectors.
    keep=weights>1.e-14
    w=weights[keep]
    q=q[keep]
    assert (q>0).all() and (q<1).all()
    top=q.max()
    xi=-1/np.log(top)
    wall=w[q.argmax()]/w.sum()
    assert .5-1.e-10 <= wall <= 1+1.e-10
    # H(n) divided by H(0) exp(-n/xi).
    h=np.array([(w@(q/top)**n)/w.sum() for n in range(129)])
    assert h.min()>=.5-1.e-10 and h.max()<=1+1.e-10
    ratios=np.array([h[n+m]/(h[n]*h[m]) for n in range(1,65) for m in range(1,65)])
    assert ratios.min() >= 1-1.e-10 and ratios.max() <= 2+1.e-10
    chi=w@((1+q)/(1-q))
    longitudinal2=(w@(q*(1+q)/(1-q)**3))/chi
    exactmono=top/(1-top)**2
    assert 0.5*exactmono <= longitudinal2 <= exactmono*(1+1.e-10)
    print("%d %.2f %.7f %.8f %.8f %.8f %.7f"%(width,beta,xi,wall,ratios.max(),
           longitudinal2/exactmono,chi/w.sum()))

if __name__=='__main__':
    print("width K xi pole_fraction max_H_ratio longitudinal_xi2_squared_over_mono chi_over_H0")
    for w in [1,2,3]:
        for b in [.10,.18,.22,.32]:
            run(w,b)


    # Rational check of the optimization for a pole with weight >= 1/2.
    from fractions import Fraction as F
    for i in range(201):
        z = F(i,200)
        assert 4*z**3 - 3*z + 1 == (2*z-1)**2*(z+1) >= 0
        for n in range(10,21):
            w = F(n,20)
            assert F(3,4) <= (w+(1-w)*z**3)/(w+(1-w)*z) <= 1
    print("spectral ratio tests passed",201*11)
