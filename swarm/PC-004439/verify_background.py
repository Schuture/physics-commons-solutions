#!/usr/bin/env python3
"""Tests of simultaneous restoration for noncommuting time slices and mark laws."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm,det
from scipy.linalg import expm
from verify_pulses import rand_her,local
from verify_hierarchy import configs
from math import log,exp
rng=np.random.default_rng(443945)
def restoration():
    worst=np.zeros(6)
    for n in (2,3,4,5):
        bits=configs(n)
        order=np.argsort(-bits@(2**n+2**np.arange(n)))
        for j in range(6):
            a=rng.uniform(.09,.31,n-1)
            marks=rng.integers(0,2,n-1).astype(bool)
            marks[j%(n-1)]=True
            a[marks]*=1.e-6
            b=rng.uniform(.5,2.,n-1)
            x=bits@rng.uniform(-2.,2.,n)
            ext=bits@rng.uniform(-1.,1.,n)*1.e-6
            # local finite-range coefficients and positive angular multipliers
            seq=[]
            for _ in range(3):
                row=[]
                for i in range(n):
                    for l in range(1,min(3,n-i)+1):
                        H=rand_her(2**l)
                        row.append((i,i+l,.008*local(n,i,i+l,H)))
                seq.append(row)
            def period(r,du):
                q=a*np.where(marks,r*b,1.)
                B=bits[:,:-1]*bits[:,1:]
                V=np.diag(np.exp(-1j*(x+du*ext+B@q)))
                y=sum(abs(q[marks]))+max(abs(du*ext))
                for row in seq:
                    A=np.zeros_like(V)
                    for i,j,H in row:
                        u=np.prod(q[i:j-1])
                        A+=u*H
                        if any(marks[i:j-1]):
                            y+=abs(u)*norm(H,2)
                    V=expm(-1j*A)@V
                return V,y
            V,_=period(0.,0.)
            for phi in np.exp(2j*np.pi*np.arange(7)/7):
                U,d=period(15*phi,phi)
                worst[0]=max(worst[0],norm(U-V,2)/np.expm1(d))
            # small real probe, complex Cauchy derivative
            U,_=period(1.2,0.)
            c=np.exp(2j*np.pi*np.arange(23)/23)
            z=sum(period(1.2,w)[0]/w for w in c)/len(c)
            worst[1]=max(worst[1],norm(z+1j*U@np.diag(ext),2))
            # triangular restriction under additive sign ordering
            lu=U[np.ix_(order,order)]
            worst[2]=max(worst[2],max(-log(abs(det(lu[:p,:p])))/(n*p)
                                               for p in range(1,n+2)))
            for i,j,H in seq[0]:
                tau=(2**n+2**np.arange(n))[i:j]
                s=bits[:,i:j]@tau
                M=(s[:,None]<s[None,:])*H
                tr=H[np.ix_(order,order)]
                worst[3]=max(worst[3],norm(np.tril(tr,-1)-M[np.ix_(order,order)]))
            # small-crossing comparisons in an actual partial pulse
            r=rng.uniform(1.,2.)
            U,d=period(r,0.)
            worst[4]=max(worst[4],norm(U-V,2)/d)
            worst[5]=max(worst[5],norm(U.conj().T@U-np.eye(2**n)))
    print("complex restoration, field derivative, log minor cost, triangular error,"
          " real restoration and unitarity",worst)
    assert max(worst)<1.000001 and max(worst[[1,3,5]])<1.e-10

def bins():
    worst=np.zeros(3)
    for delta in (.04,.2,.6,.99):
        for l in [2.,5.,24.,300.,900.,1.e5,1.e12]:
            width=log(2.)
            t=l+width*np.arange(1001)/1000.
            f=delta*np.log1p(t)**(delta-1.)/(1.+t)*np.exp(-np.log1p(t)**delta)
            u=np.exp(l+width-t)
            worst[0]=max(worst[0],max(f)/min(f)/5.)
            worst[1]=max(worst[1],max(f/u)/(5*width*min(f)))
            worst[2]=max(worst[2],max(abs(l+width-np.log(u)-t))/(1+max(t)))
    print("density ratio, conditional multiplier bound and reconstruction error",worst)
    assert max(worst[:2])<1. and worst[2]<1.e-14

if __name__=="__main__":
    print("seed 443945")
    restoration()
    bins()
