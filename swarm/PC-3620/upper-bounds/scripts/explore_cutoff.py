"""Exploratory minimization for the rotating proof.

Uses a preliminary objective with a triangle bound on the commutator.
The second run also tries the factor of one half from positivity.
These approximate objectives are NOT upper bounds or proof constants.
For the final inequalities and rounding see check_rotated.py.
"""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from math import *
from scipy.optimize import minimize
def cost(p,e=.001,vec=1,prt=False):
    b,s,a,l=p
    outer=l+s*e+.0001
    dm=sqrt(max(.0001,1-(1+outer)**2+a*a))
    D=pi*(1-dm**2)
    r=1/(2*dm)
    G=sqrt(r)
    amp=1+outer-a
    J=(1-a)**3/6
    Jp=(1+l-a)**3/(6*(1+l))
    Ma=(1-(a/(1+l))**3)/6
    W=sqrt(2*Jp*(Ma+vec*Jp/(1-l)**2))
    A=(1-exp(-2*s*(1/b+e)))/(1/b+e)
    main=sqrt(2/A*pi**3*(2+l)*(r+s)*b/2*W*r)
    P=sqrt(1+vec*.5)
    Kn=comm_factor*P*amp*G
    corr1=Kn*(b/((l-s*e)*(2-l+s*e))+(r+s)/l)
    corr2=2*P*G*(1+amp/(1-l-s*e))*s
    re=b/(a+dm)*amp*r*G
    d=vec*b*Kn
    jj=max(1.,(1-a)/outer)
    base=sqrt(2*pi*J)-jj*G*r*e*sqrt(D)
    f=sqrt(1+4/b**2)
    m=(main+sqrt(e)*sqrt(D)*(corr1+corr2+re+d))/base*f*2/(1-e)
    if prt: print(p,b,s,a,l,'d,G2',dm,r,'D,J,Jp,Ma,W,A=',D,J,Jp,Ma,W,A,'K=',Kn,'corr1,2,re,d',corr1,corr2,re,d,'base,f',base,f,'main',main,'C0',main/sqrt(2*pi*J)*f*2,'C',m)
    if base<0:return 90000
    return m
comm_factor=2
print("Initial triangle estimate")
for vec in 0,1:
    for C in 64,80,96,112,128:
        e=(2.02/C)**2
        z=minimize(lambda p:cost(p,e,vec),[1.8,1.,.62,.05],bounds=[(1,3),(.25,1.5),(.46,.86),(.005,.095)])
        print(vec,C,z.fun,z.x)
    cost([2,.75,.62,.05],.001,vec,1)

comm_factor=1
print("Estimate using positivity")
for vec in 0,1:
    for C in 48,52,56,58,60,62,64:
        e=(2.02/C)**2
        z=minimize(lambda p:cost(p,e,vec),[2.5,.7,.65,.06],bounds=[(1,3),(.25,1.5),(.46,.86),(.005,.095)])
        print(vec,C,z.fun,z.x)
cost([2.5,.75,.65,.055],.001,1,1)
