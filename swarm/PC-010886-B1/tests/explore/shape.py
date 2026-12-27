import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import differential_evolution as de
from math import sin,cos,exp
def f(x,full=False):
    a,b,p,q,w=x
    a,b=exp(a),exp(b)
    v=np.array([[1,0,0],[a*cos(p),a*sin(p),0],[b*cos(q),b*sin(q)*cos(w),b*sin(q)*sin(w)]])
    n=np.array([1,a*a,b*b])
    d=np.sum((v[[1,2,0]]-v[[2,0,1]])**2,axis=1)
    c=(d[[1,2,0]]*d[[2,0,1]]/(n*n))**(1/6)
    term=9*d+5*n-6*((v*(v[[1,2,0]]+v[[2,0,1]])).sum(1))
    B=3*n.sum()+d.sum()+c@term
    if full: print(v,n,d,c,term,B)
    return B/n.sum()
if __name__=='__main__':
    for j in range(4):
        r=de(f,[(-12,0),(-12,0),(0,3.1415926),(0,3.1415926),(0,3.1415926)],tol=1e-7,seed=j,popsize=10)
        print(r.fun,r.x)
        f(r.x,True)

