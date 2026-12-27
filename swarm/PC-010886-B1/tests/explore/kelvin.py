import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.integrate import quad
def C(x,y):
    u,v=min(x,y),max(x,y)
    return 2/(v*(np.sqrt(v+u)+np.sqrt(v-u)))
def energy(a,b):
    return C(1,a*b)
def I(a,b):
    z=sorted([0.,a,b,np.inf])
    return sum(quad(lambda t:t*t*C(t,a)**3*C(t,b),s,h)[0] for s,h in zip(z,z[1:]))
c=np.sqrt(2)
ip=I(1,1)
def obj(params,verbose=False):
    a,h,b=params
    if min(a,h,b)<=0 or a>=1 or h>1:return 1e10
    s=np.exp(h)
    H=C(s,a)*s**.75
    L=energy(a,a)-2*C(1,a)**2/c
    gap=L+2*b*H-b*b*c
    if gap<=0:return 1e9-gap
    iz=I(a,s)*s**.75
    zi=iz*H
    pi=ip*c
    e=2*(2*np.sinh(h))**(-1.5)
    cost=2*b*(e*6)**.25*np.sqrt(np.sqrt(zi)+b*b*np.sqrt(pi)/3)
    if verbose: print(params, H,L,gap,iz,ip,e,cost,0.5*(gap/cost)**4)
    return (cost/gap)**4
if __name__=='__main__':
 for start in [[.3,.08,.45],[.48,.06,.5],[.65,.05,.6]]:
    res=minimize(obj,start,method='Nelder-Mead')
    obj(res.x,True)
 for test in [[.54,.08,.475],[.58,.05,.475],[.45,.10,.38]]:
    obj(test,True)
