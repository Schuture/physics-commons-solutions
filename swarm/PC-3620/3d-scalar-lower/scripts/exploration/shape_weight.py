import numpy as np
from math import pi
from scipy.optimize import minimize
u=(np.arange(160)+.5)/160*pi
t=(np.arange(1000)+.5)/1000
z=np.sqrt(t)
S=np.sin(u)
C=np.cos(u)
def value(q,grad=False):
    y=z[:,None]*q
    y1,y2=np.cos(y),np.sin(y)
    f=pi/2*y1@(S/len(q))
    g=pi/2*y2@(C/len(q))
    A=f*f+g*g
    if not grad:return A
    return A,((-f*z)[:,None]*S*y2+(g*z)[:,None]*C*y1)*(pi/len(q))
def ramp(A):
    def fun(q):
        y=q[0]+t*q[1]
        if min(y)<=0 or 1-3*q[0]-q[1]<=0:return 1e6
        return np.mean(A*(-np.log(np.sin(pi/2*y))))*(4/pi**2)/(1-3*q[0]-q[1])
    r=minimize(fun,[.0355,.312],method='Nelder-Mead',options={'xatol':1.e-10})
    return r.x,1/(9*r.fun)
def opt():
    q=(u/pi-.5)*4.
    for _ in range(4):
        v,b=ramp(value(q))
        print(v,b,q[::10])
        y=np.dot(np.c_[t*0+1,t],v)
        D=-np.log(np.sin(pi/2*y))
        def tar(x):
            a,g=value(x,True)
            return -D@a,-D@g
        q=minimize(tar,q,jac=True,method='L-BFGS-B').x
    print('q',q)
    print('A',value(q)[::50])
if __name__=='__main__':opt()
