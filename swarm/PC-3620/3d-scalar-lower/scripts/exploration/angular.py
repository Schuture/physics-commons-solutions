import numpy as np
from scipy.optimize import minimize
from math import pi

def fun(q,N=100,M=100):
    p,b=np.polynomial.legendre.leggauss(N)
    x=np.sqrt((p+1)/2)
    b=b/2
    y,a=np.polynomial.legendre.leggauss(M)
    y=y*pi/2
    a=a*pi/4
    d=q[0]*y+sum(q[j]*np.sin(2*j*y) for j in range(1,len(q)))
    Q=np.cos(x[:,None]*d)@(a*np.cos(y))
    R=np.sin(x[:,None]*d)@(a*np.sin(y))
    t=Q*Q+R*R
    return b@(2*t*t[::-1]/(t+t[::-1])),min(t),max(t)
if __name__=='__main__':
    q=np.array([4/pi])
    for dim in [1,2,3,5,8]:
        sol=minimize(lambda q:-fun(q,N=35,M=40)[0],np.r_[q,np.zeros(dim-len(q))])
        q=sol.x
        print(q,fun(q))
