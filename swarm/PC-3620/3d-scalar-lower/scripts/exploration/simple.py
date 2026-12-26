import numpy as np, scipy.optimize as so
from math import pi

def wcoef(m,h=None):
    if h is None:h=np.sin(pi*(np.arange(m)+.5)/m)
    h=h/sum(h)
    f=np.r_[np.correlate(h,h,'full')[m-1:],0.]
    A=f@np.arange(m+1)/f[0]
    y=f+A*(2*f-np.r_[f[1],f[:-1]]-np.r_[f[1:],0.]);y[1:]*=2
    return A,y

def LP(y):
    m=len(y)-1
    z=np.arange(m)
    Q=[]
    for k in range(m):
        for j in range(k,m):
            if j+k+2<=m:Q.append((z==k)*1+(z==j)*1-(z==k+j+1)*1)
    Q=np.asarray(Q).T
    lp=so.linprog(np.ones(Q.shape[1]),A_ub=Q,b_ub=y[1:],method='highs',options={'threads':1})
    return lp.success

def best(y):
    m=len(y)-1
    q=np.arange(m+1)
    x=np.linspace(0,1,5001)
    def f(t):
        w=np.cos(np.sqrt(x[:,None])*(t/m)*q)@y
        return np.trapezoid(2*w*w[::-1]/(w+w[::-1]),x)
    v=so.minimize_scalar(lambda t:-f(t),bounds=(2.,6.),method='bounded')
    return v.x,-v.fun,pi*pi/(36*1.9209*(-v.fun))

if __name__=='__main__':
    for m in [4,6,8,10,12,20,28,40,60,100]:
        A,y=wcoef(m)
        print(m,A,y@np.arange(m+1), LP(y),best(y), y.min(),y.max())
