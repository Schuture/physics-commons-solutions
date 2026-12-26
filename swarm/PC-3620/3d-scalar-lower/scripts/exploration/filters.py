"""LP test for squared norm spectral weights of a real bounded function."""
import numpy as np,scipy.optimize as so
from scipy.sparse import csr_matrix,hstack,vstack,eye,coo_matrix
from math import pi

def avg(t):
    return 2*np.sinc(t/pi)-np.sinc(t/2/pi)**2

def solve(m,t,res=512):
    n=2**m
    z=np.arange(n*2)
    a=z//2;b=z%n
    C0=np.column_stack((np.ones(n*2),np.array([1-2*((z&1)^((z>>k)&1)) for k in range(1,m+1)]).T))
    C1=coo_matrix((np.r_[np.ones(2*n),-np.ones(2*n)],(np.r_[z,z],np.r_[a,b])),shape=(2*n,n)).tocsr()
    f=np.arange(m+1)
    W=-np.cos(np.linspace(0,pi,res+1)[:,None]*f)
    costs=np.r_[-avg(t*f),np.zeros(n)]
    lp=so.linprog(costs,vstack((hstack((csr_matrix(C0),C1)),hstack((csr_matrix(W),csr_matrix((res+1,n)))))),np.r_[np.ones(n*2),np.zeros(res+1)],bounds=[(0,None)]+[(None,None)]*(n+m),method='highs',options={'threads':1})
    y=lp.x[:m+1]
    u=np.arange(5001)/5000
    g=lambda x:np.cos(t*np.sqrt(x[:,None])*f)@y
    q=g(u)
    h=np.mean(2*q*q[::-1]/(q+q[::-1]))
    return -lp.fun,h,y

if __name__=='__main__':
    for m in [3,4,5,6,7,8,9]:
        A=[]
        for t in np.linspace(.37,1.2,25):
            s,h,y=solve(m,t)
            A.append((h,s,t,y))
        print(m,*max(A,key=lambda a:a[0]),flush=True)
