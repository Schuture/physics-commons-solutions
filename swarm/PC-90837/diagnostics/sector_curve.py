"""Check strict magnetization curvature and the differential identity in XLV."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from winding_checks import states
from math import comb

def sector(b,n,J,j):
 r=states(b,n,j)
 w=(b+1)**np.arange(n-1,-1,-1)
 ix=r@w
 z=b/2-r
 H=np.diag((z*np.roll(z,-1,axis=1))@J)
 for a in range(n):
    d=(a+1)%n
    k=np.where((r[:,a]>0)&(r[:,d]<b))[0]
    x=r[k,a]*1.;y=r[k,d]*1.
    u=np.searchsorted(ix,ix[k]-w[a]+w[d])
    H[k,u]=H[u,k]=-.5*J[a]*np.sqrt(x*(b+1-x)*(y+1)*(b-y))
 E,U=eigh(H)
 v=U[:,0]*np.sign(U[0,0])
 assert v.min()>0
 bit=states(1,n*b,j)
 R=bit.reshape((-1,n,b)).sum(2)
 labels=np.searchsorted(ix,R@w)
 c=v[labels]/np.sqrt(np.prod(np.array([comb(b,i) for i in range(b+1)])[R],axis=1))
 a=np.arange(n*b)//b
 flip=np.where(a%2,1-bit,bit)
 c*=(-1.)**flip[:,np.array(a%2==1)].sum(1)
 assert abs(np.linalg.norm(c)-1)<1.e-10
 def evaluate(t,hess=False):
    v=np.where(flip,np.sin(t),np.cos(t))
    y=c*np.prod(v,axis=1)
    g=np.where(flip,np.cos(t),-np.sin(t))/v
    f=y.sum()
    b1=y@g/f
    if not hess:return f,b1
    b2=(g.T*y)@g/f
    np.fill_diagonal(b2,-1.)
    return f,b1,b2-np.outer(b1,b1)
 return E[0],evaluate
def trial(b,n,J,rng):
 M=b*n
 fs=[sector(b,n,J,j) for j in range(M//2,M+1)]
 en=np.array([z[0] for z in fs])
 dd=np.diff(en,2)
 assert min(dd)>1.e-10
 print("b,n,J",b,n,np.round(J,4),"second differences",np.round(dd,8))
 a=np.arange(M)//b
 ia,ib=np.where((a[None,:]-a[:,None])%n==1)
 w=J[a[ia]]
 def run(f,t):
    h=[F(t,True) for _,F in f]
    u,l,r=map(np.array,zip(*h))
    q=u[2]*u[0]/u[1]**2
    dp=l[2]-l[1]
    dm=l[0]-l[1]
    g=dp+dm
    H=r[0]+r[2]-2*r[1]
    x=t[ia]+t[ib]
    c=np.cos(x);s=np.sin(x)
    L=H+np.outer(l[1],g)+np.outer(g,l[1])+np.outer(dp,dp)+np.outer(dm,dm)
    val=w@(c**2*L[ia,ib]+c*s*(g[ia]+g[ib]))/2
    err=abs(val-(f[2][0]+f[0][0]-2*f[1][0]))
    assert err<2.e-7
    if q<=0:return
    assert min(dp)*max(dp)>0 and min(-dp*dm)>0
    a1=np.sqrt(dp[ib]/dp[ia]);a2=1/a1
    hdir=a1**2*H[ia,ia]+a2**2*H[ib,ib]-2*H[ia,ib]
    check=-hdir/2-((a1*dm[ia]-a2*dm[ib])**2)/2-(a1**2*l[1,ia]*g[ia]+a2**2*l[1,ib]*g[ib])+l[1,ia]*g[ib]+l[1,ib]*g[ia]
    assert abs(check-L[ia,ib]).max()<2.e-7
    return q,abs(g).max(),np.max(np.linalg.eigvalsh(H)),err
 for j in range(M//2-1):
    f=fs[j:j+3]
    t=np.where(a%2,-np.pi/4,np.pi/4)
    def fun(z):
      h=[F(z) for _,F in f]
      u,l=map(np.array,zip(*h))
      q=u[0]*u[2]/u[1]**2
      return -q,-q*(l[0]+l[2]-2*l[1])
    for l in range(12):
      p=t+rng.normal(size=M)*.18
      run(f,p)
    m=minimize(fun,t,jac=True,method="BFGS",options={'gtol':1.e-9})
    def normal(z):
       x=np.where(a%2,-np.tan(z),-1./np.tan(z))
       y=np.sort(x)
       l=M//2+j+1
       o=np.argmin(y[l:]-y[:-l])
       v=(x-y[o])/(y[o+l]-y[o])-.45123
       return np.where(a%2,-np.arctan(v),np.arctan2(-1,v))
    r=normal(m.x)
    if abs(m.fun-fun(r)[0])>1.e-5:
        print("rescaling",m.fun,fun(r)[0])
    assert abs(m.fun-fun(r)[0])<1.e-5
    k=minimize(fun,r,jac=True,method="BFGS",options={'gtol':1.e-9})
    p=normal(k.x)
    for unused in range(4):
        H=[F(p,True) for _,F in f]
        u,l,R=map(np.array,zip(*H))
        g=l[2]+l[0]-2*l[1]
        r=R[2]+R[0]-2*R[1]
        p-=np.linalg.pinv(r,rcond=1.e-6)@g
    data=run(f,p)
    print("  j",M//2+j+1,"Q, gradient norm, max Hessian eigenvalue, equation error",np.round(data,10))
    assert data[1]<1.e-6 and data[2]<1.e-5
if __name__=="__main__":
 rng=np.random.default_rng(925)
 for b,n in [(1,4),(1,6),(1,8),(2,4),(2,6),(3,4)]:
    trial(b,n,np.ones(n),rng)
    trial(b,n,np.exp(rng.uniform(-1.,1.,n)),rng)
