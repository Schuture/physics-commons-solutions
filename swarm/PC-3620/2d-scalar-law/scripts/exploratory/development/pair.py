"""Test for the central-pair projection argument. Uncontrolled fixed meshes."""
import numpy as np
import scipy.sparse as sp
from math import pi
from scipy.sparse.linalg import eigsh

def centers(x, L, drop=(0,1), include0=True):
    I=[];J=[]
    K=int(3+2*L)
    for i in range(-int(np.sqrt(L))-4,int(np.sqrt(L))+5):
        if i==0 and not include0:continue
        j=np.arange(abs(i)+1,K+1,2)
        j=np.r_[j,-j]
        if i==drop[0]:j=j[j!=drop[1]]
        I.extend([i]*len(j));J.extend(j.tolist())
    i,j=np.array(I),np.array(J)
    w=2/np.pi/abs(i-j)
    u=2*((i-x)*(j-x)-x*(x-1))
    keep=abs(u)<=2*L+.5
    return u[keep],w[keep]
def pairmat(x, L, h, sgn=1, include0=True):
    u,w=centers(x,L,include0=include0)
    stop=round(L/h); d=np.arange(-stop,stop+1)*h
    c,inv=np.unique(np.rint(u*sgn/h).astype(int),return_inverse=True)
    v=np.bincount(inv,weights=w)
    ii=np.where(abs(c)<=2*stop)[0]
    M=sp.diags(v[ii],-c[ii],shape=(len(d),len(d)),format='csc')[:,::-1].tocsr()
    return d,M
def eig(d,M,x,s,A=.30,k=.259,gscale=1.,cut=np.inf,it=30,eps=0.):
    g=2*A/pi
    T=s*(k+x*x-x)
    t=d
    a=np.sqrt(.5*(1+t/np.sqrt(t*t+(g*gscale)**2)))
    if cut<np.inf:a[abs(t)>cut]=(t[abs(t)>cut]>0)+0.
    lam=T+2*g*a*a[::-1]+t*(a**2-a[::-1]**2)-eps
    if min(lam)<=0:return np.nan,d[0],np.nan
    b=a/np.sqrt(lam)
    f=np.exp(-abs(t)/5)
    for _ in range(it):
        h=b*(M@(b*f))
        h+=h[::-1].copy()
        f=f+h/np.linalg.norm(h)
        f/=np.linalg.norm(f)
    h=b*(M@(b*f))
    h+=h[::-1].copy()
    return A*h@f,d[np.argmax(f)],max(A*h/(f+1e-10))

def probe():
    for A,k in [(.3,.259),(.28,.235),(.32,.24)]:
        for s in (1,-1):
            for x in [.5,.48,.45,.4,.35,.3,.25,.2,.15,.12,.1,.06]:
                d,M=pairmat(x,80,.025,s)
                vals=[];t0=None
                for scale,cut in [(1,np.inf),(1,.5),(1,.25),(.7,.2),(.7,.125),(.7,.1)]:
                    e,t,u=eig(d,M,x,s,A,k,gscale=scale,cut=cut)
                    vals.append(round(float(e),3));t0=t if t0 is None else t0
                print(A,k,s,x,vals,round(float(t0),3),flush=True)
if __name__=='__main__':probe()
