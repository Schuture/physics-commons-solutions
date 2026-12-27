"""Entire high spin rectangle as a numerical Chebyshev table for the solver."""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[name]='1'
import math
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.fft import dct
import polys as P
from functools import cache

def pad(src,k):
    return np.pad(src,[0,k+1-len(src)])

@cache
def moment_polys(k):
    # m(s) = E[T_i((j-2a)/(j+1))], s=1/(j+1), T_i Chebyshev.
    r=k//2
    S=2**(2*r)*math.factorial(r)**2
    raw=np.zeros((k+1,k+1),dtype=object)
    T=raw.copy()
    T[0,0]=T[1,1]=1
    for i in range(2,k+1):
        T[i,:]=-T[i-2,:]
        T[i,1:]+=2*T[i-1,:-1]
    for h in range(r+1):
        for d,v in enumerate(P.moment(h,r)):
            for n in range(d+1):
                raw[2*h,2*h-2*d+n]+=v*(-1)**n*math.comb(d,n)*2**(r-h)
    return np.array(T@raw,dtype=np.longdouble)/np.longdouble(S)

def cosines(n):
    return np.cos(np.arange(n+1,dtype=np.longdouble)*np.arccos(np.longdouble(-1))/n)

def angular_weights(k,q):
    # polynomial interpolation on roots of T_{k+1}. Column q, row b.
    r=np.cos((np.arange(k+1,dtype=np.longdouble)+.5)*np.arccos(np.longdouble(-1))/(k+1))
    v=ch.chebvander(r,k)
    v[:,1:]*=2
    ms=np.polynomial.polynomial.polyvander(q.astype(np.longdouble),k)@moment_polys(k).T
    return r,np.asarray(v@ms.T/(k+1),dtype=np.longdouble)

def chart(k,L,p):
    # (4/d)^k B_mn over x=(j+1)/d, q=1/(j+1)
    w=cosines(k)
    q=(w+1)/(2*(L+1))
    x=(w+1)*.5
    nodes,weight=angular_weights(k,q)
    y=2*np.sqrt(np.longdouble(2))*(1+x[None,:,None]*nodes[None,None,:])
    mu=4*q[:,None,None]*x[None,:,None]
    A=[np.ones((k+1,)*3,dtype=np.longdouble)]
    mp=mu**np.arange(k+1)[:,None,None,None]
    for i in range(k):
        z=sum(mp[j]*(math.comb(2*j,j)/4**j)*A[i-j] for j in range(i+1))
        A.append((y*z-(p/2+i)*mu*A[-1])/(i+1))
    out=[]
    for m,n in P.pairs(k):
        u=np.einsum("qxa,aq->qx",A[m]*A[n][:,:,::-1],weight)
        out.append(u*mp[k-m-n,:,:,0])
    D=np.stack(out,axis=-1)
    for axis in (0,1):
        D=dct(D,type=1,axis=axis)/k
        if axis==0:D[[0,k],:]*=.5
        else:D[:,[0,k]]*=.5
    return D

@cache
def grid(deg,n):
    return np.asarray(ch.chebvander(cosines(n),deg),dtype=float)

def high_minima(C):
    # C[Q,x] for scalar functional. Find unconstrained minima and all edges.
    k=C.shape[0]-1
    nq=180
    nx=500
    V=grid(k,nq)@C@grid(k,nx).T
    clip=np.pad(V,1,constant_values=np.inf)
    mins=(V<=clip[2:,1:-1])&(V<=clip[:-2,1:-1])&(V<=clip[1:-1,2:])&(V<clip[1:-1,:-2])
    ii,jj=np.where(mins)
    ii=np.r_[ii,0,nq,0,nq]
    jj=np.r_[jj,0,0,nx,nx]
    q=cosines(nq)[ii].astype(float); x=cosines(nx)[jj].astype(float)
    u=ch.chebder(C,axis=0); v=ch.chebder(C,axis=1)
    uu=ch.chebder(u,axis=0); uv=ch.chebder(u,axis=1);vv=ch.chebder(v,axis=1)
    for _ in range(5):
        Vq=ch.chebvander(q,k);Vx=ch.chebvander(x,k)
        def ev(C):
            return ((Vq[:,:len(C)]@C)*Vx[:,:C.shape[1]]).sum(axis=1)
        a,b=ev(u),ev(v)
        A,B,D=ev(uu),ev(uv),ev(vv)
        mask=(ii>0)&(ii<nq)
        a*=mask; A=np.where(mask,A,1)
        B*=mask
        mask=(jj>0)&(jj<nx)
        b*=mask; D=np.where(mask,D,1)
        B*=mask
        det=A*D-B*B
        m=(det>1.e-60)&(A>1.e-60)
        det=np.where(m,det,1)
        dq=np.where(m,(B*b-D*a)/det,-a/np.maximum(A,1.e-60))
        dx=np.where(m,(B*a-A*b)/det,-b/np.maximum(D,1.e-60))
        q=np.clip(q+np.clip(dq,-.03,.03),-1,1)
        x=np.clip(x+np.clip(dx,-.015,.015),-1,1)
    return q,x
def extract(D,q,x):
    k=D.shape[0]-1
    Vq=ch.chebvander(q,k)
    Vx=ch.chebvander(x,k)
    return np.einsum("ab,abd->ad",Vx,(Vq@D.reshape(k+1,-1)).reshape(len(q),k+1,-1))

if __name__=='__main__':
    from solve import calc
    for k in (11,19,25,31):
        C=chart(k,36,1.028)
        rng=np.random.default_rng(56)
        err=0.
        for j in [36,42,54,102,1300]:
            d=(j+1)/rng.uniform(.015,1,size=24)
            a=extract(C,np.full(len(d),2*37/(j+1)-1),2*(j+1)/d-1)
            b=calc(j,d,1.028,k)*(4/d[:,None])**k
            err=max(err,np.max(abs((a-b)/np.max(abs(b),axis=1)[:,None])))
        print("order",k,"row relative sup error",err)

