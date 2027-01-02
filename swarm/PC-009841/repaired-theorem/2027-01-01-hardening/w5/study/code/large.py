"""Larger planted completions via active-column QR and a Woodbury inverse.
All computations in double precision. No optical weighting. See README.md.
"""
import numpy as np
from numpy.linalg import norm
from functools import lru_cache
from conditional import trials,site,basis,sym
from truth import point
from optics import rp,cp,cn,realify,lifted

@lru_cache(maxsize=1)
def reference(alpha,nu,m):
    pt=point(alpha,nu)
    k=round(alpha*m)
    st=pt.field()
    w,click=trials(pt,m)
    v,c,q,t,L=[st[i] for i in ('a','c','q','t','L')]
    M,x,Bs=site(w,click,pt,v)
    B=np.sqrt(pt.d)*M-c*w
    T=w*w/(1-q)
    R=t*np.exp(-T)
    f=click/(1-R)
    D=np.empty(2*m)
    D[::2]=f-2*f*T*R/(1-R)-c
    D[1::2]=f-c
    b=np.array([B@B,B@w,w@w])/m
    u=np.linalg.solve(np.vander(L,3,increasing=True).T,b)
    assert u.min()>0
    Y=np.sqrt(m*u)*np.array([1,1j,1])
    X=basis(np.c_[L*Y,Y])
    O,R0=np.linalg.qr(np.c_[w,B])
    O*=np.sign(R0.diagonal())
    a=1/L[2]-D
    assert abs(a).min()>.001
    return pt,k,w,click,B,Y,X,O,D,1/a,L,st,M,x,Bs

def sample(params,seed):
    alpha,nu,m=params
    rng=np.random.default_rng(seed)
    pt,k,w,click,B,Y,X,O,D,ai,L,st,M,x,Bs=reference(*params)
    v,t,u=[st[i] for i in ('a','t','u')]
    C=cn(rng,(m,k-1))
    C-=O@(O.T@C)
    Q,T=np.linalg.qr(C)
    del C
    Q*=np.sign(T.diagonal().real)
    del T
    E=np.c_[O,Q[:,0]]@X.conj().T
    Q[:,0]=E[:,1]
    V=realify(np.c_[E[:,0],Q])
    del Q
    delta=np.tile(1/L[:2]-1/L[2],k)
    W=V*ai[:,None]
    core=V.T@W+np.diag(1/delta)
    gain=sym(np.linalg.inv(core))
    del core
    def H(y):
        return L[2]*y+V@(np.tile(L[:2]-L[2],k)*(V.T@y))
    def R(y):
        return ai*y-W@(gain@(W.T@y))
    r=R(rp(Bs))
    h0=1e-5
    n0=np.sqrt(pt.d)*M-w
    def count(d):
        return site(w-d*u*n0,click,pt,v*np.exp(d))[1]
    V0=(count(h0)-count(-h0))/(2*h0)
    xp=V0+2*t*rp(Bs)@r/m
    slope=1-xp*(1/(1+x)-.5/(1+x/pt.alpha))/x
    single=np.empty(m)
    for j in range(0,m,500):
        sub=slice(j,min(j+500,m))
        A=W[2*sub.start:2*sub.stop]
        C=A@gain
        block=-np.einsum('ijk,ilk->ijl',A.reshape(-1,2,2*k),C.reshape(-1,2,2*k))
        block[:,0,0]+=ai[2*sub.start:2*sub.stop:2]
        block[:,1,1]+=ai[2*sub.start+1:2*sub.stop:2]
        single[sub]=np.abs(np.linalg.eigvalsh(block)).max(axis=1)
    r1=max(1,round(.01*m))
    idx=lifted(np.argsort(single)[-r1:])
    sparse=np.diag(ai[idx])-W[idx]@gain@W[idx].T
    quad=abs(ai[0]-W[0]@gain@W[0])
    del V0
    # G = J^{-1} = I + R D. Normalized power estimates from below.
    def G(y): return y+R(D*y)
    def GT(y): return y+D*R(y)
    z=rng.normal(size=2*m)
    z/=norm(z)
    for i in range(16):
        y=GT(G(z))
        z=y/norm(y)
        if i==7: prev=norm(G(z))
    low=norm(G(z))
    err=norm(G(z)-H(D*G(z))-z)
    out=dict(gram_error=max(norm(E@Y-B),norm(E@(L*Y)-w))/np.sqrt(m),
             root_error=norm(rp(w)-H(rp(B)))/np.sqrt(m),power_residual=err,
             invlower=low,relative_increment=low/prev-1,
             dark_quad=quad,dark_scaled=quad*np.sqrt(m),
             max_single=single.max(),max_scaled=single.max()*np.sqrt(m/np.log(m)),
             large_selected=abs(np.linalg.eigvalsh(sparse)).max(),
             resp_norm=norm(r)/np.sqrt(m),target_xp=st['xp'],xp=xp,
             slope=slope,target_slope=st['slope'],slope_bad=1.*(slope<=0),
             err_slope=abs(slope-st['slope']),err_scaled=abs(slope-st['slope'])*np.sqrt(m))
    if m<=400 and seed[-1]<10:
        H0=np.diag(np.full(2*m,L[2]))+(V*np.tile(L[:2]-L[2],k))@V.T
        J0=np.eye(2*m)-H0*D
        R0=np.linalg.solve(J0,H0)
        blocks=R0.reshape(m,2,m,2)[np.arange(m),:,np.arange(m),:]
        check=abs(np.linalg.eigvalsh(blocks)).max(axis=1)
        exact=1/np.linalg.svd(J0,compute_uv=False)[-1]
        out.update(exact_check=norm(R0@rp(Bs)-r)/norm(r),block_check=max(abs(single-check)),
                   lower_ratio=low/exact)
    return out

def design():
    for a,nu in ((.1,1.),(.1,4.),(.2,2.),(.5,1.)):
        for m,n in ((400,1024),(800,800),(1600,576),(3200,384),(6400,240)):
            if a>=.2 and m>3200: continue
            yield (n if a<.5 else n//2),(a,nu,m)
