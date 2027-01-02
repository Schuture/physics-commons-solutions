"""F9 reference completions and F14 along planted regular roots.
These are NOT optical-law samples. First two real active directions orthogonal.
"""
import numpy as np
from numpy.linalg import norm, inv, eigvalsh
from scipy.linalg import solve
from functools import lru_cache
from theory import Point,solve as root
from optics import cp,rp,haar,realify,lifted
from truth import point,norm2

def sym(A): return (A+A.T)*.5

def ratio(X): return np.max(abs(eigvalsh(sym(X))))

def basis(X):
    Q,R=np.linalg.qr(X,mode='complete')
    Q[:,:X.shape[1]]*=np.sign(np.diag(R).real)
    return Q

def trials(pt,m):
    q,z=pt.fixed()
    gamma=1-q
    h=round(pt.p*m)
    nd=m-h
    # Conditional midpoints of |w|^2/q. Fix the first dark entry at zero.
    X=-gamma*np.log1p(-(np.arange(nd)+.5)/nd)
    X[0]=0.
    def tail(x): return (np.exp(-x)-pt.d*np.exp(-x/gamma))/pt.p
    vals=[root(lambda x:tail(x)-p,0,100) for p in (np.arange(h)+.5)/h]
    w=np.sqrt(q*np.r_[X,vals])
    return w,np.arange(m)>=nd

def site(w,click,pt,v):
    # A can be complex. Return unscaled M, normalized count and response.
    A=w/np.sqrt(pt.d)
    T=(1-v)*abs(A)**2
    R=(1-v)*np.exp(-T)
    f=click/(1-R)
    u=v/(1-v)
    n=u*(f-f*T*R/(1-R))
    Bstar=-u*f*R/(1-R)*(2-T*(1+R)/(1-R))*A
    return A*f,n.mean(),Bstar

@lru_cache(None)
def record(alpha,nu,m):
    pt=point(alpha,nu)
    st=pt.field()
    k=int(round(alpha*m))
    a,q,z,c,L,t=[st[i] for i in ('a','q','z','c','L','t')]
    w,click=trials(pt,m)
    M,x,Bstar=site(w,click,pt,a)
    B=np.sqrt(pt.d)*M-c*w
    T=w*w/(1-q)
    R=t*np.exp(-T)
    f=click/(1-R)
    D=np.empty(2*m)
    D[::2]=f-2*f*T*R/(1-R)-c
    D[1::2]=f-c
    b=np.array([B@B,B@w,w@w])/m
    u=np.linalg.solve(np.vander(L,3,increasing=True).T,b)
    assert min(u)>0,(u,alpha,nu,m)
    Y=np.zeros(m,complex)
    Y[0],Y[1],Y[k]=np.sqrt(m*u)*np.array([1,1j,1])
    LY=Y.copy()
    LY[[0,1,k]]*=L
    X=basis(np.stack([LY,Y],axis=1))
    O=basis(np.stack([w,B],axis=1)).astype(complex)
    Ls=np.r_[np.tile(L[:2],k),np.full(2*(m-k),L[2])]
    return pt,k,w,click,B,Y,LY,X,O,D,Ls

def mismatch(x,pt,v):
    return np.log(v)-np.log(pt.lam)-.5*np.log1p(pt.alpha/x)+np.log1p(1/x)

def newton(KM,w0,click,pt,v):
    m=len(w0)
    w=w0.copy().astype(complex)
    for n in range(12):
        M,x,_=site(w,click,pt,v)
        T=(1-v)*abs(w)**2/pt.d
        R=(1-v)*np.exp(-T)
        F=(1-v)*rp(w)/np.sqrt(pt.d)+v*rp(M)-KM@rp(M)
        if norm(F)/np.sqrt(m)<1.e-12: return w,x
        f=click/(1-R)
        vec=rp(w).reshape(m,2)
        E=2*(1-v)/pt.d*(f*R/(1-R))[:,None,None]*vec[:,:,None]*vec[:,None,:]
        D=f[:,None,None]*np.eye(2)-E
        Jac=((v*np.eye(2*m)-KM).reshape(2*m,m,2,1)*D[None,:,:,:]).sum(axis=2).reshape(2*m,2*m)
        Jac.flat[::2*m+1]+=1-v
        step=np.linalg.solve(Jac,F)
        w-=np.sqrt(pt.d)*cp(step)
    raise ValueError('local Newton missed')

def sample(params,seed):
    alpha,nu,m=params
    rng=np.random.default_rng(seed)
    pt,k,w,click,B,Y,LY,X,O,D,Ls=record(alpha,nu,m)
    V=haar(rng,m-2)
    U=O[:,:2]@X[:,:2].conj().T+(O[:,2:]@V)@X[:,2:].conj().T
    st=pt.field()
    a,c,q,z,t,u=[st[i] for i in ('a','c','q','z','t','u')]
    Ur=realify(U)
    H=(Ur*Ls)@Ur.T
    J=np.eye(2*m)-H*D
    G=inv(J)
    R=sym(G@H)
    M,x,Bs=site(w,click,pt,a)
    response=R@rp(Bs)
    Wprime=np.sqrt(pt.d)*(cp(response)-u*(M-w/np.sqrt(pt.d)))
    h0=1e-5
    count=lambda zeta,sigma:site(zeta,click,pt,a*np.exp(sigma))[1]
    n0=np.sqrt(pt.d)*M-w
    V0=(count(w-h0*u*n0,h0)-count(w+h0*u*n0,-h0))/(2*h0)
    xp=V0+2*t*rp(Bs)@response/m
    slope=1-xp*(1/(1+x)-.5/(1+x/pt.alpha))/x
    out=dict(root_error=norm(rp(w)-H@rp(B))/np.sqrt(m),
             gram_error=max(norm(U@Y-B),norm(U@LY-w))/np.sqrt(m),
             x=x,target_x=st['x'],target_chi=st['chi'],finite_chi=np.mean(D**2)*np.mean(Ls**2),
             trD=np.mean(D),det_radial=st['radial'],det_phase=st['phase'],
             xp=xp,target_xp=st['xp'],slope=slope,target_slope=st['slope'],
             slope_bad=float(slope<=0),mis=mismatch(x,pt,a),wmass=np.max(abs(Wprime)**2)/norm(Wprime)**2,
             invnorm=norm(G,2),logdet=np.linalg.slogdet(J)[1]/(2*m),resp_norm=norm(response)/np.sqrt(m))
    # All singletons. For subsets of size r report a deterministic test and
    # a test chosen after the draw from largest diagonal blocks.
    bl=R.reshape(m,2,m,2)[np.arange(m),:,np.arange(m),:]
    blocks=np.max(abs(eigvalsh(bl)),axis=1)
    r=max(1,round(.01*m))
    ids=lifted(np.argsort(blocks)[-r:])
    out.update(dark_quad=abs(R[0,0]),dark_single=blocks[0],max_single=blocks.max(),
               max_fixed=ratio(R[:2*r,:2*r]),large_selected=ratio(R[np.ix_(ids,ids)]),
               dark_scaled=np.sqrt(m)*abs(R[0,0]),max_scaled=blocks.max()*np.sqrt(m/np.log(m)))
    # Real matched block and the Schur correction, including the extra image.
    E=U[:,[0,1,k]].copy()
    E[:,1]*=1j
    radial=realify(E)[:,::2]
    phase=realify(E)[:,1::2]
    P=realify(E)
    h=P.T@H@P
    DP=D[:,None]*P
    d=P.T@DP
    # Compute Q0 R_* Q0 on DP and on Bstar by constrained elimination
    # (R^{-1} is the symmetric saddle form H^{-1}-D).
    rp0=R@P
    S=P.T@rp0
    rhs=np.c_[DP,rp(Bs)/np.sqrt(m)]
    T=R@rhs-rp0@np.linalg.solve(S,rp0.T@rhs)
    e3=E@np.cross((E.conj().T@w).real,(E.conj().T@B).real)
    e3/=norm(e3)
    ec=ratio(rhs.T@T)
    out.update(comp_gram=ec,comp_rhs=abs(rhs[:,-1]@T[:,-1]),correction=norm(h@(DP.T@T[:,:6])),
               radial=np.linalg.det((np.eye(6)-h@d)[::2,::2]),
               phase=np.linalg.det((np.eye(6)-h@d)[1::2,1::2]),
               third_norm=m*(abs(e3)**4).sum(),
               third_form=abs((rp(e3)*D)@rp(e3)),third_dark=norm(e3[~click])**2,
               phase_radial=norm(phase.T@(D[:,None]*radial)))
    # Ellipsoid test and a local perturbation with a few flipped bits.
    eps=.002
    Z=rng.normal(size=(2*m,8))
    Z*=eps*np.sqrt(m)/norm(Z,axis=0)
    Sg,Yg=np.linalg.eigh(G.T@G)
    A=G@((Yg*np.minimum(1.,20/np.sqrt(np.maximum(1e-30,Sg))))@Yg.T)
    angles=A@Z
    errs=[]
    for j in range(Z.shape[1]):
        wj=w+cp(angles[:,j])
        bj=np.sqrt(pt.d)*site(wj,click,pt,a)[0]-c*wj
        errs.append(norm(rp(wj)-H@rp(bj)-J@angles[:,j])/np.sqrt(m))
    d0=np.zeros(2*m)
    d0[ids]=(-c-D[ids])  # set these sites dark
    out.update(rem=np.mean(errs)/eps**2,pert_norm=norm(inv(J-H*d0),2))
    # Difference quotient on actual local roots on a deterministic subsample.
    if seed[-1]<25 or seed[-1]%10==0:
        h0=max(1.e-9,h0*min(1.,(40/out['invnorm'])**1.5))
        KM=pt.lam*(Ur[:,:2*k]*np.tile([1.,-1.],k))@Ur[:,:2*k].T
        try:
            wp,xp1=newton(KM,w,click,pt,a*np.exp(h0))
            wm,xm1=newton(KM,w,click,pt,a*np.exp(-h0))
            out.update(solve_fail=0.,deriv_err=abs((xp1-xm1)/(2*h0)-xp),
                       field_err=norm((wp-wm)/(2*h0)-Wprime)/np.sqrt(m))
            if out['invnorm']<=50:
                out.update(stable_d_err=out['deriv_err'],stable_w_err=out['field_err'])
            if slope>.04 and out['invnorm']<=50:
                # Numerically locate nearby local zero, then round to m^{-2} in v.
                val=a
                try:
                    from scipy.optimize import brentq
                    def mis(y):
                        return mismatch(newton(KM,w,click,pt,y)[1],pt,y)
                    val=brentq(mis,a*.95,a*1.05,xtol=1.e-13)
                    y=np.round(val*m*m)/(m*m)
                    dev=abs(mis(y))
                    out.update(grid_found=1.,grid_dev=dev,grid_scale=m*m*dev)
                except ValueError:
                    out.update(grid_found=0.)
        except ValueError: out['solve_fail']=1.
    if alpha==.1 and nu==1.:
        # Rotate the fixed dark vector in the full invariant dark space.
        nd=(~click).sum()
        Q=basis(w[:nd,None])[:,1:]
        A=np.kron(Q,np.eye(2))
        vals=eigvalsh(A.T@R[:2*nd,:2*nd]@A)
        out.update(dark_sub_dim=len(vals),dark_specmax=np.max(abs(vals)),
                   dark_specfrac=np.mean(abs(vals)>=st['lmin']),
                   dark_rms_analytic=np.sqrt((vals.sum()**2+2*vals@vals)/(len(vals)*(len(vals)+2))))
        g=rng.normal(size=(600,len(vals)))**2
        meas=abs(g@vals/g.sum(axis=1))
        for eps in (.01,.025,.05,.1):
            out[f'dark_tail_{eps}']=np.mean(meas>eps)
    return out

def design():
    for a,nu in ((.1,1.),(.2,2.),(.5,1.),(.1,4.)):
        for m,n in ((50,320),(100,240),(200,160),(400,96)):
            yield n,(a,nu,m)
if __name__=='__main__':
    for j,(n,p) in enumerate(design()):
        try:
            d=sample(p,[44222,j,0])
            print(p,{k:float(f'{d[k]:.4g}') for k in ['gram_error','invnorm','max_single','radial','phase','xp','slope','target_slope','deriv_err','field_err']})
        except AssertionError as e: print(e)
