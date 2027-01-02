"""Repeat finite true draws per circuit, then try a local fit.
Adaptive-step Newton diagnostic (the 1/m damping test lives in photon.py)."""
import numpy as np
from optics import haar,realify,cp,rp
from truth import point,norm2,pilot,filt
from conditional import site,mismatch
from photon import photons

def equation(U,click,pt,w,v):
    c=pt.field()['c']
    lam=np.array([pt.lam,-pt.lam,0.])
    L=(lam-v)/(1-v-c*(lam-v))
    gamma=pt.d/(1-v)
    T=abs(w)**2/gamma
    R=(1-v)*np.exp(-T)
    f=click/(1-R)
    F=w-filt(U,(f-c)*w,L)
    e=np.exp(1j*np.angle(w))
    V=realify(e[:,None].conj()*U)
    s=np.tile(L[:2]-L[2],U.shape[1])
    d=np.empty(2*len(w))
    d[1::2]=f-c
    d[::2]=d[1::2]-2*T*f*R/(1-R)
    b=1-L[2]*d
    if np.min(abs(b))<1e-10: raise ValueError('small base')
    T0=np.diag(1/s)-V.T@((d/b)[:,None]*V)
    def invJ(r):
        y=rp(e.conj()*r)
        u=np.linalg.solve(T0,V.T@((d/b)*y))
        return e*cp((y+V@u)/b)
    return F,L,invJ

def solve(U,S,pt,w,v):
    for i in range(42):
        F,L,invJ=equation(U,S,pt,w,v)
        size=norm2(F)
        if size<1e-20: return w
        x=invJ(F)
        for k in range(13):
            z=w-x*(.5**k)
            f=S/(1-(1-v)*np.exp(-(1-v)*abs(z)**2/pt.d))
            if norm2(z-filt(U,(f-pt.field()['c'])*z,L))<(1-.1*.5**k)*size:
                w=z
                break
        else: raise ValueError('step cap')
    raise ValueError('max iterations')

def fit(U,S,pt,pilot0,verify=False):
    st=pt.field()
    a,u=st['a'],st['u']
    m=len(S)
    w=solve(U,S,pt,pilot0,a)
    F,L,invJ=equation(U,S,pt,w,a)
    if norm2(w)<=st['q']/10:
        return dict(solved=1,nonzero=0,nonzero_pos=0)
    M,x,Bs=site(w,S,pt,a)
    resp=invJ(filt(U,Bs,L))
    N=np.sqrt(pt.d)*M-w
    def count(h):
        return site(w-h*u*N,S,pt,a*np.exp(h))[1]
    V0=(count(1e-5)-count(-1e-5))/(2.e-5)
    xp=V0+2*(1-a)*np.vdot(Bs,resp).real/m
    slope=1-xp*(1/(1+x)-.5/(1+x/pt.alpha))/x
    mis=mismatch(x,pt,a)
    result=dict(solved=1,nonzero=1,nonzero_pos=float(slope>0),slope=slope,
                aligned=float(abs(mis)*m<1),abs_mismatch=abs(mis),count=x,
                root_energy=norm2(w),root_change=np.sqrt(norm2(w-pilot0)),
                wmass=max(abs(w)**2)/(norm2(w)*m))
    if verify:
        def rootmis(h):
            v=a*np.exp(h)
            r=solve(U,S,pt,w,v)
            return mismatch(site(r,S,pt,v)[1],pt,v)
        try:
            hh=1.e-5
            result.update(deriv_num=abs((rootmis(hh)-rootmis(-hh))/(2*hh)-slope))
        except (ValueError,np.linalg.LinAlgError): pass
    # The trial is deliberately limited to a local interval about a.
    # If the derivative is too small or the endpoint signs fail, count a miss.
    result['trial_grid']=0.
    if slope>.01 and abs(mis)<.8*slope:
        try:
            lo,hi=-.25,.25
            def fun(h):
                v=a*np.exp(h)
                r=solve(U,S,pt,w,v)
                if norm2(r-w)>st['q']: raise ValueError('abandon')
                return mismatch(site(r,S,pt,v)[1],pt,v)
            if fun(lo)<0<fun(hi):
                from scipy.optimize import brentq
                t=brentq(fun,lo,hi,xtol=1.e-11)
                y=round(a*np.exp(t)*m*m)/(m*m)
                if y>0:
                    val=fun(np.log(y/a))
                    result.update(trial_grid=float(abs(val)*m<=1),adjusted=abs(val)*m)
        except (ValueError,np.linalg.LinAlgError):
            pass
    return result

def sample(params,seed):
    a,nu,m,reps=params
    k=round(a*m)
    pt=point(a,nu)
    rng=np.random.default_rng(seed)
    U=haar(rng,m,k)
    ans=[]
    f=.9
    edge,top=pt.edge(f)[1:3]
    for j in range(reps):
        n=2*rng.negative_binomial(k/2,1/(1+nu))
        cnt,e=photons(rng,U,n)
        if cnt is None: continue
        S=cnt>0
        w,r=pilot(U,S,pt,f)
        alert=r['second']>edge+.5*(top-edge) or r['top']<edge+.5*(top-edge)
        d=dict(photons=n,clicks=S.sum(),prefix_top=r['top'],prefix_second=r['second'],
               alert=alert,q5=r['energy5'],target5=r['q5'],
               residual=r['full_res5'],large_res=float(r['full_res5']>.25),
               maxnorm=m*r['pilot_vmass'],qrad=r['G5'])
        try: d.update(fit(U,S,pt,w,j<2))
        except (ValueError,np.linalg.LinAlgError): d.update(solved=0.,nonzero=0.,nonzero_pos=0.)
        ans.append(d)
    if not ans: return dict(abort='all excluded')
    out=dict(exclusions=reps-len(ans),reps=reps,edge=edge,top=top,goal=pt.field()['slope'])
    for name in ("photons","clicks","prefix_top","prefix_second","alert","q5","target5","residual","large_res","maxnorm","qrad","solved","nonzero","nonzero_pos"):
        if all(name in r for r in ans): out[name]=np.mean([r[name] for r in ans])
    n=sum(r['nonzero'] for r in ans)
    def count(nm): return sum(r.get(nm,0.) for r in ans)
    out.update(nz_n=n,grid_n=count('trial_grid'),pos_n=count('nonzero_pos'),align_n=count('aligned'))
    if n:
        for nm in ('aligned','abs_mismatch','trial_grid','root_change','wmass','root_energy','count'):
            out[nm]=count(nm)/n
        out['median_slope']=np.median([r['slope'] for r in ans if r['nonzero']])
    errs=[r['deriv_num'] for r in ans if 'deriv_num' in r]
    if errs: out['deriv_median']=np.median(errs)
    return out

def design():
    for nu in (4.,10.):
        for m in (100,200,300,400):
            yield 128,(.01,nu,m,32)
