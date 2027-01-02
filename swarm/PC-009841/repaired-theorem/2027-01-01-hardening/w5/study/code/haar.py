"""Unconditional Haar and positive-channel tests (F2, F3 and F7).
This group does not condition on threshold masks sampled by the device."""
from functools import lru_cache
import numpy as np
from numpy.linalg import norm,eigvalsh,svd,inv,slogdet
from optics import cn,haar,realify,rp,cp
from truth import point,norm2
from scipy.special import ndtr

def normmax(T):
    return np.max(abs(eigvalsh((T+T.T)*.5)))

def pair_lists(m,rank):
    i=np.arange(m)
    L=np.stack([np.cos(3*i/m),-1.25*np.ones(m)],axis=1).ravel()
    D=np.stack([np.sin(7*i/m)+1.,1.-2*i/m],axis=1).ravel()
    L,D=np.diag(L-L.mean()),np.diag(D-D.mean())
    N=2*m
    if rank:
        # Real rank-one spikes; center *after* adding them.
        u=np.cos(np.arange(N)*.51)
        w=np.sin(np.arange(N)*.31+.6)
        L+=2.1*np.outer(u,u)/(u@u)
        D-=1.8*np.outer(w,w)/(w@w)
        L.flat[::N+1]-=np.trace(L)/N
        D.flat[::N+1]-=np.trace(D)/N
    D*=np.sqrt(.58)*N/(norm(L,'fro')*norm(D,'fro'))
    return L,D

def inverse(U,rank,rng,extra):
    m=len(U)
    N=2*m
    V=realify(U)
    L,D=pair_lists(m,rank)
    H=(V@L)@V.T
    A=H@D
    J=np.eye(N)-A
    Gi=inv(J)
    T=Gi@H
    B=np.diag(T)
    block=T.reshape(m,2,m,2)[np.arange(m),:,np.arange(m),:]
    sm=np.max(abs(eigvalsh(block)),axis=1)
    # Adaptive diagonal D, centered, aligned with the diagonal fluctuation of H.
    DD=np.sign(np.diag(H))
    DD-=DD.mean()
    DD*=np.sqrt(.58*N)/norm(L,'fro')
    Jad=np.eye(N)-H*DD
    adap=svd(Jad,compute_uv=False)
    s=svd(J,compute_uv=False)
    e=max(1,round(.01*m))
    affine=np.trace(A)/N
    A2=A@A
    tr3=np.sum(A2*A.T)/N
    odd=A[0]@H[:,0]
    out=dict(inv=1/s[-1],inverse_over20=float(s[-1]<.05),first=sm[0],max_single=sm.max(),
             first_scale=np.sqrt(m)*sm[0],max_scale=np.sqrt(m/np.log(m))*sm.max(),
             fixed_fraction=normmax(T[:2*e,:2*e]),
             clipped=np.log(np.maximum(.02,s)).mean(),logdet=np.log(s).mean(),
             clip_adaptive=np.log(np.maximum(.02,adap)).mean(),
             adaptive_scale=np.sqrt(m)*np.log(np.maximum(.02,adap)).mean(),
             trace=affine,trace_scale=m*affine,tr3_scale=m*tr3,
             HDH_00=odd,odd_scale=odd*np.sqrt(m),
             inv_err=norm(J@T-H,'fro')/np.sqrt(N),
             alpha_tail=float(sm[0]>.25))
    if extra:
        # A small complex disk mesh is a diagnostic only.
        B1=1.08
        out.update(rhoHD=np.max(abs(np.linalg.eigvals(A))),
                   invmesh=max(norm(inv(np.eye(N)-B1*z*A),2) for z in [1.,-1.,1j]),
                   p6=norm(A2@A2@A2,2),p12=norm(np.linalg.matrix_power(A2,6),2))
    return out

def semicdf(x):
    x=np.clip(x/2,-1,1)
    return .5+(np.arcsin(x)+x*np.sqrt(1-x*x))/np.pi

def couple(U,rng):
    m=len(U)
    X=rng.normal(size=(m,m))
    y=eigvalsh((X+X.T)/np.sqrt(2*m))
    g=np.arange(1,m+1)/m
    z=np.linalg.eigvals(U.T@U)
    a=np.sort(np.mod(np.angle(z)/(2*np.pi),1))
    return dict(phase_quantile=np.max(abs(a-g)),phase_coupling=np.max(abs(np.exp(1j*np.pi*a)-np.exp(1j*np.pi*semicdf(y)))),
                GOE_quantile=np.max(abs(semicdf(y)-g)),phase_trace=abs(z.sum()/m),phase_trace2=abs((z*z).sum()/m))

def initial(U,pt,rng):
    m=len(U)
    k=round(pt.alpha*m)
    C=np.r_[np.tile(pt.C[:2],k),np.full(2*(m-k),pt.C[2])]
    V=realify(U)
    F=V[:m]    # m/2 complex heterodyne sites
    Sigma=(F*C)@F.T
    s=eigvalsh(Sigma)
    # One sample of the log density ratio at the Gaussian law.
    L=-np.log(s).sum()/2
    ex=(rng.normal(size=m)**2*(s-1)).sum()/2
    Q=(V[:8]*C)@V[:8].T-np.eye(8)
    E=normmax(Q)
    v=U[0,:k]
    mass=norm(v)**2
    return dict(Z=L/m,logdet_base=L,K=pt.info(0.,.5),Lsample=(L+ex)/m,
                Zsample_center=ex/np.sqrt(m),trace_error=np.trace(Sigma)-m,
                covariance_error=E,covariance_scale=np.sqrt(m)*E,
                covmax=s[-1],covmin=s[0],mass=mass,
                mass_scale=np.sqrt(m)*(mass-pt.alpha),atom=Q[0,0]*np.sqrt(m),
                atom4=m*m*Q[0,0]**4,cov4=m*m*E**4)

def positive(U,pt,rng):
    # Two genuinely interlaced branches use A1, sharing the same data
    # but different prefixes. A cubic query uses A2 on all sites.
    m=len(U)
    k=round(pt.alpha*m)
    het=.2
    j=round(het*m)
    S=.45*pt.p
    sigma=.18
    F=np.array([[1,-1,0],[.7,-.4,.01],[-.55,.3,.1],[.2,-.45,.5]])
    F-= (F@pt.weights)[:,None]
    def filt(y,l):
        x=l[2]*y
        x[:k]=l[0]*y[:k].real+1j*l[1]*y[:k].imag
        return x
    sig=np.r_[np.tile(pt.C[:2],k),np.full(2*(m-k),pt.C[2])]
    xi=cp(rng.normal(size=2*m)*np.sqrt(sig/2))
    Z=U@xi
    marker=pt.d/(1-S)*np.exp(-S*abs(Z)**2/(1-S))
    dark=rng.uniform(size=m)<marker
    Y,X,A,B=[],[],[],[]
    ell,coef=[],[]
    # Limiting scalar moments of linear queries.
    z1=het
    a1=z1*(pt.weights@(pt.C*F[0]))
    var1=(het-het**2+sigma**2)*(pt.weights@F[0]**2)+het**2*(pt.weights@(pt.C*F[0]**2))+sigma**2
    ell.append(z1); coef.append(a1)
    base=np.zeros(m,complex); base[-j:]=Z[-j:]
    for i in range(4):
        if i==0:
            b=base
        elif i<=2:
            f=.3 if i==1 else .6
            r=round(m*f)
            gain=1.6 if i==1 else 1.2
            M=np.ones(m)
            M[-j:]=0
            M[:r]=gain*(~dark[:r])
            center=1-f-het+f*gain*pt.p
            b=base+(M-center)*A[0]
            # E((M-center)|Z|^2)=f gain d s
            ei=het+a1*f*gain*pt.d*S
            ell.append(ei); coef.append(ei*(pt.weights@(pt.C*F[i])))
            if i==1:
                # Compute E|B2|^2 including its independent noise.
                em2=(1-het-f)+f*gain**2*pt.p-center**2
                ew2=em2+f*pt.d*S*(gain**2-2*center*gain)
                eb2=het*(1-2*center*a1)+em2*(var1-a1**2)+ew2*a1**2+sigma**2
                var2=(eb2-ei**2)*(pt.weights@F[i]**2)+ei**2*(pt.weights@(pt.C*F[i]**2))+sigma**2
        else:
            b=(abs(A[1])**2-2*var2)*A[1]
            ell.append(0.); coef.append(0.)
        b=b+sigma*cn(rng,m)
        y=U.conj().T@b
        x=filt(y,F[i])+sigma*cn(rng,m)
        B.append(b);Y.append(y);X.append(x);A.append(U@x)
    b=np.stack(B,axis=1)-np.outer(Z,ell)
    x=np.stack(X,axis=1)-np.outer(xi,coef)
    y=np.stack(Y,axis=1)-np.outer(xi,ell)
    G=np.stack(A,axis=1)-np.outer(Z,coef)
    gram=b.conj().T@b/m
    pred=gram*((F*pt.weights)@F.T)+np.outer(ell,ell)*((F*(pt.C*pt.weights))@F.T)-np.outer(coef,coef)+sigma**2*np.eye(4)
    cross=b.conj().T@G/m
    return dict(energy1=norm2(A[0]),var1=var1,energy2=norm2(A[1]),var2=var2,
                cross=np.max(abs(cross)),cross_scaled=np.sqrt(m)*np.max(abs(cross)),
                cross_interlaced=abs(cross[2,1]),cross_cubic=abs(cross[3,1]),
                pseudo_X=np.max(abs(y.T@y/m)),pseudo_out=np.max(abs(G.T@G/m)),
                projection_err=np.max(abs(Z.conj()@b/m)),sigma_err=np.max(abs(G.conj().T@G/m-pred)),
                block_diff=np.max(abs(cross-y.conj().T@x/m)),cov_floor=eigvalsh(gram)[0],
                mark=dark.mean(),target_mark=pt.d)

def design():
    for kind in ('haar','spike','initial','mixed_initial','closed','positive'):
        for m,n in ((50,320),(100,260),(200,180),(400,128)):
            yield n,(kind,m)

def sample(params,seed):
    kind,m=params
    rng=np.random.default_rng(seed)
    U=haar(rng,m)
    if kind in ['haar','spike']: return inverse(U,kind=='spike',rng,seed[-1]<16)
    if kind=='positive': return positive(U,point(.2,2.),rng)
    pt={'initial':point(.2,2.),'mixed_initial':point(.5,2.),'closed':point(1.,1.)}[kind]
    r=initial(U,pt,rng)
    if kind=='initial': r.update(couple(U,rng))
    return r

if __name__=='__main__':
    for i,(n,p) in enumerate(design()):
        if p[1]==100: print(p,sample(p,[214,i]))
