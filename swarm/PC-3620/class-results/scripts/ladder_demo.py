"""Pilot periodic finite-gap ladder. Numerical only. Hill plane waves check the bands."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import eigvalsh
from numpy.polynomial.chebyshev import chebvander

def grid(M,alpha=.06):
    g=1/(M-1.5)
    return g,g*(np.arange(M)+alpha),g*(np.arange(M)+1-alpha)

def frequencies(a,b,nq=192):
    M=len(a)
    mu=(a+b)[:,None]/2+(b-a)[:,None]/2*np.cos(np.pi*(np.arange(nq)+.5)/nq)
    sc=b[-1]
    z=(2*mu/sc-1)
    # values of other roots, retaining the exact arcsine quadrature weight on this gap
    Q=(mu[:,:,None]-a)*(mu[:,:,None]-b)
    for j in range(M):Q[j,:,j]=1
    assert np.min(Q)>0
    J=(mu*np.prod(Q,axis=-1))**(-.5)*(-1.)**np.arange(M-1,-1,-1)[:,None]
    B=2*np.pi*(J[...,None]*chebvander(z,M-1)).mean(axis=1).T
    tgt=np.zeros(M)
    tgt[-1]=2*(4/sc)**(M-1)/2 if M>1 else 2
    return np.linalg.solve(B,tgt),np.linalg.cond(B)

def rhs(a,b):
    M=len(a)
    i=np.diag_indices(M)
    def fun(t,x):
        u=.5*(a+b)+.5*(b-a)*np.cos(x)
        Q=(u[:,None]-a)*(u[:,None]-b)
        d=u[:,None]-u
        Q[i]=d[i]=1.
        return 2*np.sqrt(u*np.prod(Q/(d*d),axis=1))
    return fun

def band_edges(W,L,P,K=0.,cut=2.):
    # W sampled at x=L*j/n. Floquet k=K*pi/L
    coef=np.fft.fft(W)/len(W)
    m=np.arange(-P,P+1)
    mat=coef[(m[:,None]-m[None,:])%len(coef)]
    ev=eigvalsh(mat+np.diag((np.pi/L*(2*m+K))**2),subset_by_value=[-5.,cut])
    return ev

def pilot(M,seed):
    rng=np.random.default_rng(seed)
    g,a,b=grid(M)
    nu,cond=frequencies(a,b)
    # Numerically close the Abelian frequencies by gently moving upper gap endpoints.
    # Try a sequence of periods, and accept only a small displacement.
    eps=g*.023
    jac=np.stack([(frequencies(a,b+e*eps*.01)[0]-nu)/(eps*.01) for e in np.eye(M)],axis=1)
    choices=[]
    for L in np.linspace(30,1250,20001):
        n=np.round(L*nu)
        if min(n)<1 or min(np.diff(n))<1:continue
        move=np.linalg.solve(jac,n/L-nu)
        if max(abs(move))<=eps: choices.append((L,max(abs(move))/eps))
    if not choices:
        print('no rounding found for M',M,'within scan')
        return
    L,_=choices[0]
    n=np.round(L*nu)
    sol=root(lambda x:frequencies(a,b+x)[0]-n/L,np.zeros(M),tol=1.e-10)
    b=b+sol.x
    dev=max(abs(sol.x))/g
    final,cond1=frequencies(a,b,nq=384)
    print('M=%d g=%.5g length=%.4g wavelengths=%.3g cond=%.4g max change/g=%.5g'%(M,g,L,L/(2*np.pi),cond1,dev))
    print('    windings',n.astype(int),'max frequency error',np.max(abs(final*L-n)))
    assert max(abs(final*L-n))<1.e-7 and dev<.04
    fun=rhs(a,b)
    u0=rng.uniform(0,2*np.pi,M)
    ns=2**int(np.ceil(np.log2(L*12)))
    x=np.linspace(0,L,ns+1)
    ode=solve_ivp(fun,(0,L),u0,method='DOP853',rtol=3.e-12,atol=5.e-13,t_eval=x)
    ret=ode.y[:,-1]-u0-2*np.pi*n
    W=-(b-a)@np.cos(ode.y[:,:-1])
    print('    phase return sup %.4g sup|W|=%.5g rms=%.5g'%(max(abs(ret)),abs(W).max(),np.sqrt(np.mean(W*W))))
    assert ode.success and max(abs(ret))<1.e-5
    # Extract endpoints of all genuinely open gaps using both boundary phases.
    for rad in (3.7,5.):
        P=int(np.ceil(rad*L/(2*np.pi)))
        ev=np.sort(np.r_[band_edges(W,L,P,0.,b[-1]+.2),band_edges(W,L,P,1.,b[-1]+.2)])
        pairs=np.c_[ev[2*n.astype(int)-1],ev[2*n.astype(int)]]
        err=max(abs(ev[0]),abs(pairs-np.c_[a,b]).max())
        print('    plane waves',2*P+1,'max designed edge error %.4g'%err)
    # Independently sample full Bloch phases and form all sums of numerical band intervals.
    E=np.sort(np.concatenate([band_edges(W,L,P,k,b[-1]+.04) for k in np.linspace(0,1,9)]))
    inds=np.round(E/g)
    cap=E<=1.15
    print('    sampled modes through 1.15, max distance in ladder units %.5g'%abs((E/g-inds)[cap]).max())
    lo=np.r_[ev[0],pairs[:,1]]
    hi=np.r_[pairs[:,0],2.]
    low3=lo[:,None,None]+lo[None,:,None]+lo[None,None,:]
    high3=hi[:,None,None]+hi[None,:,None]+hi[None,None,:]
    gap=np.maximum(low3-1,1-high3).min()
    print('    threefold interval-sum distance at 1: %.6g (%.6g g)'%(gap,gap/g))
    print('    contrast sufficient for this sampled profile %.5g (not a weak-contrast demonstration)'%(3*abs(W).max()))
    assert err<.002*g and gap>.19*g
if __name__=='__main__':
    for M in [3,5,8,12]:
        pilot(M,M+11)
