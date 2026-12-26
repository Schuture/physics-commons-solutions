"""Pilot for transverse-channel flattening by a fan of slow gratings.
Only a 1+1 dimensional scaled surrogate. Includes an ordinary plane wave
diagonalization and an independent split-step stroboscopic calculation.
"""
import os
for n in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[n]='1'
import numpy as np
from scipy.linalg import eigh
def phases(j,rule):
    if rule=='one':return 1.*(j==0)
    if rule=='focus':return np.ones(len(j))
    if rule=='chirp':return np.exp(1j*np.pi*j*j/37.)
    if rule=='quadratic':return np.exp(.38196601125j*np.pi*j*j)
    raise ValueError(rule)
def plane(theta,m,n,A,J,rule):
    # [(D_X+theta)^2+2D_Z + A sum cos(X+jZ+phi_j)]/2
    # quasienergy measured in longitudinal reciprocal periods
    s=np.arange(-m,m+1)
    z=np.arange(-n,n+1)
    H=np.diag((.5*(s[:,None]+theta)**2+z[None,:]).ravel()).astype(complex)
    I=np.arange(len(H)).reshape(len(s),len(z))
    j=np.arange(-J,J+1)
    coefs=A*.25*phases(j,rule)
    for dj,c in zip(j,coefs):
        if abs(dj)>=len(z):continue
        nz=z[np.abs(z+dj)<=n]+n
        i1,i2=I[1:,nz+dj],I[:-1,nz]
        H[i1,i2]=c
        H[i2,i1]=np.conj(c)
    E,U=eigh(H,driver='evd',overwrite_a=True)
    # k_X=theta, average over all Z Fourier coefficients for the central m=0
    # at representatives of quasienergies in [-.5,.5)
    mask=(E>=-.5)&(E<.5)
    return E[mask],np.sum(abs(U[I[m]][:,mask])**2,axis=0)
def floquet(theta,m,A,J,rule,N=192):
    s=np.arange(-m,m+1)
    Z=2*np.pi*(np.arange(N)+.5)/N
    j=np.arange(-J,J+1)
    w=(np.exp(1j*Z[:,None]*j)@phases(j,rule))
    # band-limited representation of a multiplicative potential
    E,B=eigh(np.diag(np.ones(len(s)-1),1)+np.diag(np.ones(len(s)-1),-1))
    f=np.exp(-.5j*np.pi/N*(s+theta)**2)
    T=np.eye(len(s),dtype=complex)
    hist=[]
    for c in w:
        hist.append(T[m].copy())
        P=B*np.exp(1j*s*np.angle(c))[:,None]
        T=f[:,None]*(P@((np.exp(-.5j*np.pi/N*A*abs(c)*E))[:,None]*(P.conj().T@(f[:,None]*T))))
    mu,U=np.linalg.eig(T)
    assert max(abs(abs(mu)-1))<1.e-10
    # Same period average of the central momentum as in the plane-wave method.
    return -np.angle(mu)/(2*np.pi),np.mean(abs(np.array(hist)@U)**2,axis=0)
def concentration(e,w):
    assert min(w)>-1.e-10
    w=w/w.sum()
    E=e%1
    moments=abs(np.exp(2j*np.pi*np.arange(1,9)[:,None]*E)@w)
    def mass(r):
        # largest fraction in any arc of length r
        ix=np.argsort(E)
        S=np.r_[E[ix],E[ix]+1]
        W=np.r_[w[ix],w[ix]]
        F=np.r_[0,np.cumsum(W)]
        return max(F[np.searchsorted(S,S[:len(E)]+r)]-F[:len(E)])
    return mass(.01),mass(.10),max(moments)
def survey(A,J,rule,method,m=5,n=18,N=192):
    out=[]
    t=np.linspace(-.5,.5,33,endpoint=False)+.5/33
    for x in t:
        if method=='plane':
            e,w=plane(x,m,n,A,J,rule)
        else:
            e,w=floquet(x,m,A,J,rule,N)
        out.append((e,w))
    e,w=[np.concatenate(v) for v in zip(*out)]
    a,b,c=concentration(e,w)
    print('%7s %9s A %4.1f J %2d m %2d n/steps %3d av.mass %.4f arc(.01) %.4f arc(.1) %.4f maxMoment1-8 %.4f'%(
        method,rule,A,J,m,n if method=='plane' else N,w.sum()/len(t),a,b,c))
if __name__=='__main__':
    for rule in ['one','focus','chirp','quadratic']:
        for A in [1.,6.]:
            J=0 if rule=='one' else 5
            survey(A,J,rule,'plane',4,12)
            survey(A,J,rule,'plane',5,18)
            survey(A,J,rule,'floquet',5,N=384)
            survey(A,J,rule,'floquet',8)
            survey(A,J,rule,'floquet',16,N=384)
    # Directly compare spectral moments at matching transverse truncations.
    for rule in ['one','focus','chirp','quadratic']:
        for A in [1.,6.]:
            def mom(e,w):return np.exp(2j*np.pi*np.arange(1,5)[:,None]*e)@w
            ep,wp=plane(.121,4,48,A,5,rule)
            ef,wf=floquet(.121,4,A,5,rule,N=3072)
            print('cross-check theta .121 rule %s A %.2g maxMomentError %.6g mass error %.4g'%(
                 rule,A,max(abs(mom(ep,wp)-mom(ef,wf))),abs(wp.sum()-1)))
    # analytic free check over one slice at generic theta
    for x in [.034,.13,.47]:
        for kind in ['plane','floquet']:
            if kind=='plane':
                e,w=plane(x,5,18,0.,5,'chirp')
            else:
                e,w=floquet(x,8,0.,5,'chirp')
            i=np.argmax(w)
            assert abs(e[i]-.5*x*x)<1.e-9 and abs(w[i]-1)<1.e-8
    print('Free checks PASS. The other rows are diagnostics, not assertions of gap absence.')
