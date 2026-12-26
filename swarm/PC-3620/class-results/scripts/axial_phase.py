"""Axial phase in the rescaled axial coordinate. All FFT coefficients
are for a single long period. Use a shorter series for small cases."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh
from scipy.optimize import brentq
def op(m):
    return norm(m,2)
class Axial:
    def __init__(self,h=.009,size=512,depth=6,eps=.003):
        self.N=depth
        self.M=size
        self.eps=eps
        self.t=np.arange(size)*2*np.pi/size
        self.h=h
        self.period=2*np.pi/h
        self.x=self.t/h
        self.k=np.rint(np.fft.fftfreq(size)*size).astype(int)
        self.q=self.k*h
        self.U=.12+.45*np.sin(self.t+.4)+.4*np.cos(2*self.t-.07)
        self.fU=np.fft.fft(self.U)/size
    def riccati(self,a,n=None):
        n=self.N if n is None else n
        a=np.asarray(a)
        parts=[a[...,None]+0*self.U]
        ratios=[]
        for j in range(1,n+1):
            rhs=self.eps*self.U-0*parts[0] if j==1 else -sum(parts[j-l]*parts[l] for l in range(1,j))
            active=abs(self.k)<=2*j
            v=np.zeros_like(parts[0],complex)
            v[...,active]=np.fft.fft(rhs,axis=-1)[...,active]/(2*a[...,None]+self.q[active])
            term=np.fft.ifft(v,axis=-1)
            ratios.append(np.max(np.max(abs(term),axis=-1)*a/np.maximum(np.max(abs(rhs),axis=-1),1.e-100)))
            parts.append(term)
        return sum(parts),max(ratios)
    def deriv(self,v):
        return np.fft.ifft(1j*self.q*np.fft.fft(v,axis=-1),axis=-1)
    def build(self,a,n=None):
        a=np.asarray(a)
        p,ratio=self.riccati(a,n)
        m=p.real
        beta=m.mean(axis=-1)
        f=np.fft.fft(m,axis=-1)
        f[...,0]=0.
        psi=np.fft.ifft(f/(1j*self.q+(self.q==0)),axis=-1).real
        amp=np.sqrt(a[...,None]/m)
        per=amp*np.exp(1j*psi)
        b=beta[...,None]
        der=b*per-1j*self.deriv(per)
        res=b*der-1j*self.deriv(der)-(a[...,None]**2+self.eps*self.U)*per
        return beta,per,der,res,ratio
def band(A,phase):
    h=A.h;cut=1.35
    kappa=phase*h
    g=np.arange(int(np.ceil((-cut-kappa)/h)),int(np.floor((cut-kappa)/h))+1)
    p=kappa+g*h
    V=A.fU[(g[:,None]-g)%A.M]
    H=np.diag(p**2)-A.eps*V
    ev,eig=eigh(H)
    idx=(abs(p)>=.21)&(abs(p)<=.92)
    beta=abs(p[idx])
    ab=beta.copy()
    for _ in range(9):
        ab+=beta-A.build(ab)[0]
    B,F,D,T,rat=A.build(ab)
    cond=p[idx]<0
    F[cond]=F[cond].conjugate()
    fe=np.fft.fft(F,axis=1)/A.M
    Z=fe[np.arange(len(B)),(g[:,None]-g[idx])%A.M]
    inter=op(H@Z-Z*ab**2)
    Gram=op(Z.conj().T@Z-np.eye(len(B)))
    close=(ev>=.255**2)&(ev<=.85**2)
    w=eig[:,close]
    err=op(Z@Z.conj().T@w-w)
    I=abs(ev-.225)<.04
    J=abs(ab**2-.225)<.05
    leak=op(eig[:,I].conj().T@Z[:,~J])
    print('phase %.3f intertwinement %.4g Gram %.4g TT* on target %.4g spectral leak %.4g'%(phase,inter,Gram,err,leak))
    assert inter<2.e-10 and leak<2.e-8 and max(Gram,err)<.02
def test():
    A=Axial(size=768)
    for depth in (1,2,4,6):
        a=np.linspace(.21,.95,110)
        p,rat=A.riccati(a,depth)
        beta,per,D,T,r=A.build(a,depth)
        res=np.max(abs(p**2-1j*A.deriv(p)-a[:,None]**2-A.eps*A.U))
        mr=np.max(abs(p.imag-(A.deriv(p.real)/(2*p.real)).real))
        print('depth',depth,'Riccati %.5g wave %.5g imag correction %.5g inverse multiplier %.3g'%(res,np.max(abs(T)),mr,rat))
        assert np.max(abs(beta-a))<.01 and rat<2 and np.max(abs(per))<1.1
    assert res<2.e-10 and np.max(abs(T))<3.e-10
    for k in (.015,.233,.497):
        band(A,k)
if __name__=='__main__':
    test()
    print('PASS')
