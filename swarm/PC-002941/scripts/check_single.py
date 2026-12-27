"""One particle per cell, Section 4X. Tests in small periodic approximations."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from stealth import cutoff,segment,monodromy
import math
pi=np.pi
n=256
t=2*pi*np.fft.fftfreq(n)
chi=cutoff(t)
filt=[chi*(-1j*t)**(m-1)/math.factorial(m) for m in range(2,10)]
def solve(y):
    c=y
    for _ in range(15):
        v=y-np.fft.ifft(sum(g*np.fft.fft(c**m) for m,g in enumerate(filt,2))).real
        if max(abs(v-c))<2.e-17:break
        c=v
    return v
def transfer(c,E,b,v):
    U=segment(E*(1+v),b) if b else np.array([[1.,0.],[v,1.]])
    return segment(E,(1-b)/2-c)@U@segment(E,(1-b)/2+c)
def probe(b,v):
    q=t[28]
    target=np.cos(q/2)
    E=brentq(lambda E:transfer(0.,E,b,v)[0,0].real-target,.001,1.5,xtol=2.e-16)
    T=transfer(0.,E,b,v).real
    mu=np.sqrt(-T[1,0]/T[0,1])
    V=np.array([[1,1],[1j*mu,-1j*mu]])
    Vi=np.linalg.inv(V)
    A=np.array([[0.,1.],[-E,0.]])
    K=(mu+E/mu)*.5
    C=(Vi@(T@A-A@T)@V)[0,1]
    D=(Vi@T@V).diagonal()
    def amp(c):
        B=Vi@transfer(c,E,b,v)@V
        j=np.arange(n)[:,None]
        return monodromy(D[None,:,None]**(-j[:,:,None]-1)*B*(D[None,None,:]**j[:,:,None]))[0,1]
    print('b v E mu kappa q/2',b,v,E,mu,K,q/2)
    y=np.cos(t[114]*np.arange(n))
    assert abs(np.fft.fft(y)[abs(t)<1.]).max()<1.e-10
    d2=np.fft.ifft(.5j*t*chi*np.fft.fft(y*y)).real
    pred=C/D[0]*(1j*q/2-1j*K)*np.fft.fft(y*y)[28]
    print('second variation target',pred)
    for s in [.001,.00025]:
        cp,cm=solve(s*y),solve(-s*y)
        gap=abs(np.sum(np.exp(-1j*t[:,None]*(np.arange(n)+cp)),axis=1))[(abs(t)<1)&(t!=0)].max()
        err=max(abs(.5*(cp+cm)/s**2-d2))
        gain=(amp(cp)+amp(cm)-2*amp(np.zeros(n)))/(2*s*s)
        print('  scale, max gap amplitude, second displacement error, ratio',s,gap,err,gain/pred)
        assert gap<1.e-10 and err<.0001 and abs(gain/pred-1)<.0003
        # Exact normalized square primitive, uniform cut at .5
        val=np.zeros(n,complex)
        for sign,c in [(1,cp),(1,cm)]:
            val+=np.array([quad(lambda u:2*u*x*x*np.exp(-1j*q*(u*x+.5)),0,1.,complex_func=True,epsabs=1.e-16)[0] for x in c])
        ratio=np.fft.fft(val)[28]/(2*s*s*np.exp(-.5j*q)*np.fft.fft(y*y)[28])
        print("  primitive-square marked variation ratio",ratio)
        assert abs(ratio-1)<.0001
    if b:
        hi=pi**2/(1+b*v)
        edge=brentq(lambda E:transfer(0.,E,b,v)[0,0].real+1,0.,hi)
    else:edge=pi**2
    T=transfer(0.,edge,b,v).real
    print('simple edge energy, D, numerator',edge,T[0,0],(edge*T[0,1]-T[1,0])**2)
    assert abs(T[0,0]+1)<1.e-7 and abs(edge*T[0,1]-T[1,0])>1.e-5
def score():
    # Product-score cross spectrum tested by averaging an exact angular identity.
    N=128;l=np.arange(N);j=l-N//2
    y=np.fft.ifft(1-cutoff(2*pi*np.fft.fftfreq(N))).real
    y=np.roll(y,N//2)
    B=np.fft.fft(y*y)
    P=abs(B)**2
    print('min response of test packet on gap, max normalized',min(P[abs(2*pi*np.fft.fftfreq(N))<=1]),max(P))
    U=np.array([np.outer(z,z.conj()) for z in np.stack([np.ones(N),B],axis=1)])
    assert min(np.linalg.eigvalsh(U).ravel())>-1.e-12
    for k in [4,16,40]:
        r=np.sqrt(1+.5*np.cos(2*pi*k/N))
        h=np.array([1,r])
        S=U+np.outer(h,h)[None]
        assert min((S[:,1,1]-abs(S[:,1,0])**2/S[:,0,0]).real)>-1.e-10
    print("spectral inequality passed")
if __name__=="__main__":
    probe(0.,.036)
    probe(.27,1.2)
    score()
