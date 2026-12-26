"""Tests for moment, cutoff and filter inequalities for clipping finite-gap q.
Small n and shorter auxiliary lengths are used for nontrivial finite tests.
"""
import numpy as np
from frame import traj,rng
from flat_search import Orbit
from period_tuning import grid,integrate
from math import sqrt,log,pi
from scipy.integrate import trapezoid

def theta(a):
    y=np.clip(a-1.,0.,1.)
    return y*y*(3-2*y)

def tail(a,T):
    # C^2 variant of smooth clipping in the proof.
    v=abs(a)/T
    y=np.clip(v-1.,0.,1.)
    return T*np.sign(a)*(y**3-.5*y**4+np.maximum(v-2.,0.)),theta(v)

def K(x):
    return .5*np.sinc(.5*x/pi)*3*np.sinc(1.5*x/pi)/pi

def kernel():
    x=np.linspace(-50,50,100011)
    assert np.max(abs(K(x))*(1+abs(x))**2)<4
    assert trapezoid(abs(K(x)),x)<3
    large=np.linspace(-1600.,1600.,200001)
    for w in (0.,.35,.99,1.,1.3,1.95,2.,2.2):
        val=trapezoid(K(large)*np.cos(w*large),large)
        print('kernel frequency',w,'value',val)
        assert abs(val-np.clip(2-w,0,1))<.002
    x=np.linspace(-20.,20.,200001)
    f,df=tail(x,.7)
    assert np.max(abs(x-f))<2*.7
    assert np.max(abs(f)-abs(x))<=1.e-10
    assert np.max(df-theta(2*abs(x)/.7))<1.e-10
    assert np.max(abs(np.gradient(f,x)-df))<1.e-5

def filter_orbit(n=12,N=8192,P=384,T=.91,M=4.):
    # M is deliberately microscopic in this test.
    s,x,q,D,p,B,F,DF=traj(n,N,P)
    T=T/np.sqrt(n)
    y,dy=tail(q,T)
    dx=P/N
    p=2*pi*np.fft.fftfreq(N,dx)
    cutoff=np.clip(2.-M*abs(p),0.,1.)
    Ktemp=np.fft.ifft(cutoff).real
    assert np.sum(abs(Ktemp))<3
    Kq=np.fft.ifft(np.fft.fft(y)*cutoff).real
    delta=Kq-y
    assert np.max(abs(np.fft.fft(delta)[abs(p)<=1/M]))<1.e-9
    print('filter test n',n,'P',P,'T',T,'M',M,'|q|',max(abs(q)),
          '|y|',max(abs(y)),'|K*y|',max(abs(Kq)),'clipped',max(abs(q+delta)))
    print('fraction',np.mean(dy>0),'max n*abs coefficient',n*np.max(abs(np.fft.fft(delta)))/N)
    assert max(abs(delta))<=4*max(abs(q))
    for m in [M,2*M,8*M,16*M,P]:
        l=int(m/dx)
        def local(v):
            u=np.cumsum(np.r_[0.,v,v])
            return np.amax((u[l:]-u[:-l])/l)
        frac=local(theta(2*abs(q)/T))
        en=local(delta*delta)
        assert en<=16*np.max(q*q)*frac
        assert max(abs(Kq))<160*max(abs(q))*frac*(m/M)
        print('h',m,'max cutoff average',frac,'n*max energy',n*en)
    e=np.linalg.norm(D,2)*sqrt(dx)
    B=np.sqrt((dy>0).mean())
    Dk=np.fft.fft(D*dy[:,None],axis=0)/N
    assert np.max(np.linalg.norm(Dk,axis=1))<=e*B/sqrt(P)
    v=2*abs(q)/T
    dv=2/T*np.maximum(0.,6*(v-1)*(2-v))*np.sign(q)
    for l in [32,127,500,N]:
        dcut=np.linalg.norm((D[:l].T@dv[:l])/l)
        assert dcut<=4/T*e/sqrt(dx*l)
        cutoff=theta(v[:l])
        # Norm of the cutoff, with an epsilon under the norm.
        dnorm=np.linalg.norm(D[:l].T@(dv[:l]*cutoff))/(sqrt(l)*sqrt(1.e-9+cutoff@cutoff))
        assert dnorm<=4/T*e/sqrt(dx*l)
        for w in np.linspace(0.,4.,34):
            d=np.linalg.norm((D[:l]*dy[:l,None]).T@np.exp(1j*w*x[:l]))*dx
            assert d<=e*sqrt(dx*l)
    return s,x,q,delta

def moment_tests():
    n,P,N=6,144.,192
    s=traj(n,32,P)[0]
    O=Orbit(s,28)
    A=rng.random((320,n))*2*pi
    x=np.arange(N)*P/N
    q,D,_=O.batched((A[:,None,:]+(x[:,None]*s.omega)%(2*pi)).reshape(-1,n))
    q=q.reshape(len(A),N)
    D=D.reshape(len(A),N,n)
    f,df=tail(q,.7/sqrt(n))
    d=2*pi/P
    rms=lambda z,p:(np.mean(abs(z)**p))**(1/p)
    for m in (0,1,4,7,11,18):
        u=np.exp(1j*m*d*x)/N
        g=f@u
        h=np.linalg.norm(np.sum(D*df[:,:,None]*u[None,:,None],axis=1),axis=1)
        op=np.linalg.norm(D,axis=(1,2),ord=2)/sqrt(N)
        frac=np.mean((df>0),axis=1)
        assert np.max(h-op*np.sqrt(frac))<=1.e-10
        for p in [2,4,10]:
            gp=rms(g-np.mean(g),p)
            guess=rms(h,p)*sqrt(p)
            assert gp<=20*guess
            assert guess<=sqrt(p)*rms(op,2*p)*sqrt(rms(frac,p))
            print('mode',m,'moment',p,'oscillation',gp,'gradient bound before factor',guess)

if __name__=='__main__':
    kernel()
    filter_orbit()
    filter_orbit(18,8192,432,.99,6.)
    moment_tests()
