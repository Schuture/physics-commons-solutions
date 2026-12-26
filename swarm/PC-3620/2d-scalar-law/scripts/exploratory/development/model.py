"""Numerical exploration only. FFT tests for the two-progression model with trial inverse bounds."""
import numpy as np
import scipy.fft as ft
from math import pi
def grid(x,n):
    # offsets d and -d with t on grid; centers recomputed
    # i=1,j=2: 2(x-1)(x-2)-2x(x-1)=2 at x=.5
    length=2 if x else 4
    c=np.zeros(2*n+2)
    R=(2*n+2)*length
    for i in range(-int(np.sqrt(R)+2),int(np.sqrt(R)+2)):
        if i==0:continue
        end=int((R+3)/(2*abs(x-i))+2)
        if abs(i)>=end:continue
        j=np.arange(abs(i)+1,end,2)
        j=np.r_[j,-j]
        v=np.rint((2*(i-x)*(j-x)+x)/length).astype(int)
        if x==0:v=-v
        keep=(v>=-2)&(v<2*n)
        np.add.at(c,(v[keep]+2),.191/abs(i-j[keep]))
    C=ft.rfft(c)
    d=np.arange(-1,n)*length
    # compute (f*g)(i)=sum_j c_{i+j} g(j), c stored with +2
    def act(g):
        z=ft.rfft(g,n=2*n+2,axis=0)
        return ft.irfft(C[:,None]*np.conj(z),axis=0)[:n+1]
    return d,act
def eval1(u,k=.259,x=.5,A=.30,T=.36):
    v=k-.25
    t=T/(1+T)
    if x==0:
        v=-k;t=.9/1.9
        T=.9
        mu=A-k-1.e-5
    else:
        mu=k-.259+.1812
    y=v+u
    return np.maximum(0,(y+(1+1/T)*A*A/mu-mu*(1-t/4))/(y*y-y*mu+A*A/T+t*mu*mu/4))
def pos(u,k=.259,x=.485,g=.191,Z=.48,cap=1.1,cap2=1.6,special=None):
    v=k-.25
    t=abs(u)
    z=lambda d:np.minimum(Z*d,np.where(d>=3,cap2,cap))
    if not special:
        za=np.maximum(.32,z(4*x-t))-.064
        zb=np.maximum(.32,z(8*x-t))-.30
        cost=(g*g*zb+.093**2*za+2*g*.093*.068)/(za*zb-.068**2)
        cut=.35
        crit=.55
        base=v+np.sqrt((g-.0001)**2+t**2)-cost
        base=np.where(u<-cut,np.inf,base)
        base=np.where(u>cut,v+u-cost,base)
    elif special==1:
        cut=.35;crit=.56
        base=np.where(u< -cut,np.inf,v+np.sqrt(.1909**2+t**2)-.055-.05*t)
        base=np.where(u>cut,v+u-.10,base)
    base=np.where(u>=crit,v+u-z(u),base)
    return 1./np.maximum(base,.01)
def eval2(H,eps,f,d0,it=20):
    d,act=H
    D=d[:,None]+d0[None,:]
    Dt=d[:,None]-d0[None,:]
    a=f(D)
    b=f(Dt)
    # compute leading eig via power with regularization
    v=np.sqrt(a)
    w=np.sqrt(b)
    g=v.copy()
    h=w.copy()
    for i in range(it):
        z=eps*g*a+v*act(w*h)
        t=eps*h*b+w*act(v*g)
        norm=(np.sum(z*z+t*t,axis=0))**.5
        if i:
            g=(g+z/norm)*.5;h=(h+t/norm)*.5
        else:
            g=z/norm;h=t/norm
    return norm
if __name__=='__main__':
 for n in [255,4095,32767]:
    for x in [0.,.5]:
        H=grid(x,n)
        for eps in [.0005,.003]:
            for k in [.253,.259]:
                for mode in range(3 if x else 1):
                    f=lambda y:eval1(y,k,x) if mode==0 else pos(y,k,Z=.5,cap=1.25,cap2=1.6,special=mode-1)
                    z=eval2(H,eps,f,np.arange(0,.301,.05),it=24)
                    print(n,x,eps,k,mode,'%.5f'%z.max(),np.round(z,4),flush=True)

