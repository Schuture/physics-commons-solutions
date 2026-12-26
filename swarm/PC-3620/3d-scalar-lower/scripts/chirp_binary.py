"""Periodic inverse, uniform variation, and variable-duty transfer checks."""
import numpy as np
from numpy.linalg import inv,norm
from math import pi
from scipy.optimize import brentq
k=.68
def R(t):
    return np.diag([np.exp(1j*t),np.exp(-1j*t)])
def solve(A,p):
    N=len(A)
    theta=np.arange(N+1)*2*pi/N
    beta=2j*k/p
    z=np.exp(beta*2*pi)
    D=np.exp(-beta*theta)
    I=np.r_[0,np.cumsum(A*(D[:-1]-D[1:])/(p*beta))]
    U=np.exp(beta*theta)*(I+z/(1-z)*I[-1])
    assert abs(U[0]-U[-1])<1.e-10
    assert np.max(abs(U))<=2*2*pi*np.mean(abs(A))/(abs(p)*abs(1-z))+1.e-10
    return U[:-1]
def data(s,N=4096,eps=.02):
    p=.55+1.52*s
    th=(np.arange(N)+.5)*2*pi/N
    start=.62+.07*s
    end=3.5+.66*s
    g=lambda x: .5*(1+np.tanh(x/eps))
    B=.34*(g(th-start)-g(th-end)-.5)
    D=-1j*B/(2*k)
    X=solve(D,p)
    Y=solve(2*D*X,p)
    return X,Y,B
for N in [8192,32768,131072]:
    bound=0.
    for s in [.05,.10,.3,.48,.6,.8]:
        eps=150/N
        r=min(abs(s-(k-.55)/1.52),abs(s-(2*k-.55)/1.52))
        X,Y,B=data(s,N,eps)
        h=1.e-6
        x,y,b=data(s+h,N,eps)
        vals=[r*max(abs(X)),r*r*max(abs(Y)),r*r*max(abs(X-x))/h,
              r**3*max(abs(Y-y))/h,2*pi*np.mean(abs(B-b))/h]
        bound=max(bound,max(vals))
    print('N',N,'uniform weighted inverse and variation maximum',bound)
    assert bound<1.
# Exact layer locations for a monotone quadratic phase and smoothly varying duty.
def transfer(P,t,a,b):
    pts=[a,b]
    for c,d in [(.62,.07),(3.5,.66)]:
        f=lambda x:P*(.55*x+.76*x*x)-c-d*x
        for m in range(int(np.ceil(f(a)/(2*pi))),int(np.ceil(f(b)/(2*pi)))):
            pts.append(brentq(lambda x:f(x)-m*2*pi,a,b,xtol=1.e-14))
    pts=np.sort(pts)
    x=.5*(pts[1:]+pts[:-1])
    phi=(P*(.55*x+.76*x*x))%(2*pi)
    W=.34*(((.62+.07*x<phi)&(phi<3.5+.66*x)).astype(float)-.5)
    p=np.sqrt(k*k+t/P-W/np.sqrt(P))
    u=p*P*np.diff(pts)
    A=np.stack([np.cos(u),np.sin(u)/p,-np.sin(u)*p,np.cos(u)],axis=-1).reshape(-1,2,2)
    while len(A)>1:
        if len(A)%2:A=np.concatenate([A,np.eye(2)[None,:,:]])
        A=A[1::2]@A[::2]
    B=np.array([[1.,1.],[1j*k,-1j*k]])
    F=inv(B)@A[0]@B
    assert abs(np.linalg.det(F)-1)<1.e-8
    return F
pts=[0,(k-.55)/1.52,(2*k-.55)/1.52,1]
for P in [200,800,3200,12800,51200]:
    pred=np.eye(2)
    for a,b in zip(pts,pts[1:]):
        mid=(a+b)/2
        left=transfer(P,0,a,mid)
        right=transfer(P,0,mid,b)
        pred=right@R((b-a)/(2*k))@left@pred
    actual=transfer(P,1.,0.,1.)
    print('P',P,'transfer norm',norm(actual),'Y5 product error',norm(pred-actual))
    assert norm(pred-actual)<10./np.sqrt(P)
print('binary chirp checks passed')
