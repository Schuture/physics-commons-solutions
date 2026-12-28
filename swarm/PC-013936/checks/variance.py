#!/usr/bin/env python3
"""Rigorous variance comparison for the number-sharp junction.
See variance.md for the proof of the error estimates.
"""
from certify import (arb, pi, one, check, np, strip, TBA, P, comb)
import sys

def show(a):
    return a.str(14,radius=True,more=True)

def quad(L,m,cut):
    # Keep the jump of the reference filling at a panel endpoint.
    check(0<cut and cut<one/2 and L>=20 and (L-8)%3==0,'mesh parameters')
    roots=[arb.legendre_p_root(m,j,weight=True) for j in reversed(range(m))]
    X=[];T=[]
    def add(a,b,num):
        step=(b-a)*one/num
        for i in range(num):
            for y,w in roots:
                X.append(a+(i+(1+y)/2)*step)
                T.append(w*step/2)
    add(0,cut,2)
    add(cut,8,32)
    add(8,L,2*((L-8)//3))
    return X,T,L*one*2**(2*m)/((2*m+1)*comb(2*m,m)**2)

def trial(X,T,N,M):
    x,w,n,m=(np.array([float(a) for a in vec]) for vec in [X,T,N,M])
    p=lambda y:1/(np.pi*(1+y*y))
    A=p(x[:,None]-x)*w
    B=p(x[:,None]+x)*w
    u0=np.stack([2*x,np.ones_like(x)],axis=1)
    v0=np.stack([-2*x,np.ones_like(x)],axis=1)
    u,v=u0,v0
    for i in range(450):
        a,b=n[:,None]*u,m[:,None]*v
        y=u0+A@a+B@b
        z=v0+A@b+B@a
        if max(np.max(abs(u-y)),np.max(abs(v-z)))<1.e-13:break
        u,v=y,z
    return [[arb(float(a)) for a in vec] for vec in [u[:,0],v[:,0],u[:,1],v[:,1]]]

def residuals(X,T,N,M,proposed,cut):
    A=[[t*n*z for t,n,z in zip(T,ns,zs)]
       for ns,zs in zip([N,M,N,M],proposed)]
    wcut=2*cut+sum(P(x-cut)*a+P(x+cut)*b for x,a,b in zip(X,A[0],A[1]))
    ip=1/pi
    buf=[[arb(0) for _ in X] for z in A]
    # Even and odd kernels acting on sums and differences.
    for j in [0,2]:
        A[j],A[j+1]=zip(*[((u+v)/2,(u-v)/2) for u,v in zip(A[j],A[j+1])])
    rowpairs=list(zip(A[::2],A[1::2],buf[::2],buf[1::2]))
    for i,x in enumerate(X):
        for j in range(i+1):
            u,v=x-X[j],x+X[j]
            a,b=ip/(1+u*u),ip/(1+v*v)
            even,odd=a+b,a-b
            for r,s,p,q in rowpairs:
                p[i]+=even*r[j]
                q[i]+=odd*s[j]
                if i!=j:
                    p[j]+=even*r[i]
                    q[j]+=odd*s[i]
    err=[]
    for j in [0,2]:
        err.append(max(abs(a+e+sig*f-z).upper()
               for sig in [-1,1]
               for a,e,f,z in zip([2*sig*x if j==0 else one for x in X],
                   buf[j],buf[j+1],proposed[j+(sig==-1)])))
    return wcut,*err

def verify(tL,tR,cut,L=113,order=31):
    print("left and right d/c",show(tL),show(tR),"cut",show(cut),"L",L,"order",order,flush=True)
    check(0<=tL and tL<tR and tR<=1,'reservoirs')
    for t in [tL,tR]:
        if t>0:print("strip boxes",strip(t,one/8),flush=True)
    tail=lambda t,b:t*t*(4*t/b).exp()
    check(tail(tR,7)/7**4<one/2,'far strip')
    X,T,E=quad(L,order,cut)
    print("nodes per half",len(X),flush=True)
    M=[TBA(x,tR)[0] for x in X]
    N=[m if x<cut else (TBA(x,tL)[0] if tL>0 else arb(0)) for x,m in zip(X,M)]
    Q=trial(X,T,N,M)
    wcut,ew,eh=residuals(X,T,N,M,Q,cut)
    print("discrete defects",show(ew),show(eh),flush=True)
    H=1+2*tR; C=16*one/7
    B=2*H/pi*(16+tail(tR,4)/16)
    WM=2*(L+1)+B*C
    HM=H*C
    rho=2*(pi*tR).atan()/pi+2*E*C/pi*4
    check(rho<1,'contraction')
    A=tail(tR,arb(L)/2)
    om1=4/(pi*L)+16*A/L**4
    check((1+2*E*C/pi)*max((8/(3*pi*L)).upper(),(16*A/L**4).upper())<om1,'tail profile')
    Omega=lambda x:1-((L-x).atan()+(L+x).atan())/pi
    tw=tail(tR,L)*(2*L+B)/L**4
    th=tail(tR,L)*H/L**4
    ew=(ew+2*E*C/pi*4*WM+tw*om1)/(1-rho)
    eh=(eh+2*E*C/pi*4*HM+th*om1)/(1-rho)
    eps=abs(wcut).upper()+ew+tw*Omega(cut)
    dw=H**3*eps**2/(2*pi)
    err=eps+dw
    length=H*err/2
    dh=H**2*length/pi
    print('reference error at cut',show(eps),'splice displacement bound',show(length))
    check(length<cut and length+cut<1,'zero location')
    print('kappa/c',show(cut+arb(0,length)))
    base,june,pair=arb(0),arb(0),arb(0)
    for i,(x,t,n,m) in enumerate(zip(X,T,N,M)):
        check(x<cut or x>cut,'panel test')
        a=arb(0,ew+tw*Omega(x)+dw)
        b=arb(0,eh+th*Omega(x)+dh)
        u,v,h,k=Q[0][i]+a,Q[1][i]+a,Q[2][i]+b,Q[3][i]+b
        base+=t*((-u if x<cut else u)*n*(1-n)*h*h-v*m*(1-m)*k*k)
        if x<cut:
            june-=t*u*m*(1-m)*h*h
            pair-=t*u*m*(1-m)*h*k
    gauss=E*WM*20*HM**2
    end=length*H**3*err/4
    # Tail bounds for the variance in the stationary BFT prescription.
    d0=8*tR+16*H*A/L**2
    dw0=4*B+16*A*(L+B)/L**2
    eT=arb(0)
    for t in [tL,tR]:
        R=t*t*(one/4+4*t+4*t*t*((2*t/L).exp()+(4*t/L).exp()))
        A0=tail(t,L)
        eT+=(2*(R+2*A0*A0/L**2)+A0*(dw0/L*(1+d0/L**2)**2+
                       2*d0*(2+d0/L**2)))/(4*L**4)
    base=(base+(tL*tL+tR*tR)/L**2+arb(0,2*(gauss+end)+eT))/(2*pi)
    pair=(pair+arb(0,gauss+end))/pi
    june=(june+arb(0,gauss+end))/pi
    print('scalar errors Gauss, endpoint, tails',show(gauss),show(end),show(eT))
    print("VARIANCE BFT/c^2",show(base))
    print("VARIANCE paired/c^2",show(base+pair))
    print("VARIANCE fixed/c^2",show(base-june))
    print("GAP paired-BFT/c^2",show(pair))
    print("GAP BFT-fixed/c^2",show(june),flush=True)
    check(pair>june and june>0,'strict inequalities')

if __name__=='__main__':
    for t,xi in [(one/3,'0.208278664173'),(arb(0),'0.262216227121')]:
        verify(t,one,arb(xi),*(int(a) for a in sys.argv[1:]))
