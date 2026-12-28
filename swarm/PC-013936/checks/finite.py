#!/usr/bin/env python3
"""Certified g and a rigorous lower bound on f_dyn-g at positive finite field."""
import sys
from math import comb
from fractions import Fraction
from certify import (arb, acb, ctx, np, pi, one, P, TBA, check, show)
from scipy.optimize import brentq

def D(tau,q):
    z=4*tau
    def U(a):
        check(a.real>=1,'complex strip')
        t,s=acb(1),acb(1)
        for j in range(1,28):
            t*=z/(j*(a+j-1))
            s+=t
        r=z/(28**2)
        check(r<1,'tail series')
        e=abs(t).upper()*r/(1-r)
        return s+acb(arb(0,e),arb(0,e))
    return tau*tau*U(2+acb(0,2)*q)*U(2-acb(0,2)*q)
def boxes(tau,r,radius):
    total=4*tau*(r-1)
    l=r.log()
    delta=total*radius/(1-radius)**2
    amin=l-delta
    amax=l+total+delta
    amp=arb((amin+amax)/2,(amax-amin)/2)
    eA=acb(amp,arb(0,delta)).exp()
    # acb.exp in wide boxes
    def visit(a,b,c,d,depth):
        q=acb(arb((a+b)/2,(b-a)/2),arb((c+d)/2,(d-c)/2))
        p=q*q*(q*q+one/4)
        Dl=D(tau,q); Dr=D(tau*r,q)
        dl=p+Dl; dr=p+Dr; da=p+Dl*eA
        if all(u.real>one/10**6 and abs(u)<10**9 for u in [dl,dr,da]) and abs(Dr/dr)<8 and abs(Dl/dl)<8:
            return 1
        if depth>=22:
            print('failure',q,p,Dl,Dr,da)
            raise ValueError
        if b-a>=d-c:
            return visit(a,(a+b)/2,c,d,depth+1)+visit((a+b)/2,b,c,d,depth+1)
        return visit(a,b,c,(c+d)/2,depth+1)+visit(a,b,(c+d)/2,d,depth+1)
    return visit(arb(0),arb(9),arb(0),radius,0)


def tail(tau,b):
    return tau*tau*(4*tau/b).exp()

def quadrature(tau,r,L,order):
    radius=one/16
    print("near boxes",boxes(tau,r,radius),flush=True)
    # on far complex disks
    dR=tau*r
    # split the convolution at |Re x|/2 for a smaller bound
    amax=r.log()+16*one/7*(4*tau*(r-1)/(1+one*49/4)+tail(dR,one*7/2)*16/7**4)
    small=tail(dR,7)/7**4
    check(small*amax.exp()<one/2, "far Z bound")
    gl=[arb.legendre_p_root(order,j,weight=True) for j in reversed(range(order))]
    X,W=[],[]
    def add(a, width, num):
        for i in range(num):
            for x,w in gl:
                X.append(a+width*(i+(x+1)/2))
                W.append(width*w/2)
    add(0,2*radius,64)
    check((L-8)%3==0 and L>=20,'L=8+3i')
    add(8,arb(3)/2,2*((L-8)//3))
    err=arb(L)*2**(2*order)/((2*order+1)*comb(2*order,order)**2)
    return X,W,err

def trial(X,W,n,m):
    # n,m are the L and R fillings. Candidate B=K^- Z and the
    # even (u), odd (v) parts of the splice velocity numerator.
    x,wt,n,m=(np.array([float(ai) for ai in a]) for a in (X,W,n,m))
    P0=lambda z:(1/np.pi)/(1+z*z)
    even=P0(x[:,None]-x)
    odd=P0(x[:,None]+x)
    even+=odd
    odd*=-2.
    odd+=even
    even*=wt
    odd*=wt
    e=np.sqrt((1-n)*(1-m))
    f=np.sqrt(n*m)
    b=np.zeros_like(x)
    u=np.zeros_like(x)
    v=2*x
    for it in range(350):
        z=-np.log(e+f*np.exp(-b))
        left=n*(u+v)
        right=m*(u-v)
        v_new=2*x+odd@((left-right)*.5)
        u_new=even@((left+right)*.5)
        b_new=odd@z
        diff=max(np.max(abs(p-q)) for p,q in zip((b,u,v),(b_new,u_new,v_new)))
        b,u,v=b_new,u_new,v_new
        if diff<5.e-13:
            break
    def test(a):
        return (2*a+P0(x-a)@(wt*n*(u+v))+P0(x+a)@(wt*m*(u-v)))
    xi=brentq(test,0,10)
    xi=arb(int(1000*xi)-1)/1000
    return xi,[[arb(float(y)) for y in w] for w in (np.maximum(b,0.),u,v)]

def Z(n,m,B):
    return -(((1-n)*(1-m)).sqrt()+(n*m).sqrt()*(-B).exp()).log()

def residuals(X,W,n,m,b,u,v,xi):
    Z0=[Z(nk,mk,val) for nk,mk,val in zip(n,m,b)]
    qz,qe,qo=[],[],[]
    gsum,gsens=arb(0),arb(0)
    vel=2*xi
    for x,wt,nk,mk,h,j,z in zip(X,W,n,m,u,v,Z0):
        left=nk*(h+j)*wt
        right=mk*(h-j)*wt
        qz.append(wt*z)
        qe.append((left+right)/2)
        qo.append((left-right)/2)
        gsum+=x*wt*z
        gsens+=x*wt*mk
        vel+=P(x-xi)*left+P(x+xi)*right
    sz,se,so=[[arb(0) for _ in X] for _ in range(3)]
    ip=1/pi
    for i,x in enumerate(X):
        for j in range(i+1):
            a,d=x-X[j],x+X[j]
            p,q=ip/(1+a*a),ip/(1+d*d)
            even,odd=p+q,p-q
            sz[i]+=odd*qz[j]
            se[i]+=even*qe[j]
            so[i]+=odd*qo[j]
            if i!=j:
                sz[j]+=odd*qz[i]
                se[j]+=even*qe[i]
                so[j]+=odd*qo[i]
    ez=max(abs(t-y).upper() for t,y in zip(sz,b))
    ev=max((abs(t-h)+abs(2*x+s-j)).upper() for t,s,x,h,j in zip(se,so,X,u,v))
    return ez,ev,gsum,gsens,vel

def lower_gap(xi,tau,r):
    # Integrate the pointwise lower bound on 0<x<xi by monotonicity.
    N=4096
    a=arb(0)
    sum_gap=arb(0)
    nl=arb(1)
    for i in range(1,N+1):
        b=xi*i/N
        nr=TBA(b,tau*r)[0]
        diff=-((1+nr*(1/r-1))*(1+nl*(r-1))).log()
        if diff>0:
            sum_gap+=diff*(b*b-a*a)/2
        nl=TBA(b,tau)[0]
        a=b
    return sum_gap/pi/tau**2

def tail_bound(tau,r,L):
    dR=tau*r
    def resid(t):
        return t*t*(one/4+4*t+4*t*t*((2*t/L).exp()+(4*t/L).exp()))
    ba=16*tau*(r-1)+16*tail(dR,arb(L)/2)/L**2
    e=(ba/L**2).exp()
    tr,tl=tail(dR,L),tail(tau,L)
    R=(resid(tau)+resid(dR))/2+(tl**2+tr**2)/(4*L**2)
    R+=r*e*(resid(tau)+tau*tau*ba)+(tl*r*e)**2/(2*L**2)
    return tau*tau*(r-1)**2/(4*L**2),R/(4*L**4)

def certify_gap(c_over_d,ratio,L=170,order=31):
    g=Fraction(c_over_d)
    tau=arb(g.denominator)/g.numerator
    z=Fraction(ratio)
    r=arb(z.numerator)/z.denominator
    check(tau>0 and r>1,'positive field and coupling required')
    print("c/d",c_over_d,"exp(lambda)",ratio,"L",L,"order",order,flush=True)
    X,weights,eq=quadrature(tau,r,L,order)
    print("nodes",len(X),flush=True)
    n=[TBA(x,tau)[0] for x in X]
    m=[TBA(x,tau*r)[0] for x in X]
    xi,(b,u,v)=trial(X,weights,n,m)
    check(xi>0 and all(bi>=0 for bi in b),'trial')
    ez,ev,gsum,gsens,vel=residuals(X,weights,n,m,b,u,v,xi)
    print('discrete defects',show(ez),show(ev))
    dR=tau*r
    C=16*one/7
    pmax=C/pi
    # uniform row bound from filling mass
    rho=2*(pi*dR).atan()/pi+eq*2*pmax*8
    check(rho<1,'contraction')
    bound=(1+2*dR)*2/pi*(16+tail(dR,4)/16)
    wmax=2*(L+1)+bound*C
    errk=eq*2*pmax*8*wmax+tail(dR,L)*(2*L+bound)/L**4
    ew=(ev+errk)/(1-rho)
    w_xi=vel+arb(0,errk+rho*ew)
    print('xi',show(xi),'W_sp(xi)',show(w_xi))
    check(w_xi<0,'zero bracket')
    gap=lower_gap(xi,tau,r)
    check(gap>0,'lower bound')
    eb=(ez+eq*2*pmax*50+tail(dR,L)/(2*L**4))/(1-rho)
    lead,errtail=tail_bound(tau,r,L)
    gerr=errtail+eq*50*(L+1)+gsens*eb
    value=-2/pi/tau**2*(gsum+lead+arb(0,gerr))
    print("nodal B error",show(eb),"tail integral error",show(errtail))
    print("RESULT g/d^2",show(value))
    print("LOWER BOUND on (f_dyn-g)/d^2",show(gap.lower()),flush=True)

if __name__=="__main__":
    certify_gap(sys.argv[1],sys.argv[2],*(int(a) for a in sys.argv[3:]))
