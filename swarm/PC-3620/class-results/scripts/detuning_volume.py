"""Integrated detuning with antipodal transfer, transverse slow modes, and scaled BV profiles."""
import os
for item in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
def star(A):return A.swapaxes(-1,-2).conj()
def h2(A):return np.sum(abs(A)**2,axis=(-1,-2))
def leg(n):return np.polynomial.legendre.leggauss(n)
def boxes(delta,a,Max,B=8):
    u=3*delta**2
    length=len(range(-3,4))
    J=np.arange(-3,4)
    n=length*(1+Max)
    diff=abs(J[:,None]-J)
    V=.22*(diff==1)+.08*(diff==2)+.04*(diff==3)
    S=2*((.22**2)/a+.08**2/(2*a)+.04**2/(3*a))
    b=.08
    X=np.linspace(-.06,.06,1201)
    dx=X[1]-X[0]
    Y,Yw=leg(7)
    Z,Zw=leg(9)
    tot=np.zeros(5)
    for y,wy in zip(.5*a*Y,.5*a*Yw):
        for z,wz in zip(.14*Z,.14*Zw):
            def side(s):
                p=X+s
                q=y+a*J
                F=p[:,None]**2+q[None,:]**2+z*z-1
                if Max:
                    h=np.sqrt(p[:,None]**2+q[None,:]**2)
                    g=np.sqrt(h*h+z*z)
                    e1=np.stack(np.broadcast_arrays(-q[None,:],p[:,None],0),axis=-1)/h[:,:,None]
                    e2=np.stack((z*p[:,None]/h,z*q[None,:]/h,-h),axis=-1)/g[:,:,None]
                    U=np.stack((e1,e2),axis=-2).reshape(len(p),n,3)
                    K=(U@star(U))*V.repeat(2,axis=0).repeat(2,axis=1)[None]
                    F=F.repeat(2,axis=1)
                else:
                    U=np.ones((len(X),n,1));K=V
                D=np.eye(n)*F[:,None,:]-delta*K
                E,W=np.linalg.eigh(D)
                k=W*(abs(E)[:,None,:]<=u)
                D1=star(k)@(abs(F)[:,:,None]*k)
                le,T=np.linalg.eigh(D1)
                G=(k@T)*(le<=B*u)[:,None,:]
                return U,G,h2(k),le.sum(axis=-1),np.sum(le>B*u,axis=1)
            A,C,w1,k1,m1=side(1)
            D,G,w2,k2,m2=side(-1)
            F=(A@star(D))*np.eye(length).repeat(1+Max,axis=0).repeat(1+Max,axis=1)*b
            z1=h2(star(C)@F@G)
            # E_u has width u, so the baseline u term in Q must be subtracted
            z2=(k1+k2)-2*u*(w1+w2)
            tot+=dx*wy*wz*np.array([(w1+w2).sum(),(k1+k2).sum(),np.maximum(0.,z2).sum(),(m1+m2).sum(),z1.sum()])
    ratios=tot/np.array([u,u*(u+delta**2*S),u*(delta**2*S),delta**2*S/B,u*u*B*2*b*b])
    print('delta',delta,'slow',a,'Maxwell',Max,'B',B,'S %.4g'%S,'test ratios',np.array2string(ratios,precision=5))
    assert ratios.max()<100. and ratios[0]>1.e-4
def broad():
    # Uniformly bounded-variation periodic example. The ball of radius .22
    # in the unit torus, scaled to period 2*pi*L in the normalized variables.
    r=.22
    print('ball interface area %.6g'%(4*np.pi*r*r))
    for L in (3,6,12,24,48):
        n=int(2.3*L)
        rs=np.arange(-n,n+1)**2
        n2=rs[:,None]+rs[None,:]
        Z=S=0.
        for j in rs:
            m2=j+n2
            m=np.sqrt(m2[m2>0])
            t=2*np.pi*r*m
            c=4*np.pi*(np.sin(t)-t*np.cos(t))/(2*np.pi*m)**3
            slow=m<.25*L;anti=abs(m/L-2)<.25
            S+=np.sum(c[slow]**2*(L/m[slow]))
            Z+=np.sum(c[anti]**2)
        area=4*np.pi*r*r
        assert S<=L and Z*L<=2*area and Z*S<2*area
        print('L',L,'S %.5g Z^2 %.5g L Z^2 %.5g S Z^2 %.5g'%(S,Z,L*Z,S*Z))
def shells():
    # Shell bound with capped small denominators including below the trial scale.
    for u in [.0001,.01]:
        for Q in [1.e-7,.0001,.3,1.8,2.0001]:
            L,J=u,2*u
            x=np.linspace(1-L,1+L,10001)
            d=2*Q*np.sqrt(x)
            width=np.maximum(0,np.minimum(1,(x+Q**2-1+J)/d)-np.maximum(-1,(x+Q**2-1-J)/d))
            area=np.pi*np.trapezoid(width*np.sqrt(x),x)
            c=area/(L*J/max(Q,u))
            print('u',u,'Q',Q,'product-shell coefficient',round(c,6))
            assert c<=20
if __name__=='__main__':
    shells()
    broad()
    for a in [.013,.05]:
        for Max in [False,True]:
            boxes(.009,a,Max)
    for Max in [False,True]:boxes(.009,.095,Max,32)
    print('PASS')
