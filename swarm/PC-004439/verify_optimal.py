#!/usr/bin/env python3
"""Small checks of the operator expansion, trigger budgets and optimal distances."""
from math import pi,log,sqrt,exp,asinh,atan,sin,tan,cos
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm,polar
from verify_hierarchy import Z,Id,tensor,configs,eigen,unitary,bare,gap
from verify_modulus import mean
from verify_kam import spin_basis,log_step
from verify_signs import sign
rng=np.random.default_rng(443956)
def op(b):
    return np.linalg.norm(b,2)
def budgets():
    a=.002;c=.48;d0=.46;w=1-a-d0
    p=d0-a-log(4)/80.
    l=[.20,.40,.62]
    costs=[]
    for i,d in enumerate(l):
        assert a<d<1-a-.2 and 4*a*3<.2
        cost=p+.940-d+(l[i-1]-a-log(4)/80 if i>0 else 0)
        assert 1-2*a-d-.05-log(2)/160>.94-d
        costs.append(cost)
    costs.extend([p+l[-1]-a-log(4)/80,1.05-a-log(4)/80,2*w,c+32*(w-c),
                  d0-a-(1.5*log(2)+log(1+exp(50))-100)/80])
    assert min(costs)>1.0304 and .48>3*a*50/log(2)
    print("trigger, discard, scalar and long-core exponents",np.round(costs,7))
    print("smallest exponent %.8f, sign test after cutoff %.8f"%(min(costs),min(costs)-.015))
def scalar():
    maxv=np.zeros(8)
    for m in (1,2,3,4):
        j=m//2
        xs,s=spin_basis(m)
        oj=np.diag(s[:,j])
        for _ in range(12):
            while True:
                h=rng.uniform(-pi,pi,m)
                J=rng.uniform(-1,1,m-1)
                z=bare(h,J)
                if gap(z)>.004 and min(abs(z-z[np.arange(1<<m)^(1<<(m-1-j))]))>.13:
                    break
            g=.0007
            v=g*np.sum(xs,axis=0)
            r=z[None,:]/z[:,None]
            d=1-r.conj()
            np.fill_diagonal(d,1)
            a=v/d
            b=1j*(a@oj-oj@a)
            assert op(b-1j*g*((xs[j]/d)@oj-oj@(xs[j]/d)))<1.e-11
            u=unitary(h,J,g*np.ones(m))
            usp=unitary(h,J,g*np.eye(m)[j])
            v1=log_step(a,v)
            y=expm(1j*a)@u@expm(-1j*a)
            err=op(y-expm(-1j*v1)*z)
            pert=.04*g*rng.uniform(-1,1,len(z))
            z2=z*np.exp(1j*pert)
            r2=z2[None,:]/z2[:,None]
            for N in (1,2,3,17,2053,None):
                def filt(r):
                    mask=np.eye(len(z))==1.
                    f=np.identity(len(z),complex)
                    if N:
                        f[~mask]=(1-r[~mask]**N)/(N*(1-r[~mask]))
                    return f
                lp=oj+(filt(r)-1)*b
                lp2=oj+(filt(r2)-1)*b
                lin=op(lp-lp2)*np.min(abs(d[b!=0]))/(4*op(b)*max(abs(pert)))
                assert lin<1.0001
                s0=mean(usp,oj,N);s1=mean(u,oj,N)
                bn=op(b)
                vals=[err,op(v1)/(op(a)*op(v)),lin,op(s0-lp)/bn**2,
                      op(s1-lp)/op(a)**2,op(s1-s0)/op(a)**2,
                      op(expm(1j*a)@oj@expm(-1j*a)-oj-b)/(2*op(a)**2),
                      op(a-a.conj().T)]
                maxv=np.maximum(maxv,vals)
    print("frame residual, V1 ratio, filter ratio, frozen, full and pair quadratic ratios, rotation ratio, Hermiticity")
    print(*(f"{x:.5g}" for x in maxv))
    assert maxv[0]<1.e-9 and maxv[-1]<1.e-9 and maxv[-2]<1.01
    assert max(maxv[1:6])<100
def central():
    worst=np.zeros(6)
    for m in (2,3,4):
        j=m//2
        s=configs(m)
        D=len(s)
        A=np.diag(s[:,j])
        for _ in range(28):
            h=rng.uniform(-pi,pi,m)
            g=rng.uniform(.015,.31)
            J=rng.uniform(-1,1,m-1)
            z,V=eigen(unitary(h,J,np.eye(m)[j]*g))
            T0=V@np.diag(np.diag(V.conj().T@A@V))@V.conj().T
            S0=sign(T0)
            theta=h[j]+J[j-1]*s[:,j-1]+(J[j]*s[:,j+1] if j<m-1 else 0)
            f=max(sin(g)/np.sqrt(sin(g)**2+(cos(g)*np.sin(theta))**2))
            target=sqrt(2-2*sqrt(1-f*f))
            rr=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
            rr+=rr.conj().T
            W=expm(.02j*rr/op(rr))
            S=W@S0@W.conj().T
            P=polar(.5*(np.eye(D)+S@S0))[0]
            C=.5*(rr+S@rr@S)/op(rr)
            Q=sign(C)
            vals=[abs(f-op(T0-A)),abs(target-op(S0-A)),abs(f-op(A@S0-S0@A)/2),
                  op(P@S0@P.conj().T-S),op(P-np.eye(D))/op(S0-S),
                  max(0,f-op(C-A),target-op(Q-A))/(2*op(S0-S))]
            worst=np.maximum(worst,vals)
            assert op(P.conj().T@C@P-A)+1.e-9>=f
            assert op(P.conj().T@Q@P-A)+1.e-9>=target
    assert max(worst[:4])<1.e-9 and max(worst[4:])<1.001
    print("optimal norm identities, central rotation error and ratios",*(f"{x:.4g}" for x in worst))
def analytic():
    for g in [.05,.002,1.e-5,1.e-7]:
        b=sin(g)
        worst=np.zeros(4)
        for d in [pi,.7,.05*g,2*g,10*g,2*sqrt(g)]:
            T=2*tan(d/4)
            U=asinh(T/b)
            # Integrate in the variable x=b sinh u=2 tan(theta/2).
            def calc(u):
                x=b*np.sinh(u)
                r=1+x*x/4
                y=x/r
                f=b/sqrt(b*b+cos(g)**2*y*y)
                h=f*sqrt(2/(1+sqrt(max(0.,1-f*f))))
                return f,h,b*np.cosh(u)/r
            v=quad(lambda u:calc(u)[0]*calc(u)[2],0,U,epsabs=1.e-15)[0]
            w=quad(lambda u:calc(u)[1]*calc(u)[2],0,U,epsabs=1.e-15)[0]
            dt=quad(lambda u:sqrt(1+exp(-2*u))-1,0,U)[0]
            p=abs(v-b*U)/(b**3*(1+U)+1.e-20)
            q=abs((w-v)-b*dt)/(b**2+1.e-19)
            r=abs(v/b-max(0,log(d/g)))
            s=abs(2*atan(T/2)-d/2)
            worst=np.maximum(worst,[p,q,r,s])
        print("g %.3g asinh and sign correction ratios, log error and substitution error"%g,*(f"{x:.5g}" for x in worst))
        assert max(worst)<8
    val=quad(lambda u:np.exp(-2*u)/(1+sqrt(1+np.exp(-2*u))),0,60)[0]
    assert abs(val-(sqrt(2)-1-log((1+sqrt(2))/2)))<1.e-9
    print("per-center sign correction %.10f"%val)
    # Test max/min truncation and small-spacing error for the iid law.
    n=95000
    u=rng.uniform(1.,2.,(2,n))
    z=rng.exponential(size=(2,n))
    Y=np.expm1(np.minimum(z**(1/.72),16.0))
    a=log(.24)+np.log(u)-Y
    L=a.min(axis=0);H=a.max(axis=0)
    ld=H+np.log(-np.expm1(L-H))
    ll=np.log(pi-np.exp(L)-np.exp(H))
    for t in [8.,40.,300.]:
        x=2*np.maximum(0.,t+L)+np.maximum(0.,t+ld)+np.maximum(0.,t+ll)
        v=4*t-2*np.minimum(t,Y.max(axis=0))-np.minimum(t,Y.min(axis=0))
        r=quad(lambda y:4*exp(-log(1+y)**.72)-exp(-2*log(1+y)**.72),0,t)[0]
        print("t %g mean log gap sum, predicted within O(1), empirical error, largest log coincidence"%(t),
              *(f"{k:.6g}" for k in (x.mean(),4*t-r,np.mean(abs(x-v)),np.max(H-ld))))
        assert np.mean(abs(x-v))<10 and abs(v.mean()+r-4*t)<6*np.std(v)/sqrt(n)
def wrapped():
    for n in (500,25000):
        A=rng.uniform(.13,4,n);B=rng.uniform(0,.13,n)
        a=np.mod(A,pi)
        points=np.sort(np.array([np.zeros(n),a,B,np.mod(A+B,pi)]),axis=0)
        jumps=np.diff(points,axis=0,append=np.full((1,n),pi))
        reg=(a>=B)&(a<=pi-B)
        v=np.minimum(a,pi-a)
        pred=np.array([np.where(reg,B,v),np.where(reg,B,v),
                       np.where(reg,a-B,B-v),np.where(reg,pi-a-B,pi-v-B)])
        assert np.max(abs(np.sort(jumps,axis=0)-np.sort(pred,axis=0)))<2.e-15
        u=rng.uniform(1.,2.,(2,n))
        z=rng.exponential(size=(2,n))
        p=np.log(1.98*u)-np.expm1(np.minimum(z**(1/.72),16.))
        # Clip the tests to the log range where wraparound is accurate.
        c=(np.min(p,axis=0)>-19.)
        A,B=np.exp(p[:,c])
        K=len(A)
        xs=np.sort(np.mod(np.array([np.zeros(K),A,B,A+B]),pi),axis=0)
        gaps=np.diff(xs,axis=0,append=np.full((1,K),pi))
        t=12.
        ph=np.sum(np.maximum(0.,t+np.log(gaps)),axis=0)
        q=t+2*np.maximum(0.,t+p[:,c].min(axis=0))+np.maximum(0.,t+p[:,c].max(axis=0))
        assert np.mean(abs(ph-q))<7.
        print("wrap geometric error, available gaps, mean clipped log error %.3g %d %.6g"%(
            np.max(abs(np.sort(jumps,axis=0)-np.sort(pred,axis=0))),K,np.mean(abs(ph-q))))
    g=1.e-6
    q=lambda d:asinh(2*tan(d/4)/sin(g))
    assert abs(2*q(2*g)+q(pi-4*g)-log(4/g)-2*asinh(1))<1.e-4
if __name__=="__main__":
    budgets()
    scalar()
    central()
    analytic()
    wrapped()
