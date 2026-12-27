#!/usr/bin/env python3
"""Additional one-strip tests. The assertions are diagnostics in floating point."""
import numpy as np
from math import pi, sqrt, log2
from scipy.linalg import eigh, norm, svdvals, expm
from strip_planar_sharp import corr
rng=np.random.default_rng(8141330)
stats={}
def test(label,x,b,tol=5e-12):
    assert x<=b+tol*(1+abs(b)),(label,x,b)
    n,w=stats.get(label,(0,0))
    stats[label]=n+1,max(w,x/b if b>0 else x-b)
def eq(label,x,y,tol=1e-10):
    test(label,norm(x-y),tol*(1+norm(y)),1e-15)
def d(p):return np.sqrt(1.-p*p)
def G(p):return (2*d(p))**-.5
def gp(p):return -p/d(p)
def chi(p,h):return np.cos(np.minimum(1,abs(p)/h)*(pi/2))*(abs(p)<h)
def rho(p):
    return np.clip(3-6*abs(p),0,1)*G(np.clip(p,-.5,.5))
def integ(delta,l,r):
    return (r-l)*np.exp(.5j*(r+l)*delta)*np.sinc(.5*(r-l)*delta/pi)
def square(fn,x,w,step):
    a,b,c=fn(x-step),fn(x),fn(x+step)
    return np.sqrt(np.dot(abs(b)**2,w)),np.sqrt(np.dot(abs((c-a)/(2*step))**2,w))
def derivs():
    # Whole-line strip taper or periodic extensions over a shifted grid.
    x,W=np.polynomial.legendre.leggauss(380)
    alpha,w=np.meshgrid(x*.4,np.linspace(-4,4,13,endpoint=False))
    alpha,w=alpha.ravel(),w.ravel()
    Ws=np.tile(W*.4*8/13,13)
    for h in [2**-24,.001]:
        w0=np.arange(32768)/4096-4
        for a in [-.4,-.13,0,.23,.4]:
            step=1e-5
            k=corr(a,w0,h)
            kp=np.gradient(k,w0)
            kpp=np.gradient(kp,w0)
            dk=np.gradient((corr(a+step,w0,h)-corr(a-step,w0,h))/(2*step),w0)
            for name,q,b in [('k prime',kp,32),('k second',kpp,128),('k mixed',dk,128)]:
                test(name,np.max(abs(q)),b)
        for S in [1.,3.2,28.,254.,773.]:
            for u in [0.,-h,1.2/S,-.015,.001,.24,.61,-1.75,3.9]:
                power=max(0,int(np.ceil(log2(max(abs(u)*S,.1)))))
                Q=2**power/S
                for v in [0.,rng.uniform(-1,1)*u]:
                    a,b=np.sort(rng.random(2)*S)
                    def X(p):
                        t=np.clip(p,-.5,.5)
                        t1=np.clip(p+u,-.5,.5)
                        return rho(p)*rho(p+u)*integ(v+d(t)-d(t1),a,b)
                    def E(dp):
                        s=w+dp/h
                        delta=v-gp(alpha)*u+h*h*(corr(alpha,s,h)-corr(alpha,s+u/h,h))
                        return G(alpha)**2*integ(delta,a,b)
                    for title,vals in [('strip',square(X,x*.5,W*.5,1e-7)),
                                       ('period',square(E,0.,Ws,h*.0002))]:
                        test(title+' integrated',vals[0],2**8*sqrt(S/Q))
                        test(title+' differentiated',vals[1],2**18*S*Q*sqrt(S/Q))
                    if u!=0:
                        p=x*.5
                        cut=abs(p+u)<.5
                        val=integ(v+d(p[cut])-d(p[cut]+u),a,b)
                        test('slope integrated in strip',(abs(val)**2@W[cut])*.5,8*S/abs(u))
    # For a fixed center grid the two implementations agree on projection.
    for phi in [.004,.03,.6,1.3]:
        h=phi*2**-24
        a=rng.uniform(-1/3,1/3,2000)
        y=a[:,None]+(rng.uniform(0,1,(len(a),1))+np.arange(-3,4))*h
        win=chi(a[:,None]-y,h)
        eq('random center partition',(win*win).sum(axis=1),np.ones(len(a)),8e-7)
        for alpha in [0.,.0001,.1,.83,1.]:
            u=h*alpha
            win1=chi((a[:,None]-y)+u,h)
            anc=(win*G(y)**2-win1*(G(a)*G(a+u))[:,None])
            test('amplitude mismatch',(abs(anc)**2).sum(axis=1).max(),256*(h*h+alpha*alpha))
def tnorm(x):return svdvals(x).sum()
def adj(X):return X.conj().T
def comm(X,Y):return X@Y-Y@X
def herm(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=A+adj(A)
    return A/norm(A,2)
def commutators():
    # Lattice model with p offsets. A smooth striplike taper, then a sharp strip.
    n=180
    p=(np.arange(n)-n*.5+.17)/n
    i=np.arange(n)[:,None]-np.arange(n)[None,:]
    coef=rng.normal(size=2*n)+1j*rng.normal(size=2*n)
    coef/=norm(coef)
    v=rng.normal(size=2*n)*.01
    u=p[:,None]-p[None,:]
    delta=v[i]+d(p)[None,:]-d(p)[:,None]
    V=coef[i]*np.outer(rho(p),rho(p))
    for S in [1,30,60,220]:
        for Q,R in [(.015,.07),(.095,.03),(.1,.13),(.32,.28)]:
            Q,R=max(Q,1/S),max(R,1/S)
            X=(V*(abs(u)<=Q))*integ(delta,0,.57*S)
            Y=(V*(abs(u)<=R))*integ(delta,.57*S,S)
            Z=comm(X,Y)
            test('full commutator model',tnorm(Z)/n,2**36*S/sqrt(Q*R)*min(1.,S*Q*R))
            widths=np.unique(np.r_[.25,abs(p)[(abs(p)>.25)&(abs(p)<1/3)],1/3])
            m=min(Q,R)
            cost=0.
            for c,e in zip(widths[:-1],widths[1:]):
                b=(c+e)/2
                I=abs(p)<=b
                P=np.ix_(I,I)
                A=comm(X[P],Y[P])-Z[P]
                edge=(~I)&(abs(p)<=b+m+1e-12)
                B=Y[np.ix_(I,edge)]@X[np.ix_(edge,I)]-X[np.ix_(I,edge)]@Y[np.ix_(edge,I)]
                eq('compressed commutator error',A,B)
                H=norm(Y[:,edge])*norm(X[edge,:])+norm(X[:,edge])*norm(Y[edge,:])
                test('boundary trace cost',tnorm(A),H)
                cost+=12*(e-c)*tnorm(A)
            test('expected crossing cost',cost,48*m*norm(X)*norm(Y))
def Y(T,A,B,X):
    u,P=eigh(A)
    v,Q=eigh(B)
    return P@((adj(P)@X@Q)*integ(u[:,None]-v[None,:],0,T))@adj(Q)
def mixed():
    # Comparable strip and extended dynamics with exactly intertwining free parts.
    n,m=6,13
    J=np.eye(m,n)
    for k in range(50):
        e=rng.uniform(.005,.26)
        phi=rng.uniform(.05,1.)
        T=10**rng.uniform(-2,2)
        A,B=[np.diag(rng.normal(size=m)) for j in range(2)]
        V,W=herm(m),herm(n)
        X=herm(m)
        C=A-e*V
        D=B+e*V
        a,b=J.T@A@J,J.T@B@J
        c,d=a-e*W,b+e*W
        E=lambda T:Y(T,c,d,J.T@X@J)-J.T@Y(T,C,D,X)@J
        lhs=tnorm(E(2*T))
        q=0.
        for U,U0,L,L0 in [(C,A,c,a),(D,B,d,b)]:
            R=expm(-1j*U*T)@J-J@expm(-1j*L*T)
            q+=norm(R)
            test('free comparison both signs',norm(R,2),2*e*T)
            P=expm(1j*T*U0)@expm(-1j*T*U)
            Q=expm(1j*T*L0)@expm(-1j*T*L)
            eq('intertwining after removing free',expm(1j*T*U0)@R,P@J-J@Q)
            k=(1 if U is C else -1)
            H=Y(T,U0,U0,V)
            K=Y(T,L0,L0,W)
            H0=expm(1j*e*k*H)
            K0=expm(1j*e*k*K)
            test('free integrals comparison',norm(H0@J-J@K0),e*norm(H@J-J@K))
            test('change to averaged exponentials',norm(R),norm(P-H0)+norm(Q-K0)+e*norm(H@J-J@K))
        test('direct split with two different signs',lhs,2*tnorm(E(T))+q*norm(Y(T,C,D,X)))
        test('end error in trace',tnorm(E(T)),4*e*T*T*sqrt(n)*norm(X))
def numerical_sums():
    for S in np.geomspace(1,1.e16,30):
        u=np.arange(int(np.ceil(log2(S)))+1)
        test('full comm rows',np.max(np.sum(2.**(-.5*abs(u[:,None]+u[None,:]-log2(S))),axis=1)),8)
        test('boundary rows',np.max(np.sum(2.**(-.5*abs(u[:,None]-u[None,:])),axis=1)),8)
    for j in [0.,.1,1.,2.,5.,9.,33.55,51.,120.,232.,350.]:
        T=2.**j
        L=np.arange(1,int(np.ceil(j/2))+1)
        phis=2.**(L-.5*j)
        S=T*2.**(-np.arange(int(j)+120,dtype=float))
        a=b=c=0.
        for phi in phis:
            a+=np.sum((T/S)*(S**.75+np.sqrt(S/phi)+phi*S)*np.minimum(S*np.sqrt(phi),np.sqrt(S/phi)))
            b+=sqrt(T/phi)
            c+=np.sqrt(phi)
        test('sum in S and phi',a,512*T**1.5)
        test('root norms of bands',b,3*T**.75)
        test('dyadic scales',c,5.)
    for val in [1.,1.e-3,1.e-19,1.e-42]:
        for a in [1.,.3,.05,val]:
            for b in [1.,.23,.08,val]:
                A=max(a,b)
                T=1/(4*A)
                test('block square cost',4/(a*b)*4*2*min(a,b)*2**80*T**-.5,2**90/sqrt(A))
                test('block trace cost',2/sqrt(a*b)*2*2*sqrt(a*b)*2**90*sqrt(T),2**96/sqrt(A))
    inequalities=[
        (8*2*2*8,2**16),(2*32*2**18*2**8,2**36),(48*2**16,2**24),
        ((2**36+2**24)*8+2**14,2**44),(4*2**43*2+16,2**50),
        (2*2**25+2**13*2**12,2**32),
        (2*pi*(1+(pi/4)**2)*2**14,2**18),(2**18/2**24,1/8),
        (8*pi*2**16*2**24,2**50),(2*2**32*2**25,2**60),
        (16*(1+3)+24+5+20,512),(64*(1024*2**90+32*2**96),2**120),
        (2**120,2**240/32)]
    for i,(v,b) in enumerate(inequalities):
        test('constant arithmetic '+str(i+1),v,b)
if __name__=='__main__':
    derivs()
    commutators()
    mixed()
    numerical_sums()
    for k,(n,r) in sorted(stats.items()):
        print(f'{k:46s} {n:5d} max ratio {r:.8g}')
    print('PASS')
