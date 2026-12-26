"""Small spin-asymmetric determinant and limit-order checks. Numerical only."""
from graph import Model,close,real_matrix,real_basis,sym_func,norm2,plus,minus,neg,dot
from math import sqrt, pi, log, atan
from itertools import combinations, product
from scipy.linalg import block_diag
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import numpy as np
rng=np.random.default_rng(516110)
alpha=(4/(9*pi))**(1/3)
ra=alpha*(pi**2-6)/(24*pi**3)
rb=alpha*(pi**2-12*log(2))/(4*pi**3)
def f(u):
    if u>100:
        x=u**-2
        return x*(1/3-x*(1/5-x*(1/7-x*(1/9-x/11))))
    return 1-u*atan(1/u) if u else 1.
def S(u):return (1-(2+3*u*u)*f(u))/(1+u*u)
def moment(fn):
    return quad(fn,0,1,epsabs=1e-13,epsrel=1e-12)[0]+quad(fn,1,np.inf,epsabs=1e-13,epsrel=1e-12)[0]
def lambdas(b):
    weights=[(2-b**3)**(1/3)]+([b] if b else [])
    F=lambda u:sum(a*f(u/a) for a in weights)/2
    # substitute u=a*t separately, including in the small-radius summand
    la=alpha/pi**4*sum(moment(lambda t:F(a*t)**2/(1+t*t)**2) for a in weights)
    lb=-3*alpha/pi**4*sum(a*moment(lambda t:F(a*t)*S(t)) for a in weights)
    return la,lb
def verify_limits():
    near=np.array([ra*2**(-7/3),rb*2**(-4/3)])
    close(lambdas(0),near)
    close(lambdas(1),[ra,rb])
    jump=alpha*2**(-1/3)/(8*pi**3)
    close(near.sum()+jump,alpha*2**(-4/3)/(4*pi**3)*(13*pi**2/12-12*log(2)+.5))
    close(lambdas(1.e-8),near+[jump,0],3e-9)
    print("minority radius, direct, insertion, sum")
    for b in [1.,.7,.1,.01,.001,.000001,1e-8,0.]:
        a,c=lambdas(b)
        print("%11g %16.12f %16.12f %16.12f"%(b,a,c,a+c))
    print("exact jump formula evaluated",jump)
def ext_factor(U,X,Y):
    m,n=X.shape
    comb=list(combinations(range(m+n),n))
    idx={x:i for i,x in enumerate(comb)}
    def lift(Z):
        t=np.zeros((len(comb),len(comb)))
        for k,old in enumerate(comb):
            for j,o in enumerate(old):
                for i in range(m+n):
                    tmp=list(old)
                    tmp.pop(j)
                    if i in tmp: continue
                    v=np.searchsorted(tmp,i)
                    tmp.insert(v,i)
                    t[idx[tuple(tmp)],k]+=(-1)**(v+j)*Z[i,o]
        return t
    wedge=lambda B:np.linalg.det(np.vstack([np.eye(n),1j*B])[np.array(comb)])
    f=wedge(X)
    h=wedge(Y).conj()
    u=lift(U)
    z=h@f
    close(z,np.linalg.det(np.eye(n)+Y.T@X))
    return (h@u@f)/z,(h@(u@u-lift(U@U))@f)/z
def trial(hf):
    states=[Model(dim=1,HF=k,cut=4) for k in hf]
    Q=block_diag(*[s.R for s in states])
    loc=np.cumsum([0]+[s.length for s in states])
    N=loc[-1]
    vals=np.zeros((N,N))
    twists={}
    for t,s in enumerate(states):
        for k,L in s.trans.items():
            for i in L:
                a=plus(i,k)
                twists.setdefault(k,[]).append((loc[t]+s.p.index(a)*s.n+s.h.index(i),t,i))
    spin_gaps=np.zeros(N)
    v=states[0].v
    for k,L in twists.items():
        ix=[e[0] for e in L]
        D=np.array([(norm2(plus(i,k))-norm2(i))/2+.03 for _,t,i in L])
        spin_gaps[ix]=D
        s=sym_func(np.diag(D**2)+2*v(k)*np.sqrt(np.outer(D,D)),np.sqrt)/np.sqrt(np.outer(D,D))
        I=np.eye(len(ix))
        T=np.linalg.solve(s+I,s-I)
        A=np.linalg.solve(I-T@T,T)
        b=np.linalg.solve(I+T,T).sum(1)
        close(A,v(k)*(1-b[:,None]-b[None,:])/(D[:,None]+D[None,:]))
        vals[np.ix_(ix,ix)]=T
        eps=lambda t: 1+2*v(k)*np.sum(D/(D**2+t**2))
        close(-.5*v(k)*np.sum(T),quad(lambda t:(np.log(eps(t))-(eps(t)-1))/(2*pi),0,np.inf)[0])
        for x,y in product(range(len(D)),repeat=2):
            d1,d2=D[x],D[y]
            formula=lambda t:v(k)/pi*(t*t+d1*d2)/((d1*d1+t*t)*(d2*d2+t*t)*eps(t))
            close(A[x,y],quad(formula,0,np.inf)[0])
    D=real_matrix(Q.conj().T@np.diag(spin_gaps)@Q)
    T=real_matrix(Q.conj().T@vals@Q)
    V=np.zeros_like(T)
    err=0
    for modes in zip(*[s.modes for s in states]):
        k=modes[0][0]
        assert all(q==k for q,_ in modes)
        e=np.concatenate([U[s.n:,:s.n].ravel() for s,(_,U) in zip(states,modes)])
        V+=v(k)*np.outer(e,e)
        for _ in range(8):
            ls=[]
            x=z=y=r=0
            for s,(_,U) in zip(states,modes):
                n,m=s.n,s.m
                C,H,P=U[n:,:n],U[:n,:n],U[n:,n:]
                X,Y=[rng.normal(size=(m,n))*.11 for j in range(2)]
                u,u2=ext_factor(U,X,Y)
                ls.append(u)
                K=np.linalg.solve(np.eye(n)+Y.T@X,Y.T)
                tr=np.trace
                l=lambda A:tr(K@A)
                F=X@C.T@X
                M=P@X-X@H
                x+=dot(C,X)-l(C)
                y+=l(F)
                z+=l(M)
                r+=tr(K@C@K@C)+dot(C,F)+2*l(X@H@H-C@C.T@X-P@X@H)-2*l(X@C.T@F)
                r+=2*tr(K@C@K@F)+tr(K@F@K@F)-tr(K@M@K@M)
                r-=u2.real+tr(H@H)
            r+=-(x-y)**2+z*z
            r-=sum((a*b).real for j,a in enumerate(ls) for k0,b in enumerate(ls) if j!=k0)
            err=max(err,abs(r))
            close(r,0)
    close(D@T+T@D,(np.eye(N)-T)@V@(np.eye(N)-T))
    print("HF squared radii",hf,"max determinant identity residual",err)
def ramps_and_crossover():
    x,w=leggauss(100)
    def R(q,u):
        h=q/2
        t=(x+1)/2
        s=abs(1-h)+(1+h-abs(1-h))*t
        a=(1-(s-h)**2).clip(min=0)/(4*h)
        return (0 if h>=1 else (1-h)*f(u/(1-h)))+min(1,h)*np.dot(w,a*s/(s*s+u*u))
    for _ in range(500):
        q,u,g=10**rng.uniform(-3,1,3)
        a=2**(1/3)
        direct=a/2*R(q/a,u/a)
        close(4*g/(pi*q*q)*direct,4*(2**(-4/3)*g)/(pi*(q/a)**2)*R(q/a,u/a))
        # The remaining powers of g, q and the positive-variable Jacobian
        # with the dimensionless signed P arbitrarily prescribed per row.
        v=np.sin(q-u)
        qr,ur=q/a,u/a
        gr=g/(2*a)
        ringweight=lambda x,q,g:q**3/g**2*(np.log1p(x)-x)
        inv=lambda g,q,L:1/(1+4*g/(pi*q*q)*L)
        xone=4*g/(pi*q*q)*direct
        xbal=4*gr/(pi*qr*qr)*R(qr,ur)
        close(a*a*ringweight(xone,q,g),ringweight(xbal,qr,gr)/2,1.e-8)
        close(a*a*g*direct/q*inv(g,q,direct)*v/2,
              gr*R(qr,ur)/qr*inv(gr,qr,R(qr,ur))*v,1.e-11)
        b=rng.uniform(.000001,1.)
        delta=b*(R(q/b,u/b)-f(u/b))
        assert abs(delta)<=3*min(b,q*q/b)
    # Normal flux on faces along a Hamiltonian path of subcells.
    for m in [2,3,4,5,11]:
        for extra in [0,1,m**2//2,m**3//2,m**3-1]:
            d=np.arange(m**3+1)*extra/m**3
            flux=np.floor(d)-d
            assert np.max(abs(flux))<=1 and flux[0]==flux[-1]==0
            close(np.diff(flux),np.diff(np.floor(d))-extra/m**3)
            assert np.max(np.diff(np.floor(d)))<=1
    print("response and ring/insertion scaling, cutoff bounds and filler flux passed")
if __name__=="__main__":
    verify_limits()
    for h in [(1,0),(0,),(1,1)]:
        trial(h)
    ramps_and_crossover()

