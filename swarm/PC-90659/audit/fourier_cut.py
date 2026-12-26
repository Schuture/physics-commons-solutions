"""Small finite checks for the Fourier cutoff of the signed spin trace."""
from math import pi, exp, sqrt, log
from itertools import product
import numpy as np
from numpy.linalg import det,norm,eigvalsh,svd
from scipy.special import roots_hermitenorm
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from graph import close
rng=np.random.default_rng(2677331)

def exterior2(A):
    Z=np.zeros((4,4),complex)
    Z[0,0]=1
    Z[1:3,1:3]=A
    Z[3,3]=det(A)
    return Z

def transfers():
    # Two determinants with different real one-body matrices on one slice.
    K=[np.array([[.7,-.5],[-.5,-.6]]),np.array([[1.3,-.35],[-.35,.1]])]
    U=np.array([[1.,.25],[.25,.15]])
    x,w=roots_hermitenorm(8)
    w/=sqrt(2*pi)
    for step in (.02,.001):
        def T(x):
            return np.kron(*[exterior2(np.eye(2)-step*e+1j*sqrt(step)*x*U) for e in K])
        def P(u):
            return sum(q*T(t+u) for t,q in zip(x,w))
        def A(b):
            return np.exp(-b*b/2)*P(1j*b)
        def mod(A,n):
            return norm(svd(A,compute_uv=False),n)
        for n in (2,4,8):
            opt=minimize_scalar(lambda b:-mod(A(b),n),bounds=(-2,2),method='bounded',options={'xatol':1.e-12})
            b0=opt.x
            M=-opt.fun
            close(np.trace(np.linalg.matrix_power(A(b0),n)),M**n)
            worst=0
            for j in range(60):
                b=rng.uniform(-1.5,1.5,n)
                h=rng.uniform(-.7,.7,n)
                mats=[]
                for r,t in zip(b,h):
                    Z=A(r+1j*t)
                    B=A(r)
                    close(B,B.conj().T)
                    assert min(eigvalsh(B))>0.
                    assert mod(Z,n)<=M*np.exp(t*t)
                    if abs(r)<1.:
                        l,S=np.linalg.eigh(P(1j*r))
                        J=S@np.diag(l**-.5)@S.conj().T
                        value=log(norm(J@P(1j*r-t)@J,2))/t**2
                        assert value<.5
                        worst=max(worst,value)
                    mats.append(Z)
                z=np.trace(np.linalg.multi_dot(mats))
                assert abs(z)<=np.prod([mod(Ai,n) for Ai in mats])+1.e-11
                assert abs(z)<=M**n*np.exp(np.sum(h*h))+1.e-11
            print("step, slices, optimizing real b, M, max sandwich log/h^2",step,n,b0,M,worst)
        # signed integral restricted to a nontrivial frame, versus its Fourier norm
        # in two slices. Quadrature is only a test here.
        xg,wg=roots_hermitenorm(145)
        wg/=sqrt(2*pi)
        v=np.array([T(t) for t in xg])
        tr=np.einsum('iab,jba->ij',v,v)
        a,b=np.meshgrid(xg,xg,indexing='ij')
        opt=minimize_scalar(lambda z:-mod(A(z),2),bounds=(-2,2),method='bounded')
        phase=np.exp(1j*opt.x*(a+b))
        M=opt.fun**2
        close(wg@(phase*tr)@wg,M)
        ang=.73
        c,d=np.cos(ang),np.sin(ang)
        R=5.
        H=[a,b,c*a+d*b,c*b-d*a]
        def tail(y):
            z=np.clip(y-R,0,1)
            return z**3*(10-15*z+6*z*z)
        restricted=np.prod([1-tail(y)-tail(-y) for y in H],axis=0)
        val=wg@(restricted*phase*tr)@wg
        assert abs(val)>.5*M
        assert wg@(restricted*np.abs(tr))@wg>.5*M
        print("signed ratio after scalar cutoffs, absolute ratio",val.real/M,wg@(restricted*np.abs(tr))@wg/M)
        # Inclusion-exclusion and the cost in imaginary arguments.
        checks=0
        for eps in product([-1,0,1],repeat=len(H)):
            k=sum(abs(e) for e in eps)
            if k==0:continue
            coeff=sum(e*y for e,y in zip(eps,H))
            assert wg@(coeff*coeff)@wg<=2*k+1.e-10
            t=R/4
            # on a shifted measure the scalar tail factor is bounded by exp(-t R)
            terms=[tail(e*y)*np.exp(-t*e*y) for e,y in zip(eps,H) if e]
            assert np.prod([max(a0.max(),0) for a0 in terms])<=np.exp(-k*t*R)
            checks+=1
        print("frame subset checks",checks)
        # Alternative continuous cutoff, both signs, B'=4 here.
        for R in (5.,9.):
            t=R/8.
            q=exp(-R*R/16.)
            G=H+[-y for y in H]
            arr=[np.exp(np.minimum(2*t*(y-R),0)) for y in G]
            for y,l in zip(G,arr):
                close(l,np.exp(t*(y-R))*np.exp(-t*np.abs(y-R)))
            pr=np.prod([1-l for l in arr],axis=0)
            cst=wg@(pr*phase*tr)@wg
            assert abs(cst-M)<=((1+q)**len(G)-1)*M
            sum_cost=0.
            for eps in product([0,1],repeat=len(G)):
                k=sum(eps)
                if not k:continue
                term=wg@(np.prod([l for e,l in zip(eps,arr) if e],axis=0)*phase*tr)@wg
                sum_cost+=abs(term)
                assert abs(term)<=M*q**k+1.e-15
            assert sum_cost<=M*((1+q)**len(G)-1)
            print("min exponential R, ratio, cost/M, bound",R,cst.real/M,sum_cost/M, (1+q)**len(G)-1)

def reflect():
    def trace(xs):
        return abs(np.trace(np.linalg.multi_dot(xs)))
    def adj(xs):
        return [x.conj().T for x in xs[::-1]]
    for n in (2,4,6,8,12,18):
        worst=0
        for it in range(32):
            m=n//2
            X=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(n)]
            run=[X[0]]
            for k in range(1,m+1):
                r=run+adj(run)
                close(r,[(X[0] if i%2==0 else adj(X[:1])[0]) for i in range(2*k)])
                run=r[:k+1]
            a,b=X[:m],X[m:]
            assert trace(X)**2<=trace(a+adj(a))*trace(b+adj(b))*(1+1.e-12)
            best=max(trace([x,x.conj().T]*m) for x in X)
            worst=max(worst,trace(X)/best)
            assert worst<=1+1.e-12
        print("reflection length and maximum trace ratio",n,worst)

def tails():
    for x in (0.,.1,.4,2.,7.):
        opts={} if x==0 else {"weight":"cos","wvar":2*pi*x}
        m=quad(lambda t:4/(1+(2*pi*t)**2),0,np.inf,epsabs=1.e-12,limit=300,**opts)[0]
        close(m,exp(-abs(x)))
        print("Cauchy characteristic",x,m)
    # Fourier transform L1 estimate for exp(-L*x) times one smooth step.
    # Use the closed expression from integrating the derivative of the step.
    for L in (1.,2.,5.,10.):
        def four(s):
            z=L+1j*s
            return (60*(z*z-6*z+12)-60*np.exp(-z)*(z*z+6*z+12))/z**6
        for s in (.01,.5,4.,12.):
            val=quad(lambda x: exp(-L*x)*np.cos(s*x)*x**3*(10-15*x+6*x*x),0,1)[0]+(np.exp(-L-1j*s)/(L+1j*s)).real
            close(four(s).real,val)
        mass=quad(lambda y:abs(four(y)),0,1.e3,epsabs=1.e-11,limit=300)[0]/pi
        assert mass<10*(1+L)**2
        print("L, truncated L1 norm in Fourier inversion",L,mass)

def frames():
    # A partial Fourier rectangular grid, with repeated real/imag constraints.
    for R,T in ((1,2),(2,1),(3,3)):
        space=np.array(list(product(range(-R,R+1),repeat=3)))
        freqs=np.array([(*q,t) for q in space if R**2/4<q@q<=R**2 for t in range(-T,T+1) if abs(t)*2>T])
        grid=np.array(list(product(range(2*R+1),range(2*R+1),range(2*R+1),range(2*T+1))))
        psi=np.exp(2j*pi*((grid/np.array([2*R+1]*3+[2*T+1]))@freqs.T))/sqrt(len(grid))
        close(psi.conj().T@psi,np.eye(len(freqs)))
        y=rng.normal(size=len(freqs))+1j*rng.normal(size=len(freqs))
        v=1./norm(freqs[:,:3],axis=1)
        assert norm(psi@(y*v))<=norm(y)*2/R+1.e-11
        print("sample grid size, shell cardinality, largest column norm",len(grid),len(freqs),norm(psi*v,axis=0).max())

if __name__=='__main__':
    transfers()
    reflect()
    tails()
    frames()
    print('PASS (numerical only)')
