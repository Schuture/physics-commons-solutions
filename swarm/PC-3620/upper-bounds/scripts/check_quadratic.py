#!/usr/bin/env python3
"""Finite tests for the transport estimate with quadratic perturbations."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
from math import pi
import numpy as np
from scipy.linalg import eigh,expm,block_diag,norm
rng=np.random.default_rng(486291)
def randh(m):
    h=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
    h=h+h.conj().T
    return h/norm(h,2)
stats={}
def ck(name,x,y):
    assert x<=y+2e-10*max(1,abs(y)),(name,x,y)
    if y>1e-14:
        c,t=stats.get(name,(0,0))
        stats[name]=(c+1,max(x/y,t))
def eq(name,x,y,tol=2e-10):
    ck(name,norm(x-y),tol*max(1,norm(y)))
def maps(z,N):
    w=z/(1+np.sqrt(1-z)*np.sqrt(1+z))
    # preserve the upper bank also on the branch cut
    if np.imag(z)==0 and abs(z)>1: w=1/z.real+1j*np.sqrt(1-1/abs(z)**2)
    a=(1-1/N)**2
    g=z+w/(1+a*w*w)
    h=g*(1-(-w*w)**N)**2
    return w,g,h
def model():
    pts,weights=np.polynomial.legendre.leggauss(240)
    for N in [2,4,9,16,33]:
        for t in pts:
            z=.5*t
            w,g,h=maps(z+0j,N)
            eq('inverse branch',2*w/(1+w*w),z)
            gp=((maps(z+1.e-6+0j,N)[1]-maps(z-1.e-6+0j,N)[1]).real)/2.e-6
            ck('real slope lower',1.,gp)
            ck('real slope upper',gp,2.)
            ck('real approximation',abs(g-h)+abs(g*g-h*h),16*2.**(-2*N))
        integ=0.;scaled=0.
        for a,b in [(0,1/N),(1/N,pi/2)]:
            for p,wt in zip(pts,weights):
                theta=(b+a+(b-a)*p)/2
                x=1/np.cos(theta)
                w,g,h=maps(x+0j,N)
                ck('exterior lower density',np.sin(theta)/(4*(1/N+N/x**2)),g.imag)
                ck('exterior cutoff',abs(h),8*min(x,N**2/x))
                integ+=wt*(b-a)*x**2*np.sin(theta)*(abs(h)**2+abs(h)**4)/g.imag
                scaled+=wt*(b-a)*x**2*np.sin(theta)*(abs(h/N)**2+abs(h/N)**4)/g.imag
        ck('scaled boundary weight inner + outer',scaled,2.**20)
        ck('two cuts scalar integral',integ,2.**20*N**4)
        for z in (rng.normal(size=50)+1j*rng.uniform(0,10,size=50)):
            w,g,h=maps(z,N)
            ck('disk bound',abs(w),1.)
            ck('upper half disk',z.imag,g.imag)
            eq('inverse branch',2*w/(1+w*w),z)
            ck('bound on h',abs(h),16*N)
from itertools import combinations
def lift(M,k):
    n=len(M)
    basis=list(combinations(range(n),k))
    A=np.zeros((len(basis),len(basis)),complex)
    for col,J in enumerate(basis):
        for l,u in enumerate(J):
            for j in range(n):
                R=list(J);R[l]=j
                if len(set(R))<k: continue
                row=basis.index(tuple(sorted(R)))
                A[row,col]+=(-1)**sum(p>q for i,p in enumerate(R) for q in R[i+1:])*M[j,u]
    A-=np.eye(len(A))*A[0,0]
    return A
def cuts():
    nodes,weights=np.polynomial.legendre.leggauss(280)
    for trial in range(10):
        n=5
        v=np.array([1.2,.3,.3,-.6,-1.8])
        V=np.diag(v)
        d=np.diag(rng.uniform(-1.,1.,size=n))
        a,b,c=[.25*randh(n) for j in range(3)]
        mass=sum(norm(e)**2 for e in [a,b,c])
        N=int(rng.integers(2,7));S=rng.uniform(.5,3)
        def loss(z):
            w,g,h=maps(z,N)
            M=d+2*g*V+a+h*b+h*h*c
            I=(M-M.conj().T)/(2j)
            vals=eigh(I,eigvals_only=True)[::-1]
            cost=0.;ly=0.;flow=0.
            for k in [1,3,4]:
                f=v[k-1]-v[k]
                bound=S*(np.sum(vals[:k])-np.trace(I[:k,:k]).real)
                ck('nonnegative excess',0.,bound)
                ly+=f*bound
                if abs(z)<=2:
                    if g.imag==0:
                        U=expm(-1j*S*M)
                        zlog=np.linalg.slogdet(U[:k,:k])[1]
                    else:
                        zlog=np.log(abs(expm(-1j*S*lift(M,k))[0,0]))
                    ck('minor versus excess',zlog,bound+1.e-7)
                    cost+=f*zlog
                    if g.imag==0:
                        flow+=f*norm(U[k:,:k])**2
            if g.imag>1.e-10:
                bound2=S*norm(I-2*g.imag*V)**2/(4*g.imag)
                ck('weighted cut excess + roundoff',ly,bound2+1e-12)
                eq('cut trace identity',ly+S*norm(vals-2*g.imag*v)**2/(4*g.imag),bound2,1.e-9)
            elif abs(z)<=1:
                ck('loss on real interval',flow,-2*cost)
            return cost,ly
        integral=0.;tail=0.;comm=0.
        for z,wt in zip(nodes,weights):
            real=complex(z,0)
            integral-=wt*loss(real)[0]
            x=.5*z
            U=expm(-1j*S*(d+2*x*V+a+x*b+x*x*c))
            comm+=.5*wt*norm(V@U-U@V)**2
            arg=pi/4*(1+z)
            tail+=pi/4*wt*np.sin(arg)/np.cos(arg)**2*sum(loss(sign/np.cos(arg)+0j)[1] for sign in [1,-1])
        ck('harmonic estimate with tails',integral,pi*S/2*norm(np.triu(a,1))**2+tail+1.e-5)
        ck('quadratic transport',comm,2.**34*N**4*S*mass)
        # Evaluate large imaginary minors on the exterior power to avoid overflow.
        from itertools import combinations
        for k in [1,3]:
            basis=list(combinations(range(n),k))
            targets=sum(abs(a[i,j])**2/(v[i]-v[j]) for i in range(k) for j in range(k,n))
            y=1.e6
            w,g,h=maps(1j*y,N)
            M=d+2*g*V+a+h*b+h*h*c
            A=lift(M,k)
            f=expm(-1j*S*A)[0,0]
            eq('minor at infinity',-2*y*np.log(abs(f)),S*targets,1.e-2)
def rescaling():
    for N in (2,5,12,30):
        n=5
        d=np.diag(rng.uniform(-1.,1.,size=n))
        v=np.diag(rng.uniform(-4.,4.,size=n))
        S=rng.uniform(.5,3.)
        b0,b1,b2=[.5*randh(n) for j in range(3)]
        mass=norm(b0)**2+norm(b1)**2+norm(b2)**2
        cost=0.
        for i in range(N):
            c=(i+.5)/N-.5
            D=N*(d+2*c*v)
            a=N*(b0+c*b1+c*c*b2)
            b=N*(b1+2*c*b2)
            g=N*b2
            m=norm(a)**2+norm(b)**2+norm(g)**2
            ck('local coefficient norm',m,9*N**2*mass)
            cost+=m*(S/N)/N
            for u in np.linspace(-.5,.5,5):
                y=c+u/N
                W=expm(-1j*S*(d+2*y*v+b0+y*b1+y*y*b2))
                Z=expm(-1j*S/N*(D+2*u*v+a+(u/N)*b+(u/N)**2*g))
                eq('rescaled interval evolution',W,Z)
                w0,g0,h0=maps(u+0j,N)
                h0=h0.real
                v0=g0.real
                Z0=expm(-1j*S/N*(D+2*v0*v+a+(h0/N)*b+(h0/N)**2*g))
                Z1=expm(-1j*S/N*(D+2*v0*v+a+(v0/N)*b+(v0/N)**2*g))
                ck('scaled approximation in evolution',norm(Z1-Z0),16*S/N*2.**(-2*N)*np.sqrt(m))
        ck('sum over local intervals',cost,9*N*S*mass)
def curl(p):
    x,y,z=p
    return 1j*np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
def pressure():
    L=4
    for case in ['scalar','vector']:
        for _ in range(14):
            p=rng.uniform(-1.,1.,size=(L,3))
            delta=.01
            U=randh(L)
            vec=case=='vector'
            m=L*(3 if vec else 1)
            M=np.eye(m)+delta*(np.kron(U,np.eye(3)) if vec else U)
            w,r=eigh(M);R=(r*w**-.5)@r.conj().T
            def matrices(x):
                q=p+np.array([x,0,0])
                D=(q*q).sum(1)
                if not vec: return R@np.diag(D)@R,np.diag(D),np.eye(L)
                C=block_diag(*map(curl,q))
                Q=block_diag(*[np.outer(u,u)/np.dot(u,u) for u in q])
                eq('free curl decomposition',C@C,np.diag(D.repeat(3))@(np.eye(m)-Q))
                F=C@R@R@C
                eq('electric and magnetic spectra',eigh(F,eigvals_only=True),eigh(R@C@C@R,eigvals_only=True))
                A=F+np.diag(D.repeat(3))@Q
                return A,np.diag(D.repeat(3)),Q
            x=rng.uniform(-.3,.3)
            A,D,Q=matrices(x)
            Ap=(matrices(x+1)[0]-matrices(x-1)[0])/2
            App=matrices(x+1)[0]+matrices(x-1)[0]-2*A
            P=np.diag(np.repeat(p[:,0]+x,3 if vec else 1))
            ck('zeroth perturbation',norm(A-D,2),512*delta)
            ck('first perturbation',norm(Ap-2*P,2),512*delta)
            ck('second perturbation',norm(App-2*np.eye(m),2),512*delta)
            if vec:
                eq('longitudinal first derivative',Q@(Ap-2*P)@Q,np.zeros_like(A))
            # Smooth polynomial pressure Tr f with f(u)=-u^4.
            lam,T=eigh(A); deriv=T.conj().T@Ap@T
            coeff=4*(lam[:,None]**2+np.outer(lam,lam)+lam[None,:]**2)
            rhs=-4*np.dot(lam**3,np.diag(T.conj().T@App@T))-np.sum(coeff*abs(deriv)**2)
            def F(s): return -sum(eigh(matrices(s)[0],eigvals_only=True)**4)
            h=.00025
            eq('trace variation',(F(x+h)+F(x-h)-2*F(x))/h**2,rhs.real,1.e-6)
            residual=norm(A-D,2)
            E=.85
            diag=(abs(T[:,lam<E])**2).sum(1)
            diff=abs(diag-(np.diag(D)<E)*1.)
            for j in range(m):
                ck('projection diagonal mismatch',diff[j],min(1.,(residual/abs(D[j,j]-E))**2))
            i=rng.uniform(1,5)
            ck('time average',1.,2*(1-np.sin(2*i)/(2*i)))
if __name__=='__main__':
    model();cuts();rescaling();pressure()
    for k,(count,t) in stats.items():
        print(f'{k:36} n={count:6d} max ratio={t:.8g}')
