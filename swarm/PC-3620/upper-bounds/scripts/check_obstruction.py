#!/usr/bin/env python3
"""Finite tests of the slow-grating obstruction. No finite truncation proves a band gap."""
import os
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from numpy import pi
import scipy.linalg as la
from scipy.sparse import diags, coo_matrix
from scipy.sparse.linalg import eigsh
rng=np.random.default_rng(771432)
stats={}
def check(k,a,b,tol=1e-10):
    assert a<=b+tol*max(1,abs(b)),(k,a,b)
    n,m=stats.get(k,(0,0))
    stats[k]=n+1,max(m,a/b if b>0 else 0)
def eq(k,a,b,tol=1e-10):
    check(k,la.norm(a-b),tol*max(1.,la.norm(b)),0.)
def d(p):
    return np.sqrt(1.-(p*p).sum(axis=-1))
def P(a):
    return -a/np.sqrt(1.+(a*a).sum(axis=-1))[...,None]
def directional():
    for N in [4,8,40]:
        gamma=1/(1024.*N)
        S=np.stack(np.meshgrid(np.arange(N),np.arange(N)),axis=-1).reshape(-1,2)
        a=np.array([.25,0])+gamma*S
        p=P(a)
        check('sector width',np.max(la.norm(p-P(np.array([.25,0.])),axis=1)),.003)
        i,j=rng.integers(len(a),size=(2,7000))
        keep=i!=j
        check('centres separated',.8,np.min(la.norm(p[i[keep]]-p[j[keep]],axis=1)/la.norm(a[i[keep]]-a[j[keep]],axis=1)))
        M=2000
        scales=10**rng.uniform(-4,-2,(M,1))
        z=rng.uniform(-2,2,size=(M,2))
        aa=a[rng.integers(len(a),size=M)]
        q=P(aa)
        s=scales[:,0]
        L=(aa*z).sum(axis=1)
        y=(z*z).sum(axis=1)+L*L
        D=d(q)+s*L
        exact=y/(D+d(q+scales*z))
        eq('rationalised second difference',s*s*exact,D-d(q+scales*z),1e-14)
        check('Taylor remainder',np.max(abs(exact-y/(2*d(q)))/s),50)
        # slow Fourier signs per group and scaled sup tests
        for n in [N,N*N]:
            c=rng.choice([-1.,1.],n)
            vals=np.zeros(256)
            for k in range(0,n,50):
                block=rng.random((min(n-k,50),256))*2*pi
                vals+=2*c[k:k+50]@np.cos(block)
            check('random-sign sample',np.max(abs(vals)),100*np.sqrt(n*np.log(N)))
            z=rng.uniform(-4,4,size=512)
            check('sign moment',max(np.cosh(z)*np.exp(-.5*z*z)),1.)
def finite_beam():
    # N=3 families and three slow spatial directions (two transverse and one axial).
    # epsilon and the off-resonant spacing are scaled independently to stress both effects.
    N=3
    g=1/(1024*N)
    j,k=1,1
    a=np.array([.25+j*g,k*g])
    p=P(a)
    G2=1/(2*d(p))
    c=np.array([[1.,-1.,-1.],[-1.,1.,1.]])
    M=10
    L=3
    grid=np.stack(np.meshgrid(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(-L,L+1),indexing='ij'),axis=-1).reshape(-1,3)
    n=len(grid)
    ix=np.arange(n).reshape(2*M+1,2*M+1,2*L+1)
    R=[]; C=[]; V=[]
    for t in range(2):
        for m in range(N):
            jump=np.array([int(t==0),int(t==1),m-1])
            for sign in [-1,1]:
                Z=grid+sign*jump
                keep=np.all(abs(Z)<=np.array([M,M,L]),axis=1)
                R.extend(ix[tuple((Z[keep]+np.array([M,M,L])).T)])
                C.extend(np.nonzero(keep)[0]); V.extend(c[t,m]*np.ones(int(keep.sum())))
    R,C,V=map(np.array,(R,C,V))
    l=grid[:,2]
    # oscillator eigenfunction and its energy through degree two
    A=(np.eye(2)+np.outer(a,a))/(2*d(p))
    w,U=la.eigh(A)
    B=(U*np.sqrt(G2/w))@U.T
    eq('Gaussian quadratic identity',B@A@B,G2*np.eye(2))
    E2=np.trace(A@B)
    soft=np.pi*np.array([1.,0.])
    sign=np.cos(grid[:,:2]@soft)
    for eps in [.9,.64,.48]:
        for gap in [100.,800.]:
            K=g*eps**4/gap
            eig=[]; states=[]
            for beta in [np.zeros(2),np.array([.24,-.19]),np.array([-.24,.19])]:
                z=grid[:,:2]+beta
                q=p+K*z
                energy=eps**4*((z*z).sum(axis=1)+(z@a)**2)/(d(p)+K*(z@a)+d(q))
                diag=gap*l+energy
                G=np.sqrt(.5/d(q))
                H=diags(diag)+coo_matrix((-V*G[R]*G[C],(R,C)),shape=(n,n)).tocsr()
                # oscillator transform with beta-dependent gauge
                test=sign*np.exp(-.5*eps**2*np.sum(z*(z@la.inv(B)),axis=1))*(l==0)
                test=test/la.norm(test)
                E=-4*G2+eps**2*E2
                Ehat,Y=eigsh(H,k=1,sigma=E,which='LM',v0=test,tol=2.e-11)
                u=Y[:,0]
                u*=np.sign(u@test)
                eig.append(Ehat[0]); states.append(u)
                check('harmonic energy error',abs(eig[-1]-E),eps**4)
                check('harmonic state overlap',.95,abs(u@test))
                check('off-axis weight',gap*la.norm(u[l!=0]),5.)
                check('eigen residual',la.norm(H@u-eig[-1]*u),1e-7)
                # leading off-resonant elimination
                off=l!=0
                x=u.copy(); x[off]=0.
                residual=(H@x)[off]/(gap*l[off])+u[off]
                check('first elimination step',gap**2*la.norm(residual),20.)
            u=states[1];v=states[2][::-1]
            overlap=abs(u@v)
            check('opposite beam overlap',.83,overlap)
            width=max(eig)-min(eig)
            check('small quasi-momentum variation',width,eps**4/20)
            print(f'eps={eps:.2f} off-resonance={gap:4.0f} modes={n} variation={width:.4g} overlap={overlap:.8f}')
def packets():
    for rep in range(400):
        n=rng.integers(4,11)
        m=rng.integers(n,3*n)
        Q=la.qr(rng.normal(size=(m,m)))[0]
        J=Q[:,:n]
        t=rng.uniform(.05,.1)
        E=np.r_[rng.uniform(-1,1,n)*t,rng.uniform(-5,5,m-n)]
        D=np.sqrt(abs(E)+t)
        B=Q@(D[:,None]*(Q.T@J))/np.sqrt(2*t)
        check('packet graph bound',la.norm(B,2),1.)
        K=rng.normal(size=(m,m))
        V=Q@(D[:,None]*(Q.T@K@Q)*D[None,:])@Q.T
        eq('weighted paired trace',np.trace(B.T@K@B),np.trace(J.T@V@J)/(2*t))
        check('paired first norm',abs(np.trace(B.T@K@B)),sum(la.svdvals(K)))
        check('paired second norm',abs(np.trace(B.T@K@B)),np.sqrt(n)*la.norm(K))
        # Orthonormal columns, perturb the approximate eigenbasis before projection.
        v=J[:,0]+.01*Q[:,-1]
        check('spectral projection error',la.norm((Q.T@v)[abs(E)>t]),la.norm((Q.T@v)*E)/t)
        for z in [.001,.06,.5,2.,7.]:
            a=np.logspace(-6,6,60)
            bound=2*z+2*z*a
            check('mixed cost implication',np.max((bound-(z+a*a*z))/(z+z)),2.)
    for rho in [.001,.004,.03,.3]:
        mu=min(.001,rho/100.)
        d0=1.5+36*mu
        check('mixed cost exponent',(2.5+76*mu)/d0,5/3+rho/2)
        check('large packet amplitude',1/d0,2/3+rho)
        # support and quasimode remainders for sufficiently large powers
        check('relative momentum separation',2*mu,20*mu)
        check('normal form order',15,mu*np.ceil(20/mu))
if __name__=='__main__':
    directional()
    finite_beam()
    packets()
    print('Equality ratios use error divided by tolerance.')
    for k,(n,m) in sorted(stats.items()):
        print(f'{k:42s} n={n:5d} max ratio {m:.8g}')
    print('PASS')
