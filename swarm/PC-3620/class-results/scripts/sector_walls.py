"""Check angular strips, rank removal, weighted norm transfer and radial logarithms."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.linalg import norm, null_space
rng=np.random.default_rng(33374)

def hs(A):
    return (abs(A)**2).sum()

def profile(n):
    # A banded test along the coordinate normal to the interface.
    z=np.arange(n)-(n-1)/2
    f=.34*rng.uniform(-1,1,n)
    V=np.zeros((n,n),complex)
    for step in range(1,5):
        v=rng.normal(size=n-step)+1j*rng.normal(size=n-step)
        V+=np.diag(v,step)
    V+=V.conj().T
    V/=norm(V,2)
    cross=(z[:,None]*z<0)
    return f,V,z,cross

def trial(d,t,n):
    Y=np.log(2/d)
    nsteps=int(np.ceil(4*Y))
    f,V,z,cross=profile(n)
    T=abs(f)+t
    m=T**-.5
    Vin=d*V*(~cross)
    Vout=d*V*cross
    D=np.diag(f)-Vin
    outer=np.abs(z)<=(nsteps+1)*4
    B=(outer*m)[:,None]*Vin*(outer*m)[None,:]
    B0=m[:,None]*Vout*m[None,:]
    E,U=np.linalg.eigh(D)
    R0=(abs(E)+t)**-.5
    R=(U*R0)@U.conj().T
    l,W=np.linalg.eigh(B)
    high=abs(l)>1/8
    big=W[:,high].conj().T
    rb=high.sum()
    assert rb<=64*hs(B)
    masks=[(np.abs(z)<=(j+1)*4).astype(float) for j in range(nsteps+1)]
    for j in range(nsteps):
        assert norm(masks[j][:,None]*Vin*(1-masks[j+1]))<1.e-12
    # The constraints split by energy interval. Work in orthogonal spectral coordinates.
    P=[]
    total=0
    worst=0.
    ratio=0.
    shell=np.maximum(np.ceil(np.log2(abs(E)/t)),0).astype(int)
    ns=shell.max()+1
    for k in range(ns):
        J=shell==k
        if not np.any(J):continue
        u=t*2**k
        A=U[:,J]
        rhs=(A*R0[J])
        C=np.vstack([(big*(np.sqrt(T)*mask))@rhs for mask in masks[1:]])
        G=null_space(C,rcond=1.e-11)
        total+=J.sum()-G.shape[1]
        P.append(A@G)
        if G.shape[1]:
            Y0=rhs@G
            Y1=np.linalg.qr(Y0,mode='reduced')[0]
            weights=np.array([norm((np.sqrt(T)*mask)[:,None]*Y1,2) for mask in masks])
            ratio=max(ratio,np.max(weights[:-1]/(3*np.sqrt(u)+.25*weights[1:])))
            assert weights[0]<=5*np.sqrt(u)
            worst=max(worst,weights[0]/np.sqrt(u))
    G=np.hstack(P)
    print('delta',d,'t',t,'rank>1/8',rb,'constraint codimension',total,'good dimension',G.shape[1])
    assert total<=ns*nsteps*rb and total+G.shape[1]==n and ratio<1.00001
    if G.shape[1]==0:return
    L=(np.sqrt(T)*masks[0])[:,None]*(R@G)
    X=R@Vout@R
    comp=G.conj().T@X@G
    proj=G@G.conj().T
    rank=np.linalg.matrix_rank(X-proj@X@proj,tol=1.e-9)
    print('   max one-step ratio %.5g local norm/sqrt(u) %.5g transfer/sqrt(Y) %.5g remainder rank %d'%(ratio,worst,norm(L,2)/np.sqrt(Y),rank))
    assert rank<=2*total and norm(L,2)<=16*np.sqrt(Y)
    assert norm(comp-L.conj().T@B0@L)<1.e-10
    assert hs(comp)<=norm(L,2)**4*hs(B0)*(1+1.e-9)+1.e-12

def geometry():
    # Direct evaluation of the two-shell logarithmic integral. Integrate height exactly.
    from scipy.integrate import quad
    for d in (1.e-2,1.e-4):
        t=d*d
        y=np.log(2/d)
        for q in (t/20,t,5*t,np.sqrt(d),.22,1.97):
            for mu in (1-d*.8,1+d*.6):
                def prim(z):return np.sign(z)*np.log1p(abs(z)/t)
                def fun(a):
                    r=np.sqrt(a+mu)
                    return np.pi*(prim(a+q*q+2*q*r)-prim(a+q*q-2*q*r))/(2*q*(abs(a)+t))
                rr=[(abs(np.sqrt(mu)+s*q))**2-mu for s in (-1,1)]
                qpts=sorted(set([-.3,.3,0.]+[v for v in rr if -.3<v<.3]+[v for v in [t,-t] if abs(v)<.3]))
                vpts=[prim(x) for x in qpts]
                def logfun(v):
                    a=np.sign(v)*t*np.expm1(abs(v))
                    return fun(a)*(abs(a)+t)
                z=sum(quad(logfun,u,v,limit=500,epsrel=1.e-9)[0] for u,v in zip(vpts[:-1],vpts[1:]))
                assert z<200*y*y/max(q,t)
            print('d',d,'q',q,'radial integral scaled',z*max(q,t)/y**2)
    for R in (.002,.08,.2):
        Z=rng.normal(size=(200000,3))
        Z/=np.linalg.norm(Z,axis=1)[:,None]
        d1=abs(Z[:,1])<R
        p=np.array([0.,1.,0.])
        p2=p+np.array([.8*R,0.,0.])
        cross=(Z@p)*(Z@p2)<=0
        assert np.all(~cross|d1)
        print('wall thickness %.5g sampled belt prob %.5g crossing %.5g'%(R,d1.mean(),cross.mean()))
        assert d1.mean()<1.15*R

if __name__=='__main__':
    for pars in [(.002,4.e-6,216),(.009,2.e-4,236),(.015,1.e-3,264),(.045,.002,196)]:
        trial(*pars)
    geometry()
    print('PASS')
