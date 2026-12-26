"""Check the energy-integrated inequalities and the 2+1 tensor argument."""
import os
for s in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from scipy.linalg import norm, eigvalsh
rng=np.random.default_rng(64784)

def herm(n):
    v=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    v+=v.conj().T
    return v/norm(v,2)
def pencils():
    # Opposite coordinate velocities, including extremely small ones.
    p=np.array([.0002,.071,.32,.67])
    q=-np.array([.00005,.04,.1,.35,.7])
    S=herm(len(p))*.015+np.diag(p*p+.4)
    T=herm(len(q))*.015+np.diag(q*q+.4)
    F=rng.normal(size=(len(p),len(q)))+1j*rng.normal(size=(len(p),len(q)))
    D=2*(p[:,None]-q)
    beta=-np.kron(S,np.eye(len(q)))+np.kron(np.eye(len(p)),T.T)
    e,R=np.linalg.eigh(beta/np.sqrt(D.ravel()[:,None]*D.ravel()))
    orig=R/np.sqrt(D.ravel()[:,None])
    wt=np.sum(abs(F)**2/D)
    err=norm((orig.T.conj()*D.ravel())@orig-np.eye(len(e)))
    print('joint surface orthogonality',err,'Bessel sum ratio',norm(orig.T.conj()@F.ravel())**2/wt)
    assert err<1.e-10
    ratios=[]
    for t in [.001,.015,.045]:
        E=np.linspace(.23,.78,233)
        x=np.linspace(-.02,.02,203)
        a,U=np.linalg.eigh(S+(x[:,None,None]*2)*np.diag(p))
        b,V=np.linalg.eigh(T+(x[:,None,None]*2)*np.diag(q))
        ce=abs(U.swapaxes(1,2).conj()@F@V)**2
        A=1/(abs(a[:,:,None]-(E-x[:,None]**2)[:,None,:])+t)
        B=1/(abs(b[:,:,None]-(E-x[:,None]**2)[:,None,:])+t)
        result=np.sum((A@B.swapaxes(1,2))*ce)*(x[1]-x[0])*(E[1]-E[0])
        lim=wt*(2*np.log(1+8/t))**2
        ratios.append(result/lim)
    print('joint weighted integral / bound',ratios)
    assert max(ratios)<1.
def cells():
    for d in (1,2,3):
        rad=.025
        n=900
        p=rng.uniform(-1.,1.,(n,d))
        p/=np.linalg.norm(p,axis=1)[:,None]
        E=rng.uniform(.25,.75)
        delta=.0008
        t=.00012
        p*=np.sqrt(E+rng.uniform(-.002,.002,(n,1)))
        p=abs(p)
        n0=np.ones(d)/np.sqrt(d)
        test=0.
        for j in range(18):
            m=24
            q=p[j*m:j*m+m]
            z=rng.normal(size=d)
            z-=n0*(z@n0)
            z*=rad/(5*max(norm(z),1.))
            H=np.diag(((q+z)**2).sum(axis=1)-E)+delta*herm(m)
            diag=2*q@n0
            assert min(diag)>.4
            def f(x):return eigvalsh(H+np.diag(diag*x+x*x))
            assert max(f(-rad/2))<-t/3 and min(f(rad/2))>t/3
            value=np.linspace(-rad/2,rad/2,161)
            test+=np.array([np.sum(abs(f(x))<t/3) for x in value]).sum()*(value[1]-value[0])
        print('d',d,'mesh crossing count / conservative lower',test/(18*24*2*t/15))
        assert test>18*24*2*t/15
        # Geometry in the opposite-sign coordinate, after division by its difference.
        for u in (1.e-7,.01,.5,1.3,6.):
            a=np.linspace(-min(u,2.),0.,101,endpoint=False)
            a+=.5*(a[1]-a[0])
            weight=1/(2*(abs(a)+abs(a+u)))
            assert weight.mean()*min(u,2)<=.5*(1+1.e-14)
def bands():
    d=.04
    K=np.sqrt(.5)
    n=np.arange(-9,10)
    V=np.diag(np.ones(18)*d/2,1)
    V+=V.T
    vals=np.array([eigvalsh(np.diag((2*K*n+y)**2)+V) for y in np.linspace(-K,K,801)])
    s=np.sort(vals.ravel())
    E=np.linspace(.25,.75,20001)
    i=np.searchsorted(s,E)
    g=np.minimum(abs(s[i]-E),abs(s[i-1]-E))
    print('1D Bragg measured gap near 0.5',min(vals[:,1])-max(vals[:,0]))
    for t in (.002,.005,.012):
        print('threshold',t,'sampled length',.5*np.mean(g>t),'t*length/delta^2',t*.5*np.mean(g>t)/d**2)
        assert t*.5*np.mean(g>t)<d*d
    # Nonseparable planar potential with diagonal and axial harmonics, tensorized with one line.
    a=np.array([(x,y) for x in range(-2,3) for y in range(-2,3)])
    jumps=a[:,None]-a
    W=sum(d/8*(np.all(jumps==v,axis=2)+np.all(jumps==-np.array(v),axis=2)) for v in [(1,0),(0,1),(1,1),(1,-1)])
    errs=[]
    for j in range(5):
        k=rng.uniform(-.4,.4,2)
        H=np.diag(((.8*a+k)**2).sum(axis=1))+W
        L=np.diag((2*K*n[7:12]+.11*j)**2)+V[7:12,7:12]
        E=np.sort((eigvalsh(H)[:,None]+eigvalsh(L)).ravel())
        exact=eigvalsh(np.kron(H,np.eye(5))+np.kron(np.eye(25),L))
        diff=max(abs(E-exact))
        x=rng.uniform(.25,.75,100)
        bound=abs(eigvalsh(H)[:,None]-x).min(axis=0)+abs(eigvalsh(L)[:,None]-(1-x)).min(axis=0)
        assert min(bound)+1.e-12>=min(abs(E-1))
        errs.append(diff)
    print('finite nonseparable plane plus line spectrum identity error',max(errs))
    assert max(errs)<1.e-11
if __name__=='__main__':
    pencils()
    cells()
    bands()
    print('PASS')
