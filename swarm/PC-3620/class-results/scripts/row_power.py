"""RMS dependent angular estimates. Magnitudes and cube sizes enlarged."""
import numpy as np
from numpy.linalg import norm,eigh,svd
from scipy.linalg import block_diag
rng=np.random.default_rng(4659)
def hs2(x):
    return (abs(x)**2).sum(axis=(-1,-2))

def finite():
    # Two directions near a diameter. A transfer joins matched rows.
    n=9
    P=rng.normal(0,.006,(n,3))
    P[:,0] += 1.
    Q=P.copy()
    Q[:,0] -= 2.
    q=P[0]-Q[0]
    d=.01
    u=.0007
    a=.014
    V=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    V=(V+V.conj().T)
    V -= np.diag(np.diag(V))
    V /= norm(V,2)
    y,z=np.meshgrid(np.linspace(-.002,.002,5),np.linspace(-.002,.002,5))
    shifts=np.stack(np.meshgrid(np.linspace(-a,a,241),
             np.linspace(-.002,.002,5),np.linspace(-.002,.002,5),indexing='ij'),
             axis=-1).reshape((-1,3))
    I=np.eye(n)
    for rho in (.9,.23,.05):
        T=rho*V
        S=norm(T,axis=1).max()
        def analyse(P,v):
            F=((P[None,:,:]+shifts[:,None,:])**2).sum(axis=-1)-1
            D=I*F[:,:,None]-d*T
            l,A=eigh(D)
            E=(A*(abs(l)<v)[:,None,:])@A.conj().transpose(0,2,1)
            ep=hs2(E)  # per shift
            row=norm(E,axis=1)**2
            tv=norm(E@T,axis=1)**2
            use=(abs(F)>2*v)&(tv>1e-13)
            ratio=(row*abs(F)**2/(4*d*d*np.maximum(1e-15,tv)))[use]
            # Integrated rank of a crossing and normalization
            assert ep.mean()>v/(10*a)
            assert len(ratio) and ratio.max()<=1+1e-8
            print('  row ratios %.4f, count*a/v %.4f'%(ratio.max(),ep.mean()*a/v))
            # Cubes represented by a line average. Enlarge distant shells.
            ec=E.reshape(241,25,n,n).mean(axis=0)
            assert norm(ec,2,axis=(1,2)).max()<5*v/a
            radial=abs(F)>3*d*S+2*v
            rms=(row*radial).reshape(241,25,n).mean(axis=0)
            assert rms.max()<1.5*v/a
            return E,row,F
        print('RMS %.4f'%S)
        E,re,fe=analyse(P,min(u,d*S))
        E2,rf,ff=analyse(Q,min(.81*u,d*S))
        # A block of a single coefficient estimated via rank-one columns.
        trace=svd(E@E2,compute_uv=False).sum(axis=-1)
        test=(re*rf)**.5
        assert np.all(trace<=test.sum(axis=1)+2e-11)
        print('  one shift trace mean %.5g <= %.5g'%(trace.mean(),test.sum(axis=1).mean()))
        # Finitely many outside labels with the longitudinal eigenvalue -1.
        U=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))*S/np.sqrt(8*n)
        B=np.diag(np.array([-.33,.4,-1.]*3))
        t=.0001
        D=np.diag(fe[0])-d*T
        lam,A=eigh(D)
        R=(A/np.sqrt(t+abs(lam)))@A.conj().T
        O=B-.5*d*T
        C=-d*d*U@np.linalg.solve(O,U.conj().T)
        x=rng.normal(size=n)
        y=d*np.linalg.solve(O,U.conj().T@x)
        h=np.block([[D,-d*U],[-d*U.conj().T,O]])
        assert norm(h@np.r_[x,y]-np.r_[(D+C)@x,np.zeros(n)])<1e-10
        assert svd(R@C@R,compute_uv=False).sum()<4*d*d*hs2(R@U)

def high():
    # A radial splitting with cube centre frozen.
    n=10
    p=np.zeros((n,3))
    p[:,0]=1
    p[:,1:]=rng.normal(size=(n,2))*.025
    u,v=.0001,.000012
    F0=(p*p).sum(axis=1)-1
    T=rng.normal(size=(n,n))
    T=(T+T.T)
    T/=norm(T,2)
    win=np.nonzero(F0>4*u)[0]
    near=np.nonzero(F0<u)[0]
    if not len(near):
        p[0]=[1.,0,0]
        F0=(p*p).sum(axis=1)-1
        win=np.nonzero(F0>4*u)[0]
    F0[0]=0
    F=F0+2*np.linspace(-u/3,u/3,4001)[:,None]*p[:,0]
    D=np.eye(n)*F[:,:,None]-u*.3*T
    E,A=eigh(D)
    peak=0
    for j in win:
        den=abs(F0[j])
        X=(abs(A[:,j,:])**2*(abs(E)<=v)).sum(axis=1)
        test=X.mean()*u/v*(den/u)**2
        assert test<8
        peak=max(test,peak)
    print('far row average scaled %.6g'%peak)
    assert peak>0

def shells():
    # The fixed-shift volume and compensation factors after radial sorting.
    s=.002
    levels=s*2.**np.arange(8)
    for L in levels:
        for J in levels:
            R=np.array([L,J])
            assert (min(1,s/L)*min(1,s/J)*L*J/min(R))<=s*(1+1e-12)
            assert (s/L)**2*(s/J)**2*L*J<=s*s*(1+1e-12)
    samples=rng.uniform([.4,0],[1.6,.4],(200000,2))
    z,x=samples.T
    a=z*z+x-1
    b=(z-2)**2+x-1
    vol=np.pi*.4*1.2
    out=[]
    for L,J in [(.032,.064),(.1,.04),(.06,.006)]:
        ratio=vol*((abs(a)<L)&(abs(b)<J)).mean()/(np.pi*L*J)
        assert 0<ratio<1
        out.append(ratio)
    print('shell volume ratios',np.round(out,4))
    print('radial compensation passed')

finite()
high()
shells()
