"""Tests of detuning on an axial spectral window with arbitrary additional harmonics."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.linalg import norm
def star(x):return x.swapaxes(-1,-2).conj()
def hs(x):return np.sum(abs(x)**2)
def pot(n,slow):
    y=n[:,None]-n[None,:]
    out=0.*y+0j
    co={0:.02,1:.11+.09j,2:-.03j}
    if not slow:co.update({3:.03,4:.015j,9:.02j,14:.07-.04j,20:.04,24:-.044j,27:.048,31:.032,45:.021j})
    for m,c in co.items():
        out[y==m]=c
        out[y==-m]=np.conj(c)
    return out
def graph(d,g):
    nz=np.linspace(-1.75*d,1.75*d,41)
    U=pot(np.arange(len(nz)),False)
    delta=g*d*d
    i=np.nonzero(abs(nz)<=.98*d)[0]
    o=np.nonzero(abs(nz)>.98*d)[0]
    w=np.sqrt(1-.17*d*d)
    f=w*w+nz**2-1
    a=(1+f[i])**(-.5)
    B=((w*w+nz[:,None]*nz[None,:])*U)[np.ix_(i,i)]
    C=(1-.5*(nz[:,None]-nz[None,:])**2)*U
    H=np.diag(f[i])-delta*(a[:,None]*B*a[None,:])
    A=np.diag(f)-delta*C
    # I* A I - H = delta (f R + L f)
    R=((a-1)/f[i])[:,None]*B*a[None,:]+.5*U[np.ix_(i,i)]
    L=B*((a-1)/f[i])[None,:]+.5*U[np.ix_(i,i)]
    err=norm(A[np.ix_(i,i)]-H-delta*(f[i,None]*R+L*f[i][None,:]))
    I=np.eye(len(f))[:,i]
    J=I-delta*I@R
    J[o,:]+=delta*C[np.ix_(o,i)]/f[o,None]
    J2=I+delta*I@L
    residual=norm(A@J-J2@H,2)
    print('axial graph','d',d,'g',g,'decomposition %.4g residual/(delta^2/d^2) %.5g'%(err,residual*d*d/delta**2))
    assert err<1.e-13 and residual<200*delta**2/(d*d)
def trial(d,g,N=24):
    # z is measured in physical units. Use a common finite window enlarged
    # around the compared axial strips.
    delta=g*d*d
    n=np.arange(-42,43)
    U=pot(n,False)
    Ulo=pot(n,True)
    b=d/N
    u=delta**2*100/d
    a=2*b
    M=240
    allrat=[]
    for second in [False,True]:
        scales=d*d*np.array([.00001,.0001,.0005,.001,.003,.01,.03,.1])
        close=np.zeros(len(scales))
        debt=0.
        debtpos=0.
        tot=0.
        ratio=[]
        lowmass=0.
        for phase in (np.arange(M)+.5)/M:
            z=(n+phase)*b
            V=U*(1-.5*int(second)*(z[:,None]-z[None,:])**2)
            T=V-Ulo
            A=np.diag(z*z)-delta*V
            F=np.diag(z*z)-delta*Ulo
            val,E=np.linalg.eigh(A)
            lm,R=np.linalg.eigh(F)
            W=(val>=.01*d*d)&(val<=.54*d*d)
            high=(lm>=.006*d*d)&(lm<=.7*d*d)
            large=E[:,W];q=R[:,high]
            lam=lm[high]
            m=(abs(z)>=.04*d)&(abs(z)<=1.3*d)
            opp=m[:,None]&m[None,:]&(z[:,None]*z[None,:]<0)
            same=m[:,None]&m[None,:]&(~opp)
            G=np.zeros_like(T)
            off=same&(~np.eye(len(n),dtype=bool))
            G[off]=T[off]/(z[:,None]**2-z[None,:]**2)[off]
            assert norm(star(G)+G)<1.e-12*max(1,norm(G))
            assert norm(G,2)<1.e2/(a*d)
            assert norm(F@G-G@F-same*T,2)<1.e3*delta/(a*d)
            # The parts of the vectors far from the energy window
            leak=norm(large[~m],2)
            leak1=norm(star(R[:,~high])@large,2)
            assert leak<500*g and leak1<500*g
            # Test both the linear error in the sign-preserving terms and
            # positive detuning excess on every on-shell eigenvector.
            B=star(R)@large
            x=lm[:,None]-val[W][None,:]
            qmom=np.sum(abs(B)**2*abs(x),axis=0)
            debt+=qmom.sum()
            debtpos+=np.maximum(0.,qmom-10*u).sum()
            tot+=qmom.size
            S=R@(np.sign(x)*B)
            offdiag=T*opp
            error=abs(np.sum(S.conj()*((T-offdiag)@large),axis=0)).max()
            assert error<=2.e3*delta/(a*d)
            # Joint spectrum of F on opposite signs
            amp=star(q)@offdiag@q
            diff=abs(lam[:,None]-lam[None,:])
            close+=np.array([np.sum(abs(amp[diff<=s])**2) for s in scales])
            lowmass+=hs(q[~m])
            ratio.append([leak/g,leak1/g,error*a*d/delta,norm(G,2)*a*d])
        norms=np.array([debt*b*d/(M*delta**2),debtpos*b*d/(M*delta**2),tot*b/(M*d)])
        ratios=close/M*b*d/scales
        print('detuning',('TM' if second else 'TE'),'d',d,'delta %.3g'%delta,'max tail/energy/commutator/generator ratios',np.round(np.max(ratio,axis=0),5))
        print('    integrated detuning, excess, rank ratios',np.round(norms,5))
        print('    mixed signs sublevel ratios',np.round(ratios,5),'leakage %.5g'%(lowmass/M))
        assert max(ratios)<1.e3 and norms.max()<1.e3
if __name__=='__main__':
    for d,g in [(0.041,1/800),(.013,1/6000)]:
        graph(d,g)
        trial(d,g)
    print('PASS')
