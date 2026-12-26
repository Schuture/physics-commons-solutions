"""Small Fourier and finite matrix checks for the unitary reduction.
Use from submission with OPENBLAS_NUM_THREADS=1.
The examples use larger spectral windows and smaller cut-off constants
than the proof in order to see non-negligible matrix entries.
"""
import numpy as np
from math import sqrt, pi, log, ceil
from numpy.linalg import norm
from scipy.linalg import expm, expm_frechet, block_diag
from numpy.polynomial.legendre import leggauss
from two_scale import hs, op, P, F as filt, F12, grid
from itertools import product
rng=np.random.default_rng(388312)

def herm(M):
    return .5*(M+M.conj().T)

def comm(M,N):
    return M@N-N@M

def hat(t):
    return (1-abs(t)).clip(0.)
def cutoff(q,a):
    return np.prod(2*hat(q/(2*a))-hat(q/a),axis=-1)

def prelims():
    x=np.linspace(-3,3,10001)
    assert np.allclose(2*hat(x/2)-hat(x),np.minimum(1.,2-abs(x)).clip(0.))
    q=rng.normal(size=(10000,3))
    f=cutoff(q,1.)
    assert f.min()>=0 and f.max()<=1.000000001
    assert np.all(f[norm(q,axis=-1)>4]==0)
    # Compare triangular multiplier to the Fourier transform of sinc squared.
    t=np.linspace(-2000,2000,400001)
    s=np.sinc(t/(2*pi))**2/(2*pi)
    err=max(abs(np.trapezoid(s*np.cos(z*t),t)-hat(np.array(z))) for z in [0.,.3,.85,1.,1.6])
    assert err<.0004
    print('cutoff test max triangle transform truncation error',round(err,7))

def lattice(h):
    ks=np.array(list(product(np.arange(-2,3),np.arange(-1,2),np.arange(-1,2))))
    # Coordinates, in an orthogonal lattice but with different spacings.
    b=h*np.array([1.,1.,.8])
    return ks,ks*b+np.array([0.,0.,1.]),b

def fourier_vec(ks,rad,amp):
    M=2*rad+1
    # Periodic convolution read in a finite box, no wrap-around in output.
    v=rng.normal(size=(M,M,M))
    v*=amp/np.max(abs(v))
    C=np.fft.fftn(v)/v.size
    def table(t):
        A=C[tuple(np.moveaxis(t%M,-1,0))]
        return A*(abs(t).max(axis=-1)<=rad)
    return table

def generator(d,W,tau):
    return W/(tau-1j*(d[:,None]-d[None,:]))

def reduced(d,V,W,tau,a,eps,direction):
    # Remove W from diagonal + V. Return unitary, error and derivatives.
    D=np.diag(d)
    F=generator(d,W,tau)
    Fp=1j*comm(np.diag(direction),F)/(tau-1j*(d[:,None]-d[None,:]))
    U,Up=expm_frechet(1j*F,1j*Fp)
    assert op(U.conj().T@U-np.eye(len(d)))<1.e-11
    assert hs(1j*comm(D,F)-(tau*F-W))<1.e-11
    H=U.conj().T@(D+V)@U
    rem=H-(D+V-W)
    # Exact first order formulas, including nonlinear commutators
    J=1j*comm(V,F)
    K=-1j*comm(W,F)
    m=np.zeros_like(U)
    ts,ws=leggauss(10)
    for t,w in zip((ts+1)/2,ws/2):
        A=expm(1j*t*F)
        m+=w*(A.conj().T@(J+(1-t)*K)@A)
    re=hs(rem-tau*F-m)
    assert re<1.e-11
    assert hs(rem)<=tau*hs(F)+hs(J)+hs(K)/2+1.e-10
    assert op(F)<=op(W)/tau+1.e-11 and op(Fp)<=op(comm(np.diag(direction),W))/tau**2+1.e-11
    assert hs(U-np.eye(len(U)))<=hs(F)+1.e-11
    assert op(Up)<=op(Fp)+1.e-11
    assert op(comm(D,U))<=2*op(W)+1.e-11
    return U,Up,rem,re,hs(F),hs(J),hs(K)

def sweep(k,ks,mom,b,eps,a0,v,nlevels,z,check=False):
    p=mom+k
    n=len(ks)
    d=p[:,0]**2+p[:,1]**2+(p[:,2]-1)*(p[:,2]+1)
    dp=2*p[:,0]
    D=np.diag(d)
    ell=ks[:,None,:]-ks[None,:,:]
    q=ell*b
    V=v(ell)
    assert op(V)<=eps+1.e-12
    lo=V*cutoff(q,a0)
    mid=V*cutoff(q,a0*2**nlevels)
    hi=V-mid
    U=np.eye(n,dtype=complex)
    Up=0*U
    E=0*U
    m=unit=fx=nonlin=0.
    # Test sequential order starting from the largest transfers.
    for j in reversed(range(nlevels)):
        a=a0*2**j
        tau=1.5*max(z,a*sqrt(eps))
        Vj=V*cutoff(q,2*a)
        W=Vj-V*cutoff(q,a)
        for h in range(3):
            X=np.diag(p[:,h])
            assert op(comm(X,W))<=40*a*op(W)+1.e-12
        R,Rp,mr,err,f1,j1,j2=reduced(d,Vj,W,tau,a,eps,dp)
        E=R.conj().T@E@R+mr
        U,Up=U@R,Up@R+U@Rp
        unit+=f1
        m=max(m,err)
        fx+=tau*f1
        nonlin+=j1+j2/2
    H=D+V
    assert hs(U.conj().T@H@U-D-lo-E-U.conj().T@hi@U)<2.e-11
    assert hs(E)<=fx+nonlin+1.e-10 and hs(U-np.eye(n))<=unit+1.e-10
    if not check:
        return U,E
    G=eps/np.sqrt(eps*eps+d*d)
    assert op(G[:,None]*U/G)<1+5*nlevels
    assert eps*op(G[:,None]*Up/G)<100*nlevels**2
    # Thin projectors, coarse and fine cubes
    r=eps**.625
    T=grid(mom,r)
    C=[]
    B=[]
    for s in T:
        ix=np.flatnonzero(s)
        A=(D+lo)[np.ix_(ix,ix)]
        C.append(np.diag(s)[ix])
        B.append(A)
    C=np.vstack(C)
    B=block_diag(*B)
    L=B@C-C@(D+lo)
    Cp=C@U.conj().T
    Z=B@Cp-Cp@H
    rebuilt=L@U.conj().T-C@E@U.conj().T-Cp@hi
    assert hs(Z-rebuilt)<1.e-10
    Q=F12(B,z)
    iQ=np.linalg.inv(Q)
    u=.7*z
    R=P(H,u)
    def diff(C):
        return filt(B,2*z)@C@(R+H@H@R/(4*z*z))-filt(B,z)@C@(R+H@H@R/(z*z))
    Y=diff(C)
    Yp=diff(Cp)
    yc=hs(iQ@(Y-Yp))
    assert yc<=6*hs((C-Cp)@R)+2.e-10
    assert hs(iQ@Yp)<=6*hs(Q@Z@R)/z+2.e-10
    assert hs(iQ@Y)<=6*hs((U.conj().T-np.eye(n))@R)+6*(hs(Q@L@U.conj().T@R)+hs(E@U.conj().T@R)+hs(Q@Cp@hi@R))/z+3.e-10
    print(f'n={n} eps={eps:.5g} nlevels={nlevels} eff rank {np.trace(R).real:.0f} max comm identity error {m:.3g} correction ratio {hs(E)/(fx+nonlin):.5g} weighted U {op(G[:,None]*U/G):.5g} delta weighted Up {eps*op(G[:,None]*Up/G):.4g} diff norm {hs(iQ@Y):.5g}')
    step=2.e-5*eps
    ep=np.array([step,0.,0.])
    Ua,Ea=sweep(k+ep,ks,mom,b,eps,a0,v,nlevels,z)
    Ub,Eb=sweep(k-ep,ks,mom,b,eps,a0,v,nlevels,z)
    print("finite difference step",step,"unitary derivative error",hs(Up-(Ua-Ub)/(2*step)))
    assert hs(Up-(Ua-Ub)/(2*step))<1.e-6
    assert hs((Ea-Eb)/(2*step))*a0<100*(fx+nonlin)
    return U,E

def taylor():
    # Direct check of the complete-lattice commutator formula by summing
    # intermediate frequencies. Also test its convergent series truncations.
    rad=3
    vec=np.array(list(product(range(-rad,rad+1),repeat=3)))
    p=np.array([.996,.013,-.021])
    a=.002
    b=a*np.array([.41,.85,1.18])
    V=fourier_vec(vec,rad,.0004)
    vv=V(vec)
    W=vv*(cutoff(vec*b,2*a)-cutoff(vec*b,a))
    B=vv*cutoff(vec*b,2*a)
    tau=58*a*a
    d=lambda w:np.sum((w+p)**2,axis=-1)
    q=vec*b
    D=tau-1j*(d(q)-d(np.zeros(3)))
    shift=2j*q@q.T
    assert abs(shift).max()<tau
    prod=B[:,None]*W[None,:]
    # first index l for V, second index q for W
    out=vec[:,None,:]+vec[None,:,:]+2*rad
    L=4*rad+1
    inn=(out[:,:,0]*L+out[:,:,1])*L+out[:,:,2]
    def collect(y):
        col=np.zeros(L**3,dtype=complex)
        np.add.at(col,inn,y)
        return col
    step=1/(D-shift)-1/D
    truth=collect(prod*step)
    exact=collect(prod*(1/(tau-1j*(d(q[:,None,:]+q[None,:,:])-d(q)[:,None]))-1/D))
    assert norm(truth-exact)<1.e-12
    terms=np.zeros_like(truth)
    residual=[]
    for m in range(1,16):
        terms+=collect(prod*(shift/D)**m/D)
        if m in [1,4,8,15]:
            residual.append(norm(terms-truth)/norm(truth))
    assert residual[-1]<1.e-5
    print('convolution commutator relative errors, Taylor orders 1,4,8,15',np.round(residual,10))

def radial_integral():
    # F bounds after integrating along a transfer, and their derivatives.
    for a in [.01,.001,.0001]:
        tau=a**1.4
        l=1.4*a
        k=np.linspace(-4,4,50001)
        D=tau-1j*(2*l*k+l*l)
        c1=np.trapezoid(abs(1/D)**2,k)*2*tau*l/pi
        c2=np.trapezoid(abs(2*l/D**2)**2,k)*2*tau*l/pi*(tau/(2*l))**2
        assert c1<=1 and c2<=1
        print('transfer',l,'weighted square integral ratios',round(c1,7),round(c2,7))

def scales():
    # Negative base-10 logarithms of scales; products become sums.
    for x in np.geomspace(32.,1.e5,300):
        r=.625*x
        s=2*r
        h=.75*x
        R=.5*x
        assert 1+ceil((h-R)/log(2.,10.))<=1+x*log(10)
        for z in np.linspace(x,s,8):
            for a in np.linspace(R,h,11):
                tau=min(z,a+R)
                # Smaller numbers mean larger terms
                target=2*x+z-h
                assert 2*x+tau-a>=target-1.e-9
                assert 4*x+3*a-3*tau>=target-1.e-9
                assert 4*x-tau>=target-1.e-9
                assert 2*x-tau-a>=target-2*z-1.e-9
                assert 3*x+h-2*r>=target-1.e-9
                assert 3*x-R>=target-1.e-9
        p=13*x/8
        assert abs(2*x-.5*h-p)<1.e-9
        assert abs(2*x+s-p-p)<1.e-9
    print('scale balances tested in log10 variables from 32 to 1e5')
    for x in (32.,100.,250.,1000.,1.e4):
        L=1+x*log(10.)
        p=13*x/8-60-6*log(L,10)
        if p>1.25*x:
            assert p<2*x
            assert 1+ceil(p/log(2,10))<4*L
    print('dyadic counts, scale and terminal tests passed')

if __name__=='__main__':
    prelims()
    radial_integral()
    taylor()
    for h,d,lev in [(.012,.01,2),(.002,.002,1),(.004,.001,2)]:
        ks,mom,b=lattice(h)
        v=fourier_vec(ks,5,d)
        k=np.array([.003,-.004,.0])
        sweep(k,ks,mom,b,d,h*.53,v,lev,d**1.25,True)
    scales()
