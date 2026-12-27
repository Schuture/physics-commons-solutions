"""Small-model checks of the proof of spectral and dynamical localization."""
import math
import numpy as np
from stealth import cells,lattice,monodromy,cutoff,conjugated
from scipy.optimize import brentq
pi=np.pi
def norm(A):return np.linalg.norm(A,2)
def bd(x):return x[0,1]
def block_checks(b,lam,W0,seed):
    rng=np.random.default_rng(seed)
    m=144;n=m*6
    x=rng.uniform(.01,.02,n)
    C=lattice(x)
    a=np.arange(m,2*m)
    band=(.09,.19)
    W=lambda E:W0 if b==0 else -b*lam*E
    def disc(A,c,E):
        return bd(monodromy(cells(A[a],c[a],b,E,W(E))))
    # Dirichlet roots and the derivative when just the block labels move together.
    print('Dirichlet data: width, lambda, point strength',b,lam,W0)
    h=1.e-5
    lo=x.copy();hi=x.copy();lo[a]-=h;hi[a]+=h
    c1=lattice(lo);c2=lattice(hi)
    roots=[]
    for i in [11,13,15,17,19]:
        Einit=lambda x:2*W0+(x*pi/m)**2/(1+2*b*lam)
        def root(A,c):
            return brentq(lambda E:disc(A,c,E).real,Einit(i-.4),Einit(i+.4),xtol=2.e-16)
        E=root(x,C);p=np.sqrt(E-2*W(E));eps=W(E)**2/p
        slope=(root(hi,c2)-root(lo,c1))/(2*h*W(E)**2)
        M=conjugated(x,C,b,p,W(E))[a]
        initial=np.array([1.,-1.])*1j
        # Generic real ray, with no canceling boundary condition in transformed coordinates.
        v=initial
        X=[v]
        for d in M:
            v=d@v;X.append(v)
        X=np.array(X)
        S=np.sum(abs(X[:-1])**2)
        maxmass=np.max(np.sum(abs(X)**2,axis=1))/S/(eps+1/m)
        cross=abs(np.vdot(X[:-1,0],X[:-1,1]))/S*p/(eps+1/m)
        print(f'  p={p:.6g} dE/W²={slope:.8g} mass ratio={maxmass:.6g} cross ratio={cross:.6g}')
        assert slope>.2 and maxmass<4 and cross<4
        roots.append(E)
    # Compare roots after changing several increasingly remote exterior labels.
    for L in [1,4,16,64,150]:
        zz=x.copy()
        outside=np.minimum((np.arange(n)-a[-1])%n,(a[0]-np.arange(n))%n)
        outside[a]=0
        zz[outside>L]=.017
        cc=lattice(zz)
        delta=norm((cc-C)[a][:,None])
        dE=abs(root(zz,cc)-roots[-1])
        print(f'    buffer={L:3d} l2-center-change={delta:.6g} root-change={dE:.6g}')
        assert dE<2*delta+1.e-14
    E=band[0]
    for eta in [1.e-2,3.e-4,1.e-6]:
        z=E+1j*eta
        B=cells(x[a],C[a],b,z,W(z))
        V=monodromy(B)
        q=V@np.array([0.,1.])
        # Negative flux and normalized complex determinant, split in all possible ways.
        ratios=[]
        for l in range(1,m):
            u=monodromy(B[:l]);v=monodromy(B[l:])
            ratios.append(abs(bd(V)/bd(v)/bd(u)))
        deta=abs(disc(x,C,E)/bd(V))
        print(f' eta={eta:g} min/max split quotient={min(ratios):.4g}/{max(ratios):.4g} norm ratio={norm(V)/abs(bd(V)):.4g} real/damped={deta:.8g}')
        assert min(ratios)>eta*.01 and max(ratios)<200*eta**-2
        assert norm(V)/abs(bd(V))<100*eta**-3 and deta<=1.+1.e-10
        difs=[]
        for j in [0,1,5,9,68,142,143]:
            M=B[j].copy()
            B[j]=cells(.01,0,b,z,W(z))
            change=norm(B[j]-M)
            shift=abs(np.log(abs(bd(monodromy(B))/bd(V))))
            B[j]=M
            difs.append(shift*eta/change)
            assert shift<=2*np.log(100/eta)
        print('    max one-cell log change * eta / matrix change',max(difs))
        assert max(difs)<100
    # Real-energy Poisson representation of a solution between Dirichlet ends.
    z=.143
    B=cells(x[a],C[a],b,z,W(z))
    u=np.array([.41,.2]);v=monodromy(B)@u
    residual=0.
    for l in [m//3,m//2,2*m//3]:
        M=monodromy(B[:l]);N=monodromy(B[l:])
        val=(bd(N)*u[0]+bd(M)*v[0])/bd(N@M)
        residual=max(residual,abs(val-(M@u)[0]))
    print('Dirichlet propagation error',residual)
    assert residual<1.e-11

def gevrey():
    n=4096
    tt=2*pi*np.fft.fftfreq(n)
    h=.025
    K=sum(np.abs(np.fft.ifft(cutoff(tt)*(-1j*tt)**(k-1)))*h**(k-1)/math.factorial(k-1) for k in range(2,10))
    l=np.minimum(np.arange(n),(-np.arange(n))%n)
    s=np.exp(.11*np.sqrt(l))
    print('common derivative majorant, discrete unweighted and weighted sums',K.sum(),K@s)
    print(' tail estimates',[(r,float(sum(K[l>=r]))) for r in (8,32,64,128,512)])
    assert K.sum()<.24 and K@s<.40
    tr=K
    H=np.zeros_like(tr)
    for j in range(14):
        H+=tr
        tr=np.fft.ifft(np.fft.fft(tr)*np.fft.fft(K)).real
    assert H@s<K@s/(1-K@s)+1.e-11
    print('convolution majorant weighted finite-sum norm, bound',H@s,K@s/(1-K@s))
    # Test the bounded differences tail estimate at several cutoff sizes,
    # with a synthetic kernel exp(-sqrt(l)). Split at 4*n^(1/4).
    l=np.arange(100001)
    for t in [2.,4.,8.,16.,32.]:
        V=np.minimum(t,np.exp(t-np.sqrt(l)))
        print('scaled influence sum t^(-3), t=N^(1/8)',t,V.sum()/t**3)
        assert V.sum()<10*t**3
    # A finite-set verification of the sub-Gaussian moment estimate
    # for the centered conditional differences used in the proof.
    rng=np.random.default_rng(57)
    v=rng.random(10)
    v-=v.mean()
    for t in np.linspace(-9,9,80):
        assert np.log(np.mean(np.exp(t*v)))<=t*t/2

if __name__=='__main__':
    gevrey()
    block_checks(0.,0.,.012,639)
    block_checks(.01,6.5,0.,993)
    print("All localization checks passed.")
