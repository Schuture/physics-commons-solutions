"""Sampled checks of the dissipative spectral average and the global gap count."""
from math import log2,log,sqrt,pi,ceil
import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy.linalg as la
from transmission import V,mat,check,summary,fro
rng=np.random.default_rng(774813)
def contour(phi,eta):
    # Two supports in the angular windows, with extra directions on both sides.
    n=9
    ss=1/64
    eps=.0001*phi
    x0=.2+eta*.5*phi
    y0=-.2+eta*.5*phi
    base=np.sort(np.r_[np.linspace(-.009,.009,n-3),[-phi/400,0.,phi/400]])
    X=x0+base
    Y=y0+base
    l1=x0-eta*phi/200
    l2=y0-eta*phi/200
    D1=phi*np.maximum(eta*(l1-X),0)
    D2=phi*np.maximum(eta*(l2-Y),0)
    Z1=np.sqrt(1+ss-X**2)+eps*rng.normal(size=n)
    Z2=-np.sqrt(1+ss-Y**2)+eps*rng.normal(size=n)
    A=V(2*n)
    signal=A[:n,n:]*np.outer(abs(base)<phi/200,abs(base)<phi/200)
    # Avoid basis conjugation at nonreal parameters.
    def operator(z):
        H=mat(X+z,ss,Z1,A[:n,:n],eps,1)
        K=mat(Y+z,ss,Z2,A[n:,n:],eps,-1)
        B=eta*(np.kron(H,np.eye(n))-np.kron(np.eye(n),K.T))+1j*np.diag((D1[:,None]+D2[None,:]).ravel())
        g=(2*np.sqrt(1+ss-(X+z)**2))**(-.5)
        f=(2*np.sqrt(1+ss-(Y+z)**2))**(-.5)
        return B,((1+ss)*signal*np.outer(g,f)).ravel()
    L=phi/1024
    vals=[]
    for arg in np.linspace(0,pi,31):
        z=2*L*np.exp(1j*arg)
        H,F=operator(z)
        im=(H-H.conj().T)/2j
        check('complex dissipation',phi/16*z.imag,la.eigvalsh(im)[0])
        check('analytic signal',fro(F),256*fro(signal))
    x,w=leggauss(120)
    for S in [1/phi,phi**-2,200*phi**-2]:
        energy=0.; mass=0.
        for d,weight in zip(x,w):
            H,F=operator(d*L)
            R=la.solve(H+1j*np.eye(n*n)/S,F)
            p=fro(R)/S
            check('Poisson form',p,-np.vdot(F,R).imag)
            # Compare the integral with the resolvent by using one augmented block.
            M=np.zeros((n*n+1,n*n+1),complex)
            M[:-1,:-1]=1j*H
            M[:-1,-1]=F
            Z=la.expm(S*M)
            e=fro(Z[:-1,-1])
            check('semigroup contraction',la.norm(Z[:-1,:-1],2),1.,1e-9)
            check('semigroup versus resolvent',e,9*S*p)
            check('Duhamel trivial estimate',e,S*S*fro(F))
            energy+=e*L*weight
            mass-=np.vdot(F,R).imag*L*weight
        check('dissipative average',mass,2**16*fro(signal)/phi)
        check('time integral average',energy,2**20*S*fro(signal)/phi)
        vals.append(round(energy*phi/(S*fro(signal)),8))
    print('Band size',phi,'time sign',eta,'averaged squared costs in units S*mass/phi',*vals)

def tiling():
    def psi(x):return np.clip(2-abs(x),0,1)
    # Use artificially large shifts relative to a few of the angular bands.
    for rho in [.000103,.000002]:
        for F in [2.e-6,1.e-5,.00025]:
            phi=F
            a=.2+.01*rng.uniform(-1,1,8000)
            d=rho*rng.uniform(-1,1,len(a))
            p= a+d+.01*rng.uniform(-1,1,len(a))
            q=-a+d+.01*rng.uniform(-1,1,len(a))
            w=p+q
            prev=0.
            while True:
                K=max(0,ceil(log2(2*rho*512/phi)))
                step=2*rho/2**K
                j=np.floor((d+rho)/step)
                motion=d-(-rho+(j+.5)*step)
                check('shift scale',max(abs(motion)),phi/1024)
                check('averaging width',min(phi,rho)/1024,step)
                u=w-2*motion
                cur=psi(u/phi)
                check('nested cutoff',max(np.maximum(prev-cur,0)),0.)
                if phi>F:
                    hit=cur>prev
                    if hit.any():
                        check('lower band',phi/3,min(abs(u[hit])))
                        check('upper band',max(abs(u[hit])),2.01*phi)
                        check('upper true sum',max(abs(w[hit])),3*phi)
                        h=phi/128
                        check('number of angular blocks',ceil(.02/h),2**10/phi)
                        for eta in [-1,1]:
                            m=hit&(eta*u>0)
                            if not m.any(): continue
                            # The lower endpoint in the oriented variable
                            v=h*np.floor(eta*(p[m]-a[m]-d[m]+eta*.01)/h)-.01+eta*(a[m]+d[m])
                            r=h*np.floor(eta*(q[m]+a[m]-d[m]+eta*.01)/h)-.01+eta*(-a[m]+d[m])
                            check('endpoint separation on supports',phi/4,min(v+r-2*eta*motion[m]))
                prev=cur
                if phi>=.04:
                    assert min(cur)==1
                    break
                phi*=2
    print('Nested moving bands and interval endpoints passed.')

def boundary():
    # Reduced-size angular integral at a tangency and other transfers.
    x,w=leggauss(1500)
    for e in [.0004,.001,.004,.01]:
        for t in [.5,.8,1.,1.2,1.8,2.]:
            for r in [sqrt(.5),1.,sqrt(1.5)]:
                E=r*r+t*t+2*r*t*np.cos(pi*x)-1
                val=np.pi*np.dot(w,1/(1+(E/(2*e))**2))
                check('polar transfer integral',val,1000*sqrt(e))
        for d in [e**.25/100,.001]:
            a=.2+np.linspace(-.01,.01,8000)
            for b,c in [(0.,.0005),(-.001,.003),(.007,-.004)]:
                p=.2+b
                q=-.2+c
                ex=(abs(p-d-a)<.01)&(abs(q-d+a)>=.01)
                check('paired aperture',ex.mean(),100*(abs(b+c)+2*d)+.0005)
    print('Opposite oriented exit and tangency integration passed.')

def high():
    # All spectral pairs with max width at least 2**J t. Use reduced ratios
    # for explicit summation over angles, then the actual log-scale thresholds.
    for eps in [.25**12,1.e-15,1.e-25,1.e-40]:
        rho=eps**.25
        elt=log2(2/eps)
        for t in [eps**(4/3),eps**1.36]:
            costs=[]
            for j in range(ceil(log2(1/t))+1):
                M=t*2**j
                H=sqrt(M)
                T=1/(4*M)
                modes=max(0,ceil(log2(.04/H)))
                phi=H*2.**np.arange(1,modes+1)
                mu=np.minimum(phi,rho)
                first=(1/sqrt(H)+(1/np.sqrt(mu)).sum())**2
                second=((1+np.log2(1+T*phi**2))**1.5/np.sqrt(phi*mu)).sum()
                check('high window angular cost',first+second,64*(1/H+elt*elt/rho))
                costs.append((1/H+elt*elt/rho)*2*(2*j+1))
            for J in range(0,len(costs),4):
                check('high window tail',sum(costs[J:]),
                      64*((1+J)/sqrt((2**J)*t)+elt**4/rho))
    for L in [2.e6,3.e6,1.e7,1.e10,1.e20,1.e100]:
        for lam in [-170,0,100,1.e4,L/40]:
            J=0 if lam<0 else ceil(1000+4*(1+lam))
            cut=-10 if lam<0 else -43
            assert 210+21+1.5*lam+log2(1+J)-J/2<cut
            assert 210+14+lam+4*log2(L+1)-5*L/12<cut
            assert -14-lam+2*L/3>100
            assert -14-lam-L/3<0
            assert -28-2*lam+L/12>100+log2(L+1)
            assert 128*100<2.**min(100.,-7-lam/2+L/3)
    print('High spectral windows and independent upper bound passed.')

def series():
    x=0.
    for T in np.geomspace(.15,1e24,60):
        for phi in np.geomspace(1.e-15,.1,14):
            for delta in [phi,1e-3*phi]:
                S=T*2.**(-np.arange(240))
                v=np.sqrt(S/phi*(1+np.log2(1+S*phi**2)))
                w=np.minimum(S*np.sqrt(phi),np.sqrt(S/delta))
                cost=sum(T/S*v*w)
                bd=T/sqrt(phi*delta)*(1+log2(1+T*phi**2))**1.5
                check('trace recursion',cost,20*bd)
                x=max(x,cost/bd)
    print('Series ratio maximum before slack',round(x,6))
    for L in [2.e6,3.e6,1.e7,1.e10,1.e20,1.e100]:
        for lam in [0,1,40,6.e2,L/100,L/40]:
            ell=1+L
            A=1+lam
            t=-14-lam-4*L/3
            rho=-L/4
            F=2000-2*L-t+4*log2(A)
            J=ceil(1000+4*A)
            assert F<rho-100
            assert 2*t>100+log2(ell)-11*L/4
            assert 201+1.5*lam+log2(1+J)-J/2<-100
            assert 1+log2(1+2**min(500.,4042+3*lam+8*log2(A)))<=2**14*A
            # Cancel terms linear in L before checking the near-power connection.
            assert 4044+3*lam+8*log2(A)<=2**14*A
            assert 320+2*log2(A)+1.5*log2(A)-2000-4*log2(A)<-100
            assert 320+2*log2(A)+2*log2(ell)-2*L-rho<t-100
            assert 80+2000+3*14+6<2200
            assert 682+4*log2(41)<2200
            assert L+1<1.e120
    print('Power and log exponents passed.')
if __name__=='__main__':
    boundary();tiling();series();high()
    for phi in [.02,.004]:
        for eta in [1,-1]:contour(phi,eta)
    for key,value in sorted(summary.items()):
        print('%-37s peak ratio %.8g'%(key,value))
