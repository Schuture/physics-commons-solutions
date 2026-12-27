"""Small tests of the period-area obstruction for optimal planar gaps.
All results are diagnostics, independent of the proof.
"""
import numpy as np, scipy.linalg as la
from math import sqrt,log,log2,pi,ceil
from strip_assembly import test,equal,stats
rng=np.random.default_rng(401103)

def f(p):
    return np.sqrt(1-p*p)
def slope(p):
    return -p/f(p)
def G(p):
    return 1/np.sqrt(2*f(p))
def shifted(p,mu):
    return f(p)+mu/(2*f(p))
def lattice():
    maxratio=0.
    # Delta horizontal spacing, rho length of shortest vertical vector.
    for _ in range(180):
        rho=10**rng.uniform(-6,-.5)
        Delta=rho*10**rng.uniform(0,3)
        shear=rho*rng.uniform(-.5,.5)
        V0=1/(rho*Delta)
        mu=rng.uniform(-.03,.03)
        T=rho*10**rng.uniform(-2,1)
        m=np.arange(ceil(.25/Delta),int(.55/Delta)+1)
        x=m*Delta
        if len(m)==0:continue
        g=(2*shifted(x/2,mu)-m*shear)/rho
        cap=(np.floor(g+T/rho)-np.ceil(g-T/rho)+1)
        N=int(cap.sum())
        test('translated arc lattice count',N,2**32*(V0*T+T**-.5))
        maxratio=max(maxratio,N/(V0*T+T**-.5))
        # Derivative and consecutive increments, including mixed signs.
        curv=-(1-(x/2)**2)**(-1.5)/2+mu/4*(1+x*x/2)/(1-(x/2)**2)**2.5
        assert np.min(abs(curv))>.25 and np.max(abs(curv))<2
        if T/rho<1/8:
            k=int(rho/(4*T))
            assert k>=2
            m0=g-np.rint(g)
            ok=abs(m0)<=T/rho
            fejer=np.abs(np.sinc(k*m0)/np.sinc(m0))**2
            assert np.all(fejer[ok]>=.4)
            # Fourier coefficients of normalized squared sum
            full=len(g)/k
            for j in range(1,k):
                S=np.sum(np.exp(2j*pi*j*m0))
                c=j*Delta**2/rho
                test('second derivative sum',abs(S),1000*(len(g)*sqrt(c)+1/sqrt(c)))
                full+=2*(k-j)/(k*k)*S.real
            test('triangular kernel identity',abs(full-fejer.sum()),1.e-8)
            test('minor arc filter',N,3*full,1.e-6)
    print('Largest count divided by area term plus thickness term',round(maxratio,6))

def angles():
    # Measure of near-resonance events over random aperture centers.
    for rho,delta,theta in [(.005,.008,.0013),(.0625,.0625,.02),(.002,.15,.001),(1.e-5,.08,1.e-6)]:
        vol=1/(rho*delta)
        H=.16
        a=.1*delta
        for sign in [1,-1]:
            total=0
            length=0.
            for j in range(-int(H/delta),int(H/delta)+1):
                if j==0:continue
                u=j*delta
                v=theta*j+rho*np.arange(-ceil(2*H/rho),ceil(2*H/rho)+1)
                v=v[abs(v)<=2*abs(u)]
                lo=(v-a)/(u*sign)
                hi=(v+a)/(u*sign)
                p1=-lo/np.sqrt(1+lo*lo)
                p2=-hi/np.sqrt(1+hi*hi)
                vals=np.maximum(0,np.minimum(.4,np.maximum(p1,p2))-np.maximum(-.4,np.minimum(p1,p2)))
                test('bad length per vertical line',max(vals),2*a/abs(u))
                total+=len(v)/abs(u)
                length+=sum(vals)
                # Integral of the squared primitive with denominator cut
                x=np.linspace(-.4,.4,4000)
                for y in rng.choice(v,4):
                    den=y-sign*u*slope(x)
                    v2=.8*np.mean((abs(den)>a)*(u/np.maximum(1.e-15,abs(den)))**2)
                    test('derivative integral',v2,4*abs(u)/a)
            test('weighted reciprocal line count',total,64*H*vol)
            test('total near-resonant length',length,128*a*vol*H)
    print('Lattice rows and resonant centers passed.')

def gauge():
    side=128
    r=np.fft.fftfreq(side)*side
    m=r[:,None]
    n=r[None,:]
    Delta=.043
    rho=.017
    a=.0048
    u=m*Delta
    v=m*a+n*rho
    coeff=lambda w:np.fft.fft2(w,norm='forward')
    poly=lambda w:np.fft.ifft2(w,norm='forward')
    dx=lambda w:poly(1j*u*coeff(w))
    dz=lambda w:poly(1j*v*coeff(w))
    z=rng.normal(size=(side,side))
    W=coeff(z)
    W[(abs(m)>3)|(abs(n)>2)]=0.
    V=poly(W).real
    V=V/max(abs(V).ravel())
    c=coeff(V)
    h=.088
    e=.0005
    c[(abs(u)>h)|(abs(n)>2)]=0
    trunc=poly(c)
    mean=c[0,0].real
    c[0,0]=0
    for center in [.1854,-.2049,.02834]:
        for s in [-1,1]:
            det=v-s*slope(center)*u
            assert np.sum(det==0)==1
            det[0,0]=1
            U=c/(1j*det)
            prim=poly(U)
            test('real affine primitive',np.max(abs(prim.imag)),1.e-10)
            test('primitive and mean',np.max(abs(dz(prim)-s*slope(center)*dx(prim)-trunc+mean)),1.e-10)
            # Reduce the parameter in nearly resonant samples to prevent aliasing.
            amp=e*G(center)**2
            amp=min(amp,.075/max(1.e-10,max(abs(prim).ravel())))
            g=np.exp(1j*s*amp*prim.real)
            equal('phase derivative',dx(g),1j*s*amp*dx(prim)*g)
            def trans(x):
                return (dz(x)-s*slope(center)*dx(x))/1j
            w=poly(c*np.exp(1j*rng.random(c.shape)))
            lhs=trans(g*w)-s*amp*trunc*g*w
            rhs=g*(trans(w)-s*amp*mean*w)
            equal('affine generator identity',lhs,rhs)
            fg=coeff(g)
            big=np.sum(abs(fg[abs(m[:,0])*Delta>h,:])**2)
            test('gauge leakage',big,amp**2*np.sum(abs(u*U)**2)/h**2)
            K=3.12
            # Integration of the conjugated potential by scalar phases.
            D=det.copy()
            D[0,0]=0
            inc=np.exp(1j*K*D)
            B=poly(U*(inc-1))+K*mean
            exact=np.exp(1j*s*amp*B.real)
            # U_z(s) is the affine translation of the initial gauge
            calc=poly(coeff(g)*inc)*g.conj()*np.exp(1j*s*amp*mean*K)
            equal('affine time conjugation',exact,calc)
    print('Torus affine gauge and power leakage passed.')

def comparison():
    for _ in range(40):
        a=rng.uniform(-.32,.32,5000)
        h=10**rng.uniform(-5,-1.7)
        p=a+h*rng.uniform(-1,1,len(a))
        u=h*rng.uniform(-1,1)
        sign=rng.choice([-1,1])
        z=rng.normal()*abs(u)
        A=z+sign*(2*p+u)*u/(f(p+u)+f(p))
        B=z-sign*slope(a)*u
        test('affine dispersion error',np.max(abs(f(p)-f(a)-slope(a)*(p-a))),2*h*h)
        test('detuning change',np.max(abs(A-B)),4*h*abs(u))
        test('window amplitude mismatch',np.max(abs(G(p)*G(p+u)-G(a)**2)),8*h)
        S=10**rng.uniform(-.1,6)
        raw=lambda y:S*np.sinc((S/(2*pi))*y)*np.exp(.5j*S*y)
        D=raw(A)-raw(B)
        test('time derivative bound',np.max(abs(D)),4*h*abs(u)*S**2)
        # Use quadrature in the center for a chosen window position.
        w=.53
        def g(x):
            y=x+h*w
            return abs(raw(z+sign*(2*y+u)*u/(f(y+u)+f(y)))-raw(z-sign*slope(x)*u))**2
        if S*abs(u)<400:
            pts,weights=np.polynomial.legendre.leggauss(24)
            grid=(np.arange(32)*.6/32-.3)[:,None]+(pts+1)*.3/32
            val=np.sum(g(grid)*weights)*.3/32
            mid=-.3+np.arange(.5,8192)*(.6/8192)
            val2=.6*np.mean(g(mid))
            test('curved time integral comparison',abs(val-val2),1.e-4*abs(val)+1.e-9)
            test('averaged affine time error',val,150*h**3*S**3)
    print('Affine and curved dispersions passed.')

def mask():
    # Filter kernel with convolution of one interval and five small boxes.
    def kernel(s):
        return 8*np.sinc(8*s/pi)*np.sinc(s/pi)**5/pi
    for x in [.01,.7,1.4,2.95,3.2,6.,10.,12.,13.1,14.,24.]:
        nodes,weights=np.polynomial.legendre.leggauss(32)
        grid=np.arange(500)[:,None]*.5+(nodes+1)*.25
        wt=.5*np.sum(weights*kernel(grid)*np.cos(x*grid))
        pts=np.arange(-20000,20001)*.025
        wt2=.025*np.sum(kernel(pts)*np.cos(x*pts))
        test('two filter quadratures',abs(wt2-wt),1.e-10)
        if x<3:equal('spectral passband',np.array([wt]),np.array([1.]))
        if x>13:equal('spectral stopband',np.array([wt]),np.zeros(1))
        test('spectral mask magnitude',abs(wt),1+1.e-9)
    for _ in range(60):
        e=10**rng.uniform(-9,-3)
        F=2*e**(2/3)
        h=F*.23
        mu=e*rng.uniform(-1,1)
        A=rng.uniform(.18-h,.22+h,1000)
        B=-A+F*rng.uniform(-2.5,2.5,1000)
        ok=(B>=-.22-h)&(B<=-.18+h)
        if not ok.any():continue
        A=A[ok]
        B=B[ok]
        p=B+2*h*rng.uniform(-1,1,len(A))
        y=A+2*h*rng.uniform(-1,1,len(A))
        u=y-p
        assert min(u)>.25 and max(u)<.55
        v=f(A)+slope(A)*(y-A)+mu*G(A)**2+f(B)+slope(B)*(p-B)+mu*G(B)**2
        v+=13*F**2*rng.uniform(-1,1,len(A))
        test('post-filter arc support',np.max(abs(v-2*shifted(u/2,mu))),128*F**2)
        test('post-filter transverse support',max(abs(y-u/2)),4*F)
    p=31
    U,V=la.qr(rng.normal(size=(p,p)))[0],la.qr(rng.normal(size=(p,p)))[0]
    z=U@np.diag(1./(1+np.arange(p)))@V.T
    for m in [1,4,8,16]:
        x=z[:m]
        test('narrow output trace',sum(la.svdvals(x)),sqrt(m)*la.norm(z))
    print('Time filter and thin support passed.')

if __name__=='__main__':
    lattice()
    angles()
    gauge()
    comparison()
    mask()
    for k,(n,y) in sorted(stats.items()):
        print('%-39s %7d tests, maximum ratio %.6g'%(k,n,y))
    print('PASS')

