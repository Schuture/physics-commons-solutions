"""Finite checks of the spectral argument for the plane wave equation. Numerical only."""
from spin import *
from scipy.linalg import eigh,expm
from math import pi

def square(n):
    u=T(n)
    d,r=eigh(u)
    d/=d.max()
    # Spectra of vertical arrows on the square torus at its discrete Fourier momenta
    m=bits(n)-.5
    p=np.arange(n)*2*pi/n
    p2=4*np.sin(p/2)**2
    full=[]
    for k in range(n):
        y=m@np.exp(1j*p[k]*np.arange(n))/np.sqrt(n)
        z=r.T@(y[:,None]*r)
        c=[(d**(n-j))@abs(z)**2@(d**j)/(d**n).sum() for j in range(n)]
        full.append(np.fft.fft(c))
    full=np.array(full)
    assert abs(full.imag).max()<1.e-12
    assert full.real.min()>-1.e-12
    assert abs(full.sum()/n**2-.25)<1.e-12
    err=abs(full*p2-(full*p2).T).max()
    assert err<5.e-11
    # The following pair-value is for the finite square, not the infinite cylinder.
    print(n,"%.3e %.7f %.7f"%(err,full[1,0].real,2*full[1,1].real))

def cylinder(n):
    s=marshall(n)
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    h=H(n)[sel][:,sel].toarray()*s[sel,None]*s[None,sel]
    u=T(n)[np.ix_(sel,sel)]
    sh=T(n,0)[np.ix_(sel,sel)]
    m=bits(n)[sel]-.5
    p=np.arange(n)*2*pi/n
    sp2=4*np.sin(p/2)**2
    psi=ground(n)[1][sel]*s[sel]
    ee=psi@(h@psi)
    u/=psi@(u@psi)
    _,r=eigh(h+.023*u+.003*(sh+sh.T)+.0053j*(sh-sh.T))
    lam=np.sum(r.conj()*(u@r),axis=0).real
    eps=np.sum(r.conj()*(h@r),axis=0).real-ee
    phase=np.sum(r.conj()*(sh@r),axis=0)
    assert np.max(abs(abs(phase)-1))<1.e-10
    assert np.max(abs(u@r-r*lam))<1.e-9
    d=-np.log(np.maximum(abs(lam),1.e-80))
    active=(d<1.5)&(d>1.e-4)
    arg=abs(np.angle(phase[active]*np.sign(lam[active])))
    cone=(arg-d[active])/d[active]**2
    assert np.max(cone)<1.5
    err=abs(eps[active]/V-d[active])/d[active]**2
    assert np.max(err)<1.5
    total=0.
    for k in range(n):
        v=(m@np.exp(1j*p[k]*np.arange(n)))*psi/np.sqrt(n)
        w=abs(r.conj().T@v)**2
        assert abs(w@eps+ee*sp2[k]/(3*n))<1.e-10
        total+=w.sum()
        if k==1:
            assert w.sum()<2*p[k]
            high=w@(d>1.5)
            assert high<2*sp2[k]
            phase1=np.sum(w*abs(phase-np.exp(1j*p[k])))
            assert min(phase1,np.sum(w*abs(phase-np.exp(-1j*p[k]))))<1.e-9
            delta=np.linalg.norm((np.cos(eps/V*n*.12)-np.cos(2*pi*.12))*np.sqrt(n*w))
            # Signed transfer Poisson kernel with its cosine moments
            Q=np.arange(4000)*2*pi/4000
            mask=(w>1.e-13)
            z=lam[mask,None]
            P=(1-z*z)/(1-2*z*np.cos(Q)+z*z)
            a=w[mask]@P
            assert np.min(a)>0.
            for t in range(5):
                assert abs(a@np.cos(Q*t)/len(Q)-w@(lam**t))<1.e-11
            print(n,"%.6g %.6g %.6g %.6g"%(max(cone),max(err),n*w.sum(),delta))
    assert abs(total/n-.25)<1.e-11
    # A one-winding rotation on the k=0 sector
    op=np.exp(2j*pi*(m@np.arange(n))/n)
    assert np.linalg.norm(sh@(op*psi)+op*psi)<1.e-11

def monotonic():
    # Synthetic spectral measures satisfying the approximate cone with unit error constant.
    rng=np.random.default_rng(80437)
    for z in [.1,.05,.01,.003]:
        d=z-z**2+.5*z*rng.random(2000)
        a=4*np.sinh(d/2)**2
        v=4*np.sin(z/2)**2
        q=4*np.sin(np.arange(0,101)*z/100)**2
        ratios=(v+q[None,:])/(a[:,None]+q[None,:])
        drop=np.max(np.maximum.accumulate(ratios,axis=1)-ratios)
        assert drop<5*z
        dif=ratios[:,50]-ratios[:,0]
        assert min(dif[d>=1.1*z])>.06
        weights=rng.random(len(a)); weights/=weights.sum()
        assert weights[d>=1.1*z].sum()<(weights@dif+5*z)/.06
        print("%.4g %.7f %.7f"%(z,drop,np.min(dif[d>=1.1*z])))

def operator():
    # Common graph regularizer and the differentiated trace identity
    rng=np.random.default_rng(99191)
    for n in [5,10,20]:
        def draw():
            a=randmat(rng,n,n)
            return (a+a.conj().T)/np.sqrt(n)
        a,b=draw(),draw()
        c=(a+b)/2
        G=np.linalg.inv(np.eye(n)+a@a+b@b+c@c)
        assert max(opnorm(w@G) for w in [a,b,c])<=1
        ds=[]
        for step in [.1,.01,.001]:
            def diff(x):
                m=expm(1j*step*x)
                return (m-m.conj().T)/(2j*step)
            Z=G@(diff(a)+diff(b)-2*diff(c))
            ds.append(opnorm(Z))
        assert ds[-1]<ds[0]*.001
        U=expm(1j*a)
        e=np.arange(n)*.5
        rho=np.exp(-e)
        expected=np.sum((rho[:,None]-rho)*(e-e[:,None])*abs(U)**2)
        assert expected>=0
        d=1j*(e[:,None]-e)*U
        got=np.trace(rho[:,None]*(d@U.conj().T-U.conj().T@d))
        assert abs(got+1j*expected)<1.e-9
        print(n,"%.4e %.4e %.4e %.4f"%(*ds,expected))

if __name__=="__main__":
    print("square N rotation-residual C(1,0) 2C(1,1)")
    for n in [4,6,8]: square(n)
    print("cylinder N max cone defect / D^2 max dispersion error / D^2 first spin weight wave error")
    for n in [4,6,8,10]: cylinder(n)
    print("momentum max synthetic decrease min separated gain")
    monotonic()
    print("dimension three graph residuals heat-trace form")
    operator()
    print("PASS")
