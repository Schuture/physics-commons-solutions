"""Tests of the continuous filtering argument in DETUNING.md.
Run from submission with one BLAS thread. The small matrix examples
use relaxed parameter sizes to make the projections numerically visible.
"""
from normalform import *
from numpy.linalg import eigvalsh,eigh
from two_scale import tr
from scipy.integrate import quad

def b(t):
    return 1/(1+t*t)
def f(t):
    return -2j*t/(1+t*t)**2
def c0(name,t,m):
    # coefficients on expanding at t, via partial fractions
    if name=='b':
        return .5*(-1)**m/1j*((t-1j)**(-1-m)-(t+1j)**(-1-m))
    return -.5*(-1)**m*(m+1)*((t-1j)**(-2-m)-(t+1j)**(-2-m))

def kernel_checks():
    x=np.linspace(-40.,40.,100001)
    assert np.max(abs(c0('b',x,0)-b(x)))<1.e-12
    assert np.max(abs(c0('f',x,0)-f(x)))<1.e-12
    for g in ['b','f']:
        for j in [0,1,3,6,10,20]:
            assert np.max(abs(c0(g,x,j))*np.sqrt(1+x*x))<=(j+1)*2
            assert np.max(abs(c0(g,x,j+1)*(j+1))*np.sqrt(1+x*x))<=2*(j+1)*(j+2)
    print('partial fraction coefficient tests passed')
    M=20000
    X=rng.normal(size=M)
    Y=rng.normal(size=M)
    c=rng.uniform(-.06,.06,M)
    goal=b(Y)*f(X)-b(Y-c)*f(X+c)
    ans=0j
    for m in range(1,13):
        for j in range(m+1):
            ans=ans-(-c)**j*c**(m-j)*c0('b',Y,j)*c0('f',X,m-j)
    print('Taylor difference cancellation residual',np.max(abs(ans-goal)))
    assert np.max(abs(ans-goal))<1.e-11
    a=np.linspace(0,1/100,500)
    val=sum((j+1)**7*(6*a)**j for j in range(1,90))
    print('series maximum/small ratio',np.max(val[1:]/a[1:]))
    assert np.all(val<=1.e6*a)
    # Compare with an exact time-domain cutoff at 5 frequencies.
    for x in [.01,.5,1.,1.7,5.]:
        V=quad(lambda t:np.exp(-t)*np.cos(x*t),0,40)[0]
        assert abs(V-b(x))<1.e-10

def test_paths():
    # Matrix version of the full-lattice cancellation test with a real
    # cutoff b and its homological derivative f.
    rad=3
    vec=np.array(list(product(range(-rad,rad+1),repeat=3)))
    q=vec*np.array([.00041,.00032,.00035])
    ell=1.13*q
    p=np.array([.92,.35,.08])
    tau=.00019
    V=fourier_vec(vec,rad,.01)
    A=V(vec)
    B=fourier_vec(vec,rad,.01)(vec)
    def energy(t):
        return np.sum((p+t)**2,axis=-1)
    x=(energy(ell)-energy(np.zeros(3)))/tau
    y=(energy(ell[:,None,:]+q[None,:,:])-energy(ell)[:,None])/tau
    y0=(energy(q)-energy(np.zeros(3)))/tau
    x1=(energy(ell[:,None,:]+q[None,:,:])-energy(q)[None,:])/tau
    x=x[:,None]
    c=2*ell@q.T/tau
    assert np.max(abs(x+c-x1))<5.e-12 and np.max(abs(y-c-y0))<5.e-12
    delta=b(y)*f(x)-b(y0)*f(x1)
    prod=A[None,:]*B[:,None]/tau
    dest=vec[:,None,:]+vec[None,:,:]+2*rad
    L=4*rad+1
    idx=(dest[:,:,0]*L+dest[:,:,1])*L+dest[:,:,2]
    def collect(y):
        col=np.zeros(L**3,dtype=complex)
        np.add.at(col,idx,y)
        return col
    ans=0.
    target=collect(prod*delta)
    for m in range(1,9):
        for j in range(m+1):
            ans=ans-(-c)**j*c**(m-j)*c0('b',y,j)*c0('f',x,m-j)
    residual=norm(collect(ans*prod)-target)
    print(f'convolution Taylor error norm {residual:.3g} signal {norm(target):.3g}')
    assert residual<1.e-10

def res(D,z):
    return z*np.linalg.inv(D+1j*z*np.eye(len(D)))

def flow(nom,eps,levels):
    ks,p,bv=lattice(nom)
    n=len(ks)
    v=fourier_vec(ks,5,eps)
    V=v(ks[:,None]-ks[None,:])
    q=p[:,None]-p[None,:]
    k=np.array([0.,0.,0.])
    R=eps**(1/3)
    r=R**2
    s=r*r
    z=1.1*s
    u=.4*z
    off=rng.random(3)
    cube=np.floor(p/r+off).astype(int)
    chi=np.all(cube[:,None,:]==cube[None,:,:],axis=-1).astype(float)
    d=lambda k:np.sum((p+k)**2,axis=1)-1
    D=np.diag(d(k))
    print('flow eps',eps,'r',r,'z',z,'small cubes',len(np.unique(cube,axis=0)))
    # Energy-dependent filters
    err=bal=cost=bad=0.
    a=2**levels*r
    base=V*cutoff(q,a)
    for tau in np.geomspace(z,1.,11):
        t=(d(k)[:,None]-d(k)[None,:])/tau
        B=base*b(t)
        F=base*f(t)/tau
        dot=base*2*t*t*b(t)**2
        assert hs(dot-1j*comm(D,F))<1.e-11
        assert op(B)<=op(base)+1.e-10
        H=D+B
        U=H*chi
        X=res(H,z)
        Y=res(U,z)
        delta=Y-X
        E=1j*comm(B,F)
        Et=1j*comm(B*chi,F*chi)
        part=-Y@(dot*chi)@Y/z+X@dot@X/z
        recon=1j*comm(delta,F*chi)+1j*comm(X,F*chi-F)+(Y@Et@Y-X@E@X)/z
        err=max(err,hs(part-recon))
        prod=2*np.real(np.vdot(delta,part))
        term=abs(2*np.real(np.vdot(delta,1j*comm(delta,F*chi))))
        bal=max(bal,term)
        rhs=4*hs(delta)*hs((F*chi-F)@X)+4/z*(tr(Y@Et@Y)+tr(X@E@X))
        assert abs(prod)<=rhs+2.e-10
        cost=max(cost,abs(prod)/(rhs+1.e-20))
        # Finite difference with respect to log tau
        dt=2.e-5
        def Q(v):
            H2=D+base*b(t*np.exp(-v))
            return res(H2*chi,z)-res(H2,z)
        bad=max(bad,hs((Q(dt)-Q(-dt))/(2*dt)-part))
        # Commutator on artificial boundaries by literal matrix sums.
        assert hs((E*chi-Et)-1j*((B@(F*(1-chi)))*chi-(F@(B*(1-chi)))*chi))<1.e-10
    print(f'  differential error {err:.3g} norm cancellation {bal:.3g} slope/bound {cost:.5g} log derivative error {bad:.3g}')
    assert err<1.e-8 and bal<1.e-9 and bad<1.e-6
    # Recovery of a smaller energy interval, no filtering on H.
    H=D+V
    U=H*chi
    Z=U-H
    e=0.
    for z in np.geomspace(s,1.,11):
        X=res(H,z)
        Y=res(U,z)
        delta=Y-X
        assert hs(delta+Y@Z@X/z)<1.e-10
        A=P(H,u)
        assert hs(Y@Z@A)<=sqrt(2)*z*hs(delta@A)+1.e-10
        dp=np.diag(2*p[:,0])
        derivative=(X@dp@X-Y@dp@Y)/z
        e=max(e,z*hs(derivative)/(hs(delta)+1.e-20))
        assert z*hs(derivative)<=6*hs(delta)+1.e-9
    print('  resolvent difference derivative ratio',e)

def near_test():
    # Filtered pencils with the operator depending on longitudinal shift.
    for n,epsilon in [(7,.005),(14,.001),(27,.0001)]:
        z=epsilon**(4/3)
        r=epsilon**(2/3)
        tau=1.1*z
        p=rng.uniform(-r,r,(n,3))
        p[:,0]=1+rng.uniform(-.6,.6,n)*epsilon
        M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        M=herm(M)
        M*=epsilon/op(M)
        dp=np.diag(2*p[:,0])
        I=np.eye(n)
        d0=np.sum(p*p,axis=1)-1
        def H(x):
            d=d0+np.diag(dp)*x+x*x
            return np.diag(d)+M*b((d[:,None]-d[None,:])/tau)
        X=np.linspace(-epsilon,epsilon,501)
        eig=np.array([eigvalsh(H(u)) for u in X])
        slopes=np.diff(eig,axis=0)/(X[1]-X[0])
        assert slopes.min()>=1 and slopes.max()<3
        from scipy.optimize import brentq
        roots=[brentq(lambda t:eigvalsh(H(t))[i],-epsilon,epsilon,xtol=1.e-16) for i in range(n)]
        Q=np.column_stack([eigh(H(t))[1][:,j] for j,t in enumerate(roots)])
        frame=op(Q)**2
        assert frame<=2
        # Integrated resolvent upper bound
        G=np.array([filt(H(t),z) for t in X])
        ip=op(np.trapezoid(G,X,axis=0))/z
        assert ip<=8
        print(f'moving pencil {n} min/max slope {slopes.min():.6g} {slopes.max():.6g} root frame {frame:.7g} resolvent integral/z {ip:.7g}')

def arithmetic():
    for x in np.geomspace(48,10000,60):
        # The powers are negative logs to base 10.
        R=x/3
        r=2*x/3
        s=2*r
        for z in np.linspace(x,s,8):
            assert 3*x-R-z>=s-1.e-9
            for tau in np.linspace(0,z,10):
                a=max(R,2*(tau-x))
                assert x+a-tau>=x/6-1.e-9
                assert tau-a>=z-r-1.e-9 or a<=R+1.e-8
                assert z-tau+2*x-r>=s-1.e-8
                for q in np.linspace(R,s,11):
                    for w in np.linspace(R,s,7):
                        e=2*x-tau+.5*max(0.,tau-q)+.5*max(0.,tau-w)
                        assert e+max(0.,q+w-tau)>=s-1.e-8
                        assert e+max(0.,max(q,w)-r)>=s-1.e-8
        assert abs(2*x-r/2-5*x/3)<1.e-8
    # Finite positive example for boundary masking.
    R=.04
    r=R**2
    T=rng.random((30000,3))
    for q,a in [(1.e-5,r),(.5*r,.01),(r,2*r)]:
        v=np.zeros_like(T)+[1.,0.,0.]
        ix=np.any(np.floor(T+q*v/r)!=np.floor(T),axis=1) & np.any(np.floor(T+a*v/r)!=np.floor(T),axis=1)
        assert ix.mean()<=6*min(q,a)/r
    print('detuning scales, boundary weights and final powers passed')

if __name__=='__main__':
    kernel_checks()
    test_paths()
    for h,d,j in [(.02,.007,0),(.008,.001,1),(.01,.004,2)]:
        flow(h,d,j)
    near_test()
    arithmetic()
