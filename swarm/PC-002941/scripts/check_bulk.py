"""Independent toy checks of the fully nonperiodic models and packet argument.
All floating-point results are checks, without interval certificates.
"""
import numpy as np
import math
from scipy.special import j1, spherical_jn
from scipy.integrate import quad
from stealth import cutoff,moment,freqs,structure
from stack import volume

pi=np.pi

def vecs(d):
    e=np.eye(d,dtype=int)
    return [v for v in e]+[e[i]+e[j] for i in range(d) for j in range(i+1,d)]

def radius(a,d):
    return a**(1+1/(2*d))

def linecenters(A,v,order=7,tol=2.e-17):
    axes=freqs(A.shape,real=False)
    q=sum(axis*float(t) for t,axis in zip(v,axes))
    t=(q+pi)%(2*pi)-pi
    chi=cutoff(t)
    c=np.zeros_like(A)
    for i in range(24):
        z=0.
        for n in range(order,1,-1):
            z=(z+np.fft.fftn(moment(c,A,n))/math.factorial(n))*(-1j*t)
        b=np.fft.ifftn(-chi*z).real
        if np.max(abs(b-c))<tol:return b
        c=b
    raise ValueError("fixed point error")

def realization(d,N,a,seed=222):
    rng=np.random.default_rng(seed)
    base=np.indices((N,)*d).reshape(d,-1).T+.5
    out=[]
    for j,v in enumerate(vecs(d)):
        A=rng.uniform(a,2*a,(N,)*d)
        c=linecenters(A,v)
        offset=(j-(len(vecs(d))-1)/2)*np.sqrt(a)*np.eye(d)[0]
        for sg in [-1,1]:
            y=base+offset+(c+sg*A).ravel()[:,None]*v
            out.append(y)
    return np.concatenate(out)

def gap_check(d,N,a):
    coords=realization(d,N,a)
    qty=int(np.ceil(N/(2*pi*np.sqrt(2))))
    idx=np.array([z.ravel() for z in np.meshgrid(*([np.arange(-qty,qty+1)]*d))]).T
    q=idx*2*pi/N
    keep=(np.linalg.norm(q,axis=1)<1/np.sqrt(2)) & (np.linalg.norm(q,axis=1)>0)
    v=[]
    for u in q[keep]:
        v.append(abs(np.mean(np.exp(-1j*(coords@u)))))
    print('spectral hole  d N points modes max-amplitude/point',d,N,len(coords),len(v),max(v))
    assert max(v)<1.e-12

def unit_sphere(d,n):
    phi=np.arange(n)*2*pi/n
    if d==2:
        v=np.array([np.cos(phi),np.sin(phi)]).T
        return v,np.full(n,2*pi/n)
    u,wt=np.polynomial.legendre.leggauss(n//2)
    phi=np.broadcast_to(phi[None,:],(len(u),n)).ravel()
    z=np.repeat(u,n)
    rho=np.sqrt(1-z*z)
    return np.stack([rho*np.cos(phi),rho*np.sin(phi),z],axis=1),np.repeat(wt,n)*2*pi/n

def fundamental_derivative(x,d):
    area=d*volume(d,1.)
    r=np.linalg.norm(x,axis=-1)
    return -x/(area*r[...,None]**d)

def dipole(x,d):
    area=d*volume(d,1.)
    r=np.linalg.norm(x,axis=-1)
    n=x/r[...,None]
    return (d*n[...,None]*n[...,None,:]-np.eye(d))/(area*r[...,None,None]**d)

def stress_test(d):
    # Unit constant polarizations e and h, two balls centered at ±a*e1.
    # Integrate the stress over a closed host surface around the right ball.
    e=np.array([.71+.14j,.22-.31j,.4-.07j])[:d]
    a=1.;gap=2*a;r=.17
    unit,w=unit_sphere(d,80)
    f=volume(d,r);S=d*volume(d,1.)
    v=np.eye(d)[0]
    outer=.82
    x=outer*unit
    self_field=f*dipole(x,d)@e
    other=f*dipole(x+gap*v,d)@e
    def surf(field):
        st=np.sum(abs(field)**2,axis=1)[:,None,None]*np.eye(d)-2*(field.conj()[:,:,None]*field[:,None,:]).real
        return -outer**(d-1)*np.einsum('ni,nik,k,n->',unit,st,v,w)
    num=surf(e+self_field+other)
    exact=-2*f*f*d/(S*gap**(d+1))*(d*abs(e[0])**2-np.vdot(e,e).real)
    fine=(dipole((gap+1.e-5)*v,d)-dipole((gap-1.e-5)*v,d))/(2.e-5)
    quad_ref=2*f*f*(e.conj()@fine@e).real
    print('electrostatic stress',d,'self only',surf(self_field),'total',num,'exact',exact,'finite diff',quad_ref)
    assert abs(num/exact-1)<2.e-8 and abs(quad_ref/exact-1)<1.e-8
    # Scalar Newton interaction. Use the normalized surface integral and then
    # the fact that the gradient components are harmonic throughout this ball.
    x=r*unit
    y=np.sum((fundamental_derivative(x+gap*v,d)@v)*w)/S
    ref=-(gap**(1-d))/S
    print('scalar pair radial derivative',y,ref)
    assert abs(y/ref-1)<1.e-11

def stress_dynamic(d):
    # Maxwell stress cancellation for a regular superposition of plane waves,
    # plus a longitudinal gradient source inside the integration surface.
    # Integrate the compactly supported identity against an arbitrary Maxwell jet
    # by using a standing field and its H; curl uses exp(-i omega t).
    n,w=unit_sphere(d,84)
    k=1.5;r=.26;f=volume(d,r)
    e=np.eye(3)[0];v=np.eye(3)[1]
    R=.55
    x=n*R
    S=f*dipole(x,d)@e[:d]
    E=np.zeros((len(x),3),complex);H=E.copy()
    E[:,0]=np.cos(k*x[:,1]+.2)
    H[:,2]=-1j*np.sin(k*x[:,1]+.2)
    def integral(E,H):
        ss=np.zeros((len(E),3,3))
        for field in [E,H]:
            ss+=np.sum(abs(field)**2,axis=1)[:,None,None]*np.eye(3)-2*(field.conj()[:,:,None]*field[:,None,:]).real
        return -R**(d-1)*np.einsum('ni,nik,k,n->',n,ss[:,:d],v,w)
    print('Maxwell stress of free standing wave, d',d,'residual',integral(E,H))
    assert abs(integral(E,H))<1.e-12

def frame_check(d):
    # Sampling on the unit lattice of a quadratic combination of transverse waves.
    # In 2D also check circular anisotropy for a single vector, and transversality of waves.
    rng=np.random.default_rng(5813)
    e=rng.normal(size=(2048,d))+1j*rng.normal(size=(2048,d))
    e/=np.linalg.norm(e,axis=1)[:,None]
    us=np.array(vecs(d))
    us=us/np.linalg.norm(us,axis=1)[:,None]
    vals=np.sum(abs(d*abs(e@us.T)**2-1),axis=1)
    print('minimum frame anisotropy, unit vectors',d,vals.min())
    if d==3:assert vals.min()>.25
    if d==2:
        print('circular test', np.sum(abs(2*abs(np.array([1,1j])@us.T/np.sqrt(2))**2-1)))
        t=np.linspace(0,2*pi,17,endpoint=False)
        k=np.array([np.cos(t),np.sin(t)]).T
        u=k[:,::-1]*np.array([-1.,1.])
        assert abs(np.sum(k*u,axis=1)).max()<1.e-12
        # Integrate a random shell superposition over a large region.
        x=rng.uniform(-20.,20.,(4096,2))
        D=np.exp(1j*(x@k.T))
        ratios=[]
        for m in range(100):
            z=D@((rng.normal(size=len(t))+1j*rng.normal(size=len(t)))[:,None]*u)
            norm2=np.sum(abs(z)**2,axis=1)
            ratios.append(np.sum(abs(2*abs(z@us.T)**2-norm2[:,None]))/(len(us)*np.sum(norm2)))
        print('planar transverse shell min anisotropy ratio',min(ratios))
        assert min(ratios)>.1
    # Orthogonal frequency cube with a quadratic spectrum that fits below Nyquist.
    N=16
    amps=rng.normal(size=(3,)*d)+1j*rng.normal(size=(3,)*d)
    lo=np.fft.ifftn(amps,s=(N,)*d,axes=tuple(range(d)))*N**d
    hi=np.fft.ifftn(amps,s=(2*N,)*d,axes=tuple(range(d)))*(2*N)**d
    padded=np.zeros_like(hi)
    co=np.fft.fftn(abs(lo)**2)
    it=np.r_[0:3,-2:0]
    idx=np.ix_(*([it]*d))
    padded[idx]=co[idx]*2**d
    residual=np.max(abs(np.fft.ifftn(padded)-abs(hi)**2))
    print('sub-Nyquist quadratic interpolation error',residual)
    assert residual<1.e-10

def packet_test():
    # A toy positive diagonal kernel with energy uniformly distributed on [0,1].
    # The same integral is evaluated in the time and frequency variables.
    for T in (4.,16.,64.,256.):
        x=2*quad(lambda t:(1-t/T)*np.sinc(t/(2*pi))**2,0,T,epsabs=1.e-11,limit=200)[0]
        y=2*quad(lambda u:(1-u)*T*np.sinc(T*u/(2*pi))**2,0,1.,epsabs=1.e-11,limit=200)[0]
        print('packet T and Fejer in two variables',T,x,y,'AC limit',2*pi,'flat branch',T)
        assert abs(x-y)<1.e-10 and 1.<x<2*pi
    # Vector pullback bilinear form differentiation.
    rng=np.random.default_rng(457)
    for d in [2,3]:
        J=rng.normal(size=(d,d))
        def metrics(t):
            H=np.eye(d)+t*J
            U=np.linalg.inv(H)
            b=np.linalg.det(H)*(U@U.T)
            q=(H.T@H if d==3 else np.ones((1,1)))/np.linalg.det(H)
            return b,q
        h=2.e-6
        p,q=metrics(h);m,n=metrics(-h)
        b0=J+J.T-np.trace(J)*np.eye(d)
        r1=np.linalg.norm((p-m)/(2*h)+b0)
        r2=np.linalg.norm((q-n)/(2*h)-(b0 if d==3 else -np.trace(J)))
        print('metric differentiation residuals',d,r1,r2)
        assert max(r1,r2)<1.e-8

def scales():
    for d in [2,3]:
        for a in (1.e-4,1.e-7,1.e-10):
            r=radius(a,d)
            f=volume(d,r)
            assert r<a/2 and 6*np.sqrt(a)+4*a<.4
            print('d a r/a f/a^d a^(d+1)/f small-ball scalar error ratio',d,a,r/a,f/a**d,
                  a**(d+1)/f,r*r*(1+abs(np.log(r)))/(f*a**(1-d)))

if __name__=='__main__':
    scales()
    packet_test()
    for dim in (2,3):
        gap_check(dim,32 if dim==2 else 18,1.e-4)
        stress_test(dim); stress_dynamic(dim); frame_check(dim)
    print('All tests passed.')
