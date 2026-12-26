"""Short numerical experiments for MOMENTS. These do not test the
spectrum of the full asymptotic construction. All frequencies are explicit.
"""
import numpy as np
from numpy.linalg import norm,solve
from scipy.linalg import qr
from itertools import product
from test_triad import E,P,G,J,reps,A,K,Y,R
from numpy.polynomial.legendre import leggauss
from math import pi,log,exp
rng=np.random.default_rng(318008)

def proj(v):
    v=np.asarray(v)
    return (v[...,None]*v[...,None,:])/np.sum(v*v,axis=-1)[...,None,None]

def eval_mats(v,p,t):
    y=v+t*p
    return ((y[...,None]*y[...,None,:])-t*t*E)/(np.sum(y*y,axis=-1)-t*t)[...,None,None]

def midpoint(v,p,t):
    return .5*(eval_mats(v,p,t)+eval_mats(v,-p,t))

def series(n,a,J):
    # Taylor in s/|v|. Keep even degrees only
    n=np.asarray(n)
    Q0=proj(n)
    out=[Q0]
    B=2*np.einsum('...i,i->...',n,a)[...,None,None]
    C=a@a-1
    Q1=np.einsum('...i,j->...ij',n,a)+np.einsum('i,...j->...ij',a,n)-B*Q0
    z=Q0
    w=Q1
    for i in range(2,2*J+1):
        v=-C*z-B*w
        if i==2:v+=np.outer(a,a)-E
        z,w=w,v
        if i%2==0:out.append(v)
    return np.array(out)

def pair():
    # two sign choices of a carrier and complex Fourier coefficients of
    # a real envelope, with shifts along e_1+e_3
    n0=np.array([.4,0.,.4])
    amps=np.array([.12-.11j,.5-.2j,1.3,.5+.2j,.12+.11j])
    g=np.arange(-2,3)
    p=np.array([.4,.6,-.3])
    v=np.array([1.,-1.,.4])
    rad=norm(v)*.92
    for t in [.01,.05]:
        true=np.zeros((9,3,3),complex)
        mid=true.copy()
        U=np.zeros((4,9,3,3),complex)
        for (i,ai),(j,aj) in product(zip(g,amps),repeat=2):
            k=(i+j)+4
            if norm(p+(i+j)*n0)>2.: continue
            a=p+.5*(i+j)*n0
            w=v+t*.5*(i-j)*n0
            true[k]+=.5*ai*aj*(eval_mats(v,p+i*n0,t)+eval_mats(-v,p+i*n0,t))
            mid[k]+=ai*aj*midpoint(w,a,t)
            z=rad**2/(w@w)
            for l,H in enumerate(series(w/norm(w),a,3)):
                U[l,k]+=ai*aj*(t/rad)**(2*l)*z**l*H
        errs=[norm(true-U[:j+1].sum(axis=0)) for j in range(4)]
        print('two orientations, centered identity',t,norm(mid-true),'Taylor errors',np.array(errs))
        assert norm(mid-true)<1e-13 and errs[3]<errs[0]*1e-3
        assert max(errs[j]/t**(2*j+2) for j in range(3))<1e5
    # Opposite-label assignments have zero mixed triples by modular arithmetic
    V=np.r_[np.array(reps),-np.array(reps)]
    aux=np.array([10,0,0])
    for e in V:
        assert np.any((e+2*aux)%20)
        for f in V:
            assert np.any((e+f+aux)%20)
    assert np.any((3*aux)%20)
    assert np.any((2*V[0]+aux)%20)
    print('residue check complete')

def sphere():
    # Direct product quadrature of spherical moments through order 10.
    z,w=leggauss(16)
    theta=2*pi*np.arange(32)/32
    zz,tt=np.meshgrid(z,theta)
    C=np.stack([zz,np.sqrt(1-zz*zz)*np.cos(tt),np.sqrt(1-zz*zz)*np.sin(tt)],axis=-1).reshape(-1,3)
    wt=np.broadcast_to(w/64,zz.shape).ravel()
    def average(a):
        return np.einsum('m,kmij->kij',wt,series(C,a,5))
    exact=average(E[0])
    tau=.006
    powers=tau**(2*np.arange(1,6))
    gamma=exact[1:,1,1]
    err=0.
    for p in [np.zeros(3),*E,*[rng.normal(size=3) for j in range(10)]]:
        p=p/max(1,norm(p)*.5)
        H=average(p)
        if norm(p)>0:Pp=proj(p)
        else:Pp=proj(E[0])
        W=np.einsum('mij,ji->m',H[1:],E-Pp)/2
        L=np.einsum('mij,ji->m',H[1:],Pp)
        residual=H[1:]-W[:,None,None]*(E-Pp)-L[:,None,None]*Pp
        err=max(err,norm(residual))
        if abs(p@p-1)<1e-12:
            assert norm(W-gamma)<1e-10
            ell=(powers@(gamma-L))*Pp
        else:
            ell=(powers@(W-gamma))/(p@p-1)*(E-Pp)+(powers@(gamma-L))*Pp
        T=(p@p-1)*E-np.outer(p,p)
        assert norm(np.einsum('l,lij->ij',powers,H[1:])-(powers@gamma)*E-T@ell)<1e-12
        assert norm(ell)<100*tau**2
    print('higher angular moment error and transverse coefficients',err,gamma)
    assert err<1e-8
    # analytic continuation of angular and radial variables
    for i in range(250):
        r=rng.uniform(0.,pi)
        z=(1-np.cos(r))*.5
        v=rng.normal(size=3)
        v=v/norm(v)/np.sqrt(z)
        a=1.e-8
        u=v+(rng.uniform(-a,a,3)+1j*rng.uniform(-a,a,3))
        n=u/np.sqrt(u@u)
        zz=1/(u@u)
        assert abs(zz-z)<10*a
        assert abs(np.arccos(1-2*zz).imag)<10*np.sqrt(a)
        assert abs(n.real@n.imag)<1e-12 and norm(n.imag)<10*a
        assert abs(norm(n.real)**2-norm(n.imag)**2-1)<1e-12

# sampling net on radial variable, half sphere
def cloud(m,R0):
    r=(.5+np.arange(m))*pi/m
    t=r/2
    u=2*r
    dr=np.cos(np.arange(m+1)*pi/(2*m))
    z=(1-np.cos(r))/2
    zz,tt,uu=np.meshgrid(z,t,u,indexing='ij')
    n=np.stack([np.cos(tt),np.sin(tt)*np.cos(uu),np.sin(tt)*np.sin(uu)],axis=-1).reshape(-1,3)
    wt=np.broadcast_to((-np.diff(dr))[None,:,None],zz.shape).ravel()/m**2
    y=n*(R0/np.sqrt(zz.ravel()))[:,None]
    v=20*np.rint((y-[10,0,0])/20)+[10,0,0]
    assert np.max(norm(v-y,axis=1))<18 and np.min(norm(v,axis=1))>=R0
    assert np.all(v[:,0]>0) and len(np.unique(v,axis=0))==len(v)
    assert abs(wt.sum()-1)<1e-13 and min(wt)>0
    return v,wt

def basis(v,R0):
    z=(R0**2/np.sum(v*v,axis=1))[:,None]
    x,y,t=(v/np.sqrt(np.sum(v*v,axis=1))[:,None]).T
    U=np.stack([x**i*y**j*t**k for i in range(2) for j in range(7) for k in range(7-i-j) if (i+j+k)%2==0],axis=1)
    return np.c_[z*U,z*z*U]

def controller(m=16):
    R0=5.e4
    V,w=cloud(m,R0)
    # choose approximately extremal interpolation nodes by QR for this test
    Ar=basis(V,R0)
    _,_,piv=qr(Ar.T,mode='economic',pivoting=True)
    ne=Ar.shape[1]
    interp=np.linalg.inv(Ar[piv[:ne]])
    A=Ar@interp
    gram=A.T@(w[:,None]*A)
    inv=solve(gram,np.eye(ne))
    print('auxiliary nodes and moment dimension',len(w),ne,'sup on net',np.max(abs(A)),'least Gram eigenvalue',np.linalg.eigvalsh(gram)[0])
    assert np.max(abs(A))<4 and norm(inv)<1e6
    rhs=np.hstack([np.eye(ne)[:,0],np.zeros(ne)])[:ne]
    correction=A@(inv@rhs)
    assert norm((w*correction)@A-rhs)<1e-10
    # Independent finer quadrature targets.
    g,h=cloud(24,1.e9)
    mu=h@basis(g,1.e9)@interp
    # Energy estimate for fixed quadrature discrepancy
    Delta=w@A-mu
    x=inv@Delta
    sup=max(np.max(abs(A@x)),np.max(abs(basis(g,1.e9)@interp@x)))
    quadratic=x@gram@x
    print("fixed correction sup, energy, dual gap",sup,quadratic,abs(quadratic-x@Delta))
    assert abs(quadratic-x@Delta)<1e-12
    if m<13:
        print("Under-resolved angular mesh, oscillation between sample angles invalidates this small-mesh test of the sup bound.")
        return
    assert quadratic>0 and sup<.25
    assert np.max(abs(A@x))<=sup
    rho=1.e-3
    shift=np.array([10,0,0])
    M=np.array(reps)*2.e8+shift
    c=np.array(reps)*2.00000001e8
    Jp=np.einsum('i,ikl->kl',J(np.eye(3)),proj(M))
    assert norm(Jp-E)<1e-6
    H=basis(M,R0)@interp
    base=basis(c[:3],R0)@interp
    A0=1./16.
    X=np.zeros(9)
    Z=np.zeros(len(w))
    target=np.array([[.0005,.0001,-.0001],[.0001,.0001,.0002],[-.0001,.0002,-.0002]])
    for step in range(8):
        msum=A0**2*base.sum(axis=0)+(.0625+X)@H+rho*(w*(1+Z))@A
        Pactual=np.einsum('i,ikl->kl',(.0625+X),proj(M))+rho*np.einsum('i,ikl->kl',(w*(1+Z)),proj(V))
        Perror=Pactual-(3./16)*E-target
        D=msum/rho-mu
        print('zeroth and higher moment residuals',step,norm(Perror),norm(D))
        X-=J(Perror)
        Z-=A@(inv@D)
        assert np.max(abs(X))<.005
        assert np.max(abs(Z))<.25
    assert norm(D)+norm(Perror)<1e-12
    # bilinear characteristic: the arguments g-h just differentiate
    # the two factors in opposite directions
    nu=V[211]
    n0=np.array([.6,-.2,.4])
    coeff=np.array([.2-.31j,.1+.6j,1.,.1-.6j,.2+.31j])
    k=np.arange(-2,3)
    t=.02
    M1=np.linspace(0,2*pi,101)
    y=np.zeros((len(M1),ne),complex)
    y0=y.copy()
    for (i,a),(j,b) in product(zip(k,coeff),repeat=2):
        val=(a*b*np.exp(1j*M1*(i+j)))[:,None]
        y+=val*(basis((nu+t*.5*(i-j)*n0)[None,:],R0)@interp)
        y0+=val*(basis(nu[None,:],R0)@interp)
    print('moment multiplier perturbation',np.max(abs(y-y0)), 'imaginary leakage',np.max(abs(y.imag)))
    assert np.max(abs(y-y0))<.01 and np.max(abs(y.imag))<1e-10

def formal():
    # weighted polynomial convolution, first-order iterations and truncation
    m=18
    a=rng.normal(size=m+1)*.0001*.3**np.arange(m+1)
    def sn(x):
        return sum(2**np.arange(len(x))*abs(x))
    def mul(x,y):
        return np.convolve(x,y)[:m+1]
    p=np.eye(m+1)[0]
    h=p.copy()
    for j in range(1,60):
        p=mul(p,16*a)*((1.5-j)/j)
        h+=p
    h*=.25
    err=mul(h,h)-a
    err[0]-=.0625
    print("graded polynomial sqrt residual and tail",sn(err),abs(sum(h)**2-.0625-sum(a)))
    assert sn(err)<1.e-14 and sn(h)<1
    assert abs(sum(h)**2-.0625-sum(a))<2**(-m)

def scales():
    for B in [1.e12,4.e12,1.e18,1.e80]:
        u=np.log(B)
        logq=np.log(2)-B
        assert 1.e5*u+.001*logq<-100*log(10)
        assert B**(-1.)<1.e-10
        assert (5*np.log(2)-20*B*np.log(2))<9*logq
        assert 1.e6*np.sqrt(2)*1.e-15*1.e6<.002
        # Gram, geometry and Taylor budgets in log_B units
        assert 3*32+1<100
        assert 100-2*32>20
        assert 4*3+3<20 and -32+4 < -20
        assert (-400+100)+4+120+32 < -120
        assert 3*3+1+1400-500-400 < 550
        assert 402+400+500+2<1400
        assert 3*3+1400+14-2*(500+400)<-340
        assert 12+7-500<-450
        assert 3+7-500<-450
        assert 201+6-500<-240
        assert logq/4+1400*u<-100*u
        assert -500+40+120+32<-300
        assert 12-200<-100
        print('scale B and log10 bound on Y',B,(logq/4+1400*u)/log(10))
    print('scale tests passed')
if __name__=='__main__':
    pair()
    sphere()
    controller(10)
    controller(16)
    formal()
    scales()
