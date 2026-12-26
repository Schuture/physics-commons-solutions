"""Small real-time, reflection and compact-boson checks. All are numerical."""
from spin import *
from scipy.linalg import eigh
from scipy.integrate import quad
from math import factorial
rng=np.random.default_rng(641)
def matrix(n,sites,a):
    b=bits(n)
    perm=np.r_[list(sites),[i for i in range(n) if i not in sites]]
    q=b[:,perm]@(2**np.arange(n-1,-1,-1))
    return np.kron(a,np.eye(2**(n-len(sites))))[np.ix_(q,q)]

def unit(d):
    x=randmat(rng,d,d)
    return np.linalg.qr(x)[0]
print('N    d   time    |filter residual|    LR series bound    max commutator ratio')
for n in [4,6,8]:
    e,u=eigh(H(n).toarray())
    e-=e[0]
    d=n//2
    A=u.T@matrix(n,[0],unit(2))@u
    B=u.T@matrix(n,[d],unit(2))@u
    a,b=A[0,:]*B[:,0], B[0,:]*A[:,0]
    # Gevrey bump of order 3/2, scaled to [-T,T].
    for T0 in [.05,.16]:
        def bump(t):
            return np.exp(1-(1-t*t)**(-2)) if abs(t)<1 else 0.
        f=.5-np.array([quad(lambda z:bump(z)*np.sin(z*T0*x)/(np.pi*z),0,1)[0] for x in e])
        err=abs(a.sum()-f@(a+b))
        # Integral of the factorial path bound, norm-one on one site.
        bound=4/np.pi*sum((6*T0)**i/factorial(i)/i for i in range(d,70))
        assert err<=bound+1e-13
        ratios=[]
        for t in np.linspace(.1,1,5)*T0:
            at=np.exp((1j*t)*(e[:,None]-e[None,:]))*A
            lr=4*sum((6*t)**i/factorial(i) for i in range(d,70))
            ratios.append(opnorm(at@B-B@at)/lr)
        assert max(ratios)<=1+1e-8
        print(f'{n}    {d}   {T0:.2f}    {err:.5e}          {bound:.5e}    {max(ratios):.6f}')
print('Rotor and sine-cosine finite quadrature checks')
# h/2 piecewise constant. A smooth winding profile with compactly supported derivative.
n=8
p=bits(n)-.5
sel=p.sum(axis=1)==0
q=-p.cumsum(axis=1)
q-=q[:,[0]]
theta=np.array([0,0,.3,.8,1,1,1,1])*2*np.pi
alpha=np.diff(np.r_[theta,theta[0]+2*np.pi])
ph=np.exp(1j*(q@alpha))
# The last jump through the periodic boundary supplies exp(2 pi i S_0^z)=-1.
ph=-ph
assert np.max(abs(ph[sel]-np.exp(1j*(p@theta))[sel]))<1e-10
ids=np.unique(np.round(p[sel,:5],3),axis=0)
for s in ids:
    y=ph[sel][(p[sel,:5]==s).all(axis=1)]
    assert np.max(abs(y-y[0]))<1e-10
print('winding phases versus onsite rotations, max error',f'{np.max(abs(ph[sel]-np.exp(1j*(p@theta))[sel])):.2e}')
z=np.arange(-5,6)
for d in [1,3,7]:
    t=.25/d
    ph=np.exp(1j*np.pi*t*(z**2-(z-d)**2))
    assert np.max(abs(ph/ph[len(z)//2]-np.exp(2j*np.pi*z*.25)))<1e-12
# One real pure oscillator mode n0 and its canonical quadratures.
n0=3
w=2*np.pi*n0
a=np.diag(np.sqrt(np.arange(1,40)),1)
Q=(a+a.T)/np.sqrt(4*np.pi*w)
P=(a-a.T)*np.sqrt(np.pi*w)/1j
assert opnorm((Q@P-P@Q-1j*np.eye(len(Q)))[:10,:10])<1e-12
assert abs(w*w*(Q@Q)[0,0]+(P@P)[0,0]/(2*np.pi)**2-n0)<1e-12
print('scaled derivative errors on first 8 oscillator levels')
for t in [1e-2,1e-3,1e-4]:
    x=np.exp(1j*w*t*np.arange(len(Q)))
    qo=x[:,None]*Q*x[None,:].conj()
    err=opnorm((2*np.pi*(qo-Q)/t-P)[:8,:8])
    print(f'{t:.1e} {err:.7e}')
    assert err<=w*t*opnorm(P[:8,:8])*1.01
print('smeared current variance of a trapezoid on a unit circle')
for g in [2**(-k) for k in range(3,12)]:
    # convolution of width 1/5 with normalized box of width g
    k=np.arange(1,100001)
    f=.2*np.sinc(.2*k)*np.sinc(g*k)
    v=k@(f*f)
    assert v<=3*(1+np.log(.2/g+1))
    print(f'{g:.7f} {v:.7f}')
print('PASS')
