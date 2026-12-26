"""Tests of the plane argument. All integrations and matrices are numerical."""
from spin import *
from scipy.integrate import quad
from scipy.sparse.linalg import expm_multiply

print('Real line vs circle covariance')
# f(x)=1/(1+x^2) gives f(tan pi t)=cos^2(pi t)
# Numerical line Fourier convention with kernel exp(-2 pi i x u).
norm=quad(lambda p:p*np.pi**2*np.exp(-4*np.pi*p),0,np.inf)[0]
assert abs(norm-1/16)<1e-10
for t in [0,1,3]:
    # a=-f', f Gaussian, variance via q field from autocorrelation of derivatives.
    # ∫ f(y) f(y+x) dy=sqrt(pi/2) exp(-x*x/2)
    def f(x):
        if x==0 and t==0: return 0.
        return -np.sqrt(np.pi/2)*(1-x*x)*np.exp(-x*x/2)*.5*np.log(x*x+t*t)/(4*np.pi**2)
    r=2*quad(f,0,np.inf,epsabs=1e-11)[0]
    p=quad(lambda u: u*np.pi*np.exp(-2*np.pi**2*u*u-2*np.pi*u*t),0,np.inf)[0]
    assert abs(r-p)<1e-9
    print(f't={t}  kernel {r:.9g}  Fourier {p:.9g}')
print('Plane winding cancellation in variance and phase')
# h_R Gaussian scaled and moved. Its mean is 2pi.
freq=np.arange(.00002,5,.00004)
w=2*np.pi*freq
den=8*np.pi**2*freq
for R in (1,4,16,64):
    t=.5
    h=2*np.pi*np.exp(-np.pi**2*freq**2*R**2-2j*np.pi*freq*3*R)
    X=h*(np.exp(1j*t*w)-1)
    val=2*np.sum(abs(X)**2/den)*.00004
    phase=2*np.sum(abs(h)**2*np.sin(t*w)/den)*.00004
    L2=(2*np.pi)**2/(np.sqrt(2*np.pi)*R)
    assert val<t*L2 and abs(phase)<=t*L2/2+1e-8
    print(f'R={R:2}  variance {val:.9f}  phase defect {phase:.9f}  L2 bound {t*L2:.9f}')
print('Approach to a momentum of nonzero mean')
g=np.exp(-np.pi**2*freq**2)
prev=1e10
for d in (1,2,4,8,32):
    t=1/d
    X=2*np.pi*g*((np.exp(1j*t*w)-1)/t-1j*w)
    err=2*np.sum(abs(X)**2/den)*.00004
    assert err<prev
    print(f'd={d:2}   squared norm error {err:.9f}')
    prev=err
print('Lattice energy cost and perturbation bound')
for n in [6,8,10]:
    e,u=ground(n)
    H0=H(n)
    a=np.zeros(n)
    a[:n//2]=2*np.pi/(n//2)
    theta=np.cumsum(a)
    Y=np.exp(1j*(bits(n)-.5)@theta)
    # adding 2pi on a suffix can give a scalar sign only
    Z=np.exp(1j*(bits(n)-.5)@(theta-2*np.pi*(np.arange(n)>=n//2-1)))
    assert np.allclose(Z/Y,Z[0]/Y[0])
    v=u*Z
    cost=np.vdot(v,H0@v-e*v).real
    bound=np.sum(a*a)/4
    assert 0<=cost<=bound+1e-9
    t=.25
    dvec=expm_multiply(-1j*t*H0,v)*np.exp(1j*t*e)-v
    prop=np.linalg.norm(dvec)**2
    assert prop<=2*t*cost
    print(f'N={n:2d}, cost={cost:.7f} <= {bound:.7f}, time ratio {prop/(2*t*cost):.6f}')
print('PASS')
