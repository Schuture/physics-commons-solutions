"""Small periodic algebra tests for the mixed operator and electric correction."""
import numpy as np
from scipy.linalg import block_diag, eigvalsh
rng=np.random.default_rng(4535)

# Spectral differentiation of low Fourier modes, with ample padding for products.
n=15
p=2*np.pi*np.arange(n)/n
x,y,z=np.meshgrid(p,p,p,indexing="ij")
fc=n*np.fft.fftfreq(n)
def D(f,j):
    a=f.ndim-3+j
    shape=[1]*f.ndim;shape[a]=n
    return np.fft.ifft(1j*fc.reshape(shape)*np.fft.fft(f,axis=a),axis=a).real
def grad(f):
    return np.array([D(f,j) for j in range(3)])
def div(f):
    return sum(D(f[j],j) for j in range(3))
def cross(u,v):
    return np.cross(u,v,axis=0)
def curl(f):
    return np.array([D(f[(j+2)%3],(j+1)%3)-D(f[(j+1)%3],(j+2)%3) for j in range(3)])
def dot(u,v):return np.sum(u*v,axis=0)
def l2(u):return np.linalg.norm(u.reshape(-1))
u=np.array([np.sin(x+y+z),np.cos(2*x-y+z),np.cos(-x+y+z)])
e=np.zeros_like(u);e[2]=1
for a in [.012,.006,.003,.0015]:
    w=a*np.array([np.sin(x),np.cos(y),np.zeros_like(z)])
    m=1+.04*np.sin(z)
    chi=1.3*a*np.cos(2*z)
    q=D(m,2)/m
    def M(f):
        return m*f+chi*dot(e,f)*e
    wp=np.array([D(w[i],i) for i in range(3)])
    def V(f):
        return (div(w)+dot(w,w))*f-2*wp*f-w*dot(w,f)
    def B(f):
        return M(f)-V(f)-q*(e*dot(w,f)+w*dot(e,f))
    def R(f):
        return f-grad(dot(w,f)/m)
    def Ra(f):
        return f+w*div(f)/m
    P=curl(curl(u)-cross(w,u))+cross(w,curl(u)-cross(w,u))-M(u)
    P0=curl(curl(u))+grad(dot(w,u))-w*div(u)+V(u)-M(u)
    Q=Ra(curl(curl(R(u)))-B(R(u)))
    err=l2(P-P0)/l2(u)
    diff=l2(Q-P)/(l2(u)*a**2)
    print("a",a,"curl identity",err,"congruence error / a^2",diff)
    assert err<1e-12 and .1<diff<30

# Small Fourier collocation matrices, complex quasi-momentum and arbitrary masses.
def derivative(n,angle):
    I=np.eye(n)
    return np.fft.ifft((1j*(n*np.fft.fftfreq(n)+angle))[:,None]*np.fft.fft(I,axis=0),axis=0)
def tensor(a,b,c):return np.kron(np.kron(a,b),c)
n=5
x=2*np.pi*np.arange(n)/n;I=np.eye(n)
X=derivative(n,.13)-np.diag(.05*np.sin(x))
Y=derivative(n,.36)-np.diag(.07*np.cos(x))
Z=derivative(n,.11)
dx,dy,dz=tensor(X,I,I),tensor(I,Y,I),tensor(I,I,Z)
O=dx*0
C=np.block([[O,-dz,dy],[dz,O,-dx],[-dy,dx,O]])
m=np.diag(1+.03*np.sin(x)); nn=m+np.diag(.011*np.cos(2*x))
M=block_diag(*[tensor(I,I,v) for v in (m,m,nn)])
actual=eigvalsh(C.conj().T@C-M)
want=[];worst=0.;peak=0.
for a in np.linalg.svd(X,compute_uv=False):
    for b in np.linalg.svd(Y,compute_uv=False):
        r=np.hypot(a,b)
        W=np.hstack([Z,-r*I])
        te=Z.conj().T@Z+r*r*I-m
        B=block_diag(m,nn)
        tm=W.conj().T@W-B
        want.extend(eigvalsh(te));want.extend(eigvalsh(tm))
        # Solve (W*W-B)u=f with s=Wu.
        f=rng.normal(size=2*n)+1j*rng.normal(size=2*n)
        S=W@np.linalg.inv(B)@W.conj().T-I
        s=np.linalg.solve(S,W@np.linalg.solve(B,f))
        ans=np.linalg.solve(B,W.conj().T@s-f)
        worst=max(worst,l2(tm@ans-f)/l2(f))
        gap=min(abs(eigvalsh(np.sqrt(nn)@S@np.sqrt(nn))))
        peak=max(peak,np.linalg.norm(np.linalg.inv(tm),2)*min(1,gap))
print("TE and TM block spectra discrepancy",max(abs(np.sort(want)-actual)))
print("max TM inverse residual",worst,"max min(gap,1) times inverse norm",peak)
assert np.max(abs(np.sort(want)-actual))<1e-11 and worst<1e-12 and peak<10

