"""Small numerical checks of the estimates in proof/grid.md. No certification."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"sim"))
from maxwell import symbol, dielectric, bump, labels, Host
import numpy as np
import scipy.linalg as la
pi=np.pi
rng=np.random.default_rng(499139)
ab=lambda v: np.linalg.norm(v,axis=-1)
m=1001
u=np.linspace(-.5,.5,m)
for order in (6,8):
    q,q1=symbol(u,1,order)
    assert np.all(abs(q)+1.e-14>=2/pi*abs(u))
    assert np.all(abs(q)<=abs(u)+1.e-14)
    assert np.all(abs(u-q)<=2*abs(u)**3+1.e-14)
    q2=np.gradient(q1,u)
    assert max(abs(q1))<=1+1.e-14 and max(abs(q2))<100
    print('order',order,'largest derivatives',max(abs(q1)),max(abs(q2)))
p=rng.uniform(-.5,.5,size=(100,3))
for order in (6,8):
    q,_=symbol(p,1,order)
    c=np.cross(p,q);c/=ab(c)[:,None]
    d=np.cross(p,c)/ab(p)[:,None];e=np.cross(q,c)/ab(q)[:,None]
    h,g=rng.normal(size=(2,len(q),1))
    l=np.cross(p,h*c+g*d)
    r=np.cross(q,h*c+g*e)
    assert np.max(ab(l-r)-ab(p-q)*np.hypot(h,g).ravel())<1.e-13
    assert np.max(abs(np.sinc(p).prod(axis=1)-1)-20*ab(p)**2)<0
# quadrature check, finite H1 product, transverse inverse bounds
def a(x):
    return 1/(dielectric(x)+16*bump((x+.5)%1-.5))
N=4
th=np.array([.24,.37,.19])
p=labels(N)+th
q,_=symbol(p,N)
off=(np.eye(3)*.5+.5)
x=(labels(N)[:,None,:]+off)/N
def U(x):
    return np.exp(2j*pi*np.einsum('ij,lcj->lci',p,x))/N**1.5
U0=U(x)
cross=1j*np.cross(q[:,None,:],np.eye(3)).transpose(0,2,1)
assert np.max(abs(cross-cross.conj().transpose(0,2,1)))==0
M=(U0[:,:,:,None,None]*np.eye(3)[None,:,None,:,None]*cross[None,None,:,:,:]).sum(axis=3)
M=M.reshape(3*N**3,3*N**3)
s=a(x)
g,H=la.eigh(M.conj().T@(s.ravel()[:,None]*M))
I=(g>1.e-9)&(g<=1)
v=rng.normal(size=I.sum())
h=(H[:,I]@v/la.norm(v)).reshape(-1,3)
X=np.einsum('lij,lj->li',cross,h)
d=ab(N/pi*np.sin(pi*p/N))
T=lambda x: np.einsum('lci,ic->lc',U(x),X)
w=la.norm(d[:,None]*X)
W=la.norm(ab(p)[:,None]*X)
Y=T(x)
bound=1+np.sqrt(3)*4096*la.norm(X)/(2*pi)
constant=pi/2*22*(1+np.sqrt(3)*4096*np.sqrt(22)/(2*pi))
assert constant<2e5
print("GR6 a priori bound",constant)
assert w**2/22<=w*bound and W<=pi/2*w
assert la.norm(np.einsum('lci,lc->ic',U0.conj(),s*Y)*ab(p)[:,None])<=2*(W+np.sqrt(3)*4096*la.norm(X))
print('N, low rank, curl norm, discrete and Fourier H1 seminorm',N,I.sum(),la.norm(X),w,W)
quad=(s*abs(Y)**2).sum()
avg=0
k=6
for r in (np.indices((k,)*3).reshape(3,-1).T+.5)/k-.5:
    x1=x+r/N
    avg+=(a(x1)*abs(T(x1))**2).sum()/k**3
assert abs(avg-quad)<=1.e16/N**2
print('sampled vs fine quadrature',quad,avg)
for N in (4,6):
    k=np.array([1.e-5,0.,0.])
    r=rng.uniform(-.5,.5,size=(250,3))
    assert max(abs((a(r+k)-a(r-k))/(2.e-5)))<4096
    assert max(abs((a(r+k)+a(r-k)-2*a(r))/1.e-10))<1.e10
    host=Host(N)
    y=host.bands(th)
    print('N, first 9 host bands',N,y)
    z=host.local(th)
    assert np.linalg.eigvalsh(z[1])[0]>-1.e-12
    for u0 in (2.,6.,7.):
        A=host.matrix(th,0,.612)
        # Full field inertia at the same frequency.
        F=la.block_diag(*[host.matrix(th,j,.612) for j in range(4)])
        B=np.concatenate(host.U,axis=0)[:,host.maps[0][1]]*np.sqrt(host.b)
        n=lambda L:int(np.sum(la.eigvalsh(L)<0))
        shift=n(F-.612**2*u0*B@B.conj().T)-n(F)
        diff=np.sum(la.eigvalsh(z[0])>1/u0)
        assert diff==shift
        print('amplitude, index change, count',u0,diff,shift)
# Periodic semiconvexity test including degeneracies: one-direction trace.
x=np.arange(2048)/2048
def data(s):
    a=np.array([1.05+.2*np.sin(2*pi*x),1.05-.2*np.sin(2*pi*x),1.05+.2*np.cos(2*pi*x)]).T
    M=a[:,:,None]*np.eye(3)
    M[:,0,1]=M[:,1,0]=s
    return np.linalg.eigvalsh(M)[:,::-1]
def D(x):
    return (np.roll(x,-1,axis=0)-x)*len(x)
H=.2*(2*pi)**2
s=.003
v1,v2=data(0.),data(s)
for u in (v1,v2):
    S=np.maximum(u-1,0).cumsum(1)
    assert np.all((abs(D(D(S))).mean(0))<=2*np.arange(1,4)*H)
    assert np.all((abs(D(D(np.clip(u-1,0,.1)))).mean(0))<=8*np.arange(1,4)*H)
d=np.clip(v1-1,0,.1)-np.clip(v2-1,0,.1)
v=(D(d)**2).mean(0)
bound=16*np.arange(1,4)*s*H
assert np.all(v<=bound)
print('clipped mean-square slope error and 1D upper bounds',v,bound)
# Gram scalar calculation at a degenerate equal pair of direct sums.
A=rng.normal(size=(4,4))
A=(A+A.T)/2
L=np.eye(2)*6-A[2:,2:]
R=la.solve(L,A[2:,:2])
B=np.vstack((np.eye(2),R))
T=np.kron(B[:,0:1],np.eye(2))
assert np.allclose(T.T@T,np.eye(2)*(1+la.norm(R[:,0])**2))
print('degenerate lift mass',T.T@T)
# Discrete witness for complex first phase and component blocks.
N=4
p=labels(N)+th
p=p.astype(complex)
for j in (2,3):
    p[:,0]=p[:,0].real+1j*j
    q,_=symbol(p,N)
    F=(q**2).sum(1)[:,None,None]*np.eye(3)-q[:,:,None]*q[:,None,:]
    F=la.block_diag(*F)
    F0=F.copy()
    A=.612**2*(.7*np.eye(len(p))+.3*np.ones((len(p),len(p)))/len(p))
    F-=np.kron(A,np.eye(3))
    a=np.arange(0,3*len(p),3); b=np.setdiff1d(np.arange(len(F)),a)
    S=F[np.ix_(a,a)]-F[np.ix_(a,b)]@la.solve(F[np.ix_(b,b)],F[np.ix_(b,a)])
    print('witness cancellation error',la.norm(S+A,2))
    if j==3: assert la.norm(S+A,2)<1.e-3
print('PASS')
