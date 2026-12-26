"""Four-gap example with the exact shape constraints. Independent spectral checks."""
from ladder_calculus import np,grid,deriv,freq
from ladder_demo import band_edges,rhs,frequencies
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
M=4
T=1853.74
g,a,b0=grid(M,.162)
n=np.round(T*freq(a,b0))
b=b0.copy()
for step in range(4):
    b+=deriv(a,b)[1]@(n/T-freq(a,b))
nu=frequencies(a,b,nq=128)[0]
print('T',T,'integer turns',n,'max error',max(abs(T*nu-n)))
print('a',a,'b',b,'max shift/g',abs(b-b0).max()/g)
assert max(abs(T*nu-n))<1.e-8 and abs(b-b0).max()<.001*g
f=rhs(a,b)
u0=np.random.default_rng(71).uniform(0,2*np.pi,M)
def trace(u):
    mu=(a+b+(b-a)*np.cos(u))/2
    v=f(None,u)
    dm=-.5*(b-a)*np.sin(u)*v
    dlog=.5*dm/mu
    for i in range(M):
        for j in range(M):
            if j!=i:
                dlog[i]+=.5*dm[i]*(1/(mu[i]-a[j])+1/(mu[i]-b[j]))-(dm[i]-dm[j])/(mu[i]-mu[j])
    ddm=-.5*(b-a)*np.cos(u)*v*v+dm*dlog
    return mu,dm,ddm,np.sum(a+b-2*mu)
def K(u,E):
    mu,dm,ddm,Q=trace(u)
    z=E-mu
    F=np.prod(z)
    Fx=-F*(dm/z).sum()
    Fxx=Fx*Fx/F-F*(ddm/z+(dm/z)**2).sum()
    return np.array([[-Fx/2,F],[(Q-E)*F-.5*Fxx,Fx/2]])
def R(z):
    return z*np.prod((z-a)*(z-b))
def ODE(t,w):
    u=w[:M]
    val=-(b-a)@np.cos(u)
    stack=[]
    for E,X in zip(Etest,w[M:].reshape(-1,2,2)):
        stack.append((np.array([[0.,1.],[val-E,0.]])@X).ravel())
    return np.concatenate([f(t,u)]+stack)
Etest=np.r_[0, (a+b)/2, 1., 1.6]
z=solve_ivp(ODE,(0,2.),np.r_[u0,np.tile(np.eye(2).ravel(),len(Etest))],
            method='DOP853',rtol=2.e-13,atol=1.e-14,t_eval=np.linspace(0,2,19))
err=[]
for w in z.y.T:
    u=w[:M]
    for E,X in zip(Etest,w[M:].reshape(-1,2,2)):
        err.append([abs(np.linalg.det(K(u,E))-R(E)),abs(X@K(u0,E)-K(u,E)@X).max()])
print('max abs errors in trace determinant, transfer conjugacy',np.max(err,axis=0))
assert np.max(err)<1.e-9
# Collision test on the free system where the monodromy is I at E=1.
s,w=roots_legendre(64)
t=np.pi*(s+1)
v=np.array([np.cos(t),np.sin(t)])
gram=(v*(np.pi*w))@v.T
def disc(E):
    q=np.sqrt(E)
    return -4*np.sin(2*np.pi*q)**2
for h in (1.e-4,1.e-5,1.e-6):
    x=disc(1+h)/h**2
    print('free discriminant/h^2',x,'predicted limit',-4*np.linalg.det(gram))
    assert x<0 and abs(x+4*np.linalg.det(gram))<45*h
ns=32768
sol=solve_ivp(f,(0,T),u0,method='DOP853',rtol=9.e-13,atol=4.e-14,t_eval=np.linspace(0,T,ns+1))
ret=max(abs(sol.y[:,-1]-u0-2*np.pi*n))
mu=.5*((a+b)[:,None]+(b-a)[:,None]*np.cos(sol.y[:,:-1]))
W=(a+b).sum()-2*mu.sum(axis=0)
zero=np.sqrt(mu.prod(axis=0))
k=np.fft.fftfreq(ns,T/ns)*2*np.pi
print('phase closure error',ret,'sup W',abs(W).max(),'mean W',W.mean())
print('mean W*a',np.mean(W*zero),'positive zero-mode rms residual',np.linalg.norm(np.fft.ifft(k**2*np.fft.fft(zero))+W*zero)/np.linalg.norm(zero))
assert ret<4.e-6 and abs(np.mean(W*zero))<2.e-7
assert max(abs(k*np.fft.fft(W)))/ns < M**12
assert W.min()<0<W.max()
for rad in (3.,4.3):
    P=int(np.ceil(rad*T/(2*np.pi)))
    ev=np.sort(np.r_[band_edges(W,T,P,0.,b[-1]+.2),band_edges(W,T,P,1.,b[-1]+.2)])
    pairs=np.c_[ev[2*n.astype(int)-1],ev[2*n.astype(int)]]
    err=max(abs(ev[0]),abs(pairs-np.c_[a,b]).max())
    print('plane waves',2*P+1,'largest edge error',err,'gap edges')
    print(pairs)
    lo=np.r_[ev[0],pairs[:,1]]
    hi=np.r_[pairs[:,0],2.]
    low3=lo[:,None,None]+lo[None,:,None]+lo[None,None,:]
    high3=hi[:,None,None]+hi[None,:,None]+hi[None,None,:]
    gap=np.maximum(low3-1,1-high3).min()
    print('minimum distance from 1 of threefold sums (units g)',gap/g)
assert err<.00025*g and gap>.011*g
# A finite-dimensional pencil stress test for both the gap inclusion and the width conversion.
rng=np.random.default_rng(171)
ratios=[]
for d in (.001,.05,.15,.35,.5):
    for i in range(150):
        U=rng.normal(size=(15,15))
        U=np.linalg.qr(U)[0]
        B=(U*(1+rng.uniform(-d,d,15))**(-.5))@U.T
        energies=rng.uniform(-.65,.65,15)
        energies[0]=-.65
        energies[-1]=.65
        r=min(abs(energies))/(1+d)
        E=1+np.linalg.eigvalsh((B*energies)@B)
        x=max(E[E<1])
        y=min(E[E>1])
        ratios.append([r/min(abs(E-1)),r*(x+y)/(y-x)])
print('pencil predicted/actual max distance and relative-width ratios',np.max(ratios,axis=0))
assert np.max(ratios)<1.
print('Numerical shape test only. Sampled contrast',3*abs(W).max(),'is above the weak regime.')
print('PASS')
