"""Check the fixed bandwidth truncation in a four-gap pilot and the strip estimates."""
from ladder_demo import np,grid,rhs,frequencies,band_edges,root,solve_ivp
from math import factorial,exp,log
M=4
T=1853.74
g,a,b=grid(M,.162)
nu=frequencies(a,b)[0]
n=np.round(T*nu)
b=b+root(lambda x:frequencies(a,b+x)[0]-n/T,np.zeros(M),tol=1.e-10).x
assert max(abs(frequencies(a,b)[0]*T-n))<1.e-8
u=np.random.default_rng(71).uniform(0,2*np.pi,M)
ns=32768
x=np.linspace(0,T,ns+1)
fun=rhs(a,b)
ode=solve_ivp(fun,(0,T),u,method='DOP853',rtol=9.e-13,atol=4.e-14,t_eval=x)
assert ode.success
mu=.5*((a+b)[:,None]+(b-a)[:,None]*np.cos(ode.y[:,:-1]))
Q=np.sum((a+b)[:,None]-2*mu,axis=0)
freq=2*np.pi*np.fft.fftfreq(ns,T/ns)
q=np.fft.fft(Q)
print('M',M,'g',g,'T',T,'turns',n,'sup Q %.6g'%abs(Q).max())
for cut in (2.2,4.,7.):
    q1=q.copy()
    q1[abs(freq)>cut]=0
    Q1=np.fft.ifft(q1).real
    P=int(np.ceil(4.3*T/(2*np.pi)))
    e=np.sort(np.r_[band_edges(Q1,T,P,0.,b[-1]+.2),band_edges(Q1,T,P,1.,b[-1]+.2)])
    pairs=np.c_[e[2*n.astype(int)-1],e[2*n.astype(int)]]
    lo=np.r_[e[0],pairs[:,1]]
    hi=np.r_[pairs[:,0],2.]
    dist=np.maximum(lo[:,None,None]+lo[None,:,None]+lo[None,None,:]-1,
        1-hi[:,None,None]-hi[None,:,None]-hi[None,None,:]).min()
    print('cut',cut,'waves',2*P+1,'sup error %.6g edge error %.6g threefold distance/g %.8g'%
        (max(abs(Q-Q1)),max(abs(e[0]),abs(pairs-np.c_[a,b]).max()),dist/g))
assert dist>.011*g
def J(w):
    return np.exp(.5*np.sum(np.log(1-w*mu)-.5*np.log(1-w*a[:,None])-.5*np.log(1-w*b[:,None]),axis=0))
def cauchy_J(w):
    return np.exp(.5*np.sum(np.log(1-w*mu[:,::256])-.5*np.log(1-w*a[:,None])-.5*np.log(1-w*b[:,None]),axis=0))
for k in (1,2,3,4,5):
    nodes=-np.linspace(1/32,1/64,k+1)
    val=np.array([cauchy_J(j)-1 for j in nodes])
    assert np.max(abs(val))<np.max(abs(Q))
    errs=[]
    for w in np.exp(1j*np.linspace(0,2*np.pi,39))/64:
        r=w-nodes
        m=nodes[:,None]-nodes
        np.fill_diagonal(m,1)
        y=(np.prod(r)/r)/np.prod(m,axis=1)
        assert abs(y).sum()<(6*np.e)**k
        err=max(abs(cauchy_J(w)-1-y@val))
        errs.append(err)
        assert err<3*(3/14)**(k+1)
    print('Lagrange k',k,'max interpolation error %.7g'%max(errs))
ws=np.exp(2j*np.pi*np.arange(48)/48)/64
j=np.stack([J(w) for w in ws])
V=4*(j/ws[:,None]).mean(axis=0)
jj=np.fft.fft(j,axis=1)
dx=np.fft.ifft(1j*freq*jj,axis=1)
dxx=np.fft.ifft(-(freq**2)*jj,axis=1)
print('circle error %.5g, ODE error %.5g, J deviation %.6g, derivative %.6g'%
     (max(abs(V-Q)),abs(dxx-Q*j+(j-j**(-3))/ws[:,None]).max(),abs(j-1).max(),abs(dx).max()))
assert max(abs(V-Q))<1.e-10 and abs(dxx-Q*j+(j-j**(-3))/ws[:,None]).max()<1.e-4
assert abs(j-1).max()<.01 and abs(dx).max()<1.
for Y in np.r_[np.linspace(np.log(4),200,2500),[3.e2,1.e3,1.e4,1.e6]]:
    N=int(np.ceil(Y/4.5))
    b0=log(2)-Y+N*log(6*np.e)
    b1=log(3)+(N+1)*log(3/14)
    assert np.logaddexp(b0,b1)<log(50)-Y/3
    if Y>=100:
        assert log(500)-Y/3+100*Y/5000<log(.12)
    else:
        assert .04*exp(100*Y/50000)<.12
    # Conservative contour height Y/1e5. Geometric tail through cut 1e7.
    logM=11*Y
    logT=log(2.e13)+logM
    assert log(100)+log(2)+logT+log(1.e5)-100*Y < -logM+log(1.e-5)
    assert 6*1.e7/(2*np.pi)<1.e7
    assert 1.99e-2/1.5>.013
print('strip and truncation constants passed')
