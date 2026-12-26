"""Numerical diagnostics for the response estimate retaining the ratio of scales."""
from spin import *
from stress import currents
from entropy_gradient import gradient, apply
from numpy.polynomial.legendre import leggauss

def window(n):
    _,h,j,t=currents(n)
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    e,p=np.linalg.eigh(H(n)[sel][:,sel].toarray())
    e-=e[0]
    psi=np.zeros(1<<n)
    psi[sel]=p[:,0]
    def mat(x):
        return p.T@(x[sel][:,sel]@p)
    def mov(x):
        return sum(s*np.roll(x,k,axis=0) for s,k in zip([1,4,6,4,1],range(-2,3)))/16.
    xv=mov(np.array([mat(ti-V**2*hi)[:,0] for ti,hi in zip(t,h)]))
    jv=mov(np.array([mat(ji)[:,0] for ji in j]))
    r=n/2
    de=e[:,None]-e[None,:]
    # odd smooth time test, v*u*exp(-u^2/2) up to normalization in frequency
    X=sum((1.+np.cos(4*np.pi*a/n))*mat(ti-V**2*hi) for a,(ti,hi) in enumerate(zip(t,h)))
    # the energy-bin check works with any smooth rapid multiplier
    Y=1j*r*de*np.exp(-.025*(r*de/V)**2)*X
    assert np.linalg.norm(Y-Y.conj().T)<1.e-10
    Y/=np.linalg.norm(Y[:,0])
    bins=np.floor(r*e/V).astype(int)
    est=0
    for a in range(bins.max()+1):
        A=np.flatnonzero(bins==a)
        if len(A)==0: continue
        local=sum(opnorm(Y[np.ix_(A,bins==b)])*np.linalg.norm(Y[bins==b,0])
                  for b in set(bins))
        est+=local**2
    y2=(Y@Y)[:,0]
    assert np.linalg.norm(y2)<=np.sqrt(est)+1.e-10
    # truncate the operator at K and bound the effect on a vacuum perturbation
    err=0
    a,u=np.linalg.eigh(Y)
    for k in [.75,1.,2.,4.]:
        Yk=(u*np.clip(a,-k,k))@u.conj().T
        dx=np.linalg.norm(Y[:,0]-Yk[:,0])
        err=max(err,dx*k/np.linalg.norm(y2))
        assert dx*k<=np.linalg.norm(y2)+1.e-10
    # exact zero and sine frequency cancellation on the entire set of bonds
    l=n//3
    q=np.arange(n)
    f=n/(2*np.pi)*np.sin((q-(l-1)/2)*2*np.pi/n)
    g=np.roll(f,-1)-f
    omega=2*V*np.sin(np.pi/n)
    theta=np.pi*l/n
    scale=theta/np.sin(theta)
    z=p.T@gradient(psi,n,range(l))[sel]
    def resp(a): return (2j*(a.conj()@z)).real
    x,w=leggauss(192)
    def weight(x):
        def bump(t):
            return np.exp(-1./np.maximum(1.e-12,1.-t*t))
        return (8*bump(2*x)-bump(x))/(3*(w@bump(x)))
    def phi(xi):
        return (w*weight(x))@np.cos(x[:,None]*xi[None,:]*.1)
    def Q(om,r):
        return phi(e*r)/phi(np.array([om*r]))[0]
    def k(om,r,R):
        return (Q(om,r)-Q(om,R))*(1j*e)/np.where(abs(om**2-e**2)>1e-12,om**2-e**2,1.)
    sig=scale*np.cos(theta)
    exact=resp(scale*f@jv)-resp(k(0,0,n)*xv.sum(axis=0))
    val=scale*resp(Q(omega,n)*(f@jv))
    dmax=0
    prev=0
    for R in [1,2,4,n]:
        if R<=prev: continue
        k0,kp=k(0,prev,R),k(omega,prev,R)
        direct=scale*kp*(g@xv)-sig*k0*xv.sum(axis=0)
        alt=scale*(kp*((g-np.cos(theta))@xv)+np.cos(theta)*(kp-k0)*xv.sum(axis=0))
        dmax=max(dmax,np.max(abs(direct-alt)))
        val+=resp(alt)+(sig-1)*resp(k0*xv.sum(axis=0))
        prev=R
    assert max(dmax,abs(exact-val))<1.e-9
    print(n,"%.7f %.7f %.7f %.3e"%(np.linalg.norm(y2),np.sqrt(est),err,abs(exact-val)))

def perturb(n,rng):
    psi=ground(n)[1].astype(complex)
    A=[0,1]
    T=randmat(rng,4,4)
    Y=T+T.conj().T
    chi=-1j*apply(Y,psi,n,A)
    chi/=np.linalg.norm(chi)
    def state(u):
        q=psi+u*chi
        return q/np.linalg.norm(q)
    def power(v,s,t):
        rho=reduce(v,n,s)
        a,u=np.linalg.eigh(rho)
        return apply((u*np.maximum(a,1e-30)**(1j*t))@u.conj().T,v,n,s)
    a=list(range(1,n//2+1))
    z=gradient(psi,n,a)
    first=2*np.vdot(chi,z).real
    frac=0.
    slope_err=[]
    for eps in [.25,.05,.01,.002]:
        eta=state(eps)
        for t in [.01,.3,1.,4.]:
            d=np.linalg.norm(power(eta,a,t)-power(psi,a,t))
            frac=max(frac,d/np.linalg.norm(eta-psi)/np.sqrt(1+4*t*t))
        slope_err.append(abs((ent(reduce(eta,n,a))-ent(reduce(psi,n,a)))/eps-first))
    assert frac<=np.sqrt(2.)+1.e-8
    print(n,"%.7f"%frac," ".join("%.7f"%x for x in slope_err))
if __name__=="__main__":
    print("N   second action, bin estimate, largest clipping ratio, cancellation residual")
    for n in [6,8,10]: window(n)
    print("N   phase ratio, first-variation errors at 0.25, 0.05, 0.01, 0.002")
    rng=np.random.default_rng(586)
    for n in [6,8,10]: perturb(n,rng)
    print("PASS")

