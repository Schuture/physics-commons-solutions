"""Finite checks for the log-vector decomposition and relative resolvents."""
import numpy as np
from scipy.linalg import expm
from numpy.linalg import norm
from math import pi
from spin import H,ground,ent,reduce,randmat,opnorm
from entropy_gradient import gradient,apply,power

def resolvent(v,n,A,C):
    sites=A+C
    order=sites+[x for x in range(n) if x not in sites]
    m=v.reshape([2]*n).transpose(order).reshape(2**len(sites),-1)
    x,s,y=np.linalg.svd(m,full_matrices=False)
    good=s>1.e-12
    p=s[good]**2
    sigma=np.kron(reduce(v,n,A),reduce(v,n,C))
    g,e=np.linalg.eigh(sigma)
    L=g[:,None]/p[None,:]
    r=e.conj().T@x[:,good]*s[good]
    def act(d):
        w=e@(d*r)@y[good,:]
        return w.reshape([2]*n).transpose(np.argsort(order)).ravel()
    lv=gradient(v,n,A)+gradient(v,n,C)-gradient(v,n,sites)
    assert norm(act(-np.log(L.clip(min=1.e-25)))-lv)<1.e-8
    I=ent(reduce(v,n,A))+ent(reduce(v,n,C))-ent(m@m.conj().T)
    assert abs(np.vdot(v,lv)-I)<1.e-9
    return I,lv,lambda t:act(1/(L+t))

def nested(v,n):
    a,l,r=resolvent(v,n,[0],[n//2])
    b,m,w=resolvent(v,n,[0,1],[n//2,n//2+1])
    L=8
    ts,wt=np.polynomial.legendre.leggauss(128)
    vec=np.zeros(len(v),dtype=complex)
    bound=0.;mx=0.
    for t,x in zip(np.exp(L*ts),wt*L):
        d=t*(w(t)-r(t))
        gap=np.vdot(v,d).real
        cost=norm(d)**2
        assert cost<=gap+1.e-9
        mx=max(mx,cost/max(gap,1.e-12))
        bound+=x*gap
        vec+=x*d
    assert norm(vec)**2<=2*L*(b-a)+1.e-8 and bound<=b-a+1.e-9
    print("n=%d   information loss %.8f   integrated gap %.8f   max ratio %.8f   cutoff error %.4g"%(n,b-a,bound,mx,norm(vec-(m-l))))

def centered(z,psi):
    return z-psi*np.vdot(psi,z)

def quartet(psi,N,a,b,c):
    z=lambda i,j:gradient(psi,N,range(i,j))
    t=z(0,a)-z(a,b)+z(b,c)-z(0,c)
    return centered(t,psi)

def end(psi,N,s,rev):
    order=list(range(N))
    if rev: order=order[::-1]
    z=lambda i,j:gradient(psi,N,order[i:j])
    a=s//2
    b=a//2
    e1=(z(0,a)+z(0,s)-z(a,s))/2
    e2=(z(0,b)+z(0,a)-z(b,a))/2
    q=z(0,b)-z(b,a)+z(a,s)-z(0,s)
    assert norm(e1-e2+q/2)<1.e-9
    return centered(e1-e2,psi)

def cocycle(psi,N,A,C,u):
    def power_unit(s,y):
        p=reduce(psi,N,s)
        return power(p,y)+np.eye(len(p))-power(p,0.)
    v=apply(power_unit(A+C,1j*u),psi,N,A+C)
    for b in (A,C):
        v=apply(power_unit(b,-1j*u),v,N,b)
    return v

def circle(N):
    _,psi=ground(N)
    h=H(N).toarray()
    n=N//2
    # first endpoint increment
    u=end(psi,N,n,False)
    q=quartet(psi,N,(n//2)//2,n//2,n)
    assert norm(q+2*u)<1.e-9
    end(psi,N,n,True)
    z=gradient(psi,N,range(n))
    s=np.vdot(psi,z).real
    cap=norm(centered(z,psi))**2
    p=np.linalg.eigvalsh(reduce(psi,N,range(n)))
    p=p[p>1.e-12]
    assert abs(cap-p@(np.log(p)+s)**2)<1.e-8
    if N<=8:
        A=[0]; C=[4]
        _,l,_=resolvent(psi,N,A,C)
        u=.00001
        assert norm((cocycle(psi,N,A,C,u)-psi)/(1j*u)-l)<1.e-4
        from stress import bond
        from spin import trnorm
        # evolve the two points by a cut ring on two separate three-site arcs
        hcut=-.5*sum(bond(N,i) for i in (7,0,3,4)).toarray()
        for t in (.1,.01):
            gate=expm(1j*t*(h-np.eye(1<<N)*np.vdot(psi,h@psi)))
            cut=expm(1j*t*hcut)
            chi=cut.conj().T@psi
            sm=trnorm(reduce(chi,N,A+C)-reduce(psi,N,A+C))
            _,lcut,_=resolvent(chi,N,A,C)
            d=norm(gate@l-cut@lcut)
            assert d<=5*t*t
            print("time %.3g   density distance %.6g   gradient distance %.6g"%(t,sm,d))
    else:
        # test the bound of the spectral tail by integrated time differences
        ee,R=np.linalg.eigh(h)
        eps=ee-ee[0]
        xx=abs(R.T@q)**2
        for t in (.1,.2,1.0):
            tail=xx[t*eps>1].sum()
            mean=2*np.sum((1-np.sinc(eps*t/pi))*xx)
            assert tail<4*mean+1.e-12
    print("n=%d   S=%.8f   capacity=%.8f  quartet norm=%.8f"%(N,s,cap,norm(q)))

if __name__=="__main__":
    rng=np.random.default_rng(50457)
    for N in (6,8):
        v=randmat(rng,2**N,1).ravel()
        nested(v/norm(v),N)
        nested(ground(N)[1],N)
    for N in (8,10):
        circle(N)
    print("PASS")

