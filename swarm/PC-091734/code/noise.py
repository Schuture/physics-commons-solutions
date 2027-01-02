"""Independent finite-interval checks for Appendices C and D.
Complex random axes, trace-pairing checks and direct transducer reductions.
Only numerical identities, with no bearing on the analytic constants."""
import numpy as np
from scipy.linalg import expm, norm, sinm, cosm
from scipy.integrate import solve_ivp

def rngmatrix(random, d):
    return random.normal(size=(d,d))+1j*random.normal(size=(d,d))

def herm(X):
    return (X+X.conj().T)/2

def density(random,d):
    A = rngmatrix(random,d)
    X = A@A.conj().T
    return X/np.trace(X)

def spin_channel(random,d):
    X=herm(rngmatrix(random,d))
    s,c=sinm(X),cosm(X)
    r=2.1
    f=-.72
    W=np.block([[s,c],[c,-s]])
    rho=density(random,d)
    purezero=np.diag([1.,0])
    t0=np.kron(purezero,rho)
    out=-1j*f*(W@t0-t0@W)+r*(W@t0@W-t0)
    traced=np.trace(out.reshape(2,d,2,d),axis1=0,axis2=2)
    U=expm(1j*X)
    predicted=-1j*f*(s@rho-rho@s)+r*((U@rho@U.conj().T+U.conj().T@rho@U)/2-rho)
    return max(norm(traced-predicted), norm(W@W-np.eye(2*d)),abs(np.trace(W)))

def chain(random,d,r):
    tau=2.7
    X=herm(rngmatrix(random,d))
    Y=herm(rngmatrix(random,d))
    X/=norm(X,2)
    Y/=norm(Y,2)
    rho0=density(random,d)
    P=density(random,d)
    P/=norm(P,2)
    shape=(d,d)
    def Z(t):
        return .69*(np.cos(2.4*t)*X+np.sin(2.4*t)*Y)
    def f(t):
        return np.cos(6.41*t+.41)
    def deriv(t,Q):
        return 1j*(Z(t)@Q-Q@Z(t))
    def dissip(t,Q):
        return r/2*deriv(t,deriv(t,Q))
    def back(t,z):
        A=z.reshape(shape)
        return (-dissip(t,A)-f(t)*deriv(t,A)).ravel()
    def solve(fun,t,y0):
        sol=solve_ivp(fun,t,y0,method='DOP853',rtol=2e-11,atol=2e-13,dense_output=True)
        assert sol.success
        return sol.sol
    def mat(t):
        A,H=Ad(t).reshape(shape),Z(t)
        R=np.linalg.inv(3*np.eye(d)-A)
        C=deriv(t,R)
        K=C@(3*np.eye(d)-A)@C
        return A,R,C,K
    Ad=solve(back,(tau,0),P.ravel())
    err=[]
    for t in np.linspace(.0,tau,31):
        A,R,C,K=mat(t)
        dr=R@back(t,A).reshape(shape)@R
        err.append(norm(dr+dissip(t,R)+f(t)*C-r*K))
        assert np.linalg.eigvalsh(K-2*C@C).min()>-1e-13
        assert np.linalg.eigvalsh(3*C@C-K).min()>-1e-13
    # Integrate the *forward* state derivative and check both pairings,
    # without assuming the input commutes with the backward observable.
    n=d*d
    def forward(t,y):
        sig=y[:n].reshape(shape)
        G=y[n:2*n].reshape(shape)
        A,R,C,K=mat(t)
        ds=dissip(t,sig)
        dg=dissip(t,G)-f(t)*deriv(t,sig)
        return np.r_[ds.ravel(), dg.ravel(), np.trace(sig@C)*f(t),
                     r*np.trace(sig@K),np.trace(G@(f(t)*C-r*K))]
    s0=np.r_[rho0.ravel(),np.zeros(n+3,dtype=complex)]
    end=solve(forward,(0,tau),s0)(tau)
    sig=end[:n].reshape(shape)
    G=end[n:2*n].reshape(shape)
    q,v,m=end[-3:]
    r1=abs(np.trace(rho0@mat(0)[1])-np.trace(sig@mat(tau)[1])+v-q)
    r2=abs(q-np.trace(G@mat(tau)[1])-m)
    return max(err), r1, r2

def compression(random):
    n=6
    H=np.zeros((2**n,2**n),complex)
    y=np.array([[0,-1j],[1j,0]])
    for j in range(n):
        H+=random.uniform(.1,.4)*np.kron(np.eye(2**j),np.kron(y,np.eye(2**(n-j-1))))
    psi=np.ones(1)
    for j in range(n):
        a=random.uniform(.05,.08)
        psi=np.kron(psi,[np.cos(a),np.sin(a)])
    q=np.array([i.bit_count() for i in range(2**n)])
    keep=(q<=3).astype(float)
    Hc=keep[:,None]*H*keep[None,:]
    assert norm((H-Hc)[:,q<3])<1.e-13
    assert abs(np.vdot(psi,H@psi))<1.e-13
    # Duhamel compression inequality using a quadrature.
    from scipy.integrate import quad
    b=.43
    diff=norm((expm(1j*b*H)-expm(1j*b*Hc))@psi)
    integ=quad(lambda t:norm((H-Hc)@expm(1j*t*H)@psi),0,b)[0]
    assert diff<=integ+1e-10
    return diff,integ

if __name__=='__main__':
    random=np.random.default_rng(514)
    print('spin reduction residual',max(spin_channel(random,d) for d in [2,3,7,11]))
    for rate in [0.,.037,1.,10.,100.]:
        a,b,c=chain(random,5,rate)
        assert max(a,b,c)<1.e-8
        print('r %7.3f   resolvent %.4g   endpoint %.4g   response %.4g'%(rate,a,b,c))
    print('compression: actual vs integral',*compression(random))
