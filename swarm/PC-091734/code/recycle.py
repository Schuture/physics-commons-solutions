"""Numerical checks for Appendix E, slow pulse and order of jump leakage."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from scipy.integrate import solve_ivp

def amp(z,d,phi,x,g):
    v=np.exp(1j*(d*z-phi))
    Q=g*np.exp(-z*z/2)*np.array([[v*x,v],[v.conjugate()*x,-v.conjugate()]])/np.sqrt(2)
    H=np.zeros((4,4),complex)
    H[2:,:2]=Q
    H[:2,2:]=Q.conj().T
    return H

def test(d,x,g):
    def prop(phi):
        z=solve_ivp(lambda z,y:(-1j*amp(z,d,phi,x,g)@y.reshape(4,2)).ravel(),
            (-9.,9.),np.eye(4,dtype=complex)[:,:2].ravel(),
            rtol=1e-12,atol=2e-14,method='DOP853')
        assert z.success
        return z.y[:,-1].reshape(4,2)
    U=prop(-.74)
    V=prop(1.62)
    a=1j*g*g*x*np.sqrt(np.pi)/d
    W=U[:2,:]
    # Check the real convention s, -it, and invariance of the retained block.
    F=np.diag([1.,-1j])
    error=max(norm((F.conj().T@W@F).imag),norm(V[:2,:]-W),norm(U.conj().T@U-np.eye(2)))
    assert error<1e-10 and abs(W[1,0]/a-1)<.05
    print('delta=%+g x=%.3g ratio %.8f phase/real/unitary %.3g leakage %.4g'%
           (d,x,(W[1,0]/a).real,error,norm(U[2:,:])))

def jumps():
    # No signal. Any one jump at any time cannot take s to t.
    X=lambda z:amp(z,2.36,0.,.2,.44)
    U=[expm(1j*X(z)) for z in [-.83,.24,1.1]]
    print('one jump %.3g two jump %.4g'%
          (max(abs(a[1,0]) for a in U),abs((U[1]@U[0])[1,0])))
    assert max(abs(a[1,0]) for a in U)<1e-14
    def avg(r):
        def rhs(t,y):
            V=expm(1j*X(t))
            m=y.reshape(4,4)
            return r*((V@m@V.conj().T+V.conj().T@m@V)*.5-m).ravel()
        z=solve_ivp(rhs,(-7,7),np.diag([1.+0j,0,0,0]).ravel(),
                    rtol=1.e-12,atol=1.e-15,method='DOP853')
        assert z.success
        return z.y[5,-1].real
    p=[avg(r) for r in [.1,.05,.025,.0125]]
    print('t probabilities',p,'successive ratios',np.array(p[:-1])/p[1:])
    assert 3.9<p[-2]/p[-1]<4.1

if __name__=='__main__':
    for d,x in [(6,.05),(-9.,.4),(16.,1.),(24.,.003)]:
        test(d,x,.63)
    jumps()
