"""Derivative estimates and the actual dispersion crossing in Section 32B."""
import numpy as np
from scipy.special import dawsn
from scipy.optimize import brentq
rng=np.random.default_rng(294132)
pi=np.pi

def symbol(d):
    for _ in range(300):
        q=rng.normal(size=d);u=q/np.linalg.norm(q)
        w=rng.normal(size=d);w/=np.linalg.norm(w)
        v=w@u
        x=10**rng.uniform(-3,3)
        # bounded smooth scalar multiplier |q|^2/(1+|q|^2) times transverse projection
        T=np.eye(d)-np.outer(u,u)
        X=x/np.sqrt(1+x*x)*T
        B=2*x*v/(1+x*x)**2*T-x/(1+x*x)*(np.outer(u,T@w)+np.outer(T@w,u))
        M=v/(1+x*x)**1.5*np.eye(d)-np.outer(w,u)/np.sqrt(1+x*x)
        # the parallel term of M is irrelevant to X M
        assert np.linalg.norm(X@M+M.T@X-B)<1.e-10
        assert np.linalg.norm(M,2)<=2.
    print('derivative identity passed, dimension', d)
def double():
    for E in [.1,.001,1.e-5]:
        for r in [E*.001,E*.1,E]:
            a=np.array([0.,0.,E,E,2*E,1.,1.])
            b=rng.normal(size=(7,7))
            B=np.diag(a)-E*np.eye(7)+.1*E*(b+b.T)-1j*r*np.eye(7)
            R=np.linalg.inv(B)
            x=np.diag(np.sqrt(a))
            f1=r/np.sqrt(E)*np.linalg.norm(x@R,2)
            f2=r/E*np.linalg.norm(x@R@x,2)
            print(f'E={E}, r={r} scaled factors {f1:.7g}, {f2:.7g}')
            assert f1<4 and f2<4
def limits():
    for sigma in [.3,1.,2.]:
        def F(x):
            z=x/(np.sqrt(2)*sigma)
            return (np.sqrt(2.)*dawsn(z)+1j*np.sqrt(pi/2.)*np.exp(-z*z))/sigma
        h=1.e-6*sigma
        d=np.real(1/F(h)-1/F(-h))/(2*h)
        a=brentq(lambda x:F(x).imag-.5*F(0).imag,0.,3*sigma)
        print('sigma, slope Re inverse, positive half maximum',sigma,d,a)
        assert abs(d-2/pi)<1.e-7 and abs(a-np.sqrt(2*np.log(2))*sigma)<1.e-9
if __name__=='__main__':
    symbol(2);symbol(3);double();limits()
    print('dispersion derivative checks passed')
