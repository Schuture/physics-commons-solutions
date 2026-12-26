"""Numerical illustration of the mixed symbol and normalized orbit in XXXII."""
import numpy as np
from scipy.linalg import expm
from numpy.linalg import norm

def ops(S):
    a=np.arange(1,int(2*S)+1)
    u=np.diag(np.sqrt(a*(2*S+1-a)),1)
    return np.array([.5*(u+u.T),-.5j*(u-u.T),np.diag(np.arange(S,-S-1,-1))])

def check(S):
    X=ops(S)
    dim=len(X[0])
    M,N=X[0]/S,X[1]/S
    # Evaluation at q = north pole in both cells
    R=np.array([-(M@x)[0,0] for x in X])
    L=np.array([(x@N)[0,0] for x in X])
    assert abs(R@L+.5j)<1.e-13
    assert norm(sum(x@x for x in X)-S*(S+1)*np.eye(dim))<1.e-11
    # Singlet corresponds to identity. For northern evaluation after
    # a rotation by pi in a single factor it has zero amplitude.
    amp=abs(expm(1j*np.pi*X[1])[0,0])
    assert amp<1.e-12
    # Arbitrary proportionality constant, cancellation in the Lie bracket
    a=.81+.62j
    e=np.eye(dim)[0]
    Y=a*X[0];Z=a*X[1]
    def normalized(f,G):
        w=f@G
        return w/w[0]
    def comm(f,h):
        return normalized(f,expm(h*Y)@expm(h*Z)@expm(-h*Y)@expm(-h*Z))
    target=e@(1j*a*a*X[2])
    # Nonstationary evaluation for the third-generator test
    f=e+.2*np.eye(dim)[1]
    target=f@(1j*a*a*X[2])
    target=target-target[0]*f
    errors=[norm((comm(f,h)-f)/h**2-target) for h in [.002,.001,.0005]]
    print('S, mixed term, rotated amplitude, commutator errors',S,R@L,amp,errors)
    assert errors[2]<.33*errors[0]
    rng=np.random.default_rng(516)
    q=rng.normal(size=(16,3));q/=norm(q,axis=1)[:,None]
    GR=np.einsum('ia,ajk->ijk',q,X)
    res=0.
    for a1,b1 in zip(q,GR):
        z=expm(-1j*b1)
        target=np.array([z@x@z.conj().T for x in X])
        rot=expm(np.cross(a1,np.eye(3)).T)
        actual=np.einsum('ji,jkl->ikl',rot,X)
        res=max(res,norm(actual-target))
    print('rotation max residual',res)
    assert res<1.e-11
if __name__=='__main__':
    for s in (.5,1,1.5,2,3,6): check(s)

