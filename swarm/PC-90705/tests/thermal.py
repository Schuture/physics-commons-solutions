"""Shifted real-time filter, including the ancilla in the exterior."""
from spin import *
from scipy.linalg import eigh
from scipy.integrate import quad
from math import factorial
rng=np.random.default_rng(46741)

print(' N   max u/(1+ND) for D<=.4     max shifted filter error    LR bound')
for n in [4,6,8]:
    U=T(n);U/=np.linalg.eigvalsh(U)[-1]
    h=H(n).toarray()*marshall(n)[:,None]*marshall(n)[None,:]
    _,Q=eigh(h+.157*U)
    u=(Q.T@h@Q).diagonal()
    u=n*(u-u.min())/V
    w=(Q.T@U@Q).diagonal()
    D=-np.log(abs(w).clip(min=1e-40))
    assert opnorm(Q.T@U@Q-np.diag(w))<1e-8
    compare=max((u/(1+n*D))[D<.4])
    assert compare<3
    def loc(pos):
        A=np.linalg.qr(randmat(rng,2,2))[0]
        return np.kron(np.eye(1<<pos),np.kron(A,np.eye(1<<(n-1-pos))))
    a=Q.T@loc(0)@Q
    c=Q.T@loc(n//2)@Q
    t=.12
    # fixed compact pulse, p for all spectral differences
    @lru_cache(None)
    def p(x):
        return .5-quad(lambda r: np.exp(1-(1-r*r)**-2)*np.sin(x*r*t*V/n)/r,0,1)[0]/np.pi
    P=np.vectorize(p)(np.round(u[None,:]-u[:,None],9))
    assert np.max(abs(P+P.T-1))<1e-10
    X=(P*a)@c+c@(P.T*a)
    diff=np.max(abs(X-a@c))
    bound=4/np.pi*sum((6*t)**l/factorial(l)/l for l in range(n//2,55))
    assert diff<=bound+2e-10
    print(n,f'{compare:22.8f}             {diff:.4g}             {bound:.4g}')
    for k in [n,2*n,4*n]:
        est=np.exp(-k*D)
        tr=np.sum(est**2)
        assert tr>1-1e-10
        # testing the full thermal purification on a factored exterior observable
        tmat=np.linalg.qr(randmat(rng,2**n,2**n))[0]
        y=np.sum(np.outer(est,est)*(a@c)*tmat)/tr
        z=np.sum(np.outer(est,est)*X*tmat)/tr
        assert abs(y-z)<=(diff+2e-10)*np.sum(est)**2/tr
        sv=np.diag(est)
        assert abs(np.trace(sv@(a@c)@sv@tmat.T)/tr-y)<1e-10
        budget=np.sum(np.sqrt(abs(P)),axis=1)
        assert budget.max()<2*(2**n)
        print(f'     s={k:2d} thermal trace {tr:.7f}, shifted-filter square-root sum {np.sqrt(est)@budget:.4g}')
print('PASS')
