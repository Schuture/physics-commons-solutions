"""Small tests for the angular pressure argument.
The collocation calculation uses an adapted two-bit model with complex b.
It tests the lag sign, tilt correction and q factors. It is not an
approximation to the distribution of the physical transfers in Section 4.
"""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals

# Representation of the angular integral avoiding extremely narrow features.
def J(s,x):
    if not x:return 1.
    def integrand(v):
        y=x*np.sin(v)
        den=np.sqrt((-np.expm1(-2*(x-y)))*(-np.expm1(-2*(x+y))))
        return np.exp((1-s)*y)*x*np.cos(v)/den
    return 2*np.exp(-x)/np.pi*quad(integrand,-np.pi/2,np.pi/2,epsrel=1.e-9)[0]
def model(s,x):return np.exp(-s*x)*(1+min(x,1/(1-s) if s!=1 else np.inf))
def angular():
    X=[0.,.04,.85,2.,3.17,6.,12.,36.,52.]
    ratio=[];prod=[];difs=[]
    for s in [0.,.2,.5,.75,.94,.995,1.]:
        for x in X:
            j=J(s,x)
            ratio.append(j/model(s,x))
            assert abs(j-J(2-s,x))<1.e-7
            if x<4:
                t=2*np.pi*np.arange(65536)/65536
                difs.append(abs(np.mean(np.hypot(np.exp(x)*np.sin(t),
                                        np.exp(-x)*np.cos(t))**(-s))-j))
            for y in X:
                prod.append((1+min(x,y))*J(s,x+y)/(j*J(s,y)))
    print('J/model min,max, min product bound ratio, max angular error',
            min(ratio),max(ratio), min(prod),max(difs))
    assert min(ratio)>.4 and max(ratio)<2 and min(prod)>.3 and max(difs)<1e-9
    for x in [6.,20.,72.]:
        # After tilting by inverse stretch, distribution in scaled y/x
        # tends to uniform. Also test equality of the two tails.
        def chunk(a,b):
            alpha,beta=np.arcsin([a,b])
            def f(v):
                y=x*np.sin(v)
                return x*np.cos(v)/np.sqrt((-np.expm1(-2*(x-y)))*(-np.expm1(-2*(x+y))))
            return 2/np.pi*np.exp(-x)*quad(f,alpha,beta)[0]/J(1,x)
        p=np.array([chunk(v,v+.25) for v in np.arange(-1,1,.25)])
        print('x, conditional masses of 8 equal bins',x,p)
        assert abs(p.sum()-1.)<1.e-8 and max(abs(p-p[::-1]))<1.e-9

theta=.43
d=.35-.76j; e=-.19+.41j
S=abs(d)**2+abs(e)**2+2*np.real(np.exp(2j*theta)*e.conjugate()*d)
def pressure(m,t,s):
    # Backward tilted transfer of state (previous bit, direction).
    # Odd trigonometric grid m. At t=0 constants have eigenvalue one.
    u=2*np.pi*np.arange(m)/m
    w=np.exp(1j*u)
    def mat(a,x):
        b=d*x+e*a;h=.72*x+.17*a
        al=np.sqrt(1+t*t*(abs(b)**2-h*h))+1j*t*h
        den=t*b.conjugate()*w+al.conjugate()
        w1=np.exp(2j*theta)*(al*w+t*b)/den
        phi=np.angle(w1)[:,None]-u[None,:]
        # periodic cardinal functions (direct sum near coincident knots)
        return .5*abs(den)[:,None]**(-s)*(1+2*sum(
                np.cos(j*phi) for j in range(1,1+m//2)))/m
    P=np.block([[mat(a,x) for x in [-1,1]] for a in [-1,1]])
    ev=eigvals(P)
    root=ev[np.argmin(abs(ev-1))]
    assert abs(root.imag)<1.e-8
    return -np.log(root.real)/t**2
def tilted():
    print('Treated as an adapted model. S_b, gamma coefficient',S,S/2)
    for s in [.1,.5,.9,1.,1.5]:
        expected=(s-s*s/2)*S/2
        arr=[]
        for t in [.12,.03,.0075]:
            a=pressure(45,t,s)
            b=pressure(81,t,s)
            arr.append(b)
            assert abs(b-a)<.002
        print('s, negative log eigenvalue / eps^2, expected',s,arr,expected)
        assert abs(arr[-1]-expected)<.0005
def cutting():
    # Small powers/exponents for an observable frequency of bad cuts.
    rng=np.random.default_rng(29415601)
    L=12
    power=4
    for A in (9,25,64):
        # admissibility after a cut
        bad=0
        root=int(np.sqrt(A))
        reps=5000
        z=np.arange(2*A*L)
        for j in range(reps//100):
            X=rng.random((100,2*A*L))
            good=np.zeros(100,dtype=bool)
            for h in range(1,A+1,root):
                y=X[:,h*L:]
                need=1.7/L*(1+z[:y.shape[1]]/L)**(-power)
                good|=np.min(np.minimum(y,1-y)-need,axis=1)>0.
            bad+=np.sum(~good)
        # Independent first portions, union bound on long tails
        g=(1+z/L)**(-power)
        p=1-np.prod(1-3.4*g[:root*L]/L)
        bound=p**root+root*np.sum(3.4*g[root*L:]/L)
        print('A, bad fraction, union bound',A,bad/reps,bound)
        assert bad/reps<bound+.025
        # Interval budgets after making a cut
        assert np.all(g[:-L]-g[L:]>=.5*(1+z[:-L]/L)**(-power-1))
if __name__=='__main__':
    angular()
    tilted()
    cutting()
