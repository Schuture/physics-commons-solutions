"""Four-interval phases and the sharp-cutoff calculation in Appendix V. Numerical only."""
from math import pi
import numpy as np
from spin import ground,reduce,randmat
from entropy_gradient import gradient,apply,power

def phase(v,N):
    k=N//4
    A=list(range(k)); B=list(range(k,2*k)); C=list(range(2*k,3*k)); D=list(range(3*k,N))
    def cocycle(terms,u):
        x=v.copy()
        for s,g in terms[::-1]:
            a=reduce(v,N,s)
            U=power(a,1j*u*g)+np.eye(len(a))-power(a,0.)
            x=apply(U,x,N,s)
        return x
    small=lambda u:cocycle([(B,-1),(A+C,1),(A+B+C,-1)],u)
    big=lambda u:cocycle([(B,-1),(D,-1),(B+D,1)],u)
    first=lambda u:cocycle([(A,-1),(C,-1),(A+C,1)],u)
    q=gradient(v,N,A)+gradient(v,N,C)-gradient(v,N,B)-gradient(v,N,A+B+C)
    for u in [.1,.03,.01]:
        err=np.linalg.norm(small(u)-big(u))
        assert err<1.e-9
        a=(first(u)-small(u))/(1j*u)
        d=np.linalg.norm(a-q)
        assert d<4*u
        print("N=%d  u=%.3f  local identity error %.3g   derivative error %.7g"%(N,u,err,d))

def cap_sums(x,d):
    k=np.arange(2,int(250/d),dtype=float)
    c=1/np.tan(pi*x)
    z=np.exp(-2j*pi*k*x)
    N=1+z+1j*c*(1-z)/k
    # e_d = (w_[0,d/2]+w_[0,d]-w_[d/2,d])/2
    # Fourier numerator of the endpoint profile, with r_d a step function
    b=-pi*d/np.tan(pi*d)
    a=-pi*d/np.tan(pi*d/2)
    r=np.sinc(.5*k*d)*((a+b)*np.exp(-.5j*pi*k*d)+(b-a)*np.exp(-1.5j*pi*k*d))/2
    M=N-(1+r)-z*(1+r.conj())
    s=(k/(k*k-1)*abs(M)**2).sum()/6
    R=int(1/d)
    partial=(k[:R-1]/(k[:R-1]**2-1)*abs(N[:R-1])**2).sum()/6
    f=lambda j:(1-np.cos(2*pi*j*x))/j
    p=(f(k[:R-1]-1)+f(k[:R-1]+1))*(1+c*c)/2-c*c*f(k[:R-1])
    assert abs(partial-p.sum()/3)<1.e-10
    rem=partial-(f(np.arange(1,R+1)).sum()-1)/3
    exact=(1+c*c)*(f(R+1)-f(R))/6
    assert abs(rem-exact)<1.e-10
    print("x=%.4f d=%.6f   regulated %.8f   sharp %.8f  renormalized %.8f"%(x,d,s,partial,s-np.log(np.sin(pi*x)/d)/3))
    return s

if __name__=="__main__":
    rng=np.random.default_rng(108)
    phase(ground(8)[1],8)
    v=randmat(rng,256,1).ravel()
    phase(v/np.linalg.norm(v),8)
    for d in (2**-6,2**-8,2**-10,2**-12):
        refs=[cap_sums(x,d)-np.log(np.sin(pi*x)/d)/3 for x in (.142,.27,.5)]
        assert np.ptp(refs)<3*d*np.log(1/d)
    print("PASS")

