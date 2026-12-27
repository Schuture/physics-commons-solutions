"""Compare exact ordered traces to the regularized spectral identity, Section 4E.
Dimensions are small, coefficients computed before taking any Lyapunov limit."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from stealth import lattice, cutoff, pY, pi
rng=np.random.default_rng(4122941)
def raw(x,q):
    z=np.exp(1j*q*x)
    n=len(z)
    P=np.exp(.5j*q*abs(x[:,None]-x))
    Z=P**2
    a=np.arange(len(x))
    J=np.sum(Z*np.abs(a[:,None]-a))
    H=np.sum(Z*(a[:,None]-a)**2)
    Q=0j
    for i in range(n):
        for j in range(i+1,n):
            Q+=Z[i,j]*(np.sum(Z[i:j,i:j])+np.sum(Z[i+1:j+1,i+1:j+1]))
    D=np.sum((a+1-2*x)*z)
    E=np.sum((a+1-2*x)**2*z)
    A2=abs(z@z)**2
    fact=n**(-1)
    # single and double derivatives
    S1=2*np.real(1j*(z@x)*np.conj(z.sum()))
    S2=2*abs(z@x)**2-2*np.real((z@(x*x))*np.conj(z.sum()))
    D1=np.real(((a+1-2*x)*z@x)*np.conj(z.sum())-D*np.conj(z@x))
    rho=2.
    assert abs(fact*(J.imag+rho*S1-2*(D*np.conj(z.sum())).imag))<1.e-9
    assert abs(fact*(H.real+rho**2*S2-4*rho*D1-2*(E*np.conj(z.sum())).real+2*abs(D)**2))<1.e-8
    err3=abs(np.trace(np.linalg.matrix_power(P,3))-n-3*J)
    err4=abs(np.trace(np.linalg.matrix_power(P,4))-4*H-2*Q-np.sum(Z**2))
    return np.array([J.imag,H.real,Q.real,A2,abs(D)**2])*fact,max(err3,err4)*fact
def fast(x,q):
    # Sum by parts with an arbitrary antiderivative. Return N times the sums.
    n=len(x)
    z=np.exp(1j*x[None,:]*q[:,None])
    a=np.arange(1,n+1)
    P=np.cumsum(z,axis=1)+.417-.28j
    prev=P-z
    end=P[:,-1:]
    start=prev[:,:1]
    b=z*(prev+P).conj()
    T=abs(P)**2+abs(prev)**2
    sum1=(b*((P-start).conj()*(end-P)+(prev-start).conj()*(end-prev))).sum(1).real
    sum2=-.5*(abs((P[:,-1]**2-prev[:,0]**2))**2+abs(np.sum(z*z,1))**2)+T.sum(1)
    sum3=2*(z.conj()*(end-P)*T).sum(1).real
    A=z.sum(1);D=z@(a-2*x)
    J=2*((z@a)*A.conj()).imag
    H=2*((z@(a*a))*A.conj()).real-2*abs(z@a)**2
    return np.stack((J,H,sum1+sum2+sum3,abs(np.sum(z*z,1))**2,abs(D)**2),axis=1)
def points(a,c):
    return (np.arange(len(a))[:,None]+.5+c[:,None]+a[:,None]*np.array([-1.,1.])).ravel()
def small():
    for n in [1,7,19,42]:
        x=np.sort(rng.uniform(0.,n/2,n))
        q=rng.uniform(.1,2,60)
        a,b=zip(*(raw(x,t) for t in q))
        err=np.max(abs(fast(x,q)/n-a))
        print(f'n {n}, maximum trace error {max(b):.3g}, summation error {err:.3g}')
        assert max(max(b),err)<5.e-9
def form():
    for n in [64,256,8192]:
        A=rng.uniform(.01,.02,n)
        c=lattice(A);x=points(A,c)
        q=2*pi*int(.88*n/(2*pi))/n
        D=(np.arange(1,len(x)+1)-2*x)@np.exp(1j*q*x)
        Y=[]
        for b in (0.,.01):
            B=pY(A,c,b,q/2)
            Y.append(q*np.sum(B.conj()*np.exp(1j*q*np.arange(n))))
        err=max(abs(D-Y[0]),abs(Y[0]*np.sinc(q*.01/(2*pi))-Y[1]))
        print(f'ncell {n}, q {q:.7g}, marked sum modulus {abs(D):.6g}, error {err:.3g}')
        assert err<1.e-9
    for a in [.01,.005,.0025]:
        A=rng.uniform(a,2*a,2**14)
        c=lattice(A);k=2*pi*np.arange(len(A))/len(A)
        ks=k[(k>1.6)&(k<1.99)][::17]
        err=[]
        for r in ks:
            z=np.exp(1j*r*np.arange(len(A)))
            m=2*np.sum((np.exp(1j*r*c)*np.cos(r*A)-1)*z)
            g=-r*r*(1-cutoff(np.array([r]))[0])*np.sum(A*A*z)
            err.append([m,g])
        u,v=np.array(err).T
        resid=np.linalg.norm(u-v)/np.linalg.norm(v)
        print(f'a {a}, above-gap vector rms ratio {np.linalg.norm(u)/np.linalg.norm(v):.8g}, relative remainder {resid:.4g}')
        assert resid<20*a*a
def weak():
    # Repetition is used here to produce a stringent cancellation test.
    # Dilation by 2 cancels the O(1) weak endpoint errors before division by N.
    n=97
    A=rng.uniform(.01,.02,n)
    c=lattice(A)
    q,w=leggauss(850)
    w*=np.exp(-1./(1.-q*q)*2.3)
    w/=w.sum()
    q=.535+.44*q
    s=0.
    for m in [1,2,4,8,16]:
        x=points(np.tile(A,m),np.tile(c,m))
        t=w@fast(x,q)
        J,H,Q,Z,S=t
        y=np.array([J,H+2*S,2*Q+Z])
        print('cells, weak end terms J,H+2S,2Q+Z, and N times marked power',m*n,y,S)
        if m>=8:print("doubling errors",(y-s)/len(x))
        if m==16:assert max(abs((y-s)/len(x)))<1.e-7
        s=y
    # unsmoothed endpoint oscillations
    for m in (3,6,12,24):
        x=points(np.tile(A,m),np.tile(c,m))
        q0=.77; N=m*n
        J,H=fast(x,np.array([q0]))[0,:2]/(2*N)
        mu=2*np.mean(np.exp(1j*q0*(.5+c))*np.cos(q0*A))
        L=abs(mu/(1-np.exp(1j*q0)))**2
        pred=np.array([-2*L*np.sin(q0*N),-4*L*np.cos(q0*N)])
        actual=np.array([J,H/N])
        print(f'cells {N}, point values J,H/M {actual}, leading terms using cell mean {pred}')
        assert max(abs(actual-pred))<1.
if __name__=='__main__':
    small()
    form()
    weak()
    print('ordered trace tests passed')
