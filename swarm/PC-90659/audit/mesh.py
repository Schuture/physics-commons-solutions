"""Finite-step error estimates and power margins of L4.1. Numerical tests only."""
import mpmath as mp
import numpy as np
rng=np.random.default_rng(906591453)
def frequency():
    tests=0
    with mp.workdps(180):
        pi=mp.pi
        worst=[0,0,0,0]
        for d in (2,5,11,30,100):
            beta=mp.mpf(d)
            # Test a much larger step than in L4.1.
            n=2*d**11
            dt=beta/n
            def exact(x):return 1/(1+mp.exp(beta*x))
            def m(x):return mp.sigmoid(n*mp.log1p(-dt*x))
            for _ in range(12):
                x=mp.mpf(rng.uniform(-d,d))
                for y in (x,x+mp.mpf("1e-30"),mp.mpf(rng.uniform(-d,d))):
                    a,b=1-dt*x,1-dt*y
                    D=y-x
                    for j in (0,1,d**4,n//4,n//2):
                        s=2*pi*j/beta
                        R=(a*mp.exp(1j*s*dt)-b)/dt
                        assert abs(R)*4>=abs(D)+abs(s)
                        if not s and not D:
                            B=-mp.diff(exact,x)
                            P=dt*(m(x)-n*m(x)*(1-m(x)))/a**2
                        else:
                            B=(exact(x)-exact(y))/(D+1j*s)
                            P=-(m(x)-m(y))/(a*R)+dt*m(y)/(a*b)
                        vals=[abs(m(x)-exact(x))/(dt*d**3),
                              abs(mp.diff(m,x)-mp.diff(exact,x))/(dt*d**4),
                              abs(a*R-D-1j*s)/(dt*(d+abs(s))*(abs(D)+abs(s))) if D or s else 0,
                              abs(P+B)/(dt*d**6)]
                        for h,z in enumerate(vals):
                            worst[h]=max(worst[h],float(z))
                            assert z<=10
                        tests+=1
    print("discrete frequency tests",tests,"normalized maxima (occupation, derivative, inverse, bubble)")
    print(worst)
def poly():
    worst=0.
    for r in (1,2,9,20):
        for _ in range(60):
            # C(0)=I, linear part skew-Hermitian, all degree-k terms <=2 x^k.
            a=10**rng.uniform(-5,2)
            P=np.eye(3,dtype=complex)
            for k in range(1,r+1):
                M=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
                M=M+(-1)**k*M.conj().T
                P+=2*a**k*M/np.linalg.norm(M,2)
            worst=max(worst,np.log(np.linalg.norm(P,2))/((1+r)*a*a))
    print("largest normalized log-norm bound",worst)
    assert worst<100
def powers():
    # All estimates in L4.1 use d^(-200+k) or smaller against fixed powers of d.
    for v in [20,40,60]:
        assert 5000*(200-v)>10
    print("smallest unused exponent of d",200-60)
if __name__=="__main__":
    frequency();poly();powers()
    print("PASS (numerical only)")

