"""Tests of the real and complex frequency bounds on a mean-medium ray.
Each toy model has a low sector, a gapped high sector and exact zero low-low coupling.
The tests check Schur algebra and scaling inequalities rather than proving limits.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln

pi=np.pi

def im(A):return (A-A.conj().T)/(2j)
def norm(A):return np.linalg.norm(A,2)
def gap_model(d):
    rng=np.random.default_rng(7836+d)
    n,N=6,30
    x=np.linspace(-.11,.11,n-1)
    q=np.vstack([np.zeros((1,d)),np.column_stack((x,rng.uniform(-.08,.08,(n-1,d-1))))])
    Q=rng.uniform(1.1,2.8,N)[:,None]*rng.choice(np.array([-1.,1.]),(N,d))
    R=rng.normal(size=(N,n))+1j*rng.normal(size=(N,n))
    R=np.linalg.qr(R)[0]
    phi=.19;lam=1.4;m=np.sqrt(1+lam*phi)
    h=np.sqrt(phi*(1-phi))
    # Orthogonal projection with low block phi times identity.
    I=np.block([[phi*np.eye(n),h*R.conj().T],[h*R,(1-phi)*R@R.conj().T]])
    assert norm(I@I-I)<1.e-12
    V=I-phi*np.eye(n+N)
    B00=V[:n,n:]@np.diag(1./np.sum(Q**2,axis=1))@V[n:,:n]
    lowest=np.linalg.eigvalsh(B00)[0]
    bound=phi*(1-phi)/np.max(np.sum(Q**2,axis=1))
    print('d',d,'lowest stiffness, lower bound',lowest,bound)
    assert lowest>=bound
    Qall=np.concatenate([q,Q])
    # A few points include q=0 in the toy centered block to test a hard case.
    Qall[1,:]=0
    for kap in (.015,.04):
        for eta in (.0,.03,.11):
            x=1.15;k=kap*(x+1j*eta);delta=kap**5
            z=k*k+1j*delta
            A=np.diag(np.sum(Qall**2,axis=1)+2*m*k*Qall[:,0]-1j*delta*m*m)-z*lam*V
            B=V[:n,n:]@np.linalg.inv(A[n:,n:])@V[n:,:n]
            S=A[1:n,1:n]-lam**2*z*z*B[1:n,1:n]
            u=np.linalg.inv(S)
            se=1j*delta*m**2+lam**2*z*z*B[0,0]+(lam*z)**4*(B[0,1:]@u@B[1:,0])
            v=-1/np.linalg.inv(A)[0,0]
            rel=abs(se/v-1)
            lower=np.diag(eta*kap/abs(k)**2*np.sum(Qall[1:n,:]**2,axis=1))
            lower+=(delta*m*m/(2*kap*x)+lam**2*kap**3*eta*lowest)*np.eye(n-1)
            pos=np.linalg.eigvalsh(-im(S/k)-lower).min()
            ratio=norm(u)*(kap**4*eta+delta)
            print(f'  kap={kap} eta={eta} Schur rel={rel:.4g} positive margin={pos:.4g} inverse ratio={ratio:.6g}')
            assert pos>0 and rel<1.e-10 and ratio<1.e3
            if eta==0:assert v.imag>0
            if eta:
                a=Qall[1:n,:]
                den=np.sum(a*a,axis=1)+2*m*k*a[:,0]-lam**2*k**4
                R0=np.diag(1./den)
                D=np.diag(den)-S
                f,g=B[1:,0],B[0,1:]
                err=abs(g@(u-R0)@f)
                est=np.linalg.norm(g@R0)*np.linalg.norm(R0@f)*(norm(D)+norm(D)**2*norm(u))
                assert err<=est+1.e-10
        # Illustrate a uniform norm bound on V using the binary projection.
        assert norm(V)<1

def complex_bounds(d):
    rng=np.random.default_rng(3234)
    m=1.3;lam=.75
    for kap in [.01,.002,.0004]:
        s=kap**rng.uniform(.1,3.4,100000)
        v=rng.uniform(-1.,1.,len(s))
        eta=10.**rng.uniform(-6,-1,len(s))
        k=kap*(rng.uniform(.8,2.,len(s))+1j*eta)
        den=s*s+2*m*k*s*v-lam**2*k**4
        ratio=np.min(abs(den)/(eta*(s*s+kap*abs(s*v)+kap**4)))
        # Also force points exactly onto the real shell.
        r=k.real
        rr=np.sqrt(m*m*r*r+lam**2*r**4)
        q1=rr*v-m*r
        q2=rr*rr*(1-v*v)+q1*q1
        den=q2+2*m*k*q1-lam**2*k**4
        on=np.min(abs(den)/(eta*(q2+kap*abs(q1)+kap**4)))
        deriv=2*m*q1-4*lam**2*r**3
        assert ratio>.02 and on>.02 and max(deriv)<0
        # Integrate out q_parallel by 1/(a + kap |q_parallel|)^2.
        if d==2:
            j=4./kap**3*np.arctan(.1/kap**2)
            scale=kap**-3
        else:
            j=2*pi/kap*np.log1p(.01/kap**4)
            scale=abs(np.log(kap))/kap
        print(f'  d={d}, kap={kap}: ratio min {ratio:.4g}, on-shell {on:.4g}, J/scale {j/scale:.6g}, normalized error factor {kap**4*j/kap**(d-2):.4g}')
        assert j<30*scale

def distributional_boundary(d):
    # A normalized isotropic smooth density exp(-|q|^2) at the origin.
    # Positive loss versus a radial delta from the limiting-absorption calculation.
    m=1.21;lam=.7;kap=.014
    area=2*pi**(d/2)*np.exp(-gammaln(d/2))
    theta=np.arange(128)*2*pi/128 if d==2 else None
    z=np.cos(theta) if d==2 else np.polynomial.legendre.leggauss(96)[0]
    wt=np.ones(128)/128 if d==2 else np.polynomial.legendre.leggauss(96)[1]/2
    R=np.sqrt(m*m*kap*kap+lam**2*kap**4)
    def spectrum(r):
        return wt@np.exp(-r*r-m*m*kap*kap+2*r*m*kap*z)
    ref=pi*area/2*R**(d-2)*spectrum(R)
    for loss in [1.e-2,1.e-3,1.e-4]:
        # variable t=atan((r^2-R^2)/(loss*R^2)) removes the Lorentzian.
        def f(t):
            r=R*np.sqrt(max(0.,1+loss*np.tan(t)))
            return area*.5*r**(d-2)*spectrum(r)
        val=quad(f,np.arctan(-1/loss),pi/2,epsabs=1.e-11,limit=300)[0]
        print('coarea d loss ratio',d,loss,val/ref)
    assert abs(val/ref-1)<.0002

def main():
    for d in (2,3):
        gap_model(d);complex_bounds(d);distributional_boundary(d)
    print('All cone checks passed.')
if __name__=='__main__':main()
