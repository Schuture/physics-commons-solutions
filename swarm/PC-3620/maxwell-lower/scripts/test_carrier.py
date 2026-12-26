"""Small checks for the selective stacks. We increase amplitudes and use a much
shorter finite-smoothness taper to measure effects in double precision."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import betainc
from scipy.optimize import brentq
from math import pi

rng=np.random.default_rng(8181)
J=np.array([[0.,1.],[-1.,0.]])
E=np.array([[0.,0.],[1.,0.]])
def norm(x):return np.linalg.norm(x,2)
def step(w,e):
    k=np.sqrt(complex(e));s=w*np.sinc(w*k/pi);c=np.cos(w*k)
    return np.real(np.array([[c,s],[-e*s,c]]))

def transfer(length,F,rtol=1.e-12):
    def ode(x,y):
        return np.array([y[2],y[3],-F(x)*y[0],-F(x)*y[1]])
    y=solve_ivp(ode,[0,length],[1.,0.,0.,1.],rtol=rtol,atol=.05*rtol,method='DOP853')
    if not y.success:raise RuntimeError(y.message)
    return y.y[:,-1].reshape(2,2)

def core():
    worst=0; worstG=1; worsttrans=1
    for eta in [-.001,.0001,.002,-1.e-5]:
        for phi in [-.01,0,.01,.001]:
            for det in [-.00001,0,.00001]:
                xi=det*eta
                P=transfer(pi,lambda x:1+xi+eta*np.cos(2*x+phi))
                S=pi*eta/4*np.array([[-np.sin(phi),-np.cos(phi)],[-np.cos(phi),np.sin(phi)]])
                target=np.eye(2)+S+xi*pi*.5*J
                worst=max(worst,norm(-P-target)/eta**2)
                vals,V=np.linalg.eig(P)
                worstG=min(worstG,np.log(max(abs(vals)))/abs(eta))
                worsttrans=min(worsttrans,np.min(np.abs(V)))
    print('primary core max linear residue / eta^2',worst,
          'min growth/|eta|',worstG,'min absolute unit eigenvector coordinate',worsttrans)
    # test the sign convention in variation of constants directly
    assert worst<10 and worstG>.6 and worsttrans>.6
def powers():
    # Scaled oscillatory coordinate; a monodromy is O(d) from a rotation.
    s=0; emp=0; bh=0
    for i in range(500):
        n=100; d=10**rng.uniform(-3,-.9)
        t=rng.choice([0.,pi,2*pi]) + rng.normal()*d*2 if i<350 else rng.uniform(-pi,pi)
        rot=expm(t*J);V=rng.normal(size=(2,2));V-=np.eye(2)*np.trace(V)/2
        P=rot@expm(d*V/norm(V)); u=rng.normal(size=2); A=u
        b=norm(P-rot)
        Y=[u]
        for _ in range(n): Y.append(P@Y[-1])
        vals=np.linalg.norm(Y,axis=1)
        if abs(np.trace(P))>2:
            bh=max(bh,vals.max()/max(vals[0],vals[-1]))
        else:
            emp=max(emp,np.abs(np.linalg.norm(P-.5*np.trace(P)*np.eye(2),2)-np.sqrt(max(0.,1-(np.trace(P)/2)**2)))/b)
            s=max(s,vals.max()/((2+2*b*n)*vals[0]))
    print('power estimates: elliptic peak ratio',s,'traceless estimate constant',emp,'hyperbolic peak ratio',bh)
    assert s<=1 and bh<1.000001 and emp<2.001

def off_resonance():
    # Local normal form multipliers, and off-resonant phase effects on tapered stacks.
    largest=0
    for _ in range(3000):
        K=rng.uniform(.535,1.05);t=rng.uniform(-.1,1.04);m=int(rng.integers(1,10))
        A=np.array([[0.,1.],[-t,0.]])
        B=2j*m*K*np.eye(4)-np.kron(np.eye(2),A)+np.kron(A.T,np.eye(2))
        largest=max(largest,abs(t-K*K)*norm(np.linalg.inv(B)))
    print('homological inverse times detuning, max',largest)
    assert largest<100
    cut=8
    for R in [4.,16.,64.,128.]:
        P=R*2+16
        def carrier(phi):
            return transfer(P,lambda x: .35 + .035*betainc(cut,cut,np.clip(min(x,P-x)/R,0.,1.))*np.cos(2*.91*x+phi),rtol=2e-11)
        F=carrier(0.)
        C=np.diag([np.sqrt(.35),1.])
        F0=C@F@np.linalg.inv(C)
        print('taper %3d  phase change norm %.4g, relative norm excess %.4g'%(R,norm(F-carrier(.7)),norm(F0)-1))
    # crude traveling-amplitude check on a slow site
    for R in [10.,100.]:
        T=transfer(4*R,lambda x:1+.15*betainc(6,6,np.clip(min(x,4*R-x)/R,0,1)))
        print('slow bump width',R,'transfer norm minus one',norm(T)-1)

if __name__=='__main__':
    core();powers();off_resonance()
