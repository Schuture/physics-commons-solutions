"""Finite trials for the determinant estimate and damping comparison.
The constants here exercise the estimates at much less scale separation.
"""
from math import log,pi,sqrt
import numpy as np
from scipy import linalg as la
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(7713813)
summary={}
def check(key,x,y,tol=1.e-11):
    if x>y*(1+1.e-9)+tol:
        raise AssertionError((key,x,y))
    if y>1.e-17:
        summary[key]=max(summary.get(key,0.),float(x/y))
def V(n):
    b=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (b+b.conj().T)/la.norm(b+b.conj().T,2)
def mat(p,s,Z,A,eps,sgn):
    d=np.sqrt(1+s-p*p)
    g=(2*d)**(-.5)
    return np.diag(Z-sgn*d)-sgn*(1+s)*eps*A*np.outer(g,g)
def fro(x):
    return np.vdot(x,x).real
def trn(x):
    return sum(la.svdvals(x))
def Poisson():
    a=np.linspace(-.5,.5,101)
    w=((1+a)/(1-a))**2
    c=(-7+24j)/25
    assert abs(((1+.5j)/(1-.5j))**2-c)<1.e-12
    density=c.imag/(pi*abs(w-c)**2)*4*(1+a)/(1-a)**3
    check('lower harmonic density',1.e-4,min(density))
    # Disk mapping. Include zeros in testing the log upper inequality.
    for f in [lambda z:z+.3j,lambda z:z-.48j,lambda z:z+.31,
              lambda z:np.exp(-2j*z+z*z/2),lambda z:np.sin(z+.4j)]:
        for R in [.5,.9,.997]:
            u=R*np.exp(2j*pi*np.arange(4096)/4096)
            w=(c-u*c.conjugate())/(1-u)
            a=np.sqrt(w)
            x=(a-1)/(a+1)
            check('disk mapping',max(abs(x)),1)
            check('disk upper mean',log(abs(f(.5j))),np.mean(np.log(abs(f(x)))),tol=1.e-8)
def transmission(k,sgn,side,eta):
    # Interpret p as the unshifted transverse momentum, eta as the time sign.
    # Orient the complex tilt so that the P side has larger imaginary part.
    band=side*np.r_[np.linspace(.005,.015,k),-np.linspace(.005,.013,k+1)]
    b=.20*sgn
    p=b+band
    n=len(p)
    R=.02
    eps=5.e-6
    s=.011
    A=V(n)
    Z=sgn*np.sqrt(1+s-p*p)+eps*rng.normal(size=n)
    vel=sgn*eta*side
    reg=np.abs(band)
    gap=reg[:k,None]+reg[None,k:]
    B=(abs(A[:k,k:])**2/gap).sum()
    X0=np.eye(n)[:,:k]
    e0=vel*.5j*R
    amps=[]
    for damp in (0.,.01):
        C=np.maximum(-side*band,0)*damp
        def H(t):
            return eta*mat(p+vel*t,s,Z,A,eps,sgn)-1j*np.diag(C)
        H0=H(.5j*R)
        rngv=H0[:k,:k]
        time=9000.
        def ratio(t):
            a=H(t)
            y=la.expm(-1j*time*a)[:k,:k]
            return np.linalg.slogdet(y)[1]-time*np.trace(a[:k,:k]).imag
        mean_nodes,mean_weights=leggauss(80)
        cost=0.
        for xi,wi in zip(mean_nodes,mean_weights):
            x=xi*R*.5
            T=H(x); U=la.expm(-1j*time*T)
            a=U[:k,:k]
            l=k-fro(a)
            check('leakage both directions',fro(U[k:,:k])+fro(U[:k,k:]),2*l)
            check('determinant majorant',l,-2*ratio(x),tol=1.e-9)
            cost+=wi*l*.5
        check('averaged crossing',cost,2.e4*eps**2*time*B)
        check('center lower bound',-ratio(.5j*R),1.e4*eps**2*time*B)
        for j in range(1,32):
            z=R*.96*np.exp(1j*pi*j/32)
            # The growth bound must include all moving subspaces, not
            # only the starting coordinate subspace.
            a=H(z)
            y=(a-a.conj().T)/2j
            ref=(-eta*sgn*np.sqrt(1+s-(b+vel*z)**2)).imag
            check('positive block slope',0.,la.eigvalsh(y[:k,:k]-ref*np.eye(k)-np.diag(reg[:k]*z.imag/4))[0])
            check('negative block slope',la.eigvalsh(y[k:,k:]-ref*np.eye(n-k)+np.diag(reg[k:]*z.imag/4))[-1],0.)
            check('off diagonal derivative',np.max(abs(y[k:,:k])-128*eps*z.imag*abs(A[k:,:k])),0.)
            gain=sum(la.eigvalsh(y)[-k:])-np.trace(y[:k,:k]).real
            check('volume derivative',gain,1.e4*z.imag*eps**2*B)
            check('upper half disk',ratio(z),1.e4*z.imag*eps**2*B*time,tol=1.e-8)
        samples=400
        X=np.zeros((n-k,k),complex)
        integral=0.
        Ustep=la.expm(-1j*H0*time/samples)
        # Work in graph coordinates to avoid subtracting large exponentials.
        for j in range(samples):
            Y=Ustep@np.vstack([np.eye(k),X])
            X=Y[k:]@la.inv(Y[:k])
            check('graph steepness',la.norm(X,2),1.)
            velx=-1j*(H0[k:,:k]+H0[k:,k:]@X-X@rngv-X@H0[:k,k:]@X)
            w=(gap.T*abs(X)**2).sum()
            integral+=w*time/samples
            check('graph differential',2*np.vdot(X,velx).real+.005*w,64*eps*sqrt(B*w))
            check('cubic weighted bound',(gap.T*abs(X@X.conj().T@X)**2).sum(),w)
            check('weighted pairing',abs(np.trace(H0[:k,k:]@X)),16*eps*sqrt(w*B))
        check('graph weighted time',integral,1.e7*eps**2*B*time)
        # The lower bound on the removed region in the theorem implies
        # inward pointing at the graph boundary uniformly in direction.
        assert -4*.0025*2**24+64<0.
        amps.append(cost)
    print('P ranks',k,'signs',sgn,side,eta,'averaged transmission losses',*(round(x,9) for x in amps))
def trim():
    for n in (9,27):
        p=np.linspace(-.2,.2,n)
        A=V(n)
        s=.03
        eps=.03
        barrier=.055
        Z=np.sqrt(1+s-p*p)
        small=abs(p)<barrier
        P=np.diag((~small).astype(float))
        g=np.maximum(0,-p)
        for T in [.05,1.,20.,90.]:
            H=mat(p,s,Z,A,eps,1)
            ht=mat(p,s,Z,P@A@P,eps,1)
            T1=la.expm((-1j*H-np.diag(g))*T)
            T0=la.expm((-1j*ht-np.diag(g))*T)
            check('trim trace norm',trn(T1-T0),8*eps*T*sum(small))
            keep=p>=0
            y1=T1[np.ix_(keep,keep)]
            y0=T0[np.ix_(keep,keep)]
            check('trim volume loss',abs(fro(y1)-fro(y0)),2*trn(T1-T0))
    # A continuum of starting transverse momenta.
    p=np.linspace(-2,2,400001)
    for u in [-.2,-.01,-.001,.00013,.002,.09,1.7]:
        y=p+u
        c=.1
        nc=np.count_nonzero((p<c)!=(y<c))
        check('crossing length',nc*(p[1]-p[0]),abs(u)+2*(p[1]-p[0]))
    # Finite sections of the label lattice. The artificial basis consists
    # of two generators with the same transverse component.
    tau=.08
    freq=np.array([[.03,.04],[-.03,.05],[.06,.02],[-.06,.03]])
    wave=V(4)[0]
    b=0.
    L=7
    acc=0
    for i in range(-L,L+1):
        for j in range(-L,L+1):
            # Translation by the basis label does not change the integral.
            p0=tau*(i+j)
            x=np.linspace(-2,2,100001)+p0
            hit=((x[:,None]<b)!=(x[:,None]+freq[None,:,0]<b))
            acc+=sum(hit.sum(axis=0)*np.abs(wave)**2/abs(freq[:,0]))*(x[1]-x[0])
    check('translated label average',acc/(2*L+1)**2,1.01*sum(np.abs(wave)**2))
def propagation():
    for n in [12,20,40]:
        A=V(n)
        p=np.linspace(.17,.23,n)
        eps=.003
        Z=np.sqrt(1-p*p)+.003*rng.normal(size=n)
        H=mat(p,0,Z,A,eps,1)
        m=4
        cuts=np.linspace(.1699,.2301,m+1)
        for side in [-1,1]:
            dist=lambda b:np.maximum(side*(b-p),0)
            phi=.02
            for S in [30.,500.,5000.]:
                U=la.expm(-1j*S*H)
                tot=0.;rec=0.; w=0.; jloss=0.; term=0.; out=0.
                for j in range(m):
                    keep=(p>=cuts[j])&(p<cuts[j+1])
                    b=cuts[j] if side>0 else cuts[j+1]
                    d=dist(b)
                    P=np.diag(keep.astype(float)); Q=np.eye(n)-P
                    F=-1j*H-phi*np.diag(d)
                    T=la.expm(S*F)
                    D=U-T
                    pp=trn(P@D@P)
                    rhs=2*pp+fro(P@U@Q)+fro(Q@U@P)+fro(P@T@Q)+fro(Q@T@P)
                    check('damped column loss',fro(D@P),rhs,tol=1.e-8)
                    term+=fro(P@U-T@P)
                    p2=trn(P@(U@U-T@T)@P)
                    check('two-step trace',p2,2*pp+(fro(Q@U@P)+fro(P@U@Q)+fro(Q@T@P)+fro(P@T@Q))/2)
                    totals=np.linspace(0,S,501)
                    if n>12: continue
                    R=0
                    for x in totals:
                        Vx=la.expm(-1j*H*x)@P
                        R+=phi*fro(np.sqrt(d)[:,None]*Vx)
                    R*=S/len(totals)
                    tot+=R
                    check('variation of constants',fro(D@P),1.1*R,tol=1.e-7)
                    check('base trace loss',pp,3*R,tol=1.e-7)
                    w+=fro(np.sqrt(d)[:,None]*(U@P))
                if n==12:
                    dist1=np.sum(abs(p[:,None]-p[None,:])*abs(U)**2)
                    check('distance sum',w,dist1)
                    check('commutator error',term,2*tot+4*dist1/min(np.diff(p)))
        print('Damped patch comparison identities N',n,'passed')
def main():
    Poisson()
    for k in [2,5]:
        for signs in [(1,1,1),(-1,-1,1),(-1,1,-1),(1,-1,-1)]:
            transmission(k,*signs)
    trim(); propagation()
    for key,value in sorted(summary.items()):
        print('%-34s peak ratio %.7g'%(key,value))
if __name__=='__main__':main()
