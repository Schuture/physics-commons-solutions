"""Plane-source checks. Algebraic finite models and one-dimensional integrations."""
import itertools,math
import numpy as np
from scipy.integrate import quad
from check_resolvent import partitions,keep,lift,norm,Im
pi=np.pi
def smooth_split():
    rng=np.random.default_rng(11157)
    for d in (1,2,3):
        p=rng.uniform(-2.,2.,(9,d))
        modes=[np.eye(d)*(q@q)-(np.outer(q,q) if d>1 else 0.) for q in p]
        A=np.zeros((9*d,9*d))
        for i,Q in enumerate(modes):
            A[i*d:(i+1)*d,i*d:(i+1)*d]=Q
        z=.64+.0005j
        A=A-z*np.eye(len(A))
        V=rng.normal(size=A.shape)+1j*rng.normal(size=A.shape)
        B=z*(V+V.conj().T)/10.
        X=np.diag(np.repeat(np.clip(2.1-np.linalg.norm(p,axis=1),0,1),d))
        J=np.eye(len(A))
        RH=(J-X@X)@np.linalg.inv(A)
        K=B@np.linalg.inv(J-RH@B)
        O=np.linalg.inv(A-X@K@X)
        G=np.linalg.inv(A-B)
        compare=RH+RH@K@RH+(X+RH@K@X)@O@(X+X@K@RH)
        err=norm(compare-G)/norm(G)
        print('all sources high/low inverse identity',d,err)
        assert err<1.e-9

def mixed_input():
    # N cyclic label sites, Y source instead of a constant plane entry.
    n=3;xs=np.arange(n)
    xi=np.array(list(itertools.product([-1.,1.],repeat=n)))
    X=xi+.37*np.roll(xi,1,axis=1)+.5*xi*np.roll(xi,1,axis=1)
    Y=.9*np.roll(xi,-1,axis=1)+.7*xi*np.roll(xi,-1,axis=1)
    F=np.exp(2j*pi*np.outer(xs,xs)/n)/np.sqrt(n)
    r=1./np.array([.64-.4j,.51-.14j,.98-.26j])
    R=F@np.diag(r)@F.conj().T
    S=R*(X.T@X)/len(X)
    for idx in [0,1,4]:
        vec=F[:,idx%n]
        J=Y*vec[None,:]
        corr=np.mean(X*(J@R.T),axis=0)
        assert np.linalg.norm(corr-(vec.conj()@corr)*vec)<1.e-13
        a=J@R.T;u=0.*a
        def compute(z):
            l=2*z
            data=[Y]+[X]*(l-2)+[Y]
            mu={():1};k={}
            for s in range(1,l+1):
                for I in itertools.combinations(range(l),s):
                    y=np.ones((len(X),)+(n,)*s)
                    for t,v in enumerate(I):
                        y*=data[v].reshape((len(X),)+(1,)*t+(n,)+(1,)*(s-1-t))
                    mu[I]=y.mean(axis=0)
                    p=mu[I].copy()
                    for h in range(s-1):
                        for W in itertools.combinations(range(1,s),h):
                            L=(0,)+W;M=tuple(v for v in range(s) if v not in L)
                            p-=lift(k[tuple(I[v] for v in L)],L,s)*lift(mu[tuple(I[v] for v in M)],M,s)
                    k[I]=p
            val=np.zeros((n,)*l)
            count=0
            for path in partitions(l):
                if not keep(path,z):continue
                wt=1.
                for vertex in set(path):
                    I=tuple(j for j,v in enumerate(path) if v==vertex)
                    wt=wt*lift(k[I],I,l)
                val+=wt
                count+=1
            W=lift(vec,[0],l)*lift(vec.conj(),[l-1],l)
            for i in range(1,l):
                op=R if i<z else R.conj().T if i>z else R.conj().T@R
                W=W*lift(op.T,[i-1,i],l)
            return np.sum(val*W),count
        for z in range(1,4):
            val,count=compute(z)
            exact=np.mean(np.sum(abs(a)**2,axis=1))
            err=abs(val-exact)/(1+exact)
            print('exterior input mode, level, words, norm error',idx,z,count,err)
            assert err<1.e-11
            a,u=(X*a)@R.T-(corr@R.T if z==1 else u@(R@S).T),a

def alias():
    # A line nearly tangent to the real sheet. Keep bounded detuning in
    # units of the damping and also an ordinary crossing.
    print('tangencies delta max sqrt(delta) times chord integral')
    for d in [1.e-3,1.e-6,1.e-10]:
        out=[]
        for offset in [-.43,-.03,-7*d,-d,0.,d,7*d,.1]:
            def f(s):return 1./(abs(s*s*(1+.01*s)+offset)+d)
            from scipy.optimize import brentq
            center=brentq(lambda s:s*s*(1+.01*s)+offset,0.,1.) if offset<0 else 0.
            step=d/(center+np.sqrt(d))
            pts=[0.,center,1.]
            for j in range(45):
                h=2**j*step
                if h>1.5:break
                pts+=list(filter(lambda x:0<x<1,[center-h,center+h]))
            x=quad(f,0.,1.,points=sorted(set(pts)),limit=250)[0]
            out.append(x*np.sqrt(d))
        print(d,max(out))
        assert max(out)<6.
    # The net-momentum constraints include a possible reciprocal alias only at
    # the external vertices. Check uniqueness and summability on short shells.
    for d in [2,3]:
        vals=[]
        for N in [4,8,16]:
            q=np.indices((2*N+1,)*d)-N
            m=np.sum(q*q,axis=0)
            vals.append(np.sum(1./m[m>0]**2))
        print('sum |G/(2 pi)|^-4, dimension',d,vals)
        assert vals[-1]<20.

def fourier():
    # Full positive ray, with incoming negative Fourier sign also tested.
    X=.81;zeta=.31+.5j;mass=1.24;c=.53
    alpha=mass*zeta+1j*c
    outgoing=1j*np.exp(1j*alpha*X)
    for U in [25,100,400,1600,6400]:
        def f(t):
            return 1./(t*(1.+t/(4*U))-alpha)
        def integral(s):
            h=0.j
            for a,b in zip([-2*U,-10,10],[-10,10,U]):
                co=quad(f,a,b,complex_func=True,weight='cos',wvar=X,limit=350)[0]
                si=quad(f,a,b,complex_func=True,weight='sin',wvar=X,limit=350)[0]
                h+=co+1j*s*si
            return h/(2*pi)
        p=integral(1);q=integral(-1)
        print('scaled reach, outgoing error, incoming modulus, normalized',U,abs(p-outgoing),abs(q),
              np.sqrt(U)*(abs(p-outgoing)+abs(q)))
        assert max(abs(p-outgoing),abs(q))*np.sqrt(U)<1.

def boundary():
    # Positive matrix transform and the uniform comparison after subtraction.
    rng=np.random.default_rng(119)
    x=np.linspace(-10,10,150)
    V=rng.normal(size=(150,3))+1j*rng.normal(size=(150,3))
    F=lambda z:V.conj().T@(V/(x[:,None]-z))/len(x)
    z0=.01+8j
    D=Im(F(z0))
    mst=0.
    for _ in range(200):
        z=rng.uniform(-2.,2.)+1j*10**rng.uniform(-6.,1.)
        t=norm(F(z)-F(z0))/(norm(D)*(abs(z-z0)/z0.imag)*(1+abs(z-z0)/z.imag))
        mst=max(mst,t)
    print('maximum fraction of comparison inequality',mst)
    assert mst<1.
    # Test the strip barrier and the exponents in the almost-analytic estimate.
    L=20.
    for M in (4,8):
        h=L**(-.5);width=L**(-.25);beta=pi/1.6;y0=1.5
        x=np.linspace(-.5,.5,101)
        B=np.cos(beta*x)*np.sinh(beta*h/2)/np.sinh(beta*(y0-h/2))
        a=h**M/width**(M+1)
        print('strip height, minimum barrier/height, small-height cost',h,min(B/h),a)
        assert min(B/h)>.01 and a<1.
        L*=10.

if __name__=='__main__':
    smooth_split()
    mixed_input()
    alias()
    fourier()
    boundary()
    print('Spatial response checks passed.')
