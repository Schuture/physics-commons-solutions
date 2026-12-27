"""Small numerical checks of the angular partitions and analytic estimates in blocks.md."""
from math import log2, sqrt, pi
from itertools import product
import numpy as np
import scipy.linalg as la
from numpy.polynomial.legendre import leggauss
from strip_assembly import stats,test,equal
rng=np.random.default_rng(45777186)

def values(z,s):
    d=np.sqrt(1+s-z*z)
    return d,(2*d)**(-.5),z/d,(1+s)/d**3

def circular():
    for a in np.linspace(-.28,.28,9):
        for b in np.linspace(.001,.08,5):
            for c in np.linspace(-.03,.08,7):
                for d in [-.09,-.04,.04,.09]:
                    p=a+1j*b
                    s=c+1j*d
                    y,g,dp,ddp=values(p,s)
                    for z in [1/y,g,1/g,dp,ddp,dp*g/(2*y),g/(4*y**2),1/(2*y)]:
                        test('analytic size',abs(z),3)
                    test('transverse slope',.5,ddp.real)
                    test('energy slope',.4,(1/(2*y)).real)
    print('Analytic multiplier tests passed.')

def vmat(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (a+a.conj().T)/la.norm(a+a.conj().T,2)

def data(kind):
    # Use neighboring projected momenta at the smallest separation allowed.
    m,n=3,4
    V=vmat(m+n)
    h=.002
    eps=h/2**18
    gap=2**12*eps
    ss=1/64
    p=.2+np.linspace(gap,h-gap,m)
    if kind==0:
        q=.2-np.linspace(gap,h-gap,n)
        w=np.repeat(p,n)-np.tile(q,m)
        sig,rot,L=1,1,.01
    elif kind==1:
        q=-.2+5*h-np.linspace(gap,h-gap,n)
        w=np.repeat(p,n)+np.tile(q,m)
        sig,rot,L=-1,1,h/4
    else:
        q=-.2-np.linspace(gap,h-gap,n)
        w=np.ones(n*m)
        sig,rot,L=-1,-1,1/32
    P=np.sqrt(1+ss-p*p)+np.linspace(-.001,.001,m)
    Q=sig*np.sqrt(1+ss-q*q)+np.linspace(-.001,.001,n)
    def gen(z):
        x,s=(0,ss+z) if kind==2 else (z,ss)
        u,l,_,_=values(p+x,s)
        v,r,_,_=values(q+x,s)
        H=np.diag(P-u)-eps*(1+s)*(V[:m,:m]*np.outer(l,l))
        F=np.diag(Q-sig*v)-sig*eps*(1+s)*(V[m:,m:]*np.outer(r,r))
        X=(1+s)*V[:m,m:]*np.outer(l,r)
        A=rot*(np.kron(H,np.eye(n))-np.kron(np.eye(m),F.T))
        return A,X.flatten(),H,F
    return gen,w,L,la.norm(V[:m,m:].flatten()/np.sqrt(w))

def analytic():
    xx,ww=leggauss(150)
    for kind in range(3):
        gen,w,L,bound=data(kind)
        d=len(w)
        eye=np.eye(d)
        for M in [L/4,L,L*3]:
            def g(z):
                A,X,_,_=gen(z)
                Y=gen(np.conj(z))[1]
                y=(A-A.conj().T)/2j
                if z.imag>0.:
                    mineig=la.eigvalsh(y-np.diag(w*z.imag/4))[0]
                    test('operator imaginary slope',-mineig,0.,1.e-13)
                R=la.inv(A+1j*M*eye)
                if z.imag>1.e-10:
                    test('inverse weight',la.norm(R*np.sqrt(np.outer(w,w)),2)*z.imag,4)
                val=np.vdot(Y,R@X)
                test('vector bounds',la.norm(X/np.sqrt(w)),3*bound)
                if abs(z.imag)<1.e-15:
                    test('positive resolvent',val.imag,0.)
                    equal('Poisson form',M*la.norm(R@X)**2,-val.imag)
                return val
            integral=L*sum(wi*g(x*L) for wi,x in zip(ww,xx))
            test('averaging estimate',-integral.imag,64*bound**2)
            row=2*L*sum(wi*(1-x*x)*g(x*2*L) for wi,x in zip(ww,xx))
            zs=2*L*np.exp(.5j*pi*(1+xx))
            arc=sum(wi*1j*z*pi/2*(1-(z/(2*L))**2)*g(z) for wi,z in zip(ww,zs))
            test('contour closure',abs(arc+row),2.e-8*max(1,abs(row)),1.e-15)
            test('arc integral',abs(arc),64*bound**2)
        for s in np.linspace(-L/2,L/2,5):
            A,X,H,F=gen(s)
            dp,U=la.eigh(H)
            dq,W=la.eigh(F)
            Y=U.conj().T@X.reshape(len(dp),len(dq))@W
            for a,c in product([.00003,.0005,.002,.03],repeat=2):
                width=np.maximum(0,np.minimum(a-dp[:,None],c-dq)-np.maximum(-a-dp[:,None],-c-dq))
                M,m=max(a,c),min(a,c)
                proj=np.sum(abs(Y)**2*width)
                cost=M*la.norm(la.solve(A+1j*M*eye,X))**2
                test('projected signal',proj,10*m*M*cost)
                test('weighted signal',4*proj/(a*c),40*cost)
        if kind==2:
            for M in [.0001,.001,.01]:
                t=M/4
                pts=np.arange(-L/2,L/2,t)
                def f(x):
                    A,X,_,_=gen(x)
                    return M*la.norm(la.solve(A+1j*M*eye,X))**2
                test('sum over centers',sum(f(j) for j in pts),2**16*bound**2/t)
                for j in pts[::10]:
                    for step in [-t/2,t/2]:
                        test('local comparison',f(j),300*f(j+step)+500*t*bound**2)
    print('Finite matrix contour, resolvent and energy sum tests passed.')


def partition():
    for n in [7,21,83,150]:
        h=.01/n
        eps=h/2**18
        gap=2**12*eps
        ts=.19+rng.uniform(0,.02,4*n)
        for j,c in enumerate(ts):
            shifts=rng.uniform(-.125*h,.125*h,size=2*n+1)
            u=c+h*np.arange(-n,n+1)+shifts
            a=u[:-1]+gap
            b=u[1:]-gap
            test('block width',.5*h,np.min(b-a))
            test('deleted measure',u[-1]-u[0]-sum(b-a),2**15*eps/h)
            test('total width',.019,u[-1]-u[0])
            # Covering the set of input points for a prescribed shift by
            # boundaries in the same sign and sum intervals in opposite signs.
            shift=h*rng.uniform(.001,4)
            lo=np.maximum(a[:,None],a-shift)
            hi=np.minimum(b[:,None],b-shift)
            hits=np.maximum(0.,hi-lo)
            test('same sign crossing',np.sum(hits)-np.trace(hits),2*shift/h)
            shift=2*c+rng.uniform(-.01,.01)
            i,k=np.indices((2*n,2*n))
            lo=np.maximum(-b[:,None],a-shift)
            hi=np.minimum(-a[:,None],b-shift)
            hits=np.maximum(0.,hi-lo)
            near=abs(i-k)<=7
            test('opposite near length',sum(hits[near]),9*h)
            test('opposite near width',np.max(abs(a[:,None]-b)[near]),9*h)
            far=~near
            spread=h*(abs(i-k)-1.25)
            test('opposite far spacing',np.max(np.where(far,spread-np.minimum(abs(a[:,None]-b),abs(b[:,None]-a)),0.)),1.e-14)
            A=abs(i-k)[far]
            test('direct summation',np.sum(hits[far]/A),20*h*log2(1/h))
        for _ in range(20):
            r=rng.uniform(.32,.48)
            v,z=sorted(rng.uniform(.5,1.5,2)*h)
            integral=0.
            for x,y in zip(*leggauss(25)):
                dx=(r+3*h*x)/2
                integral+=max(0,min(dx+v,r-dx)-max(dx,r-dx-z))*y*3*h/2
            test('center and length sum',integral,4*h*h)
    print('Moving angular partitions and crossing tests passed.')

def singular():
    for _ in range(200):
        n=18
        eps=.001
        t=eps*rng.uniform(.02,.12)
        q=rng.uniform(-1.7,1.7,n)
        q[:4]*=t
        v=eps*vmat(n)
        wt=1/np.sqrt(abs(q)+t)
        K=v*np.outer(wt,wt)
        boundary=np.arange(n)%5==0
        cut=(abs(q)<eps)&boundary
        use=~cut & (abs(q)<1)
        part=K[use][:,use]
        cost=2*np.sum(cut)+(32*la.norm(part))**2
        test('rank and weighted cost',np.sum(abs(la.eigvalsh(K))>1/8),cost)
        take=(abs(q)>=1)
        test('high output',la.norm(K[take],2) if np.any(take) else 0.,eps/sqrt(t))
    print('Cutoff and dimension tests passed.')

def scales():
    for b in [2**20,2**21,1.e7,1.e12]:
        ell=b+1
        x=log2(ell)
        # t in [2^200 sqrt(ell) eps^(3/2),eps].
        for r in np.linspace(b,1.5*b-.5*x-200,32):
            y=2*b-r-400-2*x
            assert 100<y<b-400
            assert 2*r<3*b-397-x
            assert r<2*b
            assert .5*r-b<-100
            assert 160-2*b+2*x+y<-r-100
            assert 3*r-4*b+4*x+640>=2*r+2*x-2*b-y+160
    for q in np.geomspace(.01,1.e5,120):
        levels=np.arange(-900,900)
        rel=q/(1+1/32)**(.5*levels)
        test('group overlap',np.sum((rel>=.3)&(rel<=.6)),64)
    print('Uniform constants, dyadic and scale tests passed.')

if __name__=='__main__':
    circular()
    analytic()
    partition()
    singular()
    scales()
    for name,(n,v) in sorted(stats.items()):
        print('%-33s %5d tests, maximum ratio %.7g'%(name,n,v))
    print('PASS')

