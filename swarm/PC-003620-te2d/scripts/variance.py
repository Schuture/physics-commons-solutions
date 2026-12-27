"""Checks for an upper bound in terms of root-mean-square contrast."""
import numpy as np
import scipy.linalg as la
from math import pi, sqrt, log2
from strip_assembly import test,stats,equal
from oriented import orientation,f
rng=np.random.default_rng(49715716)
alpha=1/64
def op(X):return la.norm(X,2) if X.size else 0.
def trnorm(X):return la.svdvals(X).sum()
def hsn(X):return np.vdot(X,X).real
def herm(n,r,scale):
    U=la.qr(rng.normal(size=(n,r))+1j*rng.normal(size=(n,r)),mode='economic')[0]
    return U@np.diag(rng.choice([-1,1],r)*scale)@U.conj().T

def time_integral():
    for n in [12,30,47]:
        for j in [1,3,5,n]:
            D=rng.uniform(-12,12,n)
            B=herm(n,j,.43)
            nu=hsn(B)/n
            for s in [.0001,.1,.36,1.]:
                u=D[:,None]-D[None,:]
                X=B*s*np.exp(.5j*s*u)*np.sinc(.5*s*u/pi)
                U=np.exp(1j*s*D)[:,None]*la.expm(-1j*s*(np.diag(D)-B))
                test('free integrated variance',hsn(X)/n,nu*s*s)
                er=U-np.eye(n)-1j*X
                zr=la.expm(1j*X)-np.eye(n)-1j*X
                if s<.01:
                    # Build second-order remainders directly. Subtracting near-unit
                    # matrices loses significant digits at this scale.
                    C=1j*s*B
                    R=np.zeros_like(C)
                    L=1j*X
                    et=np.zeros_like(C)
                    zt=et.copy()
                    for k in range(2,16):
                        R=(1j*s/k)*(u*R+C@B)
                        C=(1j*s/k)*(u*C+C@B)
                        L=1j*L@X/k
                        et+=R
                        zt+=L
                    test('series versus direct',op(et-er)+op(zt-zr),1.e-13)
                    er=et
                    zr=zt
                test('short interaction trace',trnorm(er)/n,nu*s*s/2)
                test('short approximant trace',trnorm(zr)/n,nu*s*s/2)
                test('variance in square sum',hsn(la.expm(1j*X)-U)/n,2*nu*s*s)
                # A translated spectral window in an axial variable on a finite list.
                d,P=la.eigh(np.diag(D)-B)
                T=2*s*np.sum(abs((B@P))**2)
                equal('integrated one-sided mass',T,2*s*nu*n)
    print('Trace comparisons at fixed maximum contrast and different variances passed.')

def bad(A,M,b):
    # columns of A are orthonormal, M is the map used for a cutoff
    d,U=la.eigh((M@A).conj().T@(M@A))
    return A@U[:,d>b*b],A@U[:,d<=b*b]
def projection(A):
    return A@A.conj().T

def averaging():
    nonempty=0
    for rep in range(48):
        n=26
        ell=rng.uniform(.004,.04)
        t=ell**2
        H0=rng.uniform(-4.,4.,n)*ell
        X=herm(n,3,.32)
        if rep%2:X+=herm(n,3,.019)
        H=np.diag(H0)-X
        w,U=la.eigh(H)
        badcol,goodcol=bad(U[:,abs(w)<=2*ell],X,ell)
        good=projection(goodcol)
        test('bad rank',badcol.shape[1],hsn(X@U[:,abs(w)<=2*ell])/ell**2)
        test('fixed range free domination',la.eigvalsh(good-2*np.diag(f(3*ell,H0)))[-1],0.)
        test('range localization',op(H0[:,None]*goodcol),3*ell)
        tot=np.zeros_like(H)
        # Select a variable subspace for each common shift x, then average.
        for x in np.linspace(-ell,ell,101):
            e=abs(w-x)
            keep=e<=ell
            Z=U[:,keep]@np.diag(np.minimum(1.,4.*(t/(e[keep]+t))**(.5+alpha)))
            constraint=badcol.conj().T@Z
            # Arbitrary partial isometry on the retained columns with norm <=1.
            Y=Z@la.null_space(constraint,rcond=1.e-10)
            nonempty+=int(Y.shape[1]>0)
            test('codimension cost',sum(keep),Y.shape[1]+badcol.shape[1])
            test('shifted singular avoidance',op(X@Y),ell)
            test('average range error',op(good@Y-Y),1.e-9)
            test('active shift control',op((H0-x)[:,None]*Y),2*ell)
            test('shifted order',la.eigvalsh(projection(Y)-16*U@np.diag((t/(e+t))**(1+2*alpha))@U.conj().T)[-1],0.)
            tot+=projection(Y)/101
        test('average upper order',op(tot),64*t/ell)
        test('averaged free projection',la.eigvalsh(tot-128*(t/ell)*np.diag(f(3*ell,H0)))[-1],0.)
    print('Narrow projection averaging checks passed with',nonempty,'nonempty samples.')

def physical():
    kept=0
    for i in range(210):
        n=24
        ell=rng.uniform(.008,.2)
        E=rng.uniform(-.9,2.,n)
        E[::3]=rng.uniform(-.1,.1,len(E[::3]))
        E=np.r_[E,np.full(n,-1.)]
        h=np.hypot(E/ell,1.)
        V=herm(n*2,1+i%10,.5)
        A=np.diag(E)-V
        g=min(abs(la.eigvalsh(A)))
        X=V[:,:n]/h[:n]
        W,b,d=la.svd(X,full_matrices=False)
        select=b>ell/8
        test('physical rank',sum(select),64*hsn(X)/ell**2)
        constraints=d[select,:]@(h[:n,None]*la.inv(A)[:n,:n])
        Y=la.null_space(constraints)
        R=np.vstack([Y,np.zeros_like(Y)])
        if Y.size==0:continue
        kept+=1
        G=la.solve(A,R)
        test('discarded exceptional directions',op(X@(h[:n,None]*G[:n])),(ell/8)*op(h[:,None]*G),1.e-9)
        test('perpendicular absorption',op(V[:,n:]/h[n:]),.5*ell)
        test('resolvent test',op(h[:,None]*G),4*(1/g+1/ell))
        test('filtered physical lower',min(g,ell)/8,la.svdvals((A@R)/h[:,None])[-1])
    print('Physical exceptional directions, including an infinite-block surrogate, passed in',kept,'samples.')

def regular(p,z):
    # Only needed where |p|<=1/3. Clamp normalized z at 1/2 and interpolate across zero.
    u=np.abs(z)
    v=np.maximum(.5,u)
    a,b=orientation(p,v)
    return a*np.clip(2*z,-1,1),b
def fields():
    for rep in range(30):
        n=18000
        p=rng.uniform(-1/3,1/3,n)
        z=rng.choice([-1.,1.],n)*np.sqrt(1-p*p)
        z+=rng.normal(size=n)*rng.choice([.001,1.,4.],n)
        z[::25]=0.
        ell=10**rng.uniform(-6,-1)
        x=ell*rng.uniform(-1,1)
        a,b=orientation(p,z)
        c,d=regular(p,z)
        u,v=regular(p,z+x)
        H=p*p+z*z-1.
        F=np.sqrt(f(ell,H))
        test('Lipschitz output',np.max(np.hypot(c-u,d-v)),5*abs(x))
        test('output modification',np.max(F*np.hypot(c-a,d-b)),4*ell)
        test('filter translated ratio',np.max(F/np.sqrt(f(ell,p*p+(z+x)**2-1))),6.)
        for sign in [-1,1]:
            mask=(np.where(z>=0,1,-1)==sign)
            h=np.sqrt(1-p*p)
            test('input comparison',np.max(np.hypot(mask*a-sign*p,mask*b-h)-4*abs(sign*z-h)),0.)
            test('quadratic free remainder',np.max(F*mask*abs(sign*z-h)),2*ell)
            # Enlarge one angle as in the averaged discrepancy.
            P=rng.uniform(-1.6,1.6,n)
            Z=rng.uniform(-1.6,1.6,n)
            P[:n//2]=-p[:n//2]+ell
            Z[:n//2]=-z[:n//2]+ell
            E2=P*P+Z*Z-1
            X,Y=regular(P,Z)
            D=abs(H)+abs(E2)+abs(p*Z-P*z)
            crossing=12*np.clip(np.minimum(abs(P),1/3)-np.maximum(abs(p),.25),0,None)
            both=12*np.maximum(0,1/3-np.maximum.reduce([np.full(n,.25),abs(p),abs(P)]))
            val=crossing+both*((sign*p-X)**2+(h-Y)**2)
            test('discrepancy after smoothing',np.max(mask*(val-512*D)),0.)
    print('Synthesis and shifted output bounds passed.')

def powers():
    j=np.arange(0.,4000.)
    test('tilt sum',sum((2*j+1)*2**(-j*(.5-2*alpha))),64.)
    test('window sum',sum(2**(-alpha*j)),100.)
    test('integral of order',1/alpha,64.)
    for k in [90,110,220,1.e4,1.e10]:
        # t=2^-k; ell=sqrt(t), variance=t^(3/2)*2^-300.
        test('tail of either weight',1+(-4*(.5-alpha)+.5+alpha)*k,-5.)
        test('cost of all ranks',150-300,-2.)
        test('inverse scale',-k,-k/2-30.)
        test('residual against bound',18,24)
        # Free errors relative to t^(3/2).
        test('synthesis residual',2**14*(1+2**(-k*.5)+2**(-150-k*.25))+2**(46-150),2**18)
        test('TE active lower',.5,sqrt(.5)*sqrt(1-((4*2**(-k)+.5*3/sqrt(8))/(sqrt(8)/3))**2))
    print('Common scale, tails and rank arithmetic passed.')

if __name__=='__main__':
    time_integral()
    physical()
    averaging()
    fields()
    powers()
    for name,(n,v) in sorted(stats.items()):
        print('%-39s %5d tests, peak ratio %.7g'%(name,n,v))
    print('PASS')

