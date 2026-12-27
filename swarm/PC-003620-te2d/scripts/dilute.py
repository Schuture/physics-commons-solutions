#!/usr/bin/env python3
"""Checks for the combined first and second moment theorem."""
from math import pi,sqrt,log,log2
import numpy as np
import scipy.linalg as la
from strip_assembly import stats,test,equal
from variance import op,hsn,trnorm,projection,bad
rng=np.random.default_rng(4971839)
alpha=1/64
def random_matrix(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def herm(n,scale=1.):
    A=random_matrix(n,n)
    C=A+A.conj().T
    return C*scale/op(C)
def congruence():
    for rep in range(160):
        n=17
        r=int(rng.integers(4,13))
        H0=np.diag(np.r_[rng.uniform(-1,3,r),rng.choice([-1.,3.],n-r)])
        F=la.qr(random_matrix(n,n))[0]
        v=rng.uniform(-.18,.18,n)
        u=rng.uniform(-.30,.30,n)
        U=F@np.diag(u)@F.conj().T
        V=F@np.diag(v)@F.conj().T
        X=np.diag(np.sqrt(abs(u)+4*(v*v+u*u)))@F.conj().T[:,:r]
        H=H0-U-V
        T=H[r:,r:]
        test('high inverse',op(la.inv(T)),2.)
        S=H[:r,:r]-H[:r,r:]@la.solve(T,H[r:,:r])
        err=S-(H0-V)[:r,:r]
        G=X.conj().T@X
        test('sparse domination',max(abs(la.eigvalsh(err,G))),1.)
        I=la.pinv(X)
        C=I.conj().T@err@I
        equal('sparse factorization',X.conj().T@C@X,err)
        test('sparse contraction',op(C),1.)
        d=rng.uniform(.8,1.,r)
        z=rng.uniform(0,2.,r)
        D=np.diag((z+d)**(-.5))
        A=D@S@D
        for t in [.0001,.001,.003]:
            test('physical lift count',np.sum(abs(la.eigvalsh(A))<64*t),
                 np.sum(abs(la.eigvalsh(H))<192*t))
    print('High complement and congruence checks passed.')
def shift():
    # Integrate the signed real inverse count by splitting exactly at the
    # real eigenvalues of the diagonal and both rank perturbations.
    for rep in range(120):
        n=int(rng.integers(3,12))
        m=int(rng.integers(2,13))
        X=.07*random_matrix(m,n)
        v=rng.uniform(-2.,2.,n)
        if rep%2:v[1]=v[0]
        b=10**rng.uniform(-1,1)
        A=np.diag(v)
        Z=X.conj().T@X/b
        cut=np.unique(np.r_[v,la.eigvalsh(A+Z),la.eigvalsh(A-Z)])
        count=0.
        for u,w in zip(cut[:-1],cut[1:]):
            if w-u<1.e-11:continue
            x=(u+w)*.5
            R=(X/(v[None,:]-x))@X.conj().T
            k=la.eigvalsh(R)
            test('positive pole inertia',abs((k>b).sum()-((la.eigvalsh(A-Z)<x).sum()-(v<x).sum())),0.)
            test('negative pole inertia',abs((k<-b).sum()-((v<x).sum()-(la.eigvalsh(A+Z)<x).sum())),0.)
            count+=(w-u)*sum(abs(k)>b)
        equal('integrated signed inverse',count,2.*hsn(X)/b)
        t=.002
        zeta=.03
        avg=0.
        for x in rng.uniform(-.25,.25,100):
            large=abs(v+x)>=zeta*t
            A1=X/(v[None,:]+x+1j*t)@X.conj().T
            A2=X[:,large]/(v[None,large]+x)@X[:,large].conj().T
            rem=X[:,~large]/(v[None,~large]+x+1j*t)@X[:,~large].conj().T
            test('pole cutoff remainder',trnorm(A1-A2-rem),
                 np.sum(t/(v[large]+x)**2*np.sum(abs(X[:,large])**2,axis=0)))
            avg+=trnorm(A1-A2-rem)/100
        test('mean regularization',avg,20*hsn(X)/zeta)
    print('Signed pole average passed with repeated roots.')
def geometry():
    centers=np.arange(12)*pi/6.
    az=centers[:6]
    shifts=(np.arange(321)+.5)/321*.02-.01
    def data(v,j,te):
        ang=az[j%6]
        e=np.array([np.cos(ang),np.sin(ang)])
        sig=1. if j<6 else -1.
        p=v@np.array([-e[1],e[0]])
        z=v@e
        if abs(p)>.6:return None
        d=sqrt(1-p*p)
        tip=sig*(p*np.array([-e[1],e[0]])+sig*d*e)
        k=la.norm(v)
        R=sig*v/k
        a=sig*z-d
        base=(1+0j)*np.exp(1j*centers[j])
        v0=np.angle((v[0]+1j*v[1])/base)
        phys=(abs(v0-shifts)<=pi/12)*(k<=2.)
        model=abs(np.arcsin(sig*p)-shifts)<=pi/12
        f=phys/np.sqrt(abs(z)+d)
        m=model/np.sqrt(2*d)
        if not te:tip=R=np.ones(1)
        if phys.any():
            test('support in sign',0.,sig*z)
            test('support in cylinder',abs(p),.6)
            equal('axial factorization',a,(k*k-1)/(abs(z)+d))
        diff=f[:,None]*R-m[:,None]*tip
        test('single edge',np.mean((diff**2).sum(1)),1.e3*min(1.,abs(a))+2.e-3)
        return a,f,m,R
    trials=0
    for i in range(3000):
        theta=rng.uniform(-pi,pi)
        scale=10.**rng.uniform(-5.,.35)
        v=np.array([np.cos(theta),np.sin(theta)])*(1.+scale*rng.uniform(-.4,.4))
        v1=v*rng.choice([-1.,1.])+scale*rng.uniform(-.8,.8,2)
        q=np.round(theta*6/pi)
        e=int(q)%12
        idx=[e,(e+1)%12,(e-1)%12]
        j=int(rng.choice(idx))
        k=int(rng.choice([e,(e+6)%12,(e+1)%12,(e+5)%12,(e-1)%12]))
        for te in [False,True]:
            b=data(v,j,te)
            c=data(v1,k,te)
            if b is None or c is None:continue
            a,f,m,R=b
            d,g,l,S=c
            det=abs(v[0]*v1[1]-v[1]*v1[0])
            D=abs(v@v-1.)+abs(v1@v1-1.)+det
            diff=f*g*(R@S)-(j%6==k%6)*m*l
            if min(a,d)<-.8:
                test('opposite sheet cost',np.mean(diff**2),4.)
            else:
                test('two chart comparison',np.mean(diff**2),1.e4*D+2.e-3)
            trials+=1
    assert trials>4000
    # Numerical polar integration of the two-width version.
    r=np.linspace(0,2.,700,endpoint=False)+1./700
    theta=np.linspace(0,2*pi,601,endpoint=False)[None,:]
    x=r[:,None]*np.cos(theta)
    y=r[:,None]*np.sin(theta)
    a=x*x+y*y-1.
    for s in [.01,.04,.1]:
        for b in [.02,.09,.4]:
            for v in [.0001,.1,1.5,2.,3.]:
                c=(x+v)**2+y*y-1.
                z=(abs(a)+abs(c)+abs(v*y))/((1+(a/s)**2)*(1+(c/b)**2))
                test('two free widths',np.sum(r*z.mean(1))*2*pi/350.,2*pi*pi*s*b)
    print('Sector and Jacobian checks passed.')
def windows():
    for _ in range(130):
        n=14
        t=10.**rng.uniform(-6,-1.1)
        a=t*2**rng.integers(0,int(-log2(t))+1)
        b=a+t**.125*a**.625
        D=rng.uniform(-3*a,3*a,n)
        V=herm(n,a*rng.uniform(1,10))
        w,U=la.eigh(np.diag(D)-V)
        P=U[:,abs(w)<=a]
        A,B=bad(P,V,b-a)
        test('discarded directions',A.shape[1],hsn(V@P)/(b-a)**2)
        test('free domination',op(np.sqrt(1.+(D/b)**2)[:,None]*B)**2,2.)
        # Physical multiplier and its axial approximation.
        X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        Y=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        E=X-Y
        Q=projection(B)
        G=U@np.diag(1/(w+1j*t))@U.conj().T
        err=X@Q@G@Q@X.conj().T-Y@Q@G@Q@Y.conj().T
        test('signed product difference',trnorm(err),
             op(G)*la.norm(E@B)*(la.norm(X@B)+la.norm(Y@B)))
        test('one window parameter',b**1.5,4.*a**1.125)
    for j in [5,10,20,50,70,100,500,1000,2000]:
        ja=np.arange(j+1,dtype=float)
        test('edge sum',np.sum(2.**((ja-j)/16)),32.)
        test('angle weight',np.sum(2.**(-ja/32)),64.)
        test('discard cost',np.sum(2.**(-ja/4)),10.)
        # Scaled by t^(1/4).
        total=np.sum(2.**(ja/32-j/4)+2.**(ja/32-3*ja/8))
        test('amplification sum',total,100.)
    test('large window pairs',sum((1+i)*2**(-i*(1-4*alpha)) for i in range(200)),10.)
    test('two tilts',sum((2*i+1)*2**(-i*(.5-4*alpha)) for i in range(200)),64.)
    print('Good directions and two-sided weights passed.')
def synthesis():
    counted=0
    for _ in range(600):
        n=int(rng.integers(10,45))
        r=n//4
        t=10.**rng.uniform(-5,-2)
        d=rng.uniform(-2.,2.,n)
        d[::3]=rng.uniform(-t,t,len(d[::3]))
        D=abs(d)+t
        Z=(D/t)**alpha
        K=herm(n,10.**rng.uniform(-4.,-1))
        X=10.**rng.uniform(-3.,.2)*sqrt(t)*random_matrix(r,n)
        B=herm(r)
        H=np.diag(d)+np.diag(np.sqrt(D)/Z)@K@np.diag(np.sqrt(D)/Z)+X.conj().T@B@X
        G=np.diag(1./(d+1j*t))
        Y=X/(np.sqrt(D)*Z)
        P=X@G@X.conj().T
        small=np.sum(abs(d)<t)
        # Count the ranks needed in the proof.
        lost=3*sum(la.svdvals(Y)>.01)+sum(la.svdvals(P)>.01)
        lost+=sum(la.svdvals(K)>.01)
        rest=np.sum(abs(la.eigvalsh(H))<64*t)
        test('trial rank',small,lost+rest)
        test('reverse rank',np.sum(abs(la.eigvalsh(H))<.1*t),lost+np.sum(abs(d)<128*t))
        counted+=int(lost<small)
        test('Cauchy resolvent multiplier',max(abs(D/(d+1j*t))),sqrt(2))
        test('tilted source',max(abs(Z*np.sqrt(t*D)/(d+1j*t))),2.)
        x=rng.normal(size=n)
        y=la.solve(H,x)
        f=np.sqrt(D)/Z*y
        z=X@y
        equal('resolvent reconstruction',y,G@(x+1j*t*y-np.sqrt(D)/Z*(K@f)-X.conj().T@(B@z)))
    assert counted>0
    test('reverse spectral transfer',3*(1+2*.5)*1.5,16.)
    test('reverse rank arithmetic',4*2**17,2**(60*(.5-alpha)))
    test('inverse estimate',3+2*.01*4+2*.01,4.)
    test('sparse estimate',.03+2*.01**2*4+.01,1.)
    test('contradiction',1/64+2*.01*4+.02,1.)
    print('Synthesis rank check passed, nonvacuous cases',counted)
def cutoff():
    for r in [1.,1.02,1.25,1.5,1.87,2.]:
        for u in [.5,.1,.0001]:
            values=rng.uniform(-u,u,2000)
            values[:30]*=.01
            moment=np.mean(abs(values)**r)
            clips=moment**(1./(r+1.))
            v=values*(abs(values)<=clips)
            w=values-v
            test('weak component',np.mean(v*v)**(2/3),moment**(2./(1+r)))
            test('sparse component',np.mean(abs(w)),moment**(2./(1+r)))
    print('Power interpolation passed.')
if __name__=='__main__':
    congruence()
    shift()
    geometry()
    windows()
    synthesis()
    cutoff()
    for name,(n,r) in sorted(stats.items()):
        print('%-36s %5d  peak ratio %.6g'%(name,n,r))
    print('PASS')

