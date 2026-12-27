#!/usr/bin/env python3
"""Finite inequality tests for the directed-pulse theorem.
These equations use a discrete curl in a cyclic cube. They check the
operator identities, moment inequalities, and the polarization algebra.
The proof uses continuum operators, not this finite ensemble.
"""
from math import sqrt,pi,log
import numpy as np
from scipy.linalg import block_diag,eigh,eigvalsh,norm,svdvals
from scipy.integrate import quad
from scipy.optimize import brentq
from rayleigh import projection, sym, transpose, spectral
rng=np.random.default_rng(7446515)
def matrices():
    n=3; d=n**3; m=3*d
    nin=3*n; states=2**nin
    k=np.stack(np.meshgrid(*[np.fft.fftfreq(n)*n]*3,indexing='ij'),axis=-1).reshape(d,3)
    r=norm(k,axis=-1)
    # Tune close to the first transverse plane at k = (-1,0,0).
    t0=np.nonzero(np.all(k==[-1,0,0],axis=1))[0][0]*3
    delta=.06
    f=(1+delta/2)**(-.5)
    I=np.eye(3);eye=np.eye(m)
    Q=np.clip((r/f-1.25)/.5,0,1)
    a=np.repeat(1-Q,3); b=np.sqrt(a)
    pp=projection(k)
    G=block_diag(*[h*((I-P)/(z*z/f**2-1)-P) for h,P,z in zip(Q,pp,r)])
    Z=block_diag(*[(I-P)*(z/f)**2-I for P,z in zip(pp,r)])
    C=block_diag(*[1j*np.cross(q,I).T for q in k])
    A=np.kron(np.exp(-2j*pi*k@k.T/n)/sqrt(d),I)
    assert norm(G@Z-np.diag(1-a))<1.e-13
    layers=(k.astype(int)%n)+n*np.arange(3)[None,:]
    U=[];K=[];J=[];B=[]
    for h in range(states):
        x=np.repeat(np.sum((h>>layers)%2,axis=1),3)*delta/3
        B.append(x)
        e=(A*x)@transpose(A)
        u=np.linalg.inv(eye-G@e)
        assert norm(u-(eye+G@e@u))<1.e-13
        U.append(u);K.append(e@u)
    U=np.array(U); K=np.array(K)
    J=K.mean(axis=0)
    assert norm(J-block_diag(*[J[i:i+3,i:i+3] for i in range(0,m,3)]))<1.e-13
    D=Z-a[:,None]*J
    dist=np.repeat([np.min(abs(eigvalsh(D[i:i+3,i:i+3]))) for i in range(0,m,3)],3)
    Dlt=(K-J)*b[:,None]*b
    assert abs(Dlt.mean(axis=0)).max()<1.e-13
    v=eye[:,t0+1]/sqrt(1+delta/2)
    mag=eye[:,t0+2]
    assert norm(1j*C@v/f-mag)<1.e-13
    tau=.165
    w=1/(dist+tau)
    ratio=max(spectral(sym(x)*np.sqrt(w[:,None]*w)) for x in Dlt)
    assert ratio<.25
    print('states, dimension, weighted fluctuation norm',states,m,ratio)
    ids=np.arange(states)
    F=mag.copy(); F2=v.copy()
    rray=delta**2*f**3
    # two entries chosen in the position and momentum bases
    src=A[:,0]
    path=A[:,14]
    F3=transpose(A)
    for eta in [.3,.1,.033,.01]:
        R=np.linalg.inv(D-Dlt-1j*eta*eye)
        Rm=R.mean(axis=0)
        R0=np.linalg.inv(D-1j*eta*eye)
        assert norm(D@Rm-1j*eta*Rm-eye-(Dlt@R).mean(axis=0))<1.e-12
        lhs=R@F2
        assert abs(np.mean(np.sum(abs(lhs)**2,axis=1))-(F2@Rm@F2).imag/eta)<1.e-10
        # compare the mean symbol to the deterministic free one
        obj=(Rm-R0)*(eta+dist)**2
        mx=norm(obj,ord=2)/rray
        assert mx<3.
        # covariance with hybrid single-coordinate replacements
        F=Dlt@v
        Vr=R@v
        cv=np.sum(F.conj()*Vr)/states
        bs=0; byabs=0
        for j in range(nin):
            h0=F-F[ids^(1<<j)]
            h1=Vr-Vr[ids^(1<<j)]
            # prefix of j coordinates in the second argument is independent.
            b0=h0.reshape(-1,2**j,m).mean(axis=1)
            b1=h1.reshape(-1,2**j,m).mean(axis=1)
            add=np.sum(b0.conj()*b1)/(4*len(b0))
            bs+=add;byabs+=abs(add)
        assert abs(bs-cv)<1.e-12 and byabs+1.e-13>=abs(cv)
        g=(R@src)@path.conj()
        var=np.zeros(states)
        for j in range(nin):
            var+=.25*abs(g-g[ids^(1<<j)])**2
        for p in (1,2,6,15):
            assert np.mean(abs(g-g.mean())**(2*p))**(1/(2*p))<=sqrt(2*(2*p-1))*np.mean(var**p)**(1/(2*p))
        ward=0;err=0; mass=[]
        for h in (0,1,12,37,53,64,465,511):
            Rh=R[h]
            assert norm(Rh-R0-R0@Dlt[h]@Rh)<1.e-11
            # inverse with weights at tau, checked also for eta << tau
            assert norm(Rh/np.sqrt(w[:,None]*w),ord=2)<8*max(1.,tau/eta)
            u=-1j*eta*Rh@v
            assert abs(norm(u-v)**2-(norm(v)**2-eta*(v@Rh@v).imag))<1.e-12
            assert norm((D-Dlt[h])@u-1j*eta*(u-v))<1.e-13
            E=U[h]@(b*u)
            H=1j*C@E/f
            e=(A*B[h])@transpose(A)
            assert norm((Z-e)@E-b*(1j*eta*(u-v)))<1.e-12
            assert norm(H-mag)<=2.5*norm(u-v)+5*delta
            for j in range(nin):
                alt=h^(1<<j)
                ind=np.repeat(np.any(layers==j,axis=1),3)
                diff=np.array(B[h])-B[alt]
                assert np.all(diff[~ind]==0)
                z=(transpose(A)@U[h])[:,ind] # coordinate selection below is spatial
                p0=(transpose(A)@U[h])*b
                p1=(transpose(A)@U[alt])*b
                t=p0[ind]@Rh.conj().T@path
                q=p1[ind]@R[alt]@src
                ans=np.vdot(t,diff[ind]*q)
                assert abs(ans-(g[h]-g[alt]))<1.e-12
                assert abs(ans)<=delta*norm(t)*norm(q)+1.e-13
                # local resampling for changed field
                y=p0[ind]@Rh@src
                free=(transpose(A)@U[alt])@(b*(Rh@src))
                assert norm(free[ind])<=(1+2*delta)*norm(y)+1.e-12
                loc=p1[ind]@R[alt]@transpose(p1[ind])
                assert norm(q)<=norm(free[ind])+norm(loc)*delta*norm(y)+1.e-12
            # Full Hermitian Maxwell pencil
            W=block_diag(eye,eye+e)
            H0=np.block([[np.zeros_like(eye),1j*C],[-1j*C,np.zeros_like(eye)]])
            zz=np.r_[H,E]
            err=max(err,norm(H0@zz-f*W@zz))
            assert norm(H0@zz-f*W@zz)<=f*eta*norm(u-v)+1.e-13
            l,X=eigh(H0,W)
            mag0=np.r_[mag,np.zeros(m)]
            spec=transpose(X)@(W@mag0)
            keep=abs(l-f)<=.13
            mass.append(norm(spec[keep]))
            assert mass[-1]<=1/sqrt(2)+1.e-12
            out=abs(l-f)>.13
            assert norm((transpose(X)@(W@zz))[out])<=f*eta*norm(u-v)/.13+1.e-12
            tt=.35/(eta*f)
            x=transpose(X)@(W@zz)
            assert norm(x*(np.exp(2j*pi*tt*(l-f))-1))<=2*pi*tt*f*eta*norm(u-v)+1.e-12
            ward=max(ward,abs(norm(Rh@v)**2-np.imag(v@Rh@v)/eta))
        assert ward<1.e-9
        print('eta, mean correction ratio, |cov|, hybrid upper, max pencil residual, min band norm',
              eta,mx,abs(cv),byabs,err,min(mass))

def geometry():
    for H in [9.,21.,48.,102.]:
        s0=1.5/H
        # Signed sector x1 >= |x2|, |x3|; test the angular strip and
        # weighted convolution without periodic aliasing.
        x=np.arange(-int(1.2*H),int(1.2*H)+1,dtype=float)/H
        k1=(x[(x>.3)&(x<1.18)])[:,None,None]
        k2=x[None,:,None]; k3=x[None,None,:]
        z=k1*k1+k2*k2+k3*k3
        d=abs(z-1+.001*(k3*k3-k2*k2))
        mask=(k1>=np.maximum(abs(k2),abs(k3)))&(d<=s0)
        y,x2,x3=np.where(mask)
        pts=np.column_stack([k1[y,0,0],x[x2],x[x3]])
        fx=1/H
        w=1/(fx+d[mask])
        hi=0; top=0
        for _ in range(20):
            p=pts[rng.choice(len(pts),2)].sum(axis=0)
            a=p-pts
            sh=((a*a).sum(axis=1))
            d2=abs(sh-1+.001*(a[:,2]**2-a[:,1]**2))
            eff=(a[:,0]>=np.max(abs(a[:,1:]),axis=1))&(d2<=s0)
            assert p[0]>.6 and np.all(abs(pts[eff]@(2*p)-np.dot(p,p))<3*s0)
            count=len(np.unique((x2[eff]*len(x)+x3[eff])))
            hi=max(hi,count/(H*H*s0))
            assert hi<100
            den=1/(fx+d2[eff])
            r=(w[eff]*den).sum()/H**3
            top=max(top,r*fx/(s0*(1+log(H))))
            assert top<40.
            u=rng.normal(size=len(den))+1j*rng.normal(size=len(den))
            v=rng.normal(size=len(den))+1j*rng.normal(size=len(den))
            assert abs(np.sum(u*v))**2<=r*H**3*np.sum(abs(u*v)**2/(w[eff]*den))+1.e-10
        print('radius, max projected count ratio, weighted sum ratio',H,hi,top)

def deterministic():
    # A cubic-symmetric mean model. Linear expansion at the axial degeneracy.
    j=.32
    for eps in [.001,.0001,.00001]:
        def J(k,nu):
            return (j+eps*.07*(nu-1))*np.eye(3)+eps*(np.diag(k**2)+np.outer(k,k))
        def D(k,nu):
            return ((np.dot(k,k)*np.eye(3)-np.outer(k,k))/nu**2-np.eye(3)-J(k,nu))
        n=brentq(lambda n:D(np.array([-n,0.,0.]),1.)[1,1],1.,1.9)
        k0=np.array([-n,0.,0.])
        vel=2*n/(2*n*n+.07*eps)
        assert 0<vel<1
        mx=0
        for _ in range(40):
            a=rng.normal(size=3)*eps
            k=k0+a; nu=1-vel*a[0]
            m=D(k,nu)
            u=np.array([-m[0,1]/m[0,0],1,0])/n
            mx=max(mx,norm(m@u)/norm(a)**2)
            assert mx<10
        # radial 2x2 inverse plus LT Schur correction
        eta=3*eps**1.7
        s0=sqrt(1+j)
        R=lambda s: np.linalg.inv(np.array([[-1-j,.8*eps],[.8*eps,s*s-s0*s0-eps*s]],complex)-1j*eta*np.eye(2))
        shift=eps*s0
        z=np.linspace(.8,1.4,2000)
        for t in np.r_[z,s0,np.sqrt(1+j+shift)]:
            main=1/(t*t-s0*s0-shift-1j*eta)
            assert abs(R(t)[1,1]-main)<=abs(R(t)[1,1]*main)*(eps*abs(t-s0)+eps**2)+1.e-5
        print('dispersion perturbation, maximum quadratic ratio',eps,mx)
    for g in [.1,.005,1.e-5]:
        for x in (0.,.5,16.,120.,400.):
            # symmetric principal pole, scaled coordinate near positive root
            s=quad(lambda y:y*np.sin(x*y)/(y*y+g*g),0.,1.,limit=512,epsabs=1.e-9)[0]
            assert abs(s)<5.
    # Test sharp choices of powers and absorption thresholds.
    for a in [2**12,2**24,2**40]:
        f=1./a
        for fd in (f,.1):
            de=.5 if fd==f else f
            r=de**2*fd**3; gamma=de**2*fd**2*(1+log(a))**3
            assert gamma**2/r<a**(-.1)*1.e6
    for x in np.geomspace(.00002,2.,10):
        for k in np.geomspace(10.,1.e5,10):
            y=.5*(x+sqrt(x*x+4*k))
            assert y*y<=k+x*y+1.e-9 and y<=sqrt(k)+x
    print('pole, bootstrap, frequency and angular scales passed')
if __name__=='__main__':
    deterministic()
    geometry()
    matrices()
