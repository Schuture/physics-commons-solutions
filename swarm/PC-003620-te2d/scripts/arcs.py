"""Tests for angular mass at the epsilon^(2/3) scale.
Only the analytic estimates in arcs.md are used for inference.
"""
import numpy as np
import scipy.linalg as la
from math import sqrt,log2,log,pi
from strip_assembly import stats,test,equal
rng=np.random.default_rng(8825657)

def comm():
    z=rng.normal(size=19)
    z[:4]*=.01  # keep several eigenvectors in the input window
    p=np.linspace(-.16,.16,len(z))
    g=1/np.sqrt(2*np.sqrt(1-p*p))
    y=z+np.sqrt(1-p*p)-1
    diag=np.diag(y)
    n=len(z)
    v=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    v=v+v.conj().T
    V=v*np.outer(g,g)/la.norm(v,2)
    t=.13
    eps=.024
    H=diag+V*eps
    a,P=la.eigh(H)
    src=abs(a)<t/2
    assert np.any(src)
    out=abs(a)>=t
    for G in [.05,.19,.8]:
        mask=np.maximum(0.,1-abs(p)/G)
        beta=np.diag(mask)
        cross=P.conj().T@beta@P
        m2=abs(cross)**2
        X=8/t*(a[:,None]-a)
        M=2-2*np.sinc(X/pi)
        test('time separation',np.sum(m2[out][:,src]),np.sum((M*m2)[:,src]))
        for L in [.035,1.,5.,30.,8/t]:
            for nsteps in [1,4,13]:
                l=L/nsteps
                u=y[:,None]-y
                b=V*l*np.exp(.5j*l*u)*np.sinc(.5*l*u/pi)
                Z=la.expm(-1j*eps*b)
                W=la.expm(-1j*diag*l)@Z
                Y=la.expm(-1j*L*H)
                Wn=np.linalg.matrix_power(W,nsteps)
                test('subdivision telescoping',la.norm(Wn-Y,'nuc'),
                     nsteps*la.norm(W-la.expm(-1j*l*H),'nuc'),1.e-10)
                def C(A):return A@beta-beta@A
                test('difference of commutators',la.norm(C(Y-Wn))**2,8*la.norm(Wn-Y,'nuc'))
                test('integrated phase commutator',la.norm(C(Z)),eps*la.norm(C(b)))
                test('power commutator',la.norm(C(Wn)),nsteps*eps*la.norm(C(b)))
    print('Evolution and spectral leakage tests passed.')
    for u in np.r_[np.linspace(-.1,.1,60),0.]:
        p=np.linspace(-.14,.14,8001)
        d=np.sqrt(1-p*p)
        for _ in range(4):
            v=.07*rng.normal()
            G=rng.uniform(.001,.12)
            L=10**rng.uniform(-1,3.2)
            y=v+np.sqrt(1-(p+u)**2)-d
            diff=np.maximum(0.,1-abs(p+u)/G)-np.maximum(0.,1-abs(p)/G)
            test('Lipschitz difference',max(abs(diff)),min(1.,abs(u)/G))
            val=.28*np.mean((diff*L*np.sinc(.5*L*y/pi))**2)
            test('angular flux estimate',val,8*L/G)

def selection():
    n=26
    orth=lambda n: la.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
    for j in range(100):
        t=rng.uniform(.009,.05)
        L=np.diag(rng.uniform(-.7,.7,n))
        L[:3,:3]*=.01
        l=L.diagonal()
        A=rng.uniform(1.,5.)
        H=np.eye(n)*.05+rng.normal(size=(n,n))
        H=.16*(H+H.T)/la.norm(H,2)
        Lt=L+H
        a,P=la.eigh(Lt)
        sub=P[:,abs(a)<4*t]
        q=abs(l)>=A*t
        w=np.sqrt(abs(l)+t)
        K=H/np.outer(w,w)
        b,U=la.eigh(K[q].conj().T@K[q])
        danger=U[:,b>1./64]
        use=la.null_space((danger.conj().T*w)@sub)
        S=sub@use
        if S.shape[1]:
            test('weighted projected bound',la.norm(w[:,None]*S,2),10*sqrt(A*t))
            test('weighted order',max(la.eigvalsh(S@S.conj().T-100*A*t*np.diag(w**-2))),0.)
        low=abs(l)<t
        E=orth(n)
        aperture=rng.uniform(.05,1.,n)
        beta=(E*aperture)@E.conj().T
        U0=np.diag(low)@beta@np.diag(abs(l)<t/2)/sqrt(2)
        test('weighted test norm',la.norm(w[:,None]*U0,2),sqrt(t))
        tv=la.svdvals(U0)
        tau=.18
        test('dimension lower bound',sum(tv**2)-n*tau*tau,sum(tv>tau))
        for z0 in range(3):
            acc=la.null_space(np.vstack([sub.conj().T@U0,
                 (danger.conj().T*w)@la.solve(Lt,U0,assume_a='her')]),rcond=1.e-10)
            if acc.shape[1]:
                x=U0@(acc@rng.normal(size=acc.shape[1]))
                y=la.solve(Lt,x,assume_a='her')
                test('high projection removal on inverse',la.norm(y*w),5*sqrt(A/t)*la.norm(x),1.e-9)
        # Rectangular leakage factor in the split and its ideal norm
        B=rng.normal(size=(7,n))+1j*rng.normal(size=(7,n))
        Ep=np.diag(abs(l)<t/2)
        M=np.diag(low)
        T=B@M@beta@Ep
        diff=B@beta@Ep-B@(np.eye(n)-M)@beta@Ep
        equal('input projection split',T,diff)
        test('leakage first norm',la.norm(B@beta@Ep-T,'nuc'),la.norm(B)*la.norm((np.eye(n)-M)@beta@Ep))
    print('Two rank cuts and input tests passed.')

def cover():
    for n in [9,17,53,101]:
        for _ in range(20):
            p=sorted(rng.uniform(-.005,.005,n))
            G=.005/rng.uniform(2,30)
            F=G/rng.uniform(2,11)
            u=rng.uniform(-.03,.03,109)
            vv=abs(rng.normal(size=len(u)))**2
            X=np.asarray(p)
            weak=X[(abs(2*X[:,None]-u)<=10*G)@vv<3.]
            if len(weak)==0:continue
            net=[weak[0]]
            for x in weak:
                if abs(x-net[-1])>=G: net.append(x)
            test('number of centers',len(net),2/G)
            H=np.array(net)
            good=np.min(abs(2*H[:,None]-u),axis=0)<=10*G
            beta=np.maximum(0.,1-np.min(abs(X[:,None]+weak),axis=1)/G)
            close=(abs(2*X[:,None]+u)<=2*F)&(beta>0)[:,None]
            assert not np.any(close[:,~good])
            test('mass on covering',vv[good].sum(),3*len(net))
    print('Angular covering tests passed.')

def powers():
    for u in [0.,30.,1000.,1.e6]:
        for v in [10.,100.,1.e5]:
            # Check the worst-case logarithms. All in base two.
            k=1000+u+v
            e=-1.e6*k
            t=-14-u+4*e/3
            G=10000*k+2*e/3
            D=2048*k+e
            F=512*k+2*e/3
            A=1+16*k; B=1+128*k
            assert G<-100 and D<-100 and F+100<G
            assert 2*F+4<D and B+t+10<e
            assert 2*e+F-2*t<=515*k
            assert (2*e-1.5*t+190+log2(2+B)-8*k)< -5*k
            assert (2*e-1.5*t+190+log2(2+B)+22*k-64*k)< -35*k
            assert (80+2*e-1.5*t-2000*k)<-1500*k
            assert (80+2*e+4000*k-t-G)<-1500*k
            assert (80+A+3*e+log2(1-e)-2*t)<-10*k
            assert F-(B+t)/2>=447*k
            assert (2*e-1.5*t+165+22*k-110*k)<-70*k
            assert (10+e+(B+F)/2-750*k+11*k-t)<-400*k
            assert (40+2*e+F-2*t+22*k-1100*k)<-500*k
            assert -v-4>2-4*k
            assert (log2(10.)-11*k+.5*A+v/2+2)<-5
    print('Scale, rank and power margins passed.')

if __name__=='__main__':
    comm()
    selection()
    cover()
    powers()
    for k,(n,y) in sorted(stats.items()):
        print('%-40s %7d checks, maximum ratio %.6g'%(k,n,y))
    print('PASS')

