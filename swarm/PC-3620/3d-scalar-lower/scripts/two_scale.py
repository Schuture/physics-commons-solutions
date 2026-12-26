"""Tests for the two-scale bound. These tests use ordinary floating point.
From submission, run with one BLAS thread. The matrix identities are tested
with larger contrasts so that the spectral windows are numerically resolved.
"""
from math import pi, sqrt, log, ceil
from itertools import product
import numpy as np
from scipy.integrate import quad

rng=np.random.default_rng(17457)


def op(A):
    return np.linalg.norm(A,2)


def hs(A):
    return np.linalg.norm(A,'fro')


def tr(A):
    return np.linalg.svd(A,compute_uv=False).sum()


def herm(n):
    M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    M=M+M.conj().T
    return M/op(M)


def fm(A,f):
    x,V=np.linalg.eigh(A)
    return (V*f(x))@V.conj().T


def P(A,u):
    return fm(A,lambda x:abs(x)<=u)


def F(A,s):
    return fm(A,lambda x:s*s/(x*x+s*s))


def F12(A,s):
    return fm(A,lambda x:s/np.sqrt(x*x+s*s))


def grid(p,r):
    sites=np.floor(p/r).astype(int)
    z=p/r-sites
    indic={}
    for i,u in enumerate(sites):
        for b in product([0,1],repeat=3):
            v=tuple(u+b)
            if v not in indic:
                indic[v]=np.zeros(len(p))
            indic[v][i]=np.prod(np.cos(.5*pi*(z[i]-b)))
    Y=np.array(list(indic.values()))
    assert max(abs((Y**2).sum(axis=0)-1))<1.e-12
    delta=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)/r
    ratio=np.sum((Y[:,:,None]-Y[:,None,:])**2,axis=0)
    assert (ratio<=100*np.minimum(1.,delta*delta)+1.e-11).all()
    return Y


def local(p,A,d,r,s,u):
    # Assemble B, its derivative, and the stacked commutator error.
    k=np.linalg.norm(p,axis=1)**2-1
    D=np.diag(k)+d*A
    n=len(k)
    Y=grid(p,r)
    X=P(D,u)
    I=np.eye(n)
    S=(I+D@D/s**2)@X
    assert op(S)<2.+1.e-8
    G=d/np.sqrt(k*k+d*d)
    B=0.*D
    Bp=0.*D
    E=0.*D
    cost=0
    deriv=0
    C0=[]
    for row in Y:
        z=np.where(row!=0.)[0]
        C=np.diag(row)[z,:]
        H=D[np.ix_(z,z)]
        T=F(H,s)
        Q=F12(H,s)
        L=H@C-C@D
        K=np.diag(2*p[z,0])
        Tp=-T@(H@K+K@H)@T/s**2
        iQ=np.linalg.inv(Q)
        deriv=max(deriv,s*op(iQ@Tp@iQ))
        err=C@X-T@C@S
        chk=T@(H@L@X+L@X@D)/s**2
        assert op(err-chk)<1.e-7
        inv=np.diag(G[z]**(-.5))
        assert op(inv@T@inv)<2.01
        assert op(inv@T@H@inv)<2.01*s
        assert hs(inv@err)<=4.1*hs(np.sqrt(G[z])[:,None]*(L@X))/s+1.e-7
        cost+=hs(np.sqrt(G[z])[:,None]*(L@X))**2
        E+=C.T@err
        B+=C.T@T@C
        Bp+=C.T@Tp@C
        C0.append(Q@C)
    C0=np.vstack(C0)
    assert deriv<6.
    assert op(B-C0.conj().T@C0)<1.e-8
    assert op(E-X+B@S)<1.e-8 and op(B)<1.+1.e-8
    ed=hs(G[:,None]**(-.5)*E)
    assert ed**2<16.1*cost/s**2+1.e-10
    change=1.e-6*d
    # independent differential evaluation
    Dp=np.diag(2*p[:,0])
    def Bt(t):
        result=0.*D
        for row in Y:
            z=np.where(row!=0.)[0]
            C=np.diag(row)[z,:]
            H=(D+t*Dp+t**2*I)[np.ix_(z,z)]
            result+=C.T@F(H,s)@C
        return result
    dif=s*op((Bt(change)-Bt(-change))/(2*change)-Bp)
    assert dif<1.e-5
    return (X,G,S,E,B,Bp,C0,ed,cost,deriv,dif)


def matrix_trial(n,d):
    r=d**(4./7)
    s=r*r
    # Build two near-shell sets in opposite directions and a cross block.
    def gen(sig):
        p=rng.uniform(-r,r,(n,3))
        p[:,0]=sig*np.sqrt(1+d*rng.uniform(-.5,.5,n)-(p[:,1:]**2).sum(axis=1))
        return p
    allp=np.vstack((gen(1.),gen(-1.)))
    W0=herm(2*n)*d
    A=W0[:n,:n]/d
    H=W0[n:,n:]/d
    W=W0[:n,n:]
    u=s*.34
    v=s*.86
    l=local(allp[:n],A,d,r,s,u)
    m=local(allp[n:],H,d,r,s,v)
    X,G,S,E,B,Bp,Q=l[:7]
    Y,J,T,L,C,Cp,R=m[:7]
    core=S@B@W@C@T
    E1=E.conj().T@W@Y
    E2=S@B@W@L
    assert hs(X@W@Y-core-E1-E2)<1.e-9
    ratio=hs(B@W@C)**2+s*s*hs(Bp@W@C+B@W@Cp)**2
    ref=hs(Q@W@R.conj().T)**2
    assert ratio<=150*ref
    assert tr(E1)<=l[7]*hs(np.sqrt(G)[:,None]*(W@Y))+1.e-11
    assert tr(E2)<=m[7]*hs((S@B@W)*np.sqrt(J))+1.e-11
    assert hs(core)<=4*hs(X@B@W@C)+1.e-10
    print(f'n={n} d={d:.5g} ranks={np.trace(X).real:.0f}/{np.trace(Y).real:.0f} '+
          f'scaled derivative={max(l[9],m[9]):.5g} fd={max(l[10],m[10]):.3g} '+
          f'weighted error ratios squared={s*s*l[7]**2/max(l[8],1.e-20):.6g} '+
          f'{s*s*m[7]**2/max(m[8],1.e-20):.6g} sandwich ratio={ratio/ref:.6g}')


def inertia():
    high=0
    for n in (5,10,25,60):
        for j in range(45):
            A=herm(n)
            B=herm(n)
            B=B*rng.random()**2
            t=rng.uniform(.04,.5)
            val=np.linalg.eigvalsh(A)
            w=np.linalg.eigvalsh(A+B)
            H=fm(A,lambda z:1/np.sqrt(abs(z)+t))
            Y=H@B@H
            T=Y*rng.uniform(.1,.7)
            G=Y-T
            rank=(abs(np.linalg.eigvalsh(Y))>.5).sum()
            high=max(high,rank)
            assert (abs(w)<t).sum()>=(abs(val)<t/3).sum()-2*rank
            assert rank<=16*hs(G)**2+4*tr(T)
    print('180 inertia and singular count tests, largest rank',high)
    for n in (5,18,45):
        d=.005
        H=d*herm(n)
        g=3*n
        aa=np.r_[rng.uniform(-.02,.02,n),rng.choice([-1.,1.],g)*rng.uniform(.35,1.,g)]
        D=np.diag(aa)+d*herm(n+g)
        F=D[:n,:n]
        R=D[n:,n:]
        E=D[:n,n:]
        G=min(abs(np.linalg.eigvalsh(D)))
        a=min(abs(np.linalg.eigvalsh(F)))
        assert G<=a+4*d*d
        assert op(E@np.linalg.solve(R,E.conj().T))<=4*d*d
    print('finite Schur tests passed')


def counts():
    e=np.array([1.,0.,0.])
    for n in (3,8,30,120):
        p=rng.uniform(-.004,.004,(n,3))+e
        A=.0001*herm(n)
        q=np.linalg.norm(p,axis=1)
        low=np.count_nonzero(abs(q-1.)<=.001)
        for u in range(10):
            eta=rng.normal(size=3)
            eta[0]=0.
            eta*=.0009999/np.linalg.norm(eta)
            t=.0001
            def eig(a):
                return np.linalg.eigvalsh(A+np.diag(np.sum((p+eta+a*e)**2,axis=1)-1))
            stop=eig(.005)
            start=eig(-.005)
            assert np.count_nonzero((start<-t)&(stop>t))>=low
            assert max(abs((stop-start)/.01))<3
        print('crossing counts n=%4d lower=%d observed=%d'%(n,low,np.count_nonzero((start<-t)&(stop>t))))
    for r in (.0001,.0008,.002,.0038):
        p=rng.uniform(-4.,4.,(9,3))
        # random translations of the cubic grid, test separation and strip mass
        q=rng.normal(size=(len(p),3))*.001
        off=rng.uniform(0,.01,(9000,1,3))
        a=np.floor((p+off)*100)
        b=np.floor((p+q+off)*100)
        cross=(a!=b).any(axis=2)
        near=lambda p: (abs((p+off)*100-np.round((p+off)*100))<=100*r).any(axis=2)
        assert max(near(p).mean(axis=0))<=600*r+.03
        assert max(cross.mean(axis=0)-200*np.linalg.norm(q,axis=1))<.03
        assert not ((np.linalg.norm(q,axis=1)<r)&cross&~(near(p)&near(p+q))).any()
    print('translated grid and boundary tests passed')


def weights():
    # Direct unequal-width shell integral by quadrature in the first energy.
    ratios=[]
    for u,v in [(.01,.07),(.3,.003),(.0005,.02)]:
        for q in (.03,.6,1.9,2.,2.03):
            def integrand(t):
                p=sqrt(max(0.,1.+u*np.tan(t)))
                return np.arctan(((p+q)**2-1)/v)-np.arctan(((p-q)**2-1)/v)
            a,b=np.arctan(-1/u),pi/2
            x=quad(integrand,a,b,points=[np.arctan(((1+q*z)**2-1)/u) for z in [1,-1]],
                   limit=600)[0]/pi**2
            assert x<=1.+1.e-9
            ratios.append(x)
    print('maximum unequal shells / integral bound',max(ratios))
    x=np.linspace(-1.,1.,80001)
    for u in (.001,.01,.3,.93):
        v=u*2.**np.arange(0,1+ceil(log(1/u,2)))
        f=1/(1+(x[:,None]/v)**2)
        assert all(np.sqrt(f[:,0])<=4*(f@(u/v)))
        assert all(f[:,0]<=4*((abs(x[:,None])<=v)@((u/v)**2)))
    print('dyadic majorants tested')


def constants():
    assert 2.5e8+200<=1.e10
    assert 64*1.e10<=1.e12
    assert 200*4*pi/3*1.25**3<2.e3
    assert 4*pi/3*((1.001)**3-(.999)**3)>.02
    assert .02*.2*pi*1.e-6>1.e-9
    for x in np.linspace(32.,5000.,3000):
        # log10 scale arithmetic for tiny delta
        L=1.+x*log(10)
        a=50.+3*log(L,10)-(11./7)*x
        b=-8*x/7
        assert 8000*10**(-x*(1.5-8/7))<.1
        if a>b:continue
        assert a>-2*x+4
        assert 4*L>1+ceil(-a/log(2,10))
        assert 11/7-1.5<=.08
        assert 1.e38/1.e50<.01*1.e-9
    print('exponent and scale constants tested')


if __name__=='__main__':
    for n in [6,12,23,40]:
        for d in [.003,.0003,.00002]:
            matrix_trial(n,d)
    inertia()
    counts()
    weights()
    constants()
