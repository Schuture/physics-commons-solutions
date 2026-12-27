#!/usr/bin/env python3
"""Numerical cross-checks independent of the single-site proof."""
from integrals import *
from test import angles,profile,fft_matrix,cross_matrix
import scipy.special as sp
import _ctypes
rng=np.random.default_rng(336246)
rad=np.array([.32,.28,.24])
f=.612

def independent_quad(N):
    # Gauss-Legendre quadrature in the polar cosine and radius,
    # trapezoid in azimuth. Use the original monomial list.
    X,W=sp.roots_legendre(N)
    r=np.r_[.325*(X+1),.65+.175*(X+1)]
    vr=np.r_[.325*W,.175*W]
    th=np.arange(N)*(2*np.pi/N)
    t=np.sqrt(1-X*X)
    y=np.stack([t[:,None]*np.cos(th),t[:,None]*np.sin(th),X[:,None]*np.ones(N)],-1)
    pos=(r[:,None,None,None]*y).reshape(-1,3)
    wx=((vr*r**2)[:,None,None]*W[None,:,None]*np.ones(N)).ravel()*np.prod(rad)*2*np.pi/N
    rows=np.loadtxt(here/'trial.txt')
    B=np.zeros_like(pos)
    for row in rows:
        B+=np.prod(pos**row[:3].astype(int),1)[:,None]*row[3:]/1000
    B*=(1-np.sum(pos**2,axis=1))[:,None]**2
    pos*=rad
    a=profile(*(2*np.pi*pos.T),32,21,6,inv=True)
    zz=np.clip((1-la.norm(pos/rad,axis=1))/.35,0,1)
    psi=zz**3*(10-15*zz+6*zz**2)
    wt=(B*B).sum(1)*wx*a
    print('independent A,B at order',N,*(float(x) for x in (wt.sum(),wt@(a/psi))))
    assert abs(wt.sum()-.8276994)<1e-5 and abs(wt@(a/psi)-1.00004)<1e-5
    return pos,B*wx[:,None]

def checks(P,R100):
    m,G,T,L,C,K=tables(P,R100)
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/'cc.cpp'; fn=src.with_suffix('.so')
        src.write_text('''#include "single.cpp"
extern "C" void check(int n, const int *m, const double *q, const double *j,
        const int *p,const double *w,const double *g,const double *Z,double *D,double *R){
    for(int i=0;i<n;++i)source(m+3*i,q+3*i,j,p,w,D+3*i*24);
    vector<double> t(3*n*24); action(n,g,q,Z,t.data(),R);
}
''')
        subprocess.run(['g++','-I',str(here),'-std=c++17','-O3','-march=native',
            '-fno-fast-math','-ffp-contract=off',str(src),'-shared','-fPIC','-lopenblas','-o',str(fn)],check=True)
        lib=ct.CDLL(str(fn))
        dd,ii=[np.ctypeslib.ndpointer(dtype=d,flags=['C_CONTIGUOUS']) for d in (np.float64,np.int32)]
        lib.check.argtypes=[ct.c_int,ii,dd,dd,ii,dd,dd,dd,dd,dd]
        lib.check.restype=None
        x,b=independent_quad(40)
        t=1/profile(*angles(112),32,21,6,inv=True)
        G0=fft_matrix(t,m)
        err=[0.,0.,0.]; gd=[]; md=[]
        for count,kindex in enumerate([0,len(K)//2,len(K)-1]):
            k=K[kindex,:3]/(2*P)
            q=m+k
            d=np.empty((len(m)*3,24))
            Z=rng.normal(size=d.T.shape)
            R=np.zeros_like(d)
            lib.check(len(m),m,q,T,L,C,G,Z,d,R)
            M=cross_matrix(m,G,k)-f*f*np.eye(len(d))
            err[0]=max(err[0],np.max(abs(R-M@Z.T)))
            M0=cross_matrix(m,G0,k)-f*f*np.eye(len(d))
            vals=la.eigvalsh(M)
            gd.append((-vals[2],vals[3]))
            assert vals[2]<-.01 and vals[3]>.01
            inv0=la.inv(M0);inv=la.inv(M)
            assert la.eigvalsh(inv0-inv)[0]>-1e-10
            # Expand the truncation, still below the infinite answer.
            m1=make_labels(575)
            assert (m1[:len(m)]==m).all()
            M1=cross_matrix(m1,fft_matrix(t,m1),k)-f*f*np.eye(3*len(m1))
            res=la.inv(M1);res[:len(d),:len(d)]-=inv0
            md.append(la.eigvalsh(res)[0]);assert md[-1]>-1.e-10
            idx=np.array([0,33,len(m)-1])
            for a,o in enumerate(it.permutations(range(3))):
                for j in range(-1,3):
                    sign=np.ones(3)
                    if j>=0:sign[j]=-1
                    qq=q[idx][:,o]*sign
                    # Integrate at transformed momenta and pull the original sources back.
                    bhat=np.cos((2*np.pi)*qq@x.T)@b
                    chi=np.ones(len(m)) if j<0 else (-1.)**((m.sum(1)-m[:,o[j]])//2)
                    b0=(bhat*sign)[:,np.argsort(o)]*chi[idx,None]
                    dd2=np.cross(q[idx],b0)
                    diff=np.max(abs(dd2-d.reshape(len(m),3,-1)[idx,:,4*a+j+1]))
                    err[1]=max(err[1],diff)
                    G2=fft_matrix(t,(m[:,o]*sign).astype(int))
                    err[2]=max(err[2],np.max(abs(G2-G0*chi[:,None]*chi)))
        print('cross multiplication, transformed source, symmetry max discrepancies',*map(float,err))
        print('negative and positive gap distances, enlarged inverse order slack',
            *map(float,np.min(gd,axis=0)),float(min(md)))
        assert max(err)<2e-12
        _ctypes.dlclose(lib._handle)

def identities():
    n=15
    S=rng.normal(size=(n,n));S=S@S.T/n+np.eye(n)
    S1=la.inv(S)
    U=la.qr(rng.normal(size=(n,n)))[0]
    C=(U*np.r_[-np.arange(1.,6),np.zeros(5),np.arange(1.,6)])@U.T
    V=rng.normal(size=n)
    T=lambda h: h*h*la.inv(C@C-h*h*S)
    rhs=V@C@la.solve(C@S1@C-f*f*np.eye(n),C@V)-V@S@V
    lhs=(V@S)@T(f)@(S@V)
    ev=la.eigvalsh((T(f+1.e-7)-T(f))/1.e-7)
    print('first to second order identity error, derivative range',float(abs(lhs-rhs)),float(ev[0]),float(ev[-1]))
    assert abs(lhs-rhs)<1.e-10 and ev[0]>-1.e-5
    for P in [176,352]:
        z=math.exp(-.094*P)
        err=.612e3*math.exp(.094*.64)*z*(24*(1+z)/(1-z)**3+2/(1-z))
        print('CT image upper bound',P,err)
        assert err<(.002 if P==176 else 1.e-8)
    assert 8*((.962-.828)/1.001-.002-1.e-6)>1.05
    assert (1+6*.000009)*.595002**2+.01 < .612**2
    q=(11-2*math.sqrt(10))/9
    assert 2/math.sqrt(10)*q**65/(1-q)<1.e-17
    assert 2*math.exp(197*.75)*2**-300<1.e-25
    assert 2*math.pi*64*la.norm(rad)<197
    assert 8+7*.11+51*169*.01+58*.01+438*169*.00075+231*13**4*.000051<600
    assert 300/7e8 < .03**.75/2
    for n in (16,32,128):
        a=fejer(n)
        err=max(abs(a[:,2]@(a[:,0]**k)-(1+(-1)**k)/(k+1)) for k in range(n))
        print('Fejer order',n,'power errors',float(err));assert err<1.e-13

if __name__=='__main__':
    identities()
    checks(12,520)
