"""Numerical stress tests for rationalizing the finite-gap frequencies and for the tilted moments."""
import os
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
from scipy.linalg import norm
from scipy.special import logsumexp
from ladder_demo import grid

def nodes(a,b,nq):
    u=np.cos(np.pi*(np.arange(nq)+.5)/nq)
    return ((a+b)[:,None]+(b-a)[:,None]*u)/2

def pairlog(x,a,b,y):
    d=x[:,:,None]-y
    s=x[:,:,None]-a
    t=x[:,:,None]-b
    j=np.arange(len(a))
    d[j,:,j]=1
    s[j,:,j]=1
    t[j,:,j]=1
    return -.5*np.log(x)+np.log(abs(d)/np.sqrt(abs(s*t))).sum(axis=-1),d

def meanmatrix(a,b,nq=64):
    x=nodes(a,b,nq)
    w,d=pairlog(x,a,b,b)
    r=(x-b[:,None])[:,:,None]/d
    j=np.arange(len(a))
    r[j,:,j]=1
    return 2*np.pi*(np.exp(w)[:,:,None]*r).mean(axis=1).T

def freq(a,b):
    return np.linalg.solve(meanmatrix(a,b),np.full(len(a),2.))

def roots(a,b,t=0.,nq=64,extra=False):
    x=nodes(a,b,nq)
    M=len(a)
    j=np.arange(M)
    z=.5*(a+b)
    for step in range(400):
        l,d=pairlog(x,a,b,z)
        w=l+t*(x-x[:,[0]])
        w=np.exp(w-logsumexp(w,axis=1,keepdims=True))
        y=(x*w).sum(axis=1)
        if max(abs(y-z))<4.e-15:break
        z=y
    else: raise ValueError('convergence failed')
    if not extra:return y
    C=((x-y[:,None])[:,:,None]*(-1/d)*w[:,:,None]).sum(axis=1)
    C[j,j]=0
    var=((x-y[:,None])**2*w).sum(axis=1)
    V=np.linalg.solve(np.eye(M)-C,var)
    # conditional mean derivatives and the product bounds
    assert np.max(abs(C).sum(axis=1))<=.92 and min(C.flat)>-1.e-12
    return y,C,var,V

def infnorm(A):return norm(A,np.inf)
def deriv(a,b):
    B=meanmatrix(a,b)
    Z=roots(a,b)
    c=np.prod((b[:,None]-Z)/(b[:,None]-a),axis=1)/b
    assert min(c)>0
    J=np.linalg.solve(B,np.diag(c))
    Ji=B/c[:,None]
    return J,Ji

def check_derivatives(rng,M):
    g,a,b=grid(M,.162)
    b=b+rng.uniform(-.00097,.00097,M)*g
    alpha=np.arange(M)+.5
    B=meanmatrix(a,b)
    assert abs(B).max()<M**14
    J,Ji=deriv(a,b)
    assert infnorm(Ji)<M**50
    assert infnorm(J@Ji-np.eye(M))<1.e-11
    h=g*1.e-5
    dmax=0.
    for n in range(min(6,M+1)):
        v=rng.uniform(-1,1,M)
        num=(freq(a,b+v*h)-freq(a,b-v*h))/(2*h)
        diff=max(abs(num-J@v))
        dmax=max(dmax,diff/max(abs(J@v)))
    print('M=%3d  d frequency relative err %.3g   ||B||inf=%.6g  ||Jac^-1||inf=%.6g'%
          (M,dmax,infnorm(B),infnorm(Ji)))
    assert dmax<1.e-7
    ratios=[]
    for l in (-18.,-1.,0.,.2,6.,20.):
        t=l/g
        z,C,var,V=roots(a,b,t,extra=True)
        dt=1.e-4/g
        fd=(roots(a,b,t+dt)-roots(a,b,t-dt))/(2*dt)
        ratios.append([max(abs(fd-V))/g**2,infnorm(C),max(var)/g**2,max(V)/g**2,V.sum()/(M*g*g)])
        for i in range(M):
            for j in range(M):
                if j!=i:
                    k=abs(j-i)
                    assert C[i,j]<=.34**2/(k*(k-.68))+1.e-12
        assert max(V)<2*g*g
        if t==0:
            assert min(b-z)>M**(-24.)
            assert min(np.prod((b[:,None]-z)/(b[:,None]-a),axis=1)/b)>M**(-35.)
    mx=np.max(ratios,axis=0)
    assert mx[0]<1.e-7
    print('       root derivative error/g^2, ||C||inf, var/g^2, derivative/g^2, Var(S)/(M g^2)',mx)
    # Use much smaller denominators than the worst-case M^60 to test practical rounding.
    period=round(200*M**2)
    u=freq(a,b)
    n=np.round(period*u)
    target=n/period
    sol=b.copy()
    for j in range(6):
        ds=deriv(a,sol)[1]@(target-freq(a,sol))
        sol+=ds
        if max(abs(ds))<1.e-14:break
    print('       near rational T=%d max move/g %.6g |T nu - n|inf %.6g'%
          (period,max(abs(sol-b))/g,max(abs(period*freq(a,sol)-n))))
    assert max(abs(sol-b))<.05*g and max(abs(period*freq(a,sol)-n))<1.e-7

def independent_tilt():
    # Integrate the full determinant density in three variables without root recursions.
    M=3
    g,a,b=grid(M,.162)
    N=44
    X=nodes(a,b,N)
    Np=N**M
    Y=np.stack(np.meshgrid(*X,indexing='ij'),axis=-1).reshape(Np,M)
    weight=np.ones(Np)
    for i in range(M):
        weight/=np.sqrt(Y[:,i])
        for j in range(M):
            if i!=j:
                weight/=np.sqrt(abs((Y[:,i]-a[j])*(Y[:,i]-b[j])))
            if j>i:
                weight*=Y[:,j]-Y[:,i]
    S=Y.sum(axis=1)
    for t in (0.,-5.,7.,12.):
        b0=weight*np.exp(t*(S-S.mean()))
        b0/=b0.sum()
        z,C,var,D=roots(a,b,t,extra=True)
        P=lambda w:np.prod(w-z)
        err=max(abs(P(w)-b0@np.prod(w-Y,axis=1)) for w in [.28,1.03,2.,-1.])
        vs=b0@(S-b0@S)**2
        print('tilt %.3g monic identity max abs err %.3g variance quadrature %.8g derivative %.8g'%(t,err,vs,D.sum()))
        assert err<1.e-11 and abs(vs-D.sum())<1.e-11
        if t==0:
            # resolvent trace differential identity away from the cuts
            for w in [-1.,.655,3.+.45j]:
                roots0=np.r_[0,a,b]
                R=np.prod(w-roots0)
                Rp=R*sum(1/(w-roots0))
                F=np.prod(w-Y,axis=1)
                A=b0@(1/F)
                Ap=-b0@((1/(w-Y)).sum(axis=1)/F)
                assert abs(Rp*A+2*R*Ap-P(w))<1.e-8
            ratios=[]
            for u in np.linspace(-2.,2.,41):
                W=(a+b).sum()-2*S
                mgf=np.log(b0@np.exp(u*(W-b0@W)))
                if abs(u)>.01:ratios.append(mgf/(4*u*u*M*g*g))
            print('    centered trace log-mgf max bound ratio',max(ratios))
            assert max(ratios)<=1
def constants():
    c=.34
    k=np.arange(1,11)
    row=2*c*c*(sum(1/(k*(k-2*c)))+1/(10-2*c))
    print('Dobrushin-type row sum with tail bound',row,'upper variance coefficient',c*c/(1-.92))
    assert row<.92 and c*c/(1-.92)<2
    for M in [4,5,6,7,16,80,100,10000,1.e10,1.e20]:
        l=np.log(M)
        assert 4.25*(1+l)<10*l
        assert np.log(.33/5)-21.5*l>=-24*l
        assert np.log(60)+10.5*l<14*l
        assert .5/M**10<.001/M
        assert M**-2<np.sqrt(l/M)
        assert np.log(2)+(74-100)*l<0
    d=np.geomspace(1.e-100,.5,10000)
    Y=np.log(2/d)
    M=np.ceil(1.e7*Y/d**2)
    print('log M / log(2/delta) max',max(np.log(M)/Y),'sufficient contrast ratio max',max(486*np.sqrt(np.log(M)/M)/d))
    assert max(np.log(M)/Y)<14 and max(486*np.sqrt(np.log(M)/M)/d)<1
    assert min(.01/(M*d*d/Y))>9.e-10
    print('minimum width constant using 0.01/M',min(.01/(M*d*d/Y)))
if __name__=='__main__':
    np.set_printoptions(precision=6)
    constants()
    independent_tilt()
    rng=np.random.default_rng(61)
    for m in (4,5,10,25,64,100):check_derivatives(rng,m)
    print('PASS')
