"""Small checks for the very smooth variant, Sections 34-37. No certification."""
import numpy as np
from math import factorial as fac,comb
from scipy.special import gammaln, logsumexp
from scipy.linalg import norm
from scipy.integrate import quad
from scipy.optimize import root
from numpy.fft import fft,ifft,fftfreq
rng=np.random.default_rng(34712941)
def b(x):
    return np.log(np.exp(np.e)+x)*np.log(np.log(np.exp(np.e)+x))**2
def v(x):return b(x)/b(1)
def decay(x):return x/v(x)
def weights():
    n=400
    M=np.cumsum(np.log(v(np.arange(n+1.))))
    M-=M[0]
    for j in range(1,n+1):
        k=np.arange(1,j+1)
        assert np.max(M[k]+M[j-k+1]-M[j])<1e-9
        assert np.max(M[k]+M[j-k]-M[j])<1e-9
        assert np.max((M[j]-M[k]-M[j-k])/j)<3.
    q=np.exp(rng.uniform(-6.,52.,size=(3,40000)))
    x,y,t=q; t=1/(1+t)
    for fn in (decay,lambda u:np.minimum(t*u,decay(u))):
        assert (fn(x+y)+1e-11*(1+x+y)>=fn(x)).all()
        assert (fn(x+y)<=fn(x)+fn(y)+1e-11*(1+x+y)).all()
    w=1./(np.arange(1,60000)*v(np.arange(1,60000)))
    # Upper series bound by comparison b(j)>= log j (log log j)^2, j>=3.
    U=2+b(1)/np.log(np.log(3.))
    print('weights log_M(400), bump half lengths before scaling sum_{1..59999}, upper bound',M[-1],w.sum(),U)
    assert w.sum()<U
    # Paired U variable in Section 34 with a finite series proxy.
    u=(w/(100*U))
    V=(1/163+1/(8*8*3)+np.sum(u*u)/3)
    a=1/np.sqrt(163*V)
    print('scale from finite approximation and support upper bound',a,a*(1+1/8+.01))
    assert a*1.135<1.
    # Gevrey derivative check for Fourier moment optimization
    d=np.arange(1,1001,dtype=float)
    for m in (2,8,16,40,100):
        h=np.arange(1,20000,dtype=float)
        cm=logsumexp(m*np.log(h)-decay(h))
        if np.isfinite(cm): print('moment order, normalized root',m,np.exp((cm-gammaln(m+1)-M[m])/m))
def shape():
    # 1D specialization with a group of fixed output sites.
    n=96
    q=2*np.pi*fftfreq(n)
    chi=np.exp(-(q/.27)**4)
    chi[np.abs(q)>.9]=0
    K=ifft(chi).real
    j=np.arange(n); J=np.array([0,1,2,56])
    B=.049+rng.random(n)*.02
    X=rng.uniform(-.18,.18,n)
    h0=.006
    def h(x):return h0*np.sin(2*np.pi*x)
    def corr(X,B,d=None):
        c=np.zeros(n)
        for i in range(120):
            A=X.copy()
            if d is not None:A[J]=d-c[J]
            T=A+c
            y1=T+B+h(T+B);y2=T-B+h(T-B)
            u=chi*fft(A+.5*(h(T+B)+h(T-B)))
            for m in range(2,15):
                u+=chi*(-1j*q)**(m-1)/fac(m)*fft(.5*(y1**m+y2**m))
            e=ifft(-u).real
            if max(abs(c-e))<1.e-15:return e
            c=e
        raise ArithmeticError("solve")
    d=X[J]+corr(X,B)[J]
    c=corr(X,B,d)
    assert np.max(abs(d-X[J]-c[J]))<1.e-13
    def diff(fun,r):
        steps=np.eye(len(r))*3.e-6
        return np.stack([(fun(r+t)-fun(r-t))/6.e-6 for t in steps],axis=1)
    def fwd(x):
        A=X.copy();A[J]=x
        return x+corr(A,B)[J]
    back=lambda r:r-corr(X,B,r)[J]
    F=diff(fwd,X[J])
    P=diff(back,d)
    print('change of label inverse error, determinants, inverse product error',max(abs(back(d)-X[J])),np.linalg.det(F),np.linalg.det(P),norm(F@P-np.eye(len(J))))
    assert norm(F@P-np.eye(len(J)))<1.e-8 and norm(P-np.eye(len(J)))<.5
    Bshift=B+.002
    Bshift[J]=B[J]
    Xshift=X.copy();Xshift[J]=d-corr(X,Bshift,d)[J]
    T=Xshift+corr(Xshift,Bshift)
    assert max(abs(T[J]-d))<1.e-13
    print('frozen centroid residual',max(abs(T[J]-d)))
    for dim in (2,3):
        b0=.2
        x=rng.normal(size=(5**dim,dim))
        q=rng.normal(size=(140,dim))
        q*=b0*rng.random((len(q),1))**(1/dim)/norm(q,axis=1)[:,None]
        vol=(np.pi if dim==2 else 4*np.pi/3)*b0**dim
        A=np.exp(1j*x@q.T)*np.sqrt(vol/(2*np.pi)**dim/len(q))
        v=norm(A,2)**2;bound=len(x)*vol/(2*np.pi)**dim
        assert v<=bound<.5
        print('d, discarded samples operator norm squared, trace bound',dim,v,bound)
def inverse():
    # Effective bounded Hermitian equation with a high complement, two terminal sites
    # fixed, and Gevrey tails. Test the weighted resolvent inequality.
    n=100
    i=np.arange(n)
    r=np.abs(i[:,None]-i)
    A=rng.normal(size=(n,n))
    A=.07*(A+A.T)*np.exp(-1.5*decay(r))
    A+=np.diag(np.where(i%2,1.,0.))
    X=np.diag((i%2==0)*1.)
    C=np.diag(1+.35*np.sin(i))
    e0=np.eye(n)
    S0=X@C@X
    ca=.25
    for t in (.005,.05,.25):
        S=A-1j*t*S0-1j*t*.02*e0
        R=np.linalg.inv(S)
        w=ca*np.minimum(t*i,decay(i))
        e=np.exp(w[:,None]-w)
        out=t*norm(e*R,2);delta=norm(e*S-S,2)/t
        print('height, weighted relative perturbation, inverse, end block',t,delta,out,abs(R[-1,0]))
        assert out<2. and delta*out<.9
    # Optimize the almost analytic Taylor remainder on a non-analytic bump
    # using weights from the proof.
    for n in (10,50,300,500):
        y0=.07/v(n+1)
        k=np.arange(1,n+2)
        m=np.cumsum(np.log(v(k)))
        z=np.max(np.log(k)+m+(k-1)*np.log(y0))
        e=np.log(n+1)+m[-1]+n*np.log(y0)
        print('order, height, log majorant of the defect',n,y0,e)
        assert e<-n and z<2.
if __name__=='__main__':

    weights();shape();inverse()
    print('all decay tests passed')
