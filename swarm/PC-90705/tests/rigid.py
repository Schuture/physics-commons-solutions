"""Tests of local translations, logarithmic derivatives and the two gaps. Numerical only."""
from spin import *
from scipy.linalg import eigh
from stress import currents
from entropy_gradient import gradient
from numpy.polynomial.legendre import leggauss

def multiplication():
    # X is a matrix on L x overlap x overlap-copy x R.
    rng=np.random.default_rng(5190)
    print("overlap-dimension   norm-ratio  saturated-ratio")
    for d in [1,2,4]:
        l,r=3,2
        n=l*r*d*d
        x=randmat(rng,n,n)
        def mult(x):
            return np.einsum('absci sjk->abcijk',x.reshape(l,d,d,r,l,d,d,r)).reshape(l*d*r,l*d*r)
        flip=np.eye(n).reshape(l,d,d,r,n).transpose(0,2,1,3,4).reshape(n,n)
        a=opnorm(mult(x))/opnorm(x)
        b=opnorm(mult(flip))
        assert a<=d+1.e-12 and abs(b-d)<1.e-12
        print(d,"%.6f %.6f"%(a,b))

def intervals(n,a,b,c):
    d=n-a-b-c
    assert min(a,b,c,d)>=2 and d>2
    _,h,j,t=currents(n)
    phi=ground(n)[1]
    A=list(range(a)); B=list(range(a,a+b))
    C=list(range(a+b,a+b+c)); D=list(range(a+b+c,n))
    # Abrupt plateau on A with collars on both ends
    f=np.zeros(n)
    f[-1]=f[:a+1]=1
    g=np.roll(f,-1)-f
    q=sum(f[i]*j[i] for i in np.flatnonzero(f))
    q0=sum(j)
    assert np.linalg.norm(q0@phi)<1.e-10
    z=q@phi
    def R(u,S):
        return 2*np.vdot(-1j*u,gradient(phi,n,S)).real
    def endpoint(S):
        p=S[-1]
        return R((j[p]+j[(p+1)%n])@phi,S)
    def mi(v,A,C):
        return ent(reduce(v,n,A))+ent(reduce(v,n,C))-ent(reduce(v,n,A+C))
    def rmi(u,A,C):
        return R(u,A)+R(u,C)-R(u,A+C)
    def shifted(inc):
        return [(i-inc)%n for i in A],list(range(a-inc,a+b)),D[:len(D)-inc]
    left=endpoint(B)
    right=endpoint(D)
    assert abs(R(z,B)+left)<1.e-8 and abs(R(z,D)-right)<1.e-8
    assert abs(R(z,A))+abs(R(z,C))<1.e-9
    resp=rmi(z,A,C)
    assert abs(resp-left+right-rmi(z,B,D))<1.e-8
    aa,bb,dd=shifted(2)
    def gap(A,B,D):
        return mi(phi,A,C)-mi(phi,B,D)+ent(reduce(phi,n,B))+ent(reduce(phi,n,D))
    change=mi(phi,aa,C)-mi(phi,A,C)
    assert abs(gap(A,B,D)-gap(aa,bb,dd))<1.e-9
    # Time-smoothed vectors and a twice differentiated orbit
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    ev,U=eigh(H(n)[sel][:,sel].toarray())
    ev-=ev[0]
    y=U.T@(q[sel][:,sel]@U)
    rhs=U.T@(sum(g[i]*t[i][sel][:,sel] for i in np.flatnonzero(g))@U)
    assert np.linalg.norm(1j*(ev[:,None]-ev)*y-rhs)<1.e-10
    X,W=leggauss(90)
    W=W*np.exp(-1/(1-X*X)); W/=W.sum()
    length=min(b,d)
    tau=.25*length
    filt=sum(w*np.cos(x*tau*(ev[:,None]-ev)) for x,w in zip(X,W))
    Y=y*filt
    p=U.T@phi[sel]
    y1=Y@p; y2=Y@y1
    assert np.linalg.norm(y1)*length<3 and np.linalg.norm(y2)*length**2<8
    full=np.zeros(1<<n,dtype=complex)
    full[sel]=U@y1
    deriv=rmi(full,A,C)
    h0=.0001
    def info(x):
        v=np.array(phi,dtype=complex)
        v[sel]=U@(p-1j*x*y1-x*x*y2/2)
        v/=np.linalg.norm(v)
        return mi(v,A,C)
    err=(info(h0)-info(-h0))/(2*h0)-deriv
    assert abs(err)<1.e-6
    print(n,a,b,c,d,"%.7f %.7f %.2e %.6f %.6f"%(resp,change,err,
          np.linalg.norm(y1)*length,np.linalg.norm(y2)*length**2))

def model():
    # Pure logarithmic model, natural logs. Step sign and factor for the telescope.
    const=-V**2/3
    print("n  model increment  integrated first variations  absolute error")
    for n in [12,48,192,768]:
        m=n+n//2
        d=16*n
        i=np.arange(0,m-n,2)
        main=np.log(m/n)/3.
        slope=-2*const/V**2*(1./(n+i)).sum()
        corr=2*const/V**2*(1./(d-i)).sum()
        assert abs(main-slope)<1/n
        assert abs(main+np.log((d-m+n)/d)/3.-slope-corr)<1/n
        print(n,"%.9f %.9f %.8f"%(main,slope,abs(main-slope)))

if __name__=="__main__":
    multiplication()
    print("N A B C D response shifted-MI-increment derivative-error nY n^2Y^2")
    for u in [(10,2,3,2),(12,2,2,2),(12,3,2,3)]:
        intervals(*u)
    model()
    print("PASS")
