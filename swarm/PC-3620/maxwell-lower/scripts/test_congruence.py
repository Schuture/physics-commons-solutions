"""Small tests of the general near-identity comparison in OBSTRUCTION.md.
The congruences are arbitrary in the first experiment. The second tests
the transverse submatrices on lines. The last two test the return at
different resolutions and the constants.
"""
from itertools import product
import numpy as np
from numpy.linalg import norm
from scipy.linalg import block_diag
rng=np.random.default_rng(287)
def op(A):return norm(A,2)
def rnd(n):
    B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return B/op(B)
def adj(A):return A.conj().T
def herm(n):
    A=rnd(n)
    return .5*(A+adj(A))
def cutoff(t):return np.maximum(0,np.minimum(1.,2-np.abs(t)))
def congruence(r):
    n=41
    d=np.geomspace(r/3,2,n//2-1)
    t=np.r_[-d[::-1],-.4*r*r,0.,.4*r*r,d]
    T=np.diag(t)
    J=np.diag(np.divide(1-cutoff(t/r),t,out=0*t,where=abs(t)>r))
    P=np.where(abs(t)<=r*r)[0]
    I=np.eye(n)
    W=np.diag(abs(t)+r)
    f=r*W@herm(n)@W/12.
    N=r*rnd(n)
    B=I+N
    Z1=r*r*herm(n)
    Z2=r*r*herm(n)
    S1=T+f+Z1
    S2=adj(B)@S1@B
    g=S2-T-Z2
    L=g-f-T@N-adj(N)@T
    c=op(np.diag(1/(abs(t)+r))@(g-f)[:,abs(t)<=r])/r
    error=op(L)/r**2
    paired=(g-f+Z2-Z1-g@J@g+f@J@f)[np.ix_(P,P)]
    e=op(paired)/r**3
    print("arbitrary change r",r,"weighted/linear/quadratic comparison",c,error,e)
    assert max(c,error,e)<100
    assert op(J@g[:,P])<100*r and op((I-J@T)@f[:,P])<100*r**2
def line():
    # Fixed two perpendicular components. Generate the full transverse
    # subblocks, then check the weighted inversion for the scalar and curl parts.
    rng1=np.random.default_rng(972)
    for m in [.41,.62,.78]:
        k=np.linspace(-m/2-.045,m/2+.045,77)
        p=np.array(np.meshgrid(k,[np.sqrt(1-m*m/4)],[0])).reshape(3,-1).T
        absP=norm(p,axis=1)
        c=p[:,1]/absP
        d=p[:,0]/absP
        u=np.stack((c,-d,np.zeros(len(c))),axis=-1)
        e=np.array([0,0,1.])
        a=rng1.normal(size=len(p))+1j*rng1.normal(size=len(p))
        b=rng1.normal(size=len(p))+1j*rng1.normal(size=len(p))
        h=np.arange(len(p))
        dif=h[:,None]-h[None,:]
        C=np.fft.fft(a.real)[dif]/len(h)
        W=np.fft.fft(b.real)[dif]/len(h)
        R=np.diag([-1.,1.,1.])
        U=1j*(k[:,None]-k[None,:])*W
        # Full transverse blocks computed directly.
        f=np.array([np.eye(3)*m1-R*m2 for m1,m2 in zip(C.flat,U.flat)]).reshape(len(k),len(k),3,3)
        TE=np.einsum("i,abij,j->ab",e,f,e)
        TM=np.einsum("ai,abij,bj->ab",u,f,u)
        # Exact curl test on one line
        def X(v):
            x,y,z=v
            return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
        curl=np.array([1j*X(z) for z in p])
        L1=W[:,:,None,None]*((X([1.,0.,0.])@curl)[None,:,:,:]-(curl@X([1.,0.,0.]))[:,None,:,:])
        assert norm(np.einsum("i,abij,j->ab",e,L1,e)-U)<1e-12
        assert norm(np.einsum("ai,abij,bj->ab",u,L1,u)
            -U*(np.outer(d,d)-np.outer(c,c)))<1e-12
        exact=(TM-np.outer(d,d)*TE)/np.outer(c,c)/2-TE/2
        q=np.where(abs(absP**2-1)<.01)[0]
        wt=1/(.01+abs(absP**2-1))
        def val(M):return op(wt[:,None]*M[:,q])
        ratio=val(U)/max(val(TE),val(TM))
        print("line g",m,"inversion error",norm(U-exact),"weighted ratio",ratio)
        assert norm(U-exact)<1e-12 and ratio<10.

def inverse(p,s):
    t=p@p-1
    I=np.eye(3)
    if abs(t)>2*s:return (I-np.outer(p,p))/t
    D=np.outer(p,p)/(p@p)
    f=(1-cutoff(t/s))/t if abs(t)>s else 0.
    return -D+f*(I-D)
def weight(p):
    v=np.linalg.norm(p)
    u=p/v if v>0 else p
    W=np.outer(u,u)
    return W+np.sqrt(1+v*v)*(np.eye(3)-W)
def orders():
    for s in (.01,.004,.0004):
        bnd=local=glob=0.
        for v in np.r_[np.geomspace(.00001,100,80),np.sqrt(1+s*np.linspace(-5.01,5.01,301))]:
            a,b=rng.normal(size=(2,3))
            p=v*a/norm(a)
            u=b/norm(b)
            h=1.e-8*max(v,1.) if v<1e5 else .01
            D=(inverse(p+h*u,s)-inverse(p-h*u,s))/(2*h)
            P=np.eye(3)-np.outer(p,p)/(p@p)
            W=weight(p)
            glob=max(glob,s*s*op(W@D@W))
            R=(inverse(p+h*u,2*s)-inverse(p-h*u,2*s))/(2*h)-D
            local=max(local,op(P@R@P)*s**2)
            bnd=max(bnd,op((np.eye(3)-P)@R)*s)
            if abs(p@p-1)>4*s+1.e-6:
                assert op(R)<1e-6
        print("s",s,"global derivative times s^2",glob,"localized",local,"cross times s",bnd)
        assert max(glob,local,bnd)<100
def sample():
    # Smooth selection with arbitrary parameters in each bin.
    g=np.linspace(.4,.8,500)
    t=np.arange(6)
    P=rng.normal(size=(len(g),len(t)))+1j*rng.normal(size=(len(g),len(t)))
    P=(np.arange(len(g))%3+1)[:,None]*P
    z=rng.uniform(.4,.8,len(g))
    x=np.linspace(.4,.8,1001)
    f=np.exp(2j*np.pi*x[:,None]*t)@P.T
    d=np.sum(P*np.exp(2j*np.pi*z[:,None]*t),axis=1)
    val=norm(f[0])+sum(norm(np.diff(f,axis=0),axis=1))
    print("selection actual/bound",norm(d)/val)
    assert norm(d)<val
def costs():
    assert 5*4*2*4+3<200
    assert 1+2*20+3+5<1000
    assert (2001*3)/(.4**2*2)<2.e4
    assert 2.e4*2*3+2000<1.e6
    assert 4*1e7*1e3+4*1.e7<1.e12
    assert (8e6)**2*2<1.e15
    assert 100*(8.e6)**2+1.e4*8.e6<1.e17
    assert 7e17*2/(1-np.sqrt(.5))<1.e19
    assert (4/.4)*2*1e20<1e23
    r=1.e-150
    d=4*r
    assert 1.e5*1.e-12+1.e51*np.sqrt(d)<.5
    print("comparison constants checked")
if __name__=="__main__":
    for r in [.01,.003,.001]:congruence(r)
    line()
    orders()
    sample()
    costs()

