"""Deterministic rotation and simultaneous spectral flow diagnostics."""
import numpy as np
from math import log,pi,sqrt,exp
from scipy.linalg import block_diag,eigvalsh,eigh,solve
from raw_flow import data
rng=np.random.default_rng(510795)
def angles(n,B):
    h,z,v,e,G,G0,U,a=data(n)
    groups=np.arange(2*n)*B//(2*n)
    bins=[np.flatnonzero(groups==a) for a in range(B)]
    dist=lambda a:min(a%B,(-a)%B)
    table=np.zeros((B,B))
    for i,p in enumerate(bins):
        assert np.linalg.norm(U[p])<=4/sqrt(B)
        for l,q in enumerate(bins):
            t=np.linalg.norm(G[np.ix_(p,q)],2)
            table[i,l]=t
            assert t<=10/(1+dist(l-i-B//2))
    assert max(table.sum(1))<=100*(1+log(B))
    print('Angular cells N',n,'B',B,'largest sum of reference block norms',round(table.sum(1).max(),6))
    # Compare the exact change of offset for every representative cell
    # and the associated shift for true rounded vertices.
    c=1e-6
    r=sqrt(1+.259*h*h)
    idx=np.arange(2*n)
    w=np.exp(2j*pi*groups/B)
    largest=0.
    for i in [-3,-1,1,4]:
        for l in [-4,-1,2,3]:
            if (i-l)%2==0:continue
            d=z+z[(idx+i+l)%(2*n)]-z[(idx+i)%(2*n)]-z[(idx+l)%(2*n)]
            shift=c*(d[:,0]+1j*d[:,1])
            ir=r*w*(1-np.exp(1j*h*i))*(1-np.exp(1j*h*l))/h**2
            largest=max(largest,max(abs(shift-ir)/(4*c+10*abs(i*l)/B)))
    assert largest<1
    print('  rounded motion versus cell approximation, peak ratio',round(largest,6))

def support():
    for B in [32,200,800,4096]:
        angle=np.exp(2j*pi*np.arange(B)/B)
        largest=0
        for j in range(200):
            radius=10**rng.uniform(-4,3)
            tol=rng.uniform(.1,40)*radius/B
            dist=(radius+tol*rng.uniform(-1,1))
            if tol>abs(dist)/3:continue
            center=radius*np.exp(2j*pi*rng.random())
            ind=(abs(center*angle-dist)<=tol)
            nb=ind.sum()
            largest=max(largest,nb)
            assert nb<=1+4*B*tol/abs(dist)
        print('Rotation multiplicity B',B,'max overlap',largest)
    # Rows supported where the rotated vector can hit a target. Test the
    # root square sum over the far target indices with arbitrary phases.
    B=104
    z=np.exp(2j*pi*np.arange(B)/B)
    I,J=np.meshgrid(np.arange(-41,42),np.arange(-41,42))
    y=((I+1j*J)/40).ravel()
    mask=(abs(y[None,:]-z[:,None])<=.1)&(abs(y[None,:])>=.5)
    v=mask*np.exp(1j*rng.uniform(.1,.2,mask.shape))
    U=np.max(mask.sum(0))
    norm=np.linalg.norm(v.sum(0))
    bd=sqrt(U)*np.linalg.norm(v)
    assert norm<=bd
    print('Overlap Cauchy, ratio %.6g'%(norm/bd))
    for t in [9,17,60,200,420]:
        i,l=np.meshgrid(np.r_[np.arange(-t,0),np.arange(1,t+1)],np.r_[np.arange(-t,0),np.arange(1,t+1)])
        ok=(abs(i-l)%2==1)
        ii,ll=i[ok],l[ok]
        den=abs(ii-ll)*np.sqrt(abs(ii*ll))
        assert sum(1/den)<20*(1+log(2*t))**2
        D=.518+2*ii*ll
        for x in [0.,1.,-.3,-6.,20.]:
            J=(1+abs(x))*(1+abs(D-x))
            assert min(J/abs(ii*ll))>=.5
    print('Summed nonshared step bounds passed.')

def flow(n):
    h,z,v,e,G,G0,U,a=data(n)
    b=2*n
    c=1.e-6
    ctr=[(0,0),(1,0),(-1,0),(0,1),(0,-1)]
    K=len(ctr)
    pair=[(0,1,2),(1,-1,2),(2,-2,-1),(3,-2,1)]
    for j,i,l in pair:
        ctr.append(tuple(z[j]+z[(j+i+l)%b]-z[(j+i)%b]-z[(j+l)%b]))
    def matrices(y):
        x=(v[None,:]+h*h*(y+c*(np.array(ctr)@np.array([1,1j]))[:,None])).ravel()
        d=(abs(x)**2-1)/h**2
        W=(1+abs(d))**-.5
        A=np.diag(d)+block_diag(*([G]*len(ctr)))
        for t,(j,i,l) in enumerate(pair):
            k=(j+n+i+l)%b+(K+t)*b
            s=G0[(j+i)%b,(j+l+n)%b]*(x[j]*x[k].conjugate()).real/abs(x[j]*x[k])
            A[j,k]+=s
            A[k,j]+=s.conjugate()
        F=W[:,None]*block_diag(*([U]*len(ctr)))
        Fc=F[:,:4*K]
        D=np.tile(a,K)
        A*=np.outer(W,W)
        L=A+(Fc*D)@Fc.conj().T
        return A,L,Fc,F[:,4*K:],D

    values=np.linspace(0,.4,41)
    curves=[]
    for y in values:
        A,L,F,F1,D=matrices(y)
        assert np.sum(eigvalsh(A)<0)==len(ctr)*(n-1)
        curves.append(eigvalsh(L))
    curves=np.stack(curves)
    m0=sum(curves[0]<0)
    m1=sum(curves[-1]<0)
    assert m1-m0==2*K
    # Select a common time using crossing branches and a Lipschitz bound.
    marked=curves[:,m0:m1]
    bound=np.max(abs(np.diff(curves,axis=0)))
    assert np.min(abs(marked),axis=0).max()<=bound
    num=(abs(marked)<=bound).sum(1)
    it=np.argmax(num)
    assert num[it]*len(values)>=2*K
    A,L,F,F1,D=matrices(values[it])
    ev,T=eigh(L)
    keep=abs(ev)<=bound
    T=T[:,keep]
    Z=solve(A,F,assume_a='her')
    leak=F1.conj().T@Z
    X=leak@(D[:,None]*(F.conj().T@T))
    col=np.argmin(np.linalg.norm(X,axis=0))
    a0=np.linalg.norm(leak,'fro')*.3/sqrt(T.shape[1])
    assert np.linalg.norm(X[:,col])<=a0+1.e-12
    v=T[:,col]
    err=np.linalg.norm(L@v)
    g=min(abs(eigvalsh(A)))
    assert np.linalg.norm(F.conj().T@v)*.3+err>=g
    assert np.linalg.norm(F1.conj().T@v)<=a0+err/g
    print('N',n,'offsets updated',K,'change',m1-m0,'simultaneously marked',num[it],
          'small-column bound',round(a0,6))

def rates():
    # Threshold arithmetic performed on logarithms, no construction of N.
    for e in range(80,300,5):
        u=10.**e
        z=log(u)
        # B=2*ceil(exp(U/2)/2). h=pi/N. Compare scales to exp(-U/4).
        assert log(100)+2*log(1.e6*2)+u/50-u/2<-.4*u
        assert log(20)+z+log(100)+2*(u/80)-u/2<-.4*u
        assert log(2.e6)+u/100<=u/80
        assert log(4)+u/100-u<-u*.9
        assert log(1000)+log(1.e12)+u/100<=u/20
        assert log(1.e6)+2*z<4*z
        m=u/(1.e4*z)
        assert log(2)*(m+1)+(2*m+1)*4*z<.001*u
        # Upper bounds for the flat polynomial error, boundary proportion,
        # flow dimension, small residual and the final unweighting.
        assert (3.e-5/2.e9)**2*m-log(1/3.e-5)>=1.e-35*u/z
        assert .05*u-log(1.e14)>1.e-35*u/z
        assert 1.e-35*u/z>10*(1.e-40*u/z)+log(1.e50)
        assert 1.e-40*u/z>log(1.e100)+1.e-41*u/z
        assert u/1600>1.e-40*u/z+log(1.e50)
    for n in [200,1000,2000]:
        # count boundary layer using geometric grid squares
        a=np.arange(-n,n+1)
        L=np.sqrt(np.maximum(0,n*n-a*a))
        tot=np.sum(1+2*np.floor(L))
        for t in [.01,.12,.22]:
            inner=n*(1-t)
            k=a[abs(a)<inner]
            ninside=np.sum(2*np.ceil(np.sqrt(inner*inner-k*k))-1)
            assert 1-ninside/tot<=10*(t+1/n)
    print('Mesh boundary, logarithmic rates, and unweighting bounds passed.')

if __name__=='__main__':
    for n,B in [(65,14),(201,40),(605,120)]:
        angles(n,B)
    support()
    for n in (9,13,17):flow(n)
    rates()

