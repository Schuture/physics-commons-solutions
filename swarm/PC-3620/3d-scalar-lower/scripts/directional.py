"""Small tests for DIRECTIONAL.md. All real and complex matrix runs numerical."""
from recursive import *
from math import acos
from scipy.linalg import block_diag
from numpy.linalg import norm
rng=np.random.default_rng(361370)
def cut(x):
    return (.5+.5*np.cos(pi*np.clip(x,0,1)))

def geo():
    count=0
    # A pair with distance near two. Use precise powers for the small h
    # in this test, multiplying h by an order-one random number.
    for h in np.geomspace(1.e-10,2,40):
        r=sqrt(h)
        a=r*1.e-10
        for _ in range(300):
            length=2+rng.choice([-1.,1.])*h*rng.uniform(.5,1.)
            if length<=1/16:continue
            axis=rng.normal(size=3)
            axis/=norm(axis)
            q=axis*length
            v=rng.normal(size=3)
            v-=axis*np.dot(v,axis)
            v/=norm(v)
            eps=rng.uniform(-1.,1.,2)*.03*h
            z=(eps[0]-eps[1])/(2*length)
            rho2=1.+eps[0]-(z+length/2)**2
            if rho2<=0:continue
            p1=(z+length/2)*axis+sqrt(rho2)*v
            p2=p1-q
            e1=p1+a*rng.uniform(-1.,1.,3)
            e2=p2+a*rng.uniform(-1.,1.,3)
            axis0=(e1-e2)/norm(e1-e2)
            ctr=.5*(e1+e2)
            rho=norm(ctr-(ctr@axis0)*axis0)
            assert rho>.1*r and norm(ctr)<5*r
            assert rho>1000*a/norm(e1-e2)
            assert max(norm(p1-axis),norm(p2+axis))<4*r
            count+=1
    print('inner transversality and block support pairs',count)
    # Direct model of the off-shell estimate including h equal to delta
    for _ in range(8000):
        h=rng.uniform(.0001,2.)
        e=max(h/100.,rng.uniform(.0001,1.))
        ql=2+h*rng.uniform(-1,1)
        z=rng.uniform(-1,1)*e
        y=rng.normal(size=2)*sqrt(e+h)
        p1=np.r_[z+.5*ql,y]
        p2=np.r_[z-.5*ql,y]
        if max(abs(p1@p1-1),abs(p2@p2-1))<4*e:
            assert norm(.5*(p1+p2))<12*sqrt(e)
            assert norm(p1-[1.,0.,0.])<50*sqrt(e)
    print('outer support passed')

def shifts(n,d,r):
    p=rng.uniform(-.004,.004,(n,3))
    p[:,0]=np.sqrt(1.+d*rng.uniform(-.8,.8,n)-np.sum(p[:,1:]**2,axis=1))
    E=herm(n)*d
    D=np.diag(np.sum(p*p,axis=1)-1.)+E
    C,pf,Df,Z=split(p,D,r)
    y=np.linspace(-.008,.008,12)
    widths=np.array([d/4,d,3*d])
    err=np.zeros((3,3))
    volume=(y[1]-y[0])**2*.0004
    dist=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)
    outer=0.
    for dy,dz in product(y,repeat=2):
        for x in np.arange(-.005,.0051,.0004):
            k=np.array([x,dy,dz])
            lam,U=np.linalg.eigh(D+np.diag(2*p@k+k@k))
            mu,V=np.linalg.eigh(Df+np.diag(2*pf@k+k@k))
            T=V.conj().T@C@U
            for i,w in enumerate(widths):
                X=V@(T*(w/(mu[:,None]+1j*w)-w/(lam+1j*w)))
                for j,b in enumerate([r,1.5*r,3*r]):
                    good=norm(pf+k-[1.,0.,0.],axis=1)<=b
                    err[i,j]+=hs(X[good])**2*volume*r/(b*n*d*d)
                    assert hs(X[good])**2<=2*tr(X[good])+1.e-10
                if norm(k)<3*r:
                    outer+=volume*hs((U.conj().T@(E*dist)@U)*np.outer(abs(lam)<w,abs(lam)<w))**2/(w*w*r*n*d*d)
    print('localized resolvent ratios, weighted two-window ratio',n,
          np.round(err.max(axis=1),6),outer)
    assert err.max()<10 and outer<10

def masks(n,h,d):
    r=sqrt(h)
    # Strip model for the two summands. The mask is constant on pairs
    # of fine blocks. The individual nondegenerate and remainder terms
    # can depend on k even though their sum is fixed.
    a=.05*r
    pos=[]
    for sg in [1.,-1.]:
        u=rng.uniform(-.15*a,.15*a,(n,3))
        pos.append(u+np.r_[sg*(1-.32*h),0.,0.])
    p,q=pos
    D0=d*herm(n)
    E0=d*herm(n)
    Ff=[]
    for pp,M in zip(pos,[D0,E0]):
        C,ppf,A,Z=split(pp,M,a)
        weights=grid(pp,a)
        indices=np.hstack([np.repeat(j,np.count_nonzero(row)) for j,row in enumerate(weights)])
        reps=np.vstack([pp[np.flatnonzero(row)[0]] for row in weights])
        Ff.append((C,ppf,A,reps[indices]))
    C,pf,Df,c=Ff[0]
    B,qf,Ef,b=Ff[1]
    W=herm(n)*d
    Wf=C@W@B.T
    ax=c[:,None]-b
    ax/=norm(ax,axis=2)[:,:,None]
    def parts(k):
        m=.5*(c[:,None]+b)+k
        rho=norm(m-ax*(ax*m).sum(axis=2)[:,:,None],axis=2)
        inner=cut((norm(m,axis=2)/r-5.)/5.)*(1-cut((rho/r-.05)/.05))
        U=inner*Wf
        return U,W-C.T@U@B
    res=0.
    largest=0.
    for l in range(100):
        k=np.array([rng.uniform(-.25,.25)*h,r*rng.uniform(-1.,1.),0.])
        D=D0+np.diag(norm(p+k,axis=1)**2-1)
        E=E0+np.diag(norm(q+k,axis=1)**2-1)
        U,Y=parts(k)
        assert hs(C.T@U@B+Y-W)<1.e-10
        diff=np.array([0.,r*1.e-6,0.])
        up,yp=parts(k+diff)
        assert hs(up-U)<=100*1.e-6*hs(Wf)
        assert hs(yp-Y)<=100*1.e-6*hs(W)
        d1=np.diag(D-D0).real
        d2=np.diag(E-E0).real
        e=np.maximum(abs(d1[:,None]),abs(d2))
        assert max(abs(Y[e<h/100]),default=0.)<1.e-12
        # One shell identity, sum over all angular pieces
        mats=[]
        for e0 in h*2.**np.arange(-9,7):
            mats.append(Y*(cut(3-2*e/e0)-cut(3-e/e0)))
        assert hs(sum(mats)-Y)<1.e-9
        for z in (d/3,d,2*d,3*d):
            A=P(D,z);J=P(E,z)
            for i,M in enumerate(mats):
                if hs(M)<1.e-13:continue
                e0=h*2.**(i-9)
                row=abs(d1)>=e0/2
                mat=M*row[:,None]
                T=(A@D-A@D0)[:,row]
                S=(mat@J)[row]/d1[row,None]
                res=max(res,hs(A@mat@J-T@S))
                assert tr(A@mat@J)<=hs(T)*hs(S)+1.e-11
                assert tr(A@mat@J)<=hs(T)*2/e0*hs(mat@J)+1.e-11
                assert hs(T)<=(z+d)*sqrt(n)+1.e-11
                col=~row
                mat=M*col[:,None]
                assert max(abs(mat[:,abs(d2)<e0/2]).ravel(),default=0.)<1.e-12
                largest=max(largest,tr(A@mat@J)/max(1.e-14,hs(A@mat)*hs(J)))
    print('moving pair, shell expansion, factorization',n,res,largest)
    assert largest<=1.+1.e-9 and res<1.e-11 and res>0.

def powers():
    for _ in range(20000):
        d=10**rng.uniform(-80,-20)
        R=10**rng.uniform(log(d,10),1.)
        r=10**rng.uniform(log(d,10),min(0.,log(R,10)))
        q=10**rng.uniform(log(d,10),-1.)
        w=10**rng.uniform(2*log(d,10),0.)
        h=max(R,q)
        assert max(1.,w/h)*min(1.,R/w)<=1.+1.e-9
        assert sqrt(h*R)*min(1.,q/r)/q<=R/r*(1.+1.e-9)
        assert min(1.,q/r)**2*R/q<=(1.+1.e-9)*R/r
    for _ in range(5000):
        mu=rng.uniform(0,1.,1000)
        mu=mu/mu.sum()
        a=rng.integers(1,1001)
        part=np.bincount(rng.integers(0,a,len(mu)),mu,minlength=a)
        assert sum(np.sqrt(part))<=min(sqrt(a),sum(np.sqrt(mu)))+1.e-10
    print('length and angular aggregation estimates passed')
if __name__=='__main__':
    geo()
    for n in [3,7]:shifts(n,.001,.0023)
    for n in [3,6]:masks(n,.003,.0027)
    powers()

def axial():
    # Test the axis case separately, including collinear momenta.
    res=0.
    for R in [.01,.02,.2,.5]:
        for l in [.001,.01,.018]:
            for v in [.0002,.001,.004]:
                for s in [-1.,1.]:
                    x=s*np.linspace(.501,1.3001,12000)
                    total=0.
                    for rho in np.linspace(0.,min(2*R,.299),18):
                        a=x*x+rho*rho-1
                        b=(x+l)**2+rho*rho-1
                        assert min(abs(a-b))>.9*l
                        G=v*v/(v*v+a*a)
                        H=v*v/(v*v+b*b)
                        assert np.max(G*H/(G+H))<6*min(1.,(v/l)**2)
                        assert abs(np.trapezoid(G,x))<10*v
                        total=max(total,abs(np.trapezoid(G*H,x)))
                    res=max(res,4*pi*R**2*total*l/(R*v*v))
    assert res<2000
    print('same cube radial test max normalized bound',res)
if __name__=='__main__':axial()

def sum_and_windows():
    rng=np.random.default_rng(213675)
    # The main term uses the same mask and test maps for all angular groups.
    for n in [4,6]:
        p=rng.uniform(-.001,.001,(n,3))+[1,0,0]
        q=rng.uniform(-.001,.001,(n,3))-[1,0,0]
        F=[]
        z=.0023
        for v in [p,q]:
            D=np.diag(norm(v,axis=1)**2-1)+.002*herm(n)
            C,pf,Df,Z=split(v,D,.0017)
            T=F12(Df,z)@F12(Df,z)@C@(np.eye(n)+D@D/z**2)@P(D,z)
            F.append((T,C,pf))
        T,C,pf=F[0];U,B,qf=F[1]
        W=herm(n)*.002
        lab=rng.integers(0,7,W.shape)
        mask=rng.random((len(pf),len(qf)))
        def main(A):
            Y=C@A@B.T
            return T.conj().T@(Y*mask)@U
        def weight(A):
            return np.sum(abs(A)**2/norm(p[:,None,:]-q[None,:,:],axis=2))
        pieces=[W*(lab==i) for i in range(7)]
        err=hs(main(W)-sum(map(main,pieces)))
        assert err<1.e-11
        assert abs(weight(W)-sum(map(weight,pieces)))<1.e-12
        print('common angular mask',n,'norm',hs(main(W)),'error',err)
    # Total bounds in (Y3)-(Y11).
    assert 2*1.e5*(4+144)*8*3000<1.e15
    assert 1.e15*64<1.e18
    assert 4*1.e5*1.e6*1.e21<1.e38
    assert 72*1.e5*37*2<1.e11
    assert sqrt(1.e11*1.e38)*8<1.e32
    assert sqrt(8*50*1.e10*200)*2*1.e32<1.e43
    assert 1.e44*3*(4*4**3)**2<1.e51
    assert 3*4*4**3*1.e43<1.e48
    assert 1.e32*3*sqrt(8*1.e122*20*1.e10*1.e46)<1.e130
    assert 2*sqrt(1.e5*1.e26*1.e46)*200<1.e45
    assert 1.e90*(2*4**2*8)**2<1.e96
    assert 2*4**2*9*1.e135<1.e139
    print('large coefficient margins passed')
if __name__=='__main__':sum_and_windows()
