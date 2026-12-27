"""Finite tests for spectral flow, the small angular deformation, and the
boundary comparison. No test is used for extrapolation."""
import numpy as np
import scipy.linalg as la
import math
from angular_test import circ
pi=math.pi
rng=np.random.default_rng(2817365)
ratios={}
def chk(k,x,y,tol=5.e-11):
    if x>y*(1+3.e-9)+tol:raise AssertionError((k,x,y))
    if y>0:ratios[k]=max(ratios.get(k,0),x/y)
def deform(x,h):
    d=h**.1
    z=np.abs(np.asarray(x)%pi-pi/2)
    v=np.minimum(1,np.maximum(0,2*z/d-1))
    return x+.5*h*(1-3*v**2+2*v**3)
def angles(N,n):
    h=pi/N
    t=h*np.arange(2*N)
    phi=deform(t,h)
    v=np.sqrt(1+.259*h*h)*np.exp(1j*phi)
    z=np.rint(np.stack((v[:N].real,v[:N].imag),axis=1)/(h*h*1.e-9)).astype(np.int64)
    z=np.vstack([z,-z])
    va=h*h*1.e-9*(z[:,0]+1j*z[:,1])
    K=N//2
    a=np.arange(n)
    q=va[a]+va[a+K]
    assert (n+.5)*h<h**.1/2
    chk('adjacent angles',max(abs(np.diff(phi)/h-1)),2*h**.9)
    chk('second difference',max(abs(np.diff(phi,2))),20*h**2.8)
    chk('right-angle length cause',max(abs(abs(q)**2-2)),2*h**2)
    chk('support location',max(abs(q-(1+1j))),4*n*h)
    for j in range(20):
        x=rng.uniform(0,.500001)
        theta=rng.uniform(-2*pi,2*pi)
        off=x*h*np.exp(1j*(deform(theta,h)+pi/2))
        D=.259+x*x+2*x*np.sqrt(1+.259*h**2)/h*np.sin(t-theta)
        dv=(abs(va+off)**2-1)/h**2
        chk('relative angular error',np.max(abs(D-dv)/(1+abs(D))),20*h**.9)
    return h,z,va
def m(y):
    v=np.asarray(y)-.15
    a=.45;t=.35;u=.23;p=t/(1+t)
    return np.maximum(0.,(v+(1+1/t)*a*a/u-u*(1-p/4))/(v*v-u*v+a*a/t+p*u*u/4))
def scalar():
    a=np.linspace(.009,.509,5001)
    b=np.geomspace(.509,1.e5,5001)
    chk('short cap',max(1/m(a)),.211)
    chk('long cap',.32,min(b-1/m(b)))
    y=np.r_[np.linspace(-5,5,20001),np.geomspace(5.001,1.e6,10001)]
    chk('m peak',max(m(y)),100.)
    chk('m derivative',max(abs(np.diff(m(y))/np.diff(y))),1000.)
    for nu in [1.e-3,1.e-10]:
        for v in [0,.0001,.23,.25,.251,.45,.7,1.,2.8,4.,5.,1000.]:
            D=.259+np.array([v,-v])
            d=D-1/(m(D)+nu)+1.e-6
            L=np.diag(d)+np.fliplr(.30*np.eye(2))
            vals=la.eigvalsh(L)
            assert vals[0]<-.04 and vals[1]>.32
            chk('det gap',.012,abs(la.det(L)))
            chk('inverse twist',la.norm(la.inv(L)-(np.diag(d[::-1])-np.fliplr(.3*np.eye(2)))/(d.prod()-.09)),1.e-11)
            chk('inverse upper comparison',max(la.eigvalsh(la.inv(L))),3.125)
    print('Scalar two-channel diagonal comparison passed.')
def packet(N,n):
    h,z,v=angles(N,n);M=2*N;K=N//2
    j=np.arange(M);e=np.exp(1j*j*h)
    t=.3*(-1.)**j*np.sign(e.real)
    t1=t.copy()
    t1[[K+1,K-1,1-K,-1-K]]-=.3
    G=circ(t);G1=circ(t1)
    A=np.arange(n);B=A+K
    support=np.r_[A,A+N,B,B+N]
    H=np.zeros_like(G)
    H[A,B+N]=.3;H[A+N,B]=.3;H=H+H.T
    w=np.zeros(M);w[A]=1;w[A+N]=-1;w[B]=-1;w[B+N]=1;w/=la.norm(w)
    chk('single-lag eigenvector',la.norm(H@w-.3*w),1.e-12)
    chk('cross-channel mass',la.norm((G1+H)@w),10/np.sqrt(n))
    chk('reflective product',la.norm(G@G-.09*np.eye(M),2),1.e-11)
    R=np.where(t>0)[0]
    F=np.exp(1j*h*np.outer(j,R))/math.sqrt(M)
    S=la.orth(np.column_stack([F,w]))
    eps=1.e-6
    central=G1+H+(.259-1/m(.259)+eps)*np.eye(M)
    lo=la.eigvalsh(S.conj().T@central@S,subset_by_index=[0,0])[0]
    assert S.shape[1]==N+2 and lo>0
    Lhalf=round(math.sqrt(N))
    tails=0
    for i in support:
        dist=np.abs(((j-i)%M)-N)
        tails=max(tails,la.norm(G[dist>Lhalf,i]))
    chk('packet tail',tails,2/np.sqrt(Lhalf))
    print('N',N,'n',n,'trial minimum %.6f'%lo,'tail %.6g'%tails)
    # Check the compressed inverse, both upper bounds and its approximate construction.
    hits=0;worst=0.
    for sc in [0,.09,.15,.3,.9,1.,2.4]:
        th=rng.uniform(-pi,pi)
        D=.259+(sc*h)**2+2*sc*np.sqrt(1+.259*h*h)*np.cos(j*h-th)
        cap=1/(m(D)+.01)
        L=G1+np.diag(D-cap+eps)
        T=la.inv(L)[np.ix_(support,support)]
        Lvals=la.eigvalsh(L)
        Tvals=la.eigvalsh(T)
        assert np.sum(Lvals>0)==N+1
        assert np.sum(la.eigvalsh(L+H)>0)>=N+1
        hits+=int(max(Tvals)>=3.2);worst=max(worst,max(Tvals))
        T0=np.zeros((M,len(support)),complex)
        Dp=D-cap+eps
        bounds=[]
        for r,k in enumerate([0,N,K,K+N]):
            Y=.259+2*sc*np.sqrt(1+.259*h*h)*np.cos(k*h-th)
            d=np.array([Y,.518-Y]);a=d-1/(m(d)+.01)+eps
            comp=np.arange(n*r,n*(r+1));modes=support[comp]
            T0[:,comp]=(-G[:,modes]+a[1]*np.eye(M)[:,modes])/(a.prod()-.09)
            away=abs(((j-k)%M)-N)>Lhalf+n
            sdir=max(abs(Dp[modes]-a[0]))
            sopp=max(abs(Dp[~away]-a[1]))
            stail=max(abs(Dp-a[1]))
            tail=la.norm(G[away,:][:,modes],2)
            chk('opposite tail',tail,2*np.sqrt(n/Lhalf))
            bound=(abs(a[1])*sdir+.3*sopp+stail*tail)/abs(a.prod()-.09)+20*np.sqrt(2*n/N)
            defect=L@T0[:,comp]-np.eye(M)[:,modes]
            chk('local inverse residual',la.norm(defect,2),bound)
            bounds.append(bound)
        chk('parametrix decoupling',la.norm(T-T0[support],2),la.norm((L@T0-np.eye(M)[:,support]),2)/min(abs(Lvals)))
        chk('compressed inverse with error',max(Tvals),3.125+1.e4*n/N+la.norm(bounds)/min(abs(Lvals)))
    print(' Uncorrected by finite spacing, worst upper inverse %.6g; above 3.2 in %d tests out of 7'%(worst,hits))
    return G1,H,z,v

def small_flow(N,n):
    # Matrix with nonshared entries on actual nearby offsets.
    G,H,z,v=packet(N,n)
    T=N*2;h=pi/N
    eta=rng.choice([1,-1,1j,-1j],N);eta=np.r_[eta,eta.conj()]
    def dest(j,i,l):
        return z[j]+z[(j+i+l)%T]-z[(j+i)%T]-z[(j+l)%T]
    labels=[(0,0)]+[tuple(dest(*args)) for args in [(0,1,2),(N//2,2,-1)]]
    off=1.e-9*(np.array(labels)@np.array([1,1j]))
    ref=la.block_diag(*([G]*len(off)))
    Hfull=la.block_diag(*([H]*len(off)))
    B=np.zeros_like(ref)
    for p,lab in enumerate(labels):
        for j in range(T):
            for i in range(-4,5):
                for l in range(i+1,5):
                    if not i*l or (i-l)%2==0:continue
                    b0=tuple(lab+dest(j,i,l))
                    if b0 not in labels:continue
                    q=labels.index(b0)
                    k=(j+i+l+N)%T
                    val=G[(j+i)%T,(j+l+N)%T]*eta[j].conj()*eta[(j+i)%T]*eta[(j+l)%T]*eta[k]
                    B[p*T+j,q*T+k]+=val
    assert np.max(abs(B))>.1
    chk('extra-edge reversal',la.norm(B-B.conj().T),1.e-12)
    assert max(la.norm(H@H-.09*np.diag(np.diag(H@H)/.09)),0)<1.e-9
    p=(v[None,:]+h*h*off[:,None]).ravel()
    d=(abs(p)**2-1)/h**2;W=(1+abs(d))**(-.5)
    for omega in [-1.e-6,1.e-6]:
        A=(ref+B+np.diag(d-omega))*np.outer(W,W)
        H1=Hfull*np.outer(W,W)
        start=int(np.sum(la.eigvalsh(A)<0))
        final=int(np.sum(la.eigvalsh(A+H1)<0))
        assert start==len(labels)*(N-1)
        assert final<=start-1
        # Rank factorization of the update for bisection.
        L,U=la.eigh(H1);J=np.where(abs(L)>.001)[0];U=U[:,J];L=L[J]
        K=U.conj().T@la.solve(A,U,assume_a='her')
        lo=0.;hi=1.
        for i in range(36):
            mid=.5*(lo+hi)
            ne=start+(la.eigvalsh(np.diag(1/L)+mid*K)>0).sum()-(L>0).sum()
            if ne==start:lo=mid
            else:hi=mid
        ev=la.eigvalsh(A+mid*H1)
        assert min(abs(ev))<1.e-7
        print('N',N,'omega',omega,'change',final-start,'first t %.9g residual %.6g'%(mid,min(abs(ev))))


def boundary():
    # An indefinite background chain with one channel crossing, joined at a far boundary.
    for N in [31,61,101]:
        diag=np.tile([1,-1],N)
        b=np.array([rng.uniform(-.18,.18) for i in range(2*N-1)])
        W=np.diag(diag)+np.diag(b,1)+np.diag(b,-1)
        C=np.zeros_like(W);C[N,N-1]=C[N-1,N]=W[N,N-1];W-=C
        q=np.zeros_like(W);q[1,1]=1.
        shift=np.linspace(0.,1.,2*N)
        f=np.clip(12*(shift-1./3),0,1)
        def op(A):return la.norm(A,2)
        def bottom(A):return min(abs(la.eigvalsh(A)))
        neg0=0;neg1=0
        for u in np.linspace(0,1,17):
            A=W+u*C;P=A+q
            I,Z=la.eigh(P)
            assert np.sum(I<-.1)==N-1
            g=bottom(A)
            comm=op((f[:,None]-f[None,:])*A)
            assert g>.6
            for j in np.where(abs(I)<.1)[0]:
                v=Z[:,j]
                chk('spectral localization',la.norm(v*f),comm/(g-abs(I[j])))
                chk('boundary velocity',abs(v@C@v),la.norm(v*f)*op(C))
                if j==N-1:neg1=neg1+1
            neg0+=int(np.sum(la.eigvalsh(A)<0)==N)
        assert neg0==17 and neg1>0
    print('Finite homotopy and localization test passed.')
def localization():
    # Travelling free input with the slow factor and cutoff used in the proof.
    for K in [16,36,81]:
        n=math.sqrt(K)
        L=2*pi*math.sqrt(K)
        x=np.linspace(-L,L,40001)
        v=x/L
        cut=np.cos(pi*v/2)**2
        der=-pi/(2*L)*np.sin(pi*v)
        sec=-pi*pi/(2*L*L)*np.cos(pi*v)
        chk('commutator residual',la.norm(2j*der+sec)/la.norm(cut),10/L)
        for t in [0,.2,.5,1]:
            angle=np.arccos(2*t-1)
            amp=.5*(1+np.cos(angle+x/K))
            chk('modulation variation',max(abs(amp-t)),4/n)
    print('Slow modulation and cutoff commutator passed.')
def scales():
    for L in [1.e8,1.e9,1.e100]:
        assert math.log(1.e90)+12*math.log(L)<.0002*L
        assert math.log(1.e8)+.025*L<.03*L
        assert math.log(1.e40)+.13*L-.18*L<-.04*L
        assert math.log(1.e40)+.26*L+.36*L+.01*L<.75*L
        assert math.log(1.e55)+50*math.log(L)<.002*L
        assert math.log(1.e120)<.001*L
    print('Asymptotic scales passed.')
if __name__=='__main__':
    scalar()
    for N,n in [(89,6),(129,8)]:small_flow(N,n)
    packet(385,12);packet(513,6)
    boundary();localization();scales()
    for k,v in sorted(ratios.items()):print('%-29s largest ratio %.8g'%(k,v))

