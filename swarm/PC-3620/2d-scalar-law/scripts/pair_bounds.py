"""Checks of the positive subspace near x=1/2, the diagonal costs,
the asymmetric scalar conversion and the constants. Numerical except for
the two small integer matrix-vector checks. Run from submission/."""
from math import sqrt, sin, cos, pi, log, exp
import numpy as np
from scipy.linalg import eigvalsh
from recheck import pair
from polygon_algebra import G_matrix, majorizer
rng=np.random.default_rng(320)
W=np.array([[1,1911,637,383,579],
            [1911,637,383,273,498],
            [637,383,273,213,443],
            [383,273,213,174,403],
            [579,498,443,403,3001]],dtype=np.int64)
costs=[[560,9100,14100,14100,10500],[1130,5300,9100,9100,9100]]
vectors=[[471922,111167,26642,16982,46440],[14176,6450,1553,1055,2219]]
def small():
    for C,v in zip(costs,vectors):
        r=(np.diag(C)-W)@v
        assert min(r)>0
        print('Integer residual',r,'least eigenvalue',eigvalsh((np.diag(C)-W)*1.e-4)[0])
    for i in range(4):
        l=2*i+7
        assert W[i,4]*1.e-4>.191*sqrt(1/l**2+.5/l)+.00001
        for j in range(4):
            if i+j:assert W[i,j]*1.e-4>.191/(2*(i+j)-1)+.000001
    assert 2*.30/pi>.19098 and .009+(.5-.4699)**2<.00991
    for n in (1,2,3,4):
        a=.00899+4*n*.4699-.30
        b=.00991+4*n*.50001+.30
        print('Sample envelopes at small splitting',n,a,b)
        assert a>=[1.55,3.1,3.1,6.6][n-1]+.002
        if n<=3: assert b<[3.1,6.6,6.6][n-1]-.002
    print('Earliest next level for any splitting',.00899+2*.4699)
def val(y):
    t=np.maximum(0,np.maximum(.00899-y,y-.00991))
    out=np.where((y>=-.292)&(y<=.30991),1/(np.hypot(t,.19098)-.04701),0.)
    for l,r,z in [(.30899,.91,.113),(.91,1.55,.53),(1.55,3.1,.91),(3.1,6.6,1.41),(6.6,np.inf,1.05)]:
        out=np.maximum(out,np.where((y>=l)&(y<=r),1/(np.maximum(l,y)-z),0.))
    return out
def pair_test():
    # Sample the bin maximum routines, including changes between branches.
    top=0.
    for base in [-292000,8990,9910,308990,309910,910000,1550000,3100000,6600000,2047000000]:
        for a in range(max(-292000,base-25000),base+5001,500):
            b=a+int(rng.integers(200,26000))
            p=float(pair(a,b))
            q=val(np.linspace(a,b,100)*1.e-6).max()
            top=max(top,q/p)
            assert q/p<1.+1.e-12
    print('Peak ratio on sampled bins',top)
    for u,t,eps in [(.22,.36,.017),(.1809,.36,.017),(.0409,.92,.003),(0,0,.017)]:
        y=np.r_[np.linspace(-6,6,10000),np.geomspace(6,1.e8,10000)]
        m=majorizer(y,u,t) if u else val(y)
        b=m*(eps+.00005+.00205*np.abs(y))
        assert max(b)<.16 and max(b[y>=64])<.0026
        assert max(m[y>=64]*y[y>=64])<1.1
        assert max(m[y>=2**17]*y[y>=2**17])<1.001
    print('Large-energy bounds passed')
def rays():
    # First test the geometric ordering and two-column tail bounds for finite h.
    # We only request the infinite-N comparison constants when the corrections
    # are small enough. Check positive dimensions on smaller dense matrices.
    h=pi/513
    print('Coarse example outside the range, T for N=513',
          .259+.4699**2-2*sqrt(1+.259*h*h)*.4699*sin(h/2)*cos(h)/h)
    for N in [1025,4097,65537]:
        h=pi/N
        R=sqrt(1+.259*h*h)
        S=0.
        for n in range(4):
            k=np.arange(4,(N-1)//4+1)
            diag=np.linalg.norm(.30/(N*np.cos((k-n)*h)))
            cross=np.linalg.norm(.30/(N*np.sin((2*(n+k)-1)*h/2)))
            assert cross<=W[n,4]*1.e-4
            S=max(S,float(diag+cross-W[n,4]*1.e-4))
            assert diag<=sqrt(N)*.6/N
        for x in [.4699,.48,.5,.50001]:
            for alpha in np.linspace(-h,h,21):
                n=np.arange((N-1)//4+1)
                d=np.array([.259+x*x+2*R*x/h*np.sin((2*n-.5)*h+s*alpha) for s in [-1,1]])
                T=d[:,0].mean(); t=np.abs(d[:,0]-T)[0]
                assert .00899<T<.00991 and (np.diff(d)>0).all() and d[:,1].min()>.91
                assert d[:,2:].min()>1.55
                if t<=.30:
                    assert d[:,1].min()>1.55 and d[:,1].max()<3.1
                    assert d[:,2:4].min()>3.1 and d[:,2:4].max()<6.6
                    assert d[:,4:].min()>6.6
        print('Geometry N',N,'conservative finite tail excess',S)
    for N in [17,33,65,129,257]:
        h=pi/N; R=sqrt(1+.259*h*h)
        G,_=G_matrix(N)
        low=np.inf; projected=np.inf
        for x in [.4699,.482,.499,.50001]:
            for z in np.linspace(-h,h,9):
                d=.259+x*x+2*R*x/h*np.cos(np.arange(2*N)*h-z)
                m=val(d)
                c=np.ones_like(d)*1e3
                c[m>0]=1/m[m>0]
                M=G+np.diag(d-c)
                w=eigvalsh(M)
                low=min(low,w[N-1])
                assert w[N-1]>0
                for par in range(2):
                    j=par+2*round(((z+pi/2)/h+.5-par)/2)
                    k=j+N-1
                    n=np.arange(1,(N-1)//4+1)
                    select=np.r_[j,k,j-2*n,k+2*n]%(2*N)
                    assert len(np.unique(select))==(N+3)//2
                    test=np.zeros((len(select),len(select)-1))
                    test[2:,1:]=np.eye(len(select)-2)
                    if abs(d[j]-d[k])<=.60:
                        test[:2,0]=np.linalg.eigh(G[np.ix_([j,k],[j,k])]+np.diag(d[[j,k]]))[1][:,-1]
                    else:
                        test[int(d[k]>d[j]),0]=1
                    b=test.T@M[np.ix_(select,select)]@test
                    projected=min(projected,eigvalsh(b)[0])
        print('N',N,'min N+1st from top',low,'min projected',projected)
        assert low>0 and projected>0
def converted():
    # Shift the energy in a generalized finite-dimensional pencil.
    for delta in [1.e-3,1.e-5,1.e-7]:
        for _ in range(10):
            q=np.linalg.qr(rng.normal(size=(10,10)))[0]
            H=np.eye(10)+.02*(q*np.r_[np.linspace(-2,-.003,6),np.linspace(.017,2,4)])@q.T
            rho=np.diag(1+delta*rng.uniform(-1,1,10))
            spec=eigvalsh(H+rho-np.eye(10),rho)
            assert np.min(abs(spec-(1+.007*.02)))>=.02*(.01-.007*delta)/(1+delta)-1.e-14
    for delta in [exp(-76),1.e-50,1.e-30]:
        assert 2*(.01-.007*delta)/((1+delta)*(1+.007*delta))>.01999
    for K,c in [(7.8,.0127),(234,.000135),(6.1,.0176),(3.75,.033)]:
        gain=.01999*pi*pi/(1.00001**2*K**(4/3))
        print('K',K,'width coefficient',gain)
        assert gain>c
    assert .000135/16>8.e-6 and .033/16>.002
    assert .0167/(1-3*30*1.e-7)**2<.017 and .0029/(1-3*30*1.e-7)**2<.003
    assert .0195*pi**2/(1.01**2*3.75**(4/3))>.032
    assert .0127*76**(-2./3)*exp(-4*(76-49.65)/3)>3.9e-19
    assert .192*exp(-2*49.65/3)/1.001/(201+36*(49.65+log(2)))>3.9e-19
    print('Scalar shift, constants and interpolation passed')
if __name__=='__main__':
    small(); pair_test(); rays(); converted()
