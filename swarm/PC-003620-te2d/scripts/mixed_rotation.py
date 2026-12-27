"""Small tests for the mixed norm proof of Theorem V. No extrapolation."""
import numpy as np
from math import log, pi, sqrt
from raw_flow import data
rng=np.random.default_rng(615094)
def gen(shape):
    z=rng.standard_normal(shape)+1j*rng.standard_normal(shape)
    return z*(.02+rng.integers(0,2,size=shape))
def mixed(x,p):
    return np.linalg.norm(np.linalg.norm(x.reshape(x.shape[0],-1),axis=1),ord=p)
def cyclic(n):
    h,z,v,e,G,G0,U,a=data(n)
    b=2*n
    j=np.arange(b)
    J=np.where(j>=n,j-b,j)
    assert np.count_nonzero(abs(J)<=n//2)==n
    worst=0.
    for rep in range(20):
        f=gen(b)
        m=rng.integers(1,b//20+1)
        tri=lambda u: np.maximum(0,1-abs(J)/u)
        low=2*tri(2*m)-tri(m)
        assert max(abs(np.fft.ifft(low).imag))<1.e-10
        assert sum(abs(np.fft.ifft(low)))<3.001
        q=np.fft.fft(f)*low
        v=np.fft.ifft(q)
        w=np.fft.ifft(q*(J>=0))
        assert np.linalg.norm(v,4)<=3*np.linalg.norm(f,4)
        out=2*w*v-v**2
        pr=np.fft.ifft(np.fft.fft(out)*(J>=0))
        assert np.linalg.norm(pr-w**2)<1.e-10
        assert np.linalg.norm(w,4)<=3*np.linalg.norm(v,4)
        cut=w-np.fft.ifft(q*(J>=m))
        assert np.linalg.norm(cut,4)<=18*np.linalg.norm(f,4)
        assert np.linalg.norm(cut-np.fft.ifft(np.fft.fft(f)*((J>=0)&(J<m))))<1.e-10
        V=gen((b,6))
        for p in [4.,4/3]:
            r=mixed(G@V,p)/mixed(V,p)
            assert r<=1.e4
            worst=max(r,worst)
    # Rotation shear on an orbit. Index j+t is unchanged on each summand.
    V=gen((b,b,2))
    i,k=np.meshgrid(j,j,indexing='ij')
    Vin=V[i,(k-i)%b]
    out=(G.T@Vin.reshape(b,-1)).reshape(Vin.shape)
    out=out[i,(k+i)%b]
    direct=np.zeros_like(V)
    for l in range(b):
        direct+=G[0,(-l)%b]*np.roll(V,(-l,l),axis=(0,1))
    assert np.linalg.norm(out-direct)<1.e-9
    assert mixed(out,4/3)<=1.e4*mixed(V,4/3)
    print('Cycle length',b,'projection and shear identities passed, peak vector ratio',round(worst,6))

def interp():
    peak=0.
    for i in range(40):
        n=12
        L=gen((n,n))
        V=gen((n,4))
        at=1.5
        a=np.linalg.norm(L,1)
        b=np.linalg.norm(L,2)
        c=a/b**2
        mask=np.linalg.norm(V,axis=1)>c*at
        lhs=sum(np.linalg.norm(L@V,axis=1)>at)
        rhs=2*a/at*mixed(V[mask],1) if mask.any() else 0.
        if not mask.all(): rhs+=4*b*b/at**2*mixed(V[~mask],2)**2
        assert lhs<=rhs+1e-8
        r=mixed(L@V,4/3)/(sqrt(a*b)*mixed(V,4/3))
        assert r<=8
        peak=max(peak,r)
    print('Interpolation bounds passed, peak norm/geometric mean',round(peak,6))

def approxT():
    n=65
    h,z,v,e,G,G0,U,a=data(n)
    b=2*n
    idx=np.arange(b)
    # Test a graph of actual rounded nonshared assignments.
    ds=[]; EL=[]; labels=[]
    c=1.e-6
    r=sqrt(1+.259*h*h)
    for i,l in [(1,2),(-2,1),(-2,-1),(-1,2),(-1,4),(-3,-2)]:
        zr=z+z[(idx+i+l)%b]-z[(idx+i)%b]-z[(idx+l)%b]
        shift=c*(zr[:,0]+1j*zr[:,1])
        D=r*(1-np.exp(1j*h*i))*(1-np.exp(1j*h*l))/h**2
        assert max(abs(shift/e-D))<4*c
        X=gen(b)
        target=(X+shift/e)*np.exp(-1j*(n+i+l)*h)
        ideal=(X+D)*np.exp(-1j*(n+i+l)*h)
        assert max(abs(ideal-target))<4*c
        de=abs(i*l)
        y0=v+.1*h**2
        y1=v[(idx+n+i+l)%b]+(.1+shift)*h**2
        d0=(abs(y0)**2-1)/h**2
        d1=(abs(y1)**2-1)/h**2
        assert min(abs(d0+d1))>=de
        assert min((1+abs(d0))*(1+abs(d1)))>=de
        for j in [0,1,4,11,23]:
            ds.extend([shift[j],-shift[j]])
            for a0,b0 in [(j,(j+n+i+l)%b)]:
                EL.append((D,a0,b0))
    # Monte Carlo quadrature for the disk embedding and its dual at a
    # few offsets. Integrate on a polar mesh invariant under rotations.
    offs=np.r_[0j,np.array(ds)[::6]]
    d=.18
    X=(offs[:,None]/e[None,:]).ravel()
    U0=gen(4)
    start=np.zeros((offs.size,b),complex)
    start[0,:]=U@U0/np.linalg.norm(U0)
    end=np.zeros_like(start)
    C=gen((len(offs)-1,4))
    end[1:,:]=(U@C.T).T/np.linalg.norm(C)
    W=gen(start.shape)
    total=np.zeros(6)
    # Uniform random X in a square. Contributions to norms depend only
    # on disk indicator sums, integrated in small batches.
    radius=max(abs(offs))+d
    weights=np.abs(np.array([start.ravel(),end.ravel(),W.ravel(),(W@G.T).ravel()]).T)**2
    for k in range(120):
        pts=radius*((2*rng.random(512)-1)+1j*(2*rng.random(512)-1))
        inside=(abs(X[None,:]-pts[:,None])<d)
        vals=inside@weights/(pi*d*d)
        count=inside.reshape(512,len(offs),b).sum(2)
        assert (count[:,1:]<=1+b*d/abs(offs[None,1:])).all()
        total+=np.array([(vals[:,0]**(2/3)).sum(),(vals[:,1]**2).sum(),
                         vals[:,0].sum(),vals[:,1].sum(),
                         (vals[:,2]**(2/3)).sum(),(vals[:,3]**(2/3)).sum()])
    total*=(2*radius)**2/(120*512)
    assert max(abs(total[2:4]-1))<.35,total
    assert total[0]**.75<1.5*(pi*d*d)**.25
    assert total[1]**.25*(pi*d*d)**.25<=2*(d/min(abs(offs[1:]))+1/n)**.25
    assert total[5]**.75<1.e4*total[4]**.75
    print('Packet norms, rounding and end projection passed, start mass',
          round(total[2],5),'end mass',round(total[3],5))

def dyadic():
    for k in range(1,10):
        M=2**k
        a=np.r_[np.arange(1,2*M),np.arange(1-2*M,0)]
        i,l=np.meshgrid(a,a)
        mask=(M<=abs(i*l))&(abs(i*l)<2*M)&(l>i)&((i-l)%2==1)
        i=i[mask];l=l[mask]
        cost=2/(abs(i-l)*np.sqrt(abs(i*l)))
        assert 9*sum(cost)<1e4*(1+k)**2
    q=2**(-1/16)
    assert (1-q)**-2<1000
    assert 8*sqrt(1.e4*4.e8)*1000+2+1e4<1e20
    for t in range(80,275,5):
        u=10.**t
        m=u/1e4
        assert (2*m+1)*log(1.e20)+(m+1)*log(2)<.01*u
        assert -u*.1+log(16)+.01*u<-.08*u
        assert (3.e-5/2.e9)**2*m-log(1/3.e-5)>=20.e-40*u
        assert .05*u-log(1.e14)>20.e-40*u
        assert 1.e-40*u>log(1.e100)+1.e-41*u
        assert u/1600>1.e-40*u+log(1.e50)
    print('Dyadic sums and power-in-mesh parameters passed.')

if __name__=='__main__':
    for n in (41,81,165):cyclic(n)
    interp()
    approxT()
    dyadic()
