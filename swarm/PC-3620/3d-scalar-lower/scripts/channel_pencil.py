"""Additional tests for the transfer bound. Directional twists,
a matrix Riccati equation, Schur lifting and final constants."""
from channel_sum import *
from scipy.integrate import solve_ivp
from scipy.linalg import expm

def riccati(n,eta):
    n0=n
    b,X,S=model(n,4,eta,True)
    L=1.4
    for R in [1.,8.,25.]:
        P=np.diag(np.sqrt(b+R**2))
        def run(y):
            # Propagate four constant layers, including integral of trace.
            values=[0.]
            high=0.
            for A in X:
                def rhs(t,v):
                    Y=v[:-1].reshape(n,n)
                    return np.r_[(A-P@Y-Y@P-Y@Y).ravel(),np.trace(Y)]
                w=solve_ivp(rhs,[0.,L/4],np.r_[y.ravel(),values[-1]],rtol=1.e-11,atol=1.e-13)
                high=max(high,max(norm(v[:-1].reshape(n,n),2) for v in w.y.T))
                y=w.y[:-1,-1].reshape(n,n)
                values.append(w.y[-1,-1])
            return S.conj()[:,None]*y*S[None,:],values[-1]/L,high
        y=np.zeros((n,n),dtype=complex)
        for _ in range(13):
            yp,s,m=run(y)
            if norm(yp-y)<1.e-10:break
            y=yp
        size=norm(yp-y)
        assert m<=eta and size<1.e-8
        gamma=exps([1j*R],b,X,S,L)[0,:n].sum()
        residual=abs(s+np.trace(P)-gamma)
        assert -n*eta*eta<s.real<=1.e-8 and residual<2.e-8
        print(f'R={R:5g} n={n0} Riccati max norm {m:.5g} twist residual {size:.3g} trace-log error {residual:.3g}')

def lift(n,d):
    # A finite twisted Bloch fibre with low and high transverse channels.
    # Test Schur lifting of a low residual using the high block inverse.
    vals=np.arange(-n,n+1)
    ell=1.4
    beta=.381
    ps=np.array([(m,i) for m in range(-3,4) for i in vals])
    px=(2*pi*ps[:,0]-beta*ps[:,1]+.855)/ell
    py=.78*ps[:,1]
    C=rng.normal(size=(31,31))
    C*=d/abs(C).max()
    c=np.fft.fftn(C)/C.size
    q=ps[:,None]-ps[None,:]
    A=c[q[:,:,0],q[:,:,1]]
    assert norm(A,2)<=d
    H=np.diag(px*px+py*py)+A
    i=abs(py)<=3
    Z=H[i][:,i]
    w,U=eigh(Z)
    E=w[np.argmin(abs(w-1.))]
    u=U[:,np.argmin(abs(w-1.))]
    assert .5<E<1.25
    h=H[~i][:,~i]-E*np.eye((~i).sum())
    v=np.linalg.solve(h,-H[~i][:,i]@u)
    f=np.zeros(len(H),complex)
    f[i]=u
    f[~i]=v
    res=norm(H@f-E*f)
    assert res<=d*d+1.e-12 and norm(v)<=d
    print(f'twisted Schur lift n={n} d={d} E={E:.6g} error/d^2 {res/d**2:.5g}')

def packing():
    for _ in range(50):
        G=rng.normal(size=(2,2))
        w,s,v=np.linalg.svd(G)
        G=(w*np.maximum(.1,s))@v
        ps=np.array(list(__import__('itertools').product(range(-33,34),repeat=2)))@G
        p=norm(ps,axis=1)
        assert (p<=3.).sum()<=625*(p<=.25).sum()
    for e in np.geomspace(1.e-6,1/32,100):
        for a in np.linspace(.5,1.25,15):
            assert 2*sqrt(a+2.)<4
            assert 1/3.125-1/(a+3)>1/30
            assert 2-e+.25**2>=1 and 2+e+.25**2<2.125
        for a in np.linspace(.5,.75,10):
            assert 1.-e-a>=2*e
        assert (5*2*30*30*4*25+1)<1.e6
        assert 8*(1.e6+4)/(1.-e)<1.e7
    print('random two-dimensional transverse lattices and final constants passed')

if __name__=='__main__':
    for n,d in [(3,.15),(4,.24)]:
        riccati(n,d)
    for n in [5,8,11]:
        lift(n,.025)
    packing()
