#!/usr/bin/env python3
"""One-offset spectral flow tests with true rounded labels and a finite cut in offsets."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import block_diag, eigvalsh, eigh, solve
from math import pi
rng=np.random.default_rng(517945)
def data(n,c=1e-6,seed=0):
    h=pi/n
    r=np.sqrt(1+.259*h*h)
    j=np.arange(2*n)
    ang=j*h
    e=np.exp(1j*ang)
    v0=r*e[:n]
    z0=np.rint(np.column_stack([v0.real,v0.imag])/(c*h*h)).astype(np.int64)
    z=np.vstack([z0,-z0])
    v=(z[:,0]+1j*z[:,1])*(c*h*h)
    t=.3*(-1.)**j*np.sign(e.real)
    t0=np.roll(t,-1)
    te=.5*(t0+np.roll(t,1))
    J=np.where(t0!=te)[0]
    U=e[:,None]**J/np.sqrt(2*n)
    a=te[J]-t0[J]
    assert len(J)==4 and np.allclose(abs(a),.3)
    G=np.fft.ifft(t0)[j[:,None]-j]
    G0=np.fft.ifft(t)[j[:,None]-j]
    assert np.max(abs(G+(U*a)@U.conj().T-G0*(e[:,None]*e.conj()).real))<5e-14
    return h,z,v,e,G,G0,U,a
def lift(n):
    c=1e-6
    h,z,v,e,G,G0,U,a=data(n,c)
    B=2*n
    ph0=np.exp(2j*pi*rng.random(n))
    eta=np.r_[ph0,ph0.conj()]
    # Start with the origin and the destinations of four real nonshared chords.
    def dest(j,i,k):
        return z[j]+z[(j+i+k)%B]-z[(j+i)%B]-z[(j+k)%B]
    centers=[(0,0)]+[tuple(dest(j,i,k)) for j,i,k in [(0,1,2),(2,-1,2),(5,-2,1),(7,-2,-1)]]
    offsets=c*(np.array(centers)@np.array([1,1j]))
    D=B*len(offsets)
    pairs=[]
    for a0,lbl in enumerate(centers):
        for j in range(B):
            for i in range(-4,5):
                for k in range(i+1,5):
                    if not i*k or (i-k)%2==0: continue
                    label=tuple(np.array(lbl)+dest(j,i,k))
                    if label not in centers: continue
                    b0=centers.index(label)
                    p=(j+n+i+k)%B
                    mag=G0[(j+i)%B,(j+k+n)%B]
                    u=eta[j].conj()*eta[(j+i)%B]*eta[(j+k)%B]*eta[p]
                    pairs.append((a0*B+j,b0*B+p,mag*u))
    assert len(pairs)>=8
    R0=block_diag(*([G]*len(centers)))
    Ua=block_diag(*([U]*len(centers)))
    def A(y,w):
        p=(v[None,:]+h*h*(y+offsets)[:,None]).ravel()
        m=p/abs(p)
        d=(abs(p)**2-1)/h**2
        J=(1+abs(d))**-.5
        R=R0.copy()
        for j,k,q in pairs:R[j,k]+=q*(m[j]*m[k].conj()).real
        assert norm(R-R.conj().T)<2e-14
        R=(np.diag(d-w)+R)*np.outer(J,J)
        F=Ua*J[:,None]
        f=F[:,:4]
        S=R+(f*a)@f.conj().T
        return R,F,S
    def inertia(R):
        E=eigvalsh(R)
        return (E<0).sum(),min(abs(E))
    results=[]
    for w in [-.003,0,.017]:
        left,right=0.,.42
        rL,F,sL=A(left,w);rR,F,sR=A(right,w)
        nL,lo=inertia(rL)
        nR,hi=inertia(rR)
        mL,mR=inertia(sL)[0],inertia(sR)[0]
        assert min(lo,hi)>1e-4
        assert nL==nR==len(offsets)*(n-1)
        assert mL==nL-2 and mR==nR
        # Locate the first change of inertia of the rank-four update.
        for k in range(29):
            z0=(left+right)/2
            R,F,S=A(z0,w)
            f=F[:,:4]
            Z=solve(R,f,assume_a='her')
            Q=np.diag(1/a)+f.conj().T@Z
            # Inertia(S) = inertia(R) + inertia(-Q) - inertia(-C^-1)
            if (eigvalsh(Q)>0).sum()==0:left=z0
            else:right=z0
        vals,W=eigh(S,subset_by_index=[mL,mL])
        x=W[:,0]
        err=norm(S@x)
        assert err<1e-7,err
        assert norm(f.conj().T@x)>.001
        assert norm(x+Z@(a*(f.conj().T@x)))<3e-5
        F1=F[:,4:]
        fl=norm(F1.conj().T@x)
        leak=norm(F1.conj().T@Z,2)
        extra=F1@(np.tile(a,len(offsets)-1)*(F1.conj().T@x))
        assert fl<=.3*leak+3e-5 and norm(extra)<=.3*fl+1e-12
        assert norm(S@x+extra)<=err+.3*fl+1e-12
        results.append([z0,lo,hi,err,fl])
    print('N',n,'angular dimension',B,'directed extra terms',len(pairs),
          'inertia of update minus reference -2 at y=0, 0 at y=.42')
    print('  offset, endpoint gaps of reference, residual at crossing, other projections')
    for tup in results: print(' ',*(f'{x:.6g}' for x in tup))
def wbound():
    # Discrete harmonic estimate of the norm of one weighted rank update
    for n in [101,509,4097,100001]:
        y=10.**np.linspace(0,np.log10(n),80)
        for shift in [0.,pi/2,.173]:
            c=np.cos(pi*np.arange(2*n)/n+shift)
            for r in y:
                J=1+abs(.259+2*r*c)
                assert np.sum(1/J)/(2*n)<100*((1+np.log(2+r))/r+1/n)
    print('large offset harmonic sum passed')
def rows():
    # Check dyadic row costs by sorting an explicit subset of the hyperbolic array.
    i,k=np.triu_indices(900,1)
    i,k=i-450,k-450
    z=(i!=0)&(k!=0)&((i-k)%2==1)
    i,k=i[z],k[z]
    best=0.
    for x in [0.,1e-5,.372,.5]:
        Q=.518+2*(x-i)*(x-k)
        for T in np.geomspace(1,1e6,30):
            for d in [1.,10.,-15.4,150.2,-23000.,-151100.]:
                J=1+abs(Q-d)
                a=np.sum(.191/abs(i[J<=T]-k[J<=T]))
                best=max(best,a/(np.sqrt(T)*np.log(2*T)))
                b=np.sum(.191/(abs(i[J>=T]-k[J>=T])*J[J>=T]))
                assert a<=1e6*np.sqrt(T)*np.log(2*T)
                assert b<=1e8*T**(-.25)
    print('max finite row mass / (sqrt(T) log(2T))',round(best,6))
def high():
    # Check conversion from a weighted residual via high-block elimination.
    for k in range(40):
        n=60
        d=np.linspace(-40,40,n)
        J=1+abs(d)
        Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        V=(Z+Z.conj().T)
        V=2*V/norm(V,2)
        B=np.diag(d)+V
        C=B/np.sqrt(np.outer(J,J))
        small=abs(d)<=10
        W=eigh(C)[1]
        for f in [W[:,n//2],rng.normal(size=n)]:
            r=C@f
            fc=f.astype(complex,copy=True)
            R=C[~small][:,~small]
            fc[~small]-=np.linalg.solve(R,r[~small])
            assert norm(fc-f)<=2*norm(r)+1e-11
            assert norm((C@fc)[~small])<1e-12
            assert norm(B@(fc/np.sqrt(J)))<=np.sqrt(11)*(1+2*norm(C,2))*norm(r)+1e-11
    print('weighted residual to physical residual passed')
if __name__=='__main__':
    for n in (41,65,93):lift(n)
    wbound()
    rows()
    high()
