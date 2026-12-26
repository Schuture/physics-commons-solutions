"""Numerical checks of Appendix Y with finite rings and discrete Fourier tests."""
import numpy as np
from math import pi
from scipy.linalg import eigh,svdvals
from scipy.integrate import quad
from stiffness import config,entries
from fusion import spins,harm

def comm(a,b):
    return a@b-b@a
def norm(a):
    return svdvals(a)[0]
def sh(v):
    p=np.maximum(v.ravel(),0)
    return -np.log(p[p>0])@p[p>0]
def clip(x,B):
    return np.clip(x,-B,B)
def bands(m,n):
    d=m+1
    L=config(m,n)
    h,C,lab=entries(m,n,L)
    H=h.sum(axis=0)
    e,V=eigh(H)
    e-=e[0]
    o=V[:,0]
    J=8*(m+1)**3
    ix=(L%d)*(d**(n-1))+L//d
    shift=np.eye(len(L))[ix]
    sig=np.sign(o@shift@o)
    ratios=[]
    for val in np.unique(e.round(7)):
        if val<1.e-7:continue
        A=V[:,np.abs(e-val)<1.e-7]
        p=np.angle(np.linalg.eigvals(A.T@shift@A)*sig)
        dist=np.minimum(abs(p),pi-abs(p))
        ratios.append(dist.max()/val)
    cur=-1j*h*C
    c= -o@(h[0]*C[0]**2)@o
    err=[]
    mass=[]
    r=.61
    inv=np.r_[0.,1/e[1:]]
    k=np.sinc(r*e/(2*pi))**2
    for p in np.arange(n)*2*pi/n:
        f=np.exp(1j*p*np.arange(n))/np.sqrt(n)
        I=np.einsum("j,jab->ab",f,cur)
        z=V.T@((f@lab)*o)
        i=V.T@(I@o)
        w=abs(i)**2
        s=4*np.sin(p/2)**2
        err.extend([abs(2*e@(abs(z)**2)-s*c),max(abs(e*z+1j*(np.exp(1j*p)-1)*i)),
                    abs(2*w@inv-c) if p else 0])
        hcut=2*w@((1-k)*inv)
        kernel=quad(lambda t:2*np.sin(t*e)@w*(1-t/r)**2,0,r)[0]
        err.append(abs(hcut-kernel))
        assert hcut<c+1.e-10
        mass.append(hcut)
        if not p:
            D=c-2*w@inv
            t=1.e-3
            a=np.exp(-1j*t*C[-1])
            tw=H+h[-1]*(a-1)
            e1=eigh(tw,eigvals_only=True)[0]
            e0=eigh(H,eigvals_only=True)[0]
            assert abs(2*n*(e1-e0)/t**2-D)<2.e-5
        else:
            assert c-hcut<=4*(abs(z)**2).sum()/(s*r)+1.e-8
    print(f'm={m} N={n} max momentum/energy {max(ratios):.6f} stiffness {D:.7f}',
          f'C {c:.7f}  err {max(err):.2g}')
    print('high-cut current',np.round(mass[:n//2+1],7))
    assert max(err)<1.e-9 and D>m/4 and max(ratios)<1
    # Maximal singular vector estimate, using direct spectral projectors.
    for f in (np.cos(2*pi*np.arange(n)/n),np.arange(n)%3,np.ones(n)):
        f=f.astype(float)
        Q=f@lab
        T=V.T@(Q[:,None]*V)
        cost=J*np.sum((f-np.roll(f,-1))**2)
        assert norm(comm(np.diag(Q),comm(H,np.diag(Q))))<=cost+1.e-8
        for E in (.15,.8,2.):
            P=e<=E
            M=norm(T[:,P])
            B=norm(T[e<=2*E][:,P])
            assert M*M<=2*B*B+cost/(2*E)+1.e-8
            idx=np.flatnonzero((abs(T[:,P])**2).sum(axis=1)>1.e-12)
            if len(idx)>0:
                assert (min(e[idx])-E)*M*M<=cost/2+1.e-8
            b=1.23
            lhs=np.linalg.norm((Q-clip(Q,b))*o)
            a2=np.linalg.norm(Q*o)
            tail=np.linalg.norm((V[:,~P]).T@(Q*o))
            assert tail**2<=cost/(2*E)+1.e-10
            assert lhs<=tail+M*a2/b+1.e-10
    # Check spin Ward identity for arbitrary diagonal past and spectral cut.
    sx,sy,sz=spins(m)
    def site(a,j):
        return np.kron(np.eye(d**(n-1-j)),np.kron(a,np.eye(d**j)))
    qy=site(sy,n//2)
    qz=site(sz,n//2)
    F=site(sx,0)+.5*site(sx,1)
    A=site(sz,0)
    E=3.7
    P=V[:,e<E]
    x=o@A@P@P.T@qz@o
    y=-1j*o@comm(A,F)@P@P.T@qy@o
    assert abs(x-y)<1.e-9
    assert abs(x)<=2*norm(A)*norm(F@P)*np.linalg.norm(qy@o)+1.e-10
    print('low-energy spin commutator error',round(abs(x-y),13))
    # Geometric windows here consist of just one site per wing.
    measured=np.rint(lab+m/2).astype(int)
    tab=np.zeros((d,d,d,d))
    np.add.at(tab,tuple(measured[[0,1,-1,-2]]),o**2)
    def entropy(*ix):
        return sh(tab.sum(axis=tuple(set(range(4))-set(ix))))
    mutual=entropy(0,1)+entropy(2,3)-sh(tab)
    step1=entropy(0)+entropy(2)-entropy(0,2)
    step2=entropy(0,1)+entropy(0,3)-entropy(0)-entropy(0,1,3)
    z=tab.sum(axis=2)
    law=z.sum(axis=2)[:,:,None]*z.sum(axis=1)[:,None,:]/z.sum(axis=(1,2))[:,None,None]
    f=np.arange(d)-m/2
    cov=f@(z-law).sum(axis=0)@f
    assert step2>=cov**2/(2*(m/2)**4)-1.e-10 and mutual>=step1+step2-1.e-10
    print('conditional Pinsker, chain',np.round([cov**2/(2*(m/2)**4),step2,step1+step2,mutual],8))

def fourier():
    n=65536
    p=np.fft.fftfreq(n)*2*pi
    x=np.arange(n)-n//2+.5
    def eta(t):
        return np.clip(2-abs(x)/t,0,1)
    def transform(f):
        return np.fft.fft(f)
    print('q, min p|F|, cross for model |p| covariance, sum variance')
    for q in [4,16,64,256,1024]:
        s=4096
        u=s//q
        f=eta(s)-eta(u)
        a=f*(x>0)
        b=f-a
        A,B=transform(a),transform(b)
        p0=(p>=16/s)&(p<=1/(16*u))
        edge=np.min(abs(p[p0]*A[p0])) if np.any(p0) else np.nan
        var=abs(p)@(abs(A+B)**2)/n
        cov=(abs(p)@(A.conj()*B)).real/n
        print(q,'-' if np.isnan(edge) else round(edge,6),round(cov,6),round(var,6))
        if np.any(p0):assert edge>.5
        assert abs(np.diff(a,2)).sum()<=8/u+1.e-9
    E=11/n
    b=int(np.ceil(10*E*n/(2*pi)))
    ix=np.rint(n*p/(2*pi)).astype(int)
    g=np.fft.ifft((abs(ix-4*b)<=b).astype(float))
    h=np.fft.ifft((abs(ix+4*b)<=2*b).astype(float))
    f=transform(g*h)*n/(2*b+1)
    assert np.max(abs(f[abs(ix)<=b]-1))<1.e-10 and max(abs(f[abs(ix)>3*b]))<1.e-10
    for a in (g,h):
        assert abs(np.diff(np.r_[a,a[0]]))@abs(np.diff(np.r_[a,a[0]]))<=230000*E**3
    print('rectangle width, plateau and stopband errors',
          b,'%.2g'%max(abs(f[abs(ix)<=b]-1)),'%.2g'%max(abs(f[abs(ix)>3*b])))
    for j in [1,3,5,7]:
        t=32*2**(j-1)
        f=sum(eta(t//2**i) for i in range(j))/j
        F=transform(f)
        v=abs(p)@(abs(F)**2)/n
        assert v<=8/j
        print('nested smears J, J*variance',j,round(v*j,6))
    # Grid control of real trigonometric polynomials.
    rng=np.random.default_rng(424)
    for k0 in (5,31,137):
        c=rng.normal(size=k0)+1j*rng.normal(size=k0)
        c=np.pad(c,(1,n-1-k0))
        h=transform(c)
        dd=transform(c*np.arange(n))
        assert max(abs(dd))<=3*k0*max(abs(h))
        assert max(abs(h))<=2*max(abs(h[::4]))
if __name__=='__main__':
    for m,n in ((1,8),(2,6),(3,4)):bands(m,n)
    fourier()
    print('PASS')

