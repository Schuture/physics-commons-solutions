"""Analytic continuation and angle-square tests for Sections 4O and 4P.
These are small floating-point models of the inequalities, not certificates.
"""
import numpy as np
from numpy.linalg import norm,eigvalsh
from stealth import C,Ci,cells,exp_off,monodromy
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

def passive(rng):
    # The form Q on traveling data is the physical flux.
    Q=np.diag([1.,-1.])
    for slab in [False,True]:
        smallest=1.e10
        worst=0.
        for _ in range(1500):
            a=rng.uniform(.105,.23)
            c=rng.uniform(-.21,.21)
            b=.10 if slab else 0.
            h=10.**rng.uniform(-5.,-.5)
            z=rng.uniform(.03,2.5)+1j*h
            v=rng.uniform(-.5,3.)+.002j*h*rng.uniform(-1,1)
            W=-v*b*z if slab else v
            M=Ci@cells(a,c,b,z,W)@C
            F=Q-M.conj().T@Q@M
            smallest=min(smallest,eigvalsh(F)[0]/h)
            # Disk map away from its boundary, on all input rays.
            t=np.linspace(0,2*np.pi,32)
            y=M@np.stack([np.exp(1j*t),np.ones_like(t)])
            worst=max(worst,max(abs(y[0]/y[1]))+1.e-6*h)
        print('layer, least flux gain / height, largest adjusted modulus',
              slab,smallest,worst)
        assert smallest>1.e-3 and worst<1.

def log_mean():
    # Lossless diagonal analytic example F(z,v) = i sqrt(z-v)
    # rescaled by its coefficient at z=1. Singularities lie off the test interval.
    t=(np.arange(32768)+.5)*2*np.pi/32768
    z=1.+.7*np.exp(1j*t)
    g=np.sin(t)
    print('circular mean of log |sin| minus exact',np.log(np.abs(g)).mean()+np.log(2))
    for n in (1,2,4,20):
        # All quantities treated in logarithms.
        u=(.5-n)*np.log(np.abs(z))
        ratio=abs(z.imag)/abs(z)
        assert ratio.max()<=1. and abs(u.mean())<2.e-12
        upper=.5*np.log(1.7)+n*np.log(2/.7)
        print('order, max |y/z|, mean log, integrated upper',n,ratio.max(),u.mean(),upper)
        assert u.mean()<=upper

def cocycle(rng):
    n=7
    tau=rng.uniform(.6,1.4,n)
    ph=rng.uniform(-.17,.2,n)
    i0=2*np.pi
    E0=(i0-ph.sum())/tau.sum()
    b=.23*(rng.standard_normal(n)+1j*rng.standard_normal(n))
    g=rng.standard_normal(n)+1j*rng.standard_normal(n)
    v=rng.standard_normal(n)+1j*rng.standard_normal(n)
    def U(z,h):
        a=np.exp(1j*(tau*z+ph))
        return np.roll(h,-1)/a
    def series(z,h,bwd):
        a=np.exp(1j*(tau*z+ph))
        ret=0.
        for l in range(n):
            if bwd:
                h=np.roll(a*h,1)
                ret+=h
            else:
                ret=ret-h
                h=U(z,h)
        return ret/(1-(np.prod(a) if bwd else 1/np.prod(a)))
    for z in (E0+.03j,E0+.2j,E0+.07):
        mm=series(z,b,True)
        pp=series(z,b,False)
        assert norm(U(z,mm)-mm-b)<1.e-12 and norm(mm-pp)<1.e-12
        res=norm(series(z,U(z,v)-v,True)-v)
        print('cohomology test, |X|*|y|, coboundary error',z,norm(mm)*abs(z.imag),res)
        assert res<1.e-12
    # Exact spectral measure on the isolated crossing. Shift-averaged unitary
    # powers in L^2(Z/nZ) give a line of weight 2pi n / sum(tau) at E0.
    a=np.exp(1j*(tau*E0+ph))
    mode=np.r_[1.,np.cumprod(a)[:-1]]
    vec=np.stack([b,g,U(E0,v)-v],axis=1)
    s=mode.conjugate()@vec/n
    G=(2*np.pi*n/tau.sum())*np.outer(s.conj(),s)
    assert np.all(eigvalsh(G)>-1.e-12) and G[2,2].real<1.e-20
    print('phase delays',tau,'peak',E0,'mass of b',G[0,0].real)
    # Direct quadratic sums, with test cos^8 supported on the one crossing.
    x,q=leggauss(512)
    X=.35*x+E0
    h=np.tile(vec,(len(x),1,1))
    f=h.copy()
    A=np.exp(1j*(tau[None,:]*X[:,None]+ph[None,:]))
    for l in range(1,896):
        h=np.roll(h,-1,axis=1)/A[:,:,None]
        f+=h
        if l+1 in (7,28,112,448,896):
            T=f.copy()
            H=np.einsum('zij,zik,z->jk',T.conj(),T,q*.35*np.cos(x*np.pi/2)**8)/(n*(l+1))
            er=norm(H-G)
            print('length, spectral matrix error, least eigenvalue, nulled mass',
                   l+1,er,eigvalsh(H)[0],H[2,2].real)
            assert eigvalsh(H)[0]>-1.e-12 and abs(H[0,1])**2<=H[0,0].real*H[1,1].real+1.e-13
    assert er<.03
    for r in (1,2,3):
        def T(z,delta):
            e=np.exp(.5j*(tau*z+ph+delta*g.real))
            return np.stack((e,1/e),axis=-1)[:,:,None]*exp_off(delta**r*b)
        # Real stop-band integrals include a much larger change in the center for r>=2.
        for d in (.1,.035,.012):
            def gap(z,sign):
                x=monodromy(T(z,d))
                return x[0,0].imag+sign*abs(x[0,1])
            l,h=sorted([brentq(lambda z: gap(z,sig),E0-.27,E0+.27) for sig in [-1.,1.]])
            def rate(z):
                x=monodromy(T(z,d))
                return np.arcsinh(np.sqrt(max(0.,abs(x[0,1])**2-x[0,0].imag**2)))/n
            p,w=leggauss(96)
            area=(h-l)*.5*sum(ww*rate(zz) for ww,zz in zip(w,(l+h)*.5+p*(h-l)*.5))
            ratio=area/(G[0,0].real/2*d**(2*r))
            print('order, coupling, center shift, width, area/predicted',r,d,.5*(l+h)-E0,h-l,ratio)
        assert abs(ratio-1.)<.025
        for y in (.02,.07,.17):
            z=E0+1j*y
            d=.002
            m=T(z,d)
            R=0.j
            for _ in range(160):
                for Rstep in m:
                    v0=Rstep@np.array([R,1])
                    R=v0[0]/v0[1]
            rv=[R]
            for M in m[:-1]:
                v0=M@np.array([rv[-1],1])
                rv.append(v0[0]/v0[1])
            rv=np.array(rv)
            R0=series(z,b,True)
            avg=abs(rv).mean()*y/d**r
            err=abs(rv-d**r*R0).mean()*y*y/d**(r+1)
            print('  r, y, scaled ray deviation, scaled error',r,y,avg,err)
            assert avg<2 and err<2
if __name__=='__main__':
    rng=np.random.default_rng(424192)
    passive(rng)
    log_mean()
    cocycle(rng)
