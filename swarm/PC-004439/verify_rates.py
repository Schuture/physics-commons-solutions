#!/usr/bin/env python3
"""Tests of projection variation, Cesaro estimates and inverse filters, all floating point."""
from verify_hierarchy import eigen, X, Z, pi, kick, gap
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
seed=443934
rng=np.random.default_rng(seed)
def unitary(d):
    a,b=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
    return a*(np.diag(b)/abs(np.diag(b)))
def power_filter(z,N):
    a=np.angle(z)
    return np.sinc(N*a/(2*pi))/np.sinc(a/(2*pi))*np.exp(.5j*(N-1)*a)
def inverse(U,A):
    z,V=eigen(U)
    b=V.conj().T@A@V
    f=z.conj()[:,None]*z[None,:]
    mask=~np.eye(len(U),dtype=bool)
    b[~mask]=0
    k=np.zeros_like(b)
    k[mask]=b[mask]/(1-f[mask])
    return z,V,f,b,k
def calculations():
    maxerr=np.zeros(5)
    bh=0
    changes=[]
    for d in (2,3,4,5):
        F=unitary(d)
        v=F[:,0]
        A=np.diag(np.array([1.,-1.]*d)[:d])
        V=unitary(d)
        def period(t):
            return V*np.exp(-1j*t*np.diag(A))
        def quantities(t):
            U=period(t)
            z,w,f,b,k=inverse(U,A)
            # Evaluate a polynomial in a matrix by Horner's method.
            def evalpoly(p):
                m=np.zeros_like(U)
                for c in p: m=U@m+c*np.eye(d)
                return m
            G=np.polyder(np.poly(z))
            Q=np.poly(F[:,1:].conj().T@U@F[:,1:])
            dval=abs(v.conj()@w)**2
            test=.33
            pol=np.linalg.det(evalpoly(Q-test*G))
            pr=np.prod(np.polyval(G,z)*(dval-test))
            err=max(abs(dval-np.polyval(Q,z)/np.polyval(G,z)))
            kappa=max(abs(w@k@w.conj().T-(w@k@w.conj().T).conj().T).ravel())
            errs=[err,abs(pol-pr)/(1+abs(pr)),kappa]
            step=1.e-6
            def diag_at(h):
                e,H=eigen(period(t+h))
                m=np.argmin(abs(z[:,None]-e[None,:]),axis=1)
                assert len(set(m))==d
                return abs(v.conj()@H[:,m])**2
            dif=(diag_at(step)-diag_at(-step))/(2*step)
            vec=w.conj().T@v
            ds=np.real(2j*((vec.conj()@k)*vec))
            c=norm(k,axis=0)
            assert max(abs(ds)-c)<1.e-8
            er=max(abs(dif-ds)/(1+abs(ds)))
            return pol,np.array(errs+[er,0.]),dval,c.sum(),norm(k,2)
        m=8*d*d+9
        abc=np.array([list(quantities(2*pi*j/m))[:1] for j in range(m)]).ravel()
        spectrum=abs(np.fft.fft(abc))
        high=spectrum[d*(d-1)+1:-d*(d-1)]
        maxerr[-1]=max(maxerr[-1],max(high)/max(spectrum))
        total=0.
        integral=0.
        last=None
        # Ordered d values give a lower variation test without tracking labels.
        for t in np.linspace(-pi,pi,1001):
            _,err,e,rad,even=quantities(t)
            maxerr=np.maximum(maxerr,err)
            if last is not None:
                total+=abs(np.sort(e)-last).sum()
            last=np.sort(e)
            assert even<=rad+1.e-10
            integral+=rad*2*pi/1001
        assert total<2*d*(d-1)
        assert integral<2*d*d*(d-1)
        changes.append((total,integral))
        # Test the Haar identity for a pair of eigenvalues +/-1.
        x=rng.exponential(size=(300000,d))
        bh=max(bh,abs((d*abs(x[:,0]-x[:,1])/x.sum(axis=1)).mean()-1))
        for t in range(4):
            z,H,f,b,k=inverse(period(t),A)
            for n in (1,2,15,38,73491):
                a=b*power_filter(f,n)
                assert n*norm(a,2)<=2*norm(k,2)+1.e-6
    assert max(maxerr)<1.e-6 and bh<.02
    print("max projection, determinant, Hermitian, derivative, Fourier tail errors")
    print(np.array2string(maxerr,precision=4))
    print("ordered total variation and sum of projector speed integrals")
    print(np.array2string(np.array(changes),precision=5))
    print("max Haar rank-two identity error %.5f"%bh)
    for g in (.2,.01,.00001):
        f=lambda x:norm(inverse(kick(g)*np.exp(-1j*x*np.diag(Z)),Z)[-1],axis=0).sum()
        val=2*quad(f,0,pi/2,points=[g,10*g,100*g,1000*g],epsabs=1.e-7,limit=400)[0]
        assert val<=8
        print("avoided crossing integral g %.7g, sum of speeds %.5f"%(g,val))
def gaussian_test():
    maxerr=np.zeros(5)
    for d in (2,4,7):
        B=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        B=(B+B.conj().T)/2
        V=unitary(d)
        A=np.diag(np.array([1.,-1.]*d)[:d])
        def values(t):
            U=V*np.exp(-1j*t*np.diag(A))
            z,H,f,b,k=inverse(U,A)
            E=H.conj().T@B@H
            val=E.diagonal().real
            G=np.polyder(np.poly(z))
            # Trace pairing in the eigenbasis gives Q by its adjugate formula.
            Q=sum(val[i]*np.poly(np.delete(z,i)) for i in range(d))
            r=np.prod(np.polyval(Q-.1*G,z))
            err=max(abs(np.polyval(Q,z)/np.polyval(G,z)-val))
            assert err<1.e-9
            speed=norm(k,axis=0)
            assert (abs(k)*abs(b)).sum()<=speed.sum()+1.e-10
            change=np.real(2j*np.diag(E@k))*((val>=-1)&(val<=1))
            assert np.linalg.svd(k,compute_uv=False).sum()<=speed.sum()+1.e-10
            return r,speed.sum(),abs(change).sum()
        m=4*d*d+5
        x=np.array([values(2*pi*j/m) for j in range(m)])
        af=abs(np.fft.fft(x[:,0]))
        assert max(af[d*(d-1)+1:-d*(d-1)])/max(af)<1.e-9
        # GUE coordinates along P and an orthogonal projector derivative in adapted basis
        a=rng.normal(size=(200000,3))
        der=2*(a[:,1]+1j*a[:,2]).real/np.sqrt(2.)
        test=abs(der)*(abs(a[:,0])<=1.)
        expected=2/np.sqrt(pi)*quad(lambda y:np.exp(-y*y/2)/np.sqrt(2*pi),-1.,1.)[0]
        maxerr=np.maximum(maxerr,[abs(test.mean()-expected),abs(np.cov(a[:,0],der)[0,1]),
                               max(af[d*(d-1)+1:-d*(d-1)])/max(af),
                               2*pi*x[:,1].real.mean()/(4*d*(d-1)/expected),
                               2*pi*x[:,2].real.mean()/(4*d*(d-1))])
    print("Gaussian speed factor and covariance errors, Fourier tail and integral ratios")
    print(np.array2string(maxerr,precision=6))
    assert max(maxerr[:2])<.02 and max(maxerr[3:])<1
def filters():
    rat=np.zeros(4)
    # Entire off-diagonal averaging filter, and powers of the inverse.
    for N in (7,19,33):
        co=np.arange(N-1,-1,-1)/N
        t=np.r_[rng.uniform(-pi,pi,150),np.geomspace(.0001,1.,90),0.]
        z=np.exp(1j*t)
        B=np.polynomial.polynomial.polyval(z,co)
        S=power_filter(z,N)
        assert max(abs((1-z)*B-(1-S)))<1.e-13
        for k in (1,2,3,8,12):
            p=np.r_[1.-1./N,np.full(N-1,-1./N)]
            for _ in range(k):
                p=np.convolve(p,co)
            assert len(p)<=(k+1)*N and sum(abs(p))<=2*N**k
            y=(B**k)*(1-S)
            assert abs(y[-1])<1.e-15
            # Check after multiplying by the true denominator, to avoid uncontrolled subtraction.
            err=abs((1-z[:-1])**k*y[:-1]-1)
            rel=err*N*abs(1-z[:-1])/(2**(k+1)*(k+1))
            rat[0]=max(rat[0],max(rel))
            assert rat[0]<=1
        rat[1]=max(rat[1],max(N*abs(1-z)*abs(S))/2)
    for s in (.1,.5,.9):
        t=np.arange(1,20000,dtype=float)
        b=np.r_[1.,np.cumprod((t-1+s)/t)]
        assert max(b[1:]*(t+1)**(1-s))<=1+1.e-12
        c=np.r_[1.,np.cumprod((t-1-s)/t)]
        assert sum(abs(c))<2.00000001
        for n in (2,16,1000):
            assert max(abs(np.convolve(b[:n],c[:n])[1:n]))<1.e-10
        for z in np.exp(1j*np.array([.002,.1,1.,3.])):
            x=b*(z**np.arange(len(b)))
            for n in (8,100,2000):
                y=sum(x[n:])
                rat[2]=max(rat[2],abs(y)*abs(1-z)/(2*b[n]))
    for l in (3,5):
        z,V,f,b,k=inverse(unitary(l),unitary(l))
        mask=~np.eye(l,dtype=bool)
        v=np.zeros_like(b)
        v[mask]=b[mask]/(1-f[mask])**.5
        for n in (1,31,2103):
            a=abs(np.sum(abs(b)**2*power_filter(f,n)))
            rat[3]=max(rat[3],a*n/(2*norm(v,'fro')**2))
    print("inverse, scalar and Abel bounds maximum ratios",np.array2string(rat,precision=5))
    assert max(rat)<=1+1.e-10
def exponents():
    for k in (1,2,5,8,12):
        for L in (200.,1.e4):
            # work with logarithms, absorbing ceiling factors
            assert L/(k+1)+np.log(k+1)+np.log(2)<L
            assert -L/(k+1)+(k+1)*L/1000+(k+2)*np.log(2)+np.log(k+1)<0
            assert k*(L/(k+1)+np.log(2))+np.log(2)<5*L
    for b in (1.01,1.2,2,4):
        for n in (10.,100.,1.e3,1.e7):
            r=2**np.ceil(np.log2((20*n)**(1/b)))
            assert r**b>=20*n*.999999
            assert r<=2*(20*n)**(1/b)+1.e-6
            assert ((2*r)**b)/10>n
    print("logarithmic scale, inverse cutoff and cost checks passed")
if __name__=="__main__":
    print("seed",seed)
    calculations()
    gaussian_test()
    filters()
    exponents()
