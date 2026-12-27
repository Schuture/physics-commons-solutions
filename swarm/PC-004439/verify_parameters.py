#!/usr/bin/env python3
"""Numerical checks for simultaneous parameter estimates. All bounds are proved separately."""
import math
import itertools
from math import pi, exp, log, cos, sqrt, ceil
import numpy as np
from numpy.linalg import norm
from scipy.special import comb
from verify_hierarchy import eigen, unitary, tensor, Z, Id

seed=443936
rng=np.random.default_rng(seed)

def finite_pencil():
    worst=np.zeros(5)
    worst_laurent=0.
    for n in (1,2,3):
        D=1<<n
        h=rng.uniform(-pi,pi,n)
        J=rng.uniform(.1,.46,n-1)
        A=tensor([Z]+[Id]*(n-1))
        U=unitary(h,J,np.full(n,.16))
        # Vectorized Heisenberg action, column-major convention.
        F=np.kron(U.T,U.conj().T)
        z,W=eigen(U)
        ratios=(z.conj()[:,None]*z[None,:])
        sel=~np.eye(D,dtype=bool)
        B=W.conj().T@A@W
        k=np.zeros_like(B)
        k[sel]=B[sel]/(1-ratios[sel])
        K=W@k@W.conj().T
        T=W@np.diag(np.diag(B))@W.conj().T
        flat=lambda x:x.reshape(-1,order='F')
        # Cramer's rule coefficient extraction on the resolvent circle.
        y0=.5*abs(1-ratios[sel]).min()
        L=2*D**2+3
        yy=y0*np.exp(2j*pi*np.arange(L)/L)
        eye=np.eye(D*D,dtype='complex128')
        dets=[]
        acts=[]
        for y in yy:
            C=eye-(1-y)*F
            det=np.linalg.det(C)
            dets.append(det)
            acts.append(y*det*np.linalg.solve(C,flat(A)))
        ds=np.fft.fft(dets)/L
        acts=np.fft.fft(acts,axis=0)/L
        T1=acts[D]/ds[D]
        K1=(acts[D+1]-T1*ds[D+1])/(y0*ds[D])
        error=[norm(T1-flat(T)),norm(K1-flat(K))/(1+norm(K)),norm((eye-F)@flat(K)-flat(A-T))]
        # Geometric tail and the initial high power operator test.
        worstgeometric=0.
        for N in (1,3,91,17773):
            C=np.zeros_like(B)
            C[sel]=B[sel]*(1-ratios[sel]**N)/(1-ratios[sel])
            ratio=norm(C)/(2*norm(K))
            worstgeometric=max(worstgeometric,ratio)
            assert ratio<=1+1e-8
        m=n+2
        loss=T-A
        track=np.linalg.eigvalsh(loss)
        f=(np.sum(track**(2*m)))**(.5/m)
        ratio=f/norm(loss,2)
        assert 1-1e-8<=ratio<=2**(.5*n/m)+1e-8
        worst=np.maximum(worst,error+[worstgeometric,ratio])
        if n<=2:
            # At fixed y the degree of a D² determinant is at most 2nD².
            deg=2*n*D*D
            M=4*deg+3
            values=[]
            for u in np.arange(M)*2*pi/M:
                V=unitary(h,J,np.full(n,u))
                values.append(np.linalg.det(eye-.9*np.kron(V.T,V.conj().T)))
            spec=abs(np.fft.fft(values))
            worst_laurent=max(worst_laurent,max(spec[deg+1:-deg])/max(spec))
    assert max(worst[:3])<1e-7 and worst_laurent<1e-9
    print("resolvent constant, first coeff, equation errors",*(f"{x:.3g}" for x in worst[:3]))
    print("geometric bound, Schatten to operator ratios %.6f %.6f, Laurent leakage %.3g"%(worst[3],worst[4],worst_laurent))

def polys():
    qC=np.polynomial.chebyshev
    worst=0
    maxerr=0
    maxell=0
    left,right=1.05,2.3
    mid=(left+right)/2
    l=(right-left)/2
    m=18
    for zeta in (.05,.22,.51,.9,1.51,1.99,3.3,6.2):
        rho=exp(.3/(1+zeta))
        theta=np.linspace(-pi,pi,3001)
        w=rho*np.exp(1j*theta)
        T=mid+l*(w+1/w)/2
        assert abs(zeta*T.imag).max()<pi/2
        test=lambda t:np.exp(1-np.exp(zeta*t))
        maxell=max(maxell,max(abs(test(T))))
        c=qC.chebinterpolate(lambda u:test(mid+l*u),200)
        x=np.linspace(-1.,1.,2001)
        approx=qC.chebval(x,c[:m+1])
        diff=abs(approx-test(mid+l*x)).max()
        bound=2*math.e*rho**(-m)/(rho-1)
        assert diff<=bound and np.all(abs(c[1:26])<2*math.e*rho**(-np.arange(1,26)))
        worst=max(worst,diff/bound)
        maxerr=max(maxerr,diff)
    assert maxell<math.e
    # Rational unitary replacing angle a by a polynomial approximating tan(a/2).
    # Test Cayley conversion with an extra small perturbation.
    errors=[]
    for a in np.linspace(-1.2,1.2,102):
        u=np.tan(a/2)+.0004
        r=(1-1j*u)/(1+1j*u)
        assert abs(abs(r)-1)<1e-14
        errors.append(abs(np.exp(-1j*a)-r))
    assert max(errors)<=.0008
    print("elliptic maximum %.5g, degree %d approximation error %.4g, tail fraction %.3g, Cayley error %.6g"%(maxell,m,maxerr,worst,max(errors)))
    # Join estimates use triangle inequalities only and no assumption on the gap.
    n=3
    h=rng.uniform(-pi,pi,n)
    A=tensor([Id,Z,Id])
    q=1e-6
    old=unitary(h,[.1,0.],np.repeat(.2,n))
    new=unitary(h,[.1+q/2,q],np.repeat(.2+q/3,n))
    diff=norm(old-new,2)
    assert diff<=3*q
    N0=201
    def means(U):
        z,V=eigen(U)
        b=V.conj().T@A@V
        y=z.conj()[:,None]*z[None,:]
        off=~np.eye(len(z),dtype=bool)
        K=np.zeros_like(b); K[off]=b[off]/(1-y[off])
        def S(N):
            c=np.diag(np.diag(b))
            if N: c[off]=K[off]*(1-y[off]**N)/N
            return V@c@V.conj().T
        return S,norm(K)
    s1,k1=means(old); s2,k2=means(new)
    limit=N0*diff+4*(k1+k2)/N0
    mx=max(norm(s1(n)-s2(n),2) for n in (1,200,N0,380,700000,None))
    assert mx<limit
    print("matrix join %.6g, comparison bound %.6g"%(mx,limit))

def geometry():
    # Hidden islands with no facet intersections. Critical counts after perturbation.
    # p=(poly(x))^2+(poly(y))^2-r^2, roots centered in selected grid cells.
    from numpy.polynomial import Polynomial as Pol
    a=np.array([-0.76,-0.26,.34,.74])
    f=Pol.fromroots(a)
    w=f*f
    d=w.degree()
    m=20
    pts=np.linspace(-1,1,m+1)
    eps=.0006
    assert np.min(abs(f(pts)))>eps
    interior=sum((x<a).any() and (a<x+.1).any() and ((a>x)&(a<x+.1)).any() for x in pts[:-1])**2
    assert interior==len(a)**2
    pert=w.deriv()+Pol([0.]*d+[1.e-10*(d+1)])
    cr=pert.roots()
    real=cr.real[(abs(cr.imag)<1e-6)&(abs(cr.real)<1)]
    assert interior<=len(real)**2<=d**2
    for c in a:
        assert min(abs(real-c))<1.e-4
    print("islands without facet zeros",interior,"critical points in square",len(real)**2,"degree bound",d**2)
    x=np.linspace(-1,1,200001)
    a=Pol([.3,2,-.12,-5.2,1.11,2.9])
    b=Pol([.014,.2,1])
    num=a.deriv()*b-a*b.deriv()
    values=a(x)/b(x)
    deriv=num(x)/b(x)**2
    maxratio=0
    for t,u in itertools.product((.1,.8,5.,10.),(3,10,50,200)):
        length=np.count_nonzero((abs(values)<=t)&(abs(deriv)>u*t))*2/len(x)
        budget=2*(num.degree()+b.degree()+1)/u
        assert length<budget
        maxratio=max(maxratio,length/budget)
    # Tensor grid translated in 2D for smooth cutoff trigonometric bump example.
    step=0.001
    grid=np.arange(-3,3+step/2,step)
    bump=np.zeros_like(grid)
    bump[abs(grid)<1]=np.exp(-1/(1-grid[abs(grid)<1]**2))
    bump/=bump.sum()
    cutoff=np.convolve((abs(grid)<=1.25).astype(float),bump,'same')
    assert np.max(abs(cutoff[abs(grid)<.24]-1))<1e-10 and np.max(abs(cutoff[abs(grid)>2.26]))==0
    print("clipped derivative worst length ratio %.5f, plateau error %.3g"%(maxratio,max(abs(cutoff[abs(grid)<.24]-1))))

def probability():
    # Independent color classes, Bernoulli mgf bound. The proof covers arbitrary dependencies across colors.
    worst=0
    tail=0
    for p in (.013,.05,.29,.68):
        for m in (5,15,50,120):
            k=np.arange(m+1)
            pm=comb(m,k)*p**k*(1-p)**(m-k)
            for q in (.1,.18,.25):
                v=q/2
                mgf=(1-p)*exp(-v*p)+p*exp(v*(1-p))
                worst=max(worst,mgf/exp(v*v))
                tail=max(tail,pm[k>(p+q)*m].sum()*exp(m*q*q/4))
    assert worst<=1 and tail<=1
    print("mgf ratio %.6g, single color tail ratio %.6g"%(worst,tail))
    # Count vs entropy, checked only on log scale.
    for al in (.2,.46,.81,.95):
        b=(1+1/al)/2
        a=(b+1)/2
        assert 1<a<b<1/al
        # For R chosen so R^(a-1)>=1e6, even a large linear log-cost is absorbed.
        Rlog=log(2e6)/(a-1)
        assert exp((a-1)*Rlog)>1.e6
        assert .1*(1-2*al/(1+al))>0
        assert a/b<1
    print("exponents and entropy comparisons ok")

if __name__=="__main__":
    print("seed",seed)
    finite_pencil()
    polys()
    geometry()
    probability()
