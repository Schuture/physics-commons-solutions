"""Small-matrix T-system, integral equations, wedge and dilogarithm checks."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import spence
from scipy.integrate import quad
from functools import lru_cache
from math import pi,log
from fusion import spins, kron, swap, err, mx

def interval(r,m):
    return abs(r-m)/2+np.arange(1,min(r,m)+1)

@lru_cache(None)
def pair(r,m):
    a,b=abs(r-m)/2,(r+m)/2
    x=sum(kron(u,v) for u,v in zip(spins(r),spins(m))).real
    w,U=eigh(x)
    proj={}
    for l in np.arange(a,b+.1):
        e=(l*(l+1)-r/2*(r/2+1)-m/2*(m/2+1))/2
        v=U[:,abs(w-e)<1.e-8]
        proj[l]=v@v.T
    return proj
def R(r,m,z):
    b=(r+m)/2
    j=interval(r,m)
    return sum((-1)**int(b-l)*np.prod(np.where(j<=l,j-z,j+z))*proj
                 for l,proj in pair(r,m).items())
def phi(r,m,z):
    return np.prod(interval(r,m)**2-z**2)
def T(r,m,z):
    d=m+1
    t=R(r,m,z).reshape(r+1,d,r+1,d).transpose(0,2,1,3)
    x=np.einsum('abij,bckl->acikjl',t,t,optimize=True)
    A=x.reshape(r+1,r+1,d*d,d*d)
    return np.einsum('abij,bakl->ikjl',A,A,optimize=True).reshape(d**4,d**4)
def local(r,m):
    a,b=abs(r-m)/2,(r+m)/2
    A=[kron(u,np.eye(m+1)) for u in spins(r)]
    B=[kron(np.eye(r+1),v) for v in spins(m)]
    eye=np.eye((r+1)*(m+1))
    sig=[2*X for X in spins(1)]
    S=sum(kron(x,y) for x,y in zip(sig,A))
    P=sum(kron(x,y) for x,y in zip(sig,B))
    ei=np.eye(2*len(eye))
    C=kron(np.fliplr(np.eye(r+1))@np.diag((-1)**np.arange(r+1)),np.eye(m+1))
    errors=[]
    for z in [.23+.87j,.7-.32j]:
        u=.36+.42j
        V=R(r,m,z)
        G=kron(np.eye(2),V)
        left=G@((u-z)*ei+S)@(u*ei+P)
        right=(u*ei+P)@((u-z)*ei+S)@G
        bar=C@V.reshape(r+1,m+1,r+1,m+1).transpose(2,1,0,3).reshape(V.shape)@C.T
        errors.extend([err(left,right),err(bar,(-1)**min(m,r)*R(r,m,1-z)),
                       err(V@R(r,m,-z),phi(r,m,z)*eye)])
    for l in np.arange(a+1,b+.1):
        pl=pair(r,m)[l]
        ql=pair(r,m)[l-1]
        dl=(l*l-a*a)*((b+1)**2-l*l)/(4*l*(2*l+1))
        errors.append(err(pl@sum(x@ql@x for x in A)@pl,dl*pl))
    return max(errors)
def integral(fun):
    return sum(quad(fun,x,y,epsabs=1.e-10,limit=200)[0]
                  for x,y in [(-14,-1),(-1,0),(0,1),(1,14)])
def fctr(r,m,y):
    j=interval(r,m)
    return .5*log(phi(r,m,1j*y).real)+quad(
        lambda t: np.exp(-j*t).sum()*np.cos(t*y)*(1-1/np.cosh(t/2))/t,0,55)[0]
def L(x):
    if x<1.e-14: return 0.
    if x>1-1.e-14: return pi*pi/6
    return spence(1-x)+log(x)*np.log1p(-x)/2

def main():
    print('m    local   commutator  strip bound   fusion   integral eq.   scalar source')
    for m in range(1,4):
        testN=4
        c=(m+1)**testN
        t=T(m,m,.5)
        w,q=eigh(t)
        omega=q[:,np.argmax(abs(w))]
        rmax=5
        z=.19+.35j
        closures=[]
        measures=[]
        for r in range(rmax+1):
            # Interpolate the ground polynomial on the real angle line.
            b=testN*min(r,m)
            n=2*b+1
            theta=2*pi*np.arange(n)/n
            def eval0(t):
                a=T(r,m,1j*np.tan(t))*(np.cos(t)**b)
                return omega@a@omega
            coeff=np.fft.fft([eval0(q0) for q0 in theta])/n
            def ratio(y,coeff=coeff,r=r,n=n):
                t0=np.arctan(y)
                val=coeff@np.exp(2j*pi*np.fft.fftfreq(n)*n*t0/(2*pi))
                den=np.prod(interval(r,m)**2*np.cos(t0)**2+np.sin(t0)**2)
                return abs(val)**2/den**testN
            closures.append(ratio)
            yy=[.05,.44,1.7,4.2,11.]
            assert min(map(ratio,yy))>=1-1.e-8
            assert max(map(ratio,yy))<=(r+1)**2+1.e-8
            if r==0 or r==rmax: continue
            a=T(r,m,z)
            peak=abs(omega@a@omega)/np.linalg.norm(a,2)
            f=T(r,m,z)@T(r,m,z+1)
            g=phi(r,m,z)**testN*np.eye(c)+(z if r==m else 1)**testN*(
                                           T(r+1,m,z+.5)@T(r-1,m,z+.5))
            y=.53
            scalar=fctr(r+1,m,y)+fctr(r-1,m,y)-np.log(phi(r,m,1j*y).real)
            if r==m: scalar+=log(y)-log(np.tanh(pi*y/2))
            measures.append([local(r,m),err(t@a,a@t),abs(peak-1),err(f,g),0,abs(scalar)])
        for r in range(1,rmax):
            y=.61
            lhs=np.log(closures[r](y)-1)
            rhs=integral(lambda w0:(np.log(closures[r-1](w0))+np.log(closures[r+1](w0)))/
                                   (2*np.cosh(pi*(w0-y))))
            if r==m: rhs+=4*log(np.tanh(pi*y/2))
            measures[r-1][4]=abs(lhs-rhs)
        print(m,np.array2string(np.max(measures,axis=0),precision=2))
        assert np.max(measures)<1.e-7
    print('polygon dilogarithm, regular and irregular')
    rng=np.random.default_rng(53)
    for p in range(3,18):
        theta=pi/p
        s0=sum(L((np.sin(theta)/np.sin(j*theta))**2) for j in range(1,p-1))
        goal=3*(p-2)/p*L(1)
        xx=np.sort(rng.uniform(0,1,p))
        # independent wedge test in formal variables for all p edges
        e=np.zeros((p,p,p*p))
        for i in range(p):
            for j in range(i):
                e[i,j,i*p+j]=e[j,i,i*p+j]=1.
        skew=np.zeros((p*p,p*p))
        val=0.
        for i in range(p):
            for j in range(i):
                a=(i+1)%p
                b=(j+1)%p
                if j==a or i==b:continue
                z=abs((xx[a]-xx[i])*(xx[b]-xx[j])/((xx[i]-xx[j])*(xx[a]-xx[b])))
                val+=L(z)
                X=e[i,a]+e[j,b]-e[i,j]-e[a,b]
                Y=e[i,b]+e[j,a]-e[i,j]-e[a,b]
                skew+=np.outer(X,Y)-np.outer(Y,X)
        assert mx(skew)==0.
        assert abs(val-(p-3)*L(1))<1.e-10 and abs(s0-goal)<1.e-10
        if p<10 or p%3==0:print(f'{p:2}  {s0/L(1):.10f}   {val/L(1):.10f}   {mx(skew):.0f}')
    print('PASS')
if __name__=='__main__':
    main()

