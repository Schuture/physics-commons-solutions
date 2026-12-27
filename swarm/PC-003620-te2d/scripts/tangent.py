"""Numerical diagnostics for the sharper TE stability estimate.
Test mixed coefficients, two-degeneracy identity, lag counts, filtered weights,
product rule on compressed matrices and high-energy elimination."""
import numpy as np
import scipy.linalg as la
import math
from flow import deform,chk,ratios
pi=np.pi
rng=np.random.default_rng(3750985)
def tangent():
    # Algebra before the energy cut, both deformed and undeformed radii.
    for _ in range(100):
        p=rng.normal(size=(561,2))
        q=rng.normal(size=(561,2))
        Q=rng.normal(size=(561,2))
        y=p-q-Q
        dot=lambda a,b:(a*b).sum(axis=-1)
        norm=lambda a:dot(a,a)
        a=norm(p-q);b=norm(y+q)
        C=-dot(p,y)+.5*dot(q,p-y)
        G=.5*norm(Q)+norm(q)+.25*(norm(p)+norm(y))-.75*(a+b)
        chk('mixed multiplier identity',max(abs(C-G)),1.e-11)
        chk('two squared radii',max(abs(a+b-norm(p)-norm(y)+2*dot(q,Q))),1.e-11)
    q=1+1j
    for al in [0,1.e-8,1.e-5,.001,.01]:
        for s in [1.,-1.]:
            p=(1+s*1.e-3*al)*np.exp(1j*s*al)
            y=1j*np.exp(-1j*al*s)
            Q=p-y-q
            r=abs(p-q)**2;u=abs(y+q)**2
            C=-np.real(p*y.conjugate())+.5*np.real(q*(p-y).conjugate())
            chk('tangent cancellation',abs(C),8*al)
            chk('tangent radii',abs(r-1)+abs(u-5),7*al)
    print('Mixed Fourier identity and double degeneracy passed.')

def geometry(N):
    h=pi/N
    f=lambda x:deform(x,h)
    r=np.sqrt(1+.259*h*h)
    t=np.arange(2*N)*h
    z=r*np.exp(1j*f(t))
    z=h*h*1.e-7*(np.rint(z.real/(h*h*1.e-7))+1j*np.rint(z.imag/(h*h*1.e-7)))
    q=z[0]+z[N//2]
    centers=[1-q,1+q,-1+q,-1-q,1j-q,1j+q,1j*1.0001-q,1.465+0j,-1.7j,.5j]
    centers.extend(np.exp(2j*pi*rng.random(8))-q)
    hits=0;groups=0
    for M in (1,2,4,8,16,32,64):
        if 2*M>N:continue
        shift=z[:,None]+np.roll(z[:,None]+np.zeros((1,M)),0,0)[(np.arange(2*N)[:,None]+np.arange(M,2*M))%(2*N),np.arange(M)]
        for a in centers:
            d=abs(abs(a-shift)**2-1)/h**2
            for T in [1.,8.,81.,400.]:
                count=np.count_nonzero(d<=T)
                chk('group count',count/M,1.e6*np.sqrt(T)*(1+math.log(2*T)))
                hits+=count;groups+=1
                if M*h>.06 or T*h*h>.01:continue
                rho=abs(a)**2
                sig=min(abs(rho-1),abs(rho-5))
                if sig<.25:continue
                G=np.argwhere(d<=T)
                if not len(G):continue
                midpoint=(2*G[:,0]+G[:,1]+M)%(4*N)
                _,counts=np.unique(midpoint,return_counts=True)
                chk('midpoint count',len(counts),1.e3*(1+(T*h+M*M*h)/np.sqrt(sig)))
                chk('lag count at a midpoint',max(counts),1.e3*(1+T/(M*sig)))
    print('N',N,'observed rectangular tests',groups,'hits',hits)
def midpoint_test():
    # Differentiate in d^2 algebraically. Use a moderate deformation and small h.
    for N in [10001,100001,1000001,10000001]:
        h=pi/N
        d0=h**.1
        q=np.r_[np.linspace(pi/2-d0,pi/2+d0,5001),rng.uniform(-pi,pi,5000)]
        d=rng.uniform(1.e-4,.02,len(q))
        r=np.sqrt(1+.259*h*h)
        f=lambda v:deform(v,h)
        def fp(x):
            dist=np.asarray(x)%pi-pi/2
            u=np.clip(2*np.abs(dist)/d0-1,0.,1.)
            return 1+h/d0*6*u*(u-1)*np.sign(dist)
        a=.5*(f(q+d)+f(q-d));b=.5*(f(q+d)-f(q-d))
        ad=.25*(fp(q+d)-fp(q-d))/d
        bd=.25*(fp(q+d)+fp(q-d))/d
        rad=2*r*np.cos(b);rd=-2*r*np.sin(b)*bd
        chk('mean angle displacement',max(abs(a-f(q))/(h**.8*d*d)),12)
        chk('mean angle derivative',max(abs(ad)),12*h**.8)
        chk('radius variation',max(abs(rd+1)/(h**.9+d*d)),20)
        u=np.exp(1j*rng.uniform(0,2*pi,len(q)))
        p=rad*np.exp(1j*a)+u
        deriv=-2*np.real(np.conj(u)*np.exp(1j*a)*(rd+1j*rad*ad))
        chk('crossing derivative',max(abs(deriv-.5*(abs(p)**2-5))/(d**2+h**.8)),300)
        k=np.abs(p)**2
        sl=2*np.abs(p)*rad
        cos=(k+rad**2-1)/sl
        chk('comparison cosine',max(abs(cos-(k+3)/(4*np.abs(p)))/(h**2+d**2)),20)
    print('Derivative and midpoint geometry passed.')


def forms():
    # Exact product rule on smooth finite Fourier sums sampled without aliasing.
    t=np.arange(48)*2*pi/48
    x,y=np.meshgrid(t,t)
    def sample(J,s):
        return sum(np.exp(1j*(u*x+v*y))*rng.normal() for u,v in
                   rng.integers(-J,J+1,size=(s,2)))
    def grad(u):
        j=np.fft.fftfreq(48)*48
        return np.array([np.fft.ifft2(np.fft.fft2(u)*1j*b) for b in [j[None,:],j[:,None]]])
    def lap(u):
        j=np.fft.fftfreq(48)*48
        return np.fft.ifft2(-np.fft.fft2(u)*(j[None,:]**2+j[:,None]**2))
    def mul(u,v):return (grad(u).conj()*grad(v)).sum(0)
    def norm(u):return np.sqrt(np.mean(abs(u)**2+mul(u,u).real))
    for eps in [.02,.008,.002]:
        for i in range(10):
            X=np.real(sample(3,20));X*=.6*eps/np.max(abs(X))
            R=np.cos(x+y)+.3*np.sin(x-y)+.02*np.cos(2*x+y)
            Y=eps**(4/3)*R*.3
            a=1/(1+X);b=1/(1+X-Y)
            E=1+.1*eps
            u=sample(3,17);v=sample(4,7)
            def L(A,u,v):return np.mean(A*mul(u,v)-E*u.conj()*v)
            residual=L(b,(1-.5*Y)*u,v)-L(a,u,(1+.5*Y)*v)
            residual-=.5*np.mean((2*E*Y+lap(Y))*u.conj()*v)
            mixed=np.mean(-X*Y*mul(u,v)+.5*X*(grad(Y)*grad(u.conj()*v)).sum(0))
            chk('TE mixed terms',abs(residual-mixed),1.e2*eps**(8/3)*norm(u)*norm(v))
            # Direct Fourier verification of the mixed symbol.
            def coeff(w):
                vals=np.fft.fft2(w)/w.size
                return {tuple((z+24)%48-24):vals[tuple(z)] for z in np.argwhere(abs(vals)>1.e-12)}
            U,V,H,K=map(coeff,[u,v,X,Y])
            acc=0
            for pp,r in U.items():
                p=np.asarray(pp)
                for yy,w in V.items():
                    b0=np.asarray(yy)
                    for qq,g in K.items():
                        q=np.asarray(qq)
                        c=-p@b0+.5*q@(p-b0)
                        acc+=r.conjugate()*w*g*H.get(tuple(p-b0-q),0)*c
            chk('Fourier bilinear cancellation',abs(mixed-acc),1.e-11)
    print('Mixed form comparison passed.')
def high():
    for n in [7,25,91]:
        T=10.
        d=np.linspace(-2,2,n)
        d[n//2]=.04
        d[3*n//5:]=rng.uniform(50,100,n-3*n//5)
        a=rng.normal(size=(n,n))
        a=(a+a.T)/(100*n)
        A=np.diag(d)+a
        W=np.sqrt(1+abs(d))
        B=A/W[:,None]/W[None,:]
        H=abs(d)>T
        b=la.eigvalsh(A)
        R=la.inv(A)
        dis=min(abs(b))
        chk('weighted high inverse',la.norm(la.inv(B[H][:,H]),2),2.)
        chk('resolvent control',la.norm(W[:,None]*R,2)*min(dis,1),10*np.sqrt(T))
    for s in [1/32,1/64,1/128]:
        val=0
        for k in range(40):
            for l in range(40):
                val+=min((k+1)**.5*(l+1)**.5*2**(-.25*(k+l)),
                         (2**(-.25*(k+l)))*2**(.01*(k+l)))
        chk('energy shell summation',val,1.e4)
        for N in [100,10000]:
            h=pi/N
            v=np.array([max(1/2**k,2**k*h) for k in range(math.floor(math.log2(1/h))+1)])
            chk('lag powers',np.sum(v**s),4/(s*math.log(2)))
    print('High block and summation passed.')
if __name__=='__main__':
    tangent();midpoint_test()
    for N in [193,769,3073]:geometry(N)
    forms();high()
    for k,v in sorted(ratios.items()):print('%-36s largest ratio %.8g'%(k,v))

