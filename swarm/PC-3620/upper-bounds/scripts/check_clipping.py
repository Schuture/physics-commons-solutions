#!/usr/bin/env python3
"""Trimming and Bloch comparison in sampled one dimensional models."""
from check_modulation import *

def H(a):
    return np.conjugate(a).T

def tnorm(q):
    return la.svdvals(q)[0] if q.size else 0.
def moment_poincare():
    n=5
    # Product Haar, periodic trigonometric test. Quadrature exact here
    # for moments up to degree eight.
    J=20
    grid=np.arange(J)*2*np.pi/J
    Z=np.zeros([J]*n)
    A=np.zeros_like(Z)
    f=[]
    for i,a in enumerate([1.,-.8,1.1,.4,.7]):
        V=[1]*n;V[i]=J
        Z+=a*np.sin(grid.reshape(V))
        A+=(a*np.cos(grid.reshape(V)))**2
    B=.2
    F=Z+B*Z**2
    G=np.abs(1+2*B*Z)*np.sqrt(A)
    f=F-F.mean()
    for p in [2,4,8]:
        v=np.mean(abs(f)**p)
        z=(np.mean(abs(f)**(p/2)))**2
        d=(p/2)**2*np.mean(f**(p-2)*G**2)
        test("Poincare recursion",v,z+d)
        test("moment bound",v**(1/p),2*p*np.mean(G**p)**(1/p))
def clip(U,a):
    # C1 saturating cutoff, identity near zero
    y=np.maximum(0.,np.abs(U)-a)
    X=np.sign(U)*np.where(y<a,y*y/(2*a),y-.5*a)
    return -X,-np.minimum(1.,y/a)

def schur(D,U,L):
    n=D.size
    X=np.diag(D)+U
    A=X[np.ix_(L,L)]
    B=X[np.ix_(L,~L)];C=X[np.ix_(~L,~L)]
    return A-B@la.solve(C,H(B),assume_a='her')

def artificial():
    # Fourier-space perturbation with separated low/high cutoffs.
    for n in [30,47,66]:
        M=2*n+1
        k=np.arange(-n,n+1)/10
        s=k[:,None]-k[None,:]
        B=1.2;T=.35;gap=.0001
        for _ in range(4):
            F=lambda z:np.fft.fft(z)/z.size
            C=lambda z:F(z)[(np.arange(M)[:,None]-np.arange(M))%M]
            U=C(.00045*rng.uniform(-1.,1.,M))
            R=C(.00012*rng.uniform(-1.,1.,M))*(abs(s)>B+1.e-9)
            D=k*k-rng.uniform(-T*T/10.,T*T/10.)
            L=abs(k)<=T
            P=abs(k)>B/2.
            r=tnorm(R[:,L]);a=tnorm(U);b=tnorm(R)
            x=schur(D,U+R,L);y=schur(D,U,L)
            test("low Schur difference",tnorm(x-y),16*(2*a+b)*r/B**2+16*(a+b)**3/T**4)
            A=U[:,L][~L,:];W=R[:,L][~L,:]
            delta=1./D[~L,None]
            corr=H(A+W)@((A+W)*delta)-H(A)@(A*delta)
            test("quadratic difference",tnorm(corr),8*(2*a+b)*r/B**2)
            test("sum of remainders",tnorm(x-y+corr),16*(a+b)**3/T**4)
            t=la.eigvalsh(np.diag(D)+U)
            test("inverse of compression",np.min(abs(t)),la.svdvals(y)[-1])
def model(n,P):
    c,u=periodic(n,P);h=2./n
    M=P*10
    x=P*np.arange(M)/M
    ph=u.sol(x).T
    U=c.b-2.*np.cos(ph)@c.d
    t=theta_matrix(c,ph);D=tnorm(t)/np.sqrt(M)
    f=np.fft.fftfreq(M,d=P/M)*2*np.pi
    a=.55*np.max(abs(U))
    R,r=clip(U,a);S,_=clip(U,.25*a)
    p=np.mean(abs(U)>a)
    test("trimming height",abs(U+R),2*a)
    test("exceptional fraction",np.sqrt(p),2*la.norm(S)/a/np.sqrt(M))
    test("Fourier derivative of cut",np.linalg.norm(np.fft.fft(t*r[:,None],axis=0)/M,axis=1),D*np.sqrt(p))
    B=.9;T=.19
    def mask(s):
        x=np.clip(2.-abs(s),0.,1.)
        return x*x*(3.-2.*x)
    m=mask(f/B);K=np.fft.ifft(m)
    test("low pass kernel L1",np.sum(abs(K)),5.)
    test("low pass kernel L2",np.sqrt(np.sum(abs(K)**2)*M),3.*np.sqrt(P*B))
    V=(np.fft.ifft(m*np.fft.fft(R))).real
    A=R-V
    d=np.fft.ifft(m[:,None]*np.fft.fft(t*r[:,None],axis=0),axis=0)
    test("smoothed derivative",np.linalg.norm(d,axis=1),D*la.norm(m))
    test("low high split",abs(U+A),2*a+abs(V))
    test("high-pass spectral zero",abs(np.fft.fft(A)[abs(f)<=B]),1.e-9)
    k=round(M/P/T)
    def loc(z):
        return np.sqrt(sum(np.roll(abs(z)**2,i) for i in range(k))/k).max()
    test("averages of high-pass part",loc(A),loc(R)*(1+sum(abs(K))))
    d0=la.norm(R[:k])
    test("local RMS derivative",la.norm((R[:k]*r[:k])@t[:k])/(np.sqrt(k)*d0) if d0>0. else 0.,D*np.sqrt(M/k))
    low=np.where(abs(f)<=T)[0]
    Z=np.exp(1.j*np.outer(x,f[low]))
    test("low momentum multiplication",tnorm(A[:,None]*Z)/np.sqrt(M),2.*loc(A))
    R2=la.norm(A)/np.sqrt(M)
    print("N=%2d L=%4d L2(U) %.5f sup %.5f -> %.5f, RMS edit %.6f"%(n,P,la.norm(U)/np.sqrt(M),np.max(abs(U)),np.max(abs(U+A)),R2))
    for b in [0.,.27,.5]:
        # Compress around energies <= 4 and retain tails to momentum 5
        I=np.arange(-int(P*.95),int(P*.95)+1)
        p0=(I+b)*2*np.pi/P
        idx=(I[:,None]-I)%M
        H0=np.diag(p0*p0)+np.fft.fft(U)[idx]/M
        X=np.fft.fft(A)[idx]/M
        w,G=la.eigh(H0)
        lo=(w>=.07)&(w<=4.)
        a1=G[:,lo]
        hi=abs(p0)>5.
        aa=abs(a1[~hi]).sum(axis=0)
        tail=np.linalg.norm(a1[hi],axis=0)
        test("Bloch far kinetic tails",tail,np.max(abs(U))/20)
        Y=H(a1)@X@a1
        Vsup=abs(np.fft.fft(A)/M).max()
        bound=Vsup*aa[None,:]*aa[:,None]+R2*(tail[:,None]*aa[None,:]+aa[:,None]*tail[None,:])+np.max(abs(A))*tail[:,None]*tail[None,:]
        test("Bloch perturbation elements",abs(Y),bound+1.e-12)
        for E in c.c[(c.c>.2)&(c.c<1.6)]:
            d=abs(w[lo]-E)
            test("sample eigenvalue separation",h*.1,d)
            test("local count",np.sum(d<h),10*P*h)
            test("resolvent weights",np.sum(1/d),100*P*np.log(2*n))
            B0=H(G[:,~lo])@X@a1
            DH=np.diag(w[~lo]-E)+H(G[:,~lo])@X@G[:,~lo]
            Z=H(B0)@la.solve(DH,B0,assume_a='her')
            test("Schur matrix bound",abs(Z),np.outer(la.norm(B0,axis=0),la.norm(B0,axis=0))/la.svdvals(DH)[-1]+1.e-12)
            m=(Y-Z)/np.sqrt(d[None,:]*d[:,None])
            test("weighted Schur bound",tnorm(m),np.max(abs(Y-Z))*sum(1/d))
            D1=abs(w[lo]-E)**-.5
            test("weighted inverse margin",max(0.,1.-tnorm(m)),la.svdvals(np.diag(np.sign(w[lo]-E))+m)[-1])
if __name__=="__main__":
    moment_poincare()
    artificial()
    for n in [3,5,8]:model(n,n*40)
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
