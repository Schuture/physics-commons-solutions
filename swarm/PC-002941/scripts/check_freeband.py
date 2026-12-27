"""Independent small tests for Sections 4J--4L.  Ordinary numerical checks only."""
import numpy as np
from stealth import cutoff
import math
rng=np.random.default_rng(29410315)
m=32
q=m-4
delta=.03
b=.004
lam=20.
g=b*lam/(1+m*b*lam)
i=np.arange(m)
gray=i^(i>>1)
F=np.array([[(-1.)**(int(j&k).bit_count()) for k in i] for j in gray])
v=F[:,[1,2,4]]/np.sqrt(3.)
r=np.delete(F,[0,1,2,4],axis=1)/np.sqrt(q)
D0=1/6+delta**2/q-m*b/6+m*m*b*b/12
base=(i+.5)/m

def norm(a):return float(np.max(np.abs(a)))

def sphere(n,d):
    z=rng.normal(size=(n,d))
    return z/np.linalg.norm(z,axis=1)[:,None]

def anchors(u):
    l=rng.integers(m,size=len(u))
    w=u@v.T
    mask=i[None,:]==l[:,None]
    a=np.argmax(w-10*mask,axis=1)
    b=np.argmin(w+10*mask,axis=1)
    return (np.arange(len(u)),a),(np.arange(len(u)),b),l

def check_frames():
    print('m, q, largest |r_i.r_j| offdiagonal, adjacent bound')
    print(m,q,norm(r@r.T-np.eye(m)),np.max(np.linalg.norm(v-np.roll(v,1,axis=0),axis=1)))
    assert norm(v.T@r)<1.e-13 and norm(F.T@F-m*np.eye(m))<1.e-12
    assert norm(r@r.T-np.eye(m))<=4/q+1.e-13
    u=sphere(75000,3)
    d=.5*(u@v.T)+delta*(sphere(len(u),q)@r.T)
    ac,bc,l=anchors(u)
    err=norm(d.mean(1))
    err2=norm(np.mean(d*d,1)-1/12-delta**2/q)
    print('centroid, sphere invariant, min anchor spread, min internal spacing x m',
          err,err2,min(d[ac]-d[bc]),np.min(1+np.diff(d,axis=1)))
    assert max(err,err2)<1.e-12 and min(d[ac]-d[bc])>=1./np.sqrt(3)-2*delta
    d2=.5*(u@v.T)+delta*(sphere(len(u),q)@r.T)
    z=np.exp(2j*np.pi*(base+d/m))
    z2=np.exp(2j*np.pi*(base+d2/m))
    t=np.ones_like(z)
    t2=t.copy()
    dif=[]
    for j in range(1,43):
        t*=z
        t2*=z2
        if j in [1,2,16,32,41]:print('sample aggregate harmonic, abs value',j,abs(t.mean()))
        x=(t-t2).mean(axis=1)
        dif.extend([x.real,x.imag])
    V=np.stack(dif,axis=-1)
    e=np.linalg.eigvalsh(V.T@V/len(u)) # sqrt(2) real normalized cancels 1/2 from paired draws
    print('truncated conditional covariance form 84x84 min, median, max',e[0],np.median(e),e[-1])
    assert e[0]>0.

def corrected(d,ac,bc,K,B):
    n=len(d)
    t=2*np.pi*np.fft.fftfreq(n)
    C=np.zeros(n)
    for k in range(30):
        z=d.copy()
        H=d[ac]+d[bc]+m*m*C
        gap2=2.*(d[ac]**2+d[bc]**2+m*B)-H*H
        assert np.min(gap2)>.02
        z[ac]=(H+np.sqrt(gap2))/2.
        z[bc]=H-z[ac]
        L=base+z/m-.5
        term=np.zeros(n,complex)
        for j in range(16,1,-1):
            term=(term+np.fft.fft((L**j).mean(1))/math.factorial(j))*(-1j*t)
        C1=-np.fft.ifft(cutoff(t,K)*term).real
        if norm(C-C1)<5.e-17:break
        C=C1
    assert k<29
    gap=[abs(np.exp(-1j*r0*(L+.5+np.arange(n)[:,None])).mean())
                        for r0 in t[(t>0)&(t<K)]]
    assert norm((z*z-d*d).mean(axis=1)-B)<2.e-15 and max(gap)<2.e-12
    return L,C,max(gap),norm(z-d)

def premultiply(L,p,K):
    n=len(L)
    t=2*np.pi*np.fft.fftfreq(n)
    y=np.exp(1j*t)
    ph=np.exp(-1j*p)
    rr=np.exp(2j*p)
    f=np.sinc(b*p/np.pi)
    wf=m*ph*(f-np.sinc(p/np.pi))/(2j*p)*rr/(1.-rr)
    v0=np.zeros(n,complex)
    for j in range(2,17):
        g0=((2*p)**(j-1)-cutoff(t,K)*t**(j-1))/(y-rr)
        v0+=-m*ph*f*rr*(-1j)**(j-1)*g0*np.fft.fft((L**j).mean(1))/math.factorial(j)
    U=wf+np.fft.ifft(v0)
    X=m*ph*(f*np.exp(-2j*p*L).mean(axis=1)-np.sinc(p/np.pi))/(2j*p)
    assert norm(np.roll(U,-1)-rr*(U+X))<1.e-9
    p=np.longdouble(p)
    w=-np.longdouble(g)*p*p
    E=p*p+m*w
    inc=E-w/b
    def seg(h,z=E):
        z0=np.sqrt(z)
        co=np.cos(z0*h)
        si=np.sin(z0*h)
        return np.stack([np.stack([co,p*si/z0],-1),np.stack([-z0*si/p,co],-1)],-2)
    def up(v):
        a=abs(v)
        u=v*np.sinh(a)/a
        return np.stack([np.stack([np.cosh(a),u],-1),np.stack([u.conj(),np.cosh(a)],-1)],-2)
    L=L.astype(np.longdouble)
    A=seg(L[:,0]+.5-b/2)
    I=seg(np.longdouble(b),inc)
    for j in range(m):
        if j>0:A=seg(L[:,j]-L[:,j-1]-b)@A
        A=I@A
    A=seg(.5-L[:,-1]-b/2)@A
    C=np.array([[1.,1.],[1j,-1j]],dtype=np.clongdouble)
    M=up(-w*np.roll(U,-1))@C.conj().T@A@C@up(w*U)/2
    return (M*np.exp(-1j*p))[...,0,1]*2*p/(1j*w*w)

def transfer_test():
    n=512
    t=np.arange(n)*2*np.pi/n
    # Fixed finite input for this scaling check.
    U=np.stack([np.cos(t),np.sin(t),np.zeros(n)],1)
    d=.5*U@v.T+delta*sphere(n,q)@r.T
    a,c,l=anchors(U)
    print('K, centroid/K, largest displacement, gap, coefficient/K error, control derivative error')
    for K in (.20,.10,.05,.025):
        L,C,err,size=corrected(d,a,c,K,0.)
        val=premultiply(L,K/6,K)
        h=.00005
        y=np.cos(3*t)
        L1,*_=corrected(d,a,c,K,h*y)
        der=(premultiply(L1,K/6,K)-val)/h
        print(K,norm(C)/K,size,err,norm(val-D0)/K,norm(der-y))
        assert norm(der-y)<.1 and norm(val-D0)<.3*K

def scaled_test():
    print('scaled projection, integral tail, Newton exponents')
    for K in (.2,.1,.05,.025,.0125):
        m=8192
        t=2*np.pi*np.fft.fftfreq(m)
        f=cutoff(t,K)
        z=np.fft.fft(f)/m
        print(K,norm(z)/K,np.sum(abs(z)),np.sum(abs(z))/(m*K))
        assert norm(z)<K and np.sum(abs(z))<4.
    A=10
    R=8000
    L=36
    a=-A+L*(A+300+60)/R
    print('Newton low, quadratic, high-growth exponents',a,2*a,60+300+L+1)
    assert 2*a<-15 and 60+300+L+1<450

if __name__=='__main__':
    check_frames()
    transfer_test()
    scaled_test()
