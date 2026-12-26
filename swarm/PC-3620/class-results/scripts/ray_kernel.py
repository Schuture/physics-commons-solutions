"""Finite oscillator tests of dyadic kernel, phase and coherent-state estimates."""
import os
for s in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm
from scipy.special import roots_legendre

def quadrature(r):
    # Compactly supported time bump. Coordinates are scaled by r.
    n=int(32+1.6*r)
    uc,wc=roots_legendre(32)
    u=(-1+(1+uc[None,:]+2*np.arange(n)[:,None])/n).ravel()
    w=np.tile(wc/n,n)
    s=.48+.31*u
    b=(1.-u*u)**12
    m=np.array([.06,.11,.18])
    t=m[None,:]*s[:,None]
    wt=.31*b*w*s**(-1.5)*np.prod((t/np.sin(t))**.5,axis=1)
    def tau(x,y):
        p=s+(m*((x*x+y*y)*np.cos(t)-2*x*y)/(4*np.sin(t))).sum(axis=1)
        z=np.array(norm(x-y)/2.)
        for _ in range(9):
            a=m*z
            B=x*x+y*y-2*x*y*np.cos(a)
            D=1-np.sum(m*m*B/(4*np.sin(a)**2))
            H=np.sum(m**3*(B*np.cos(a)-x*y*np.sin(a)**2)/(2*np.sin(a)**3))
            z=z-D/H
        zz=m*z
        p0=z+np.sum(m*((x*x+y*y)*np.cos(zz)-2*x*y)/(4*np.sin(zz)))
        return np.sqrt(r)*np.sum(wt*np.exp(1j*r*(p-p0)))
    X=np.array([.8,.16,.25])
    Y=np.array([-.23,-.1,.02])
    u0=tau(X,Y)
    mg,eg=[],[]
    for e in np.eye(3):
        eta=.03/np.sqrt(r)
        z1=tau(X+eta*e,Y)
        z2=tau(X-eta*e,Y)
        mg.append(abs(z1-z2)/(2*eta))
        eg.append(abs(z1+z2-2*u0)/eta**2)
    tail=abs(tau(X*3.2,Y))
    print('r',r,'scaled |K| %.5g  annular d1 %.4g d2 %.4g  tail %.4g'%(abs(u0),max(mg),max(eg),tail))
    assert abs(u0)<20
    assert max(mg)<100 and max(eg)<2000
    if r>=256: assert tail<r**-2

def ray_phase(r,n=18):
    a=.07
    e=(np.arange(n)+.5)*2*a/n-a
    z=np.stack(np.meshgrid(e,e),axis=-1).reshape(-1,2)
    x=np.c_[z, .56*np.ones(len(z))]
    y=np.c_[z,-.44*np.ones(len(z))]
    m=np.array([.08,.11,.12])
    xy=x[:,None,:]*y[None,:,:]
    r2=x[:,None,:]**2+y[None,:,:]**2
    h=.5*np.sqrt(np.sum(r2-2*xy,axis=2))
    for j in range(5):
        b=m*h[...,None]
        B=r2-2*xy*np.cos(b)
        D=1-np.sum(m*m*B/(4*np.sin(b)**2),axis=2)
        H=np.sum(m**3*(B*np.cos(b)-xy*np.sin(b)**2)/(2*np.sin(b)**3),axis=2)
        h-=D/H
    b=m*h[...,None]
    p=h+np.sum(m*(r2*np.cos(b)-2*xy)/(4*np.sin(b)),axis=2)
    assert np.max(abs(D))<1.e-9
    K=np.exp(2j*r*p)
    # normalized L2 integral norm on patches of fixed angular size
    C=norm(K,2)*(2*a/n)**2*r
    print('r',r,'n',n,'transverse L2 times r %.6g  quadrature spacing bound %.5g'%(C,4*a*2*a*r/n))
    assert C<10.
    return C

def weights():
    # One mixed Hessian and signed filter in a free test.
    om=np.array([.1,.22,.3])
    for s in np.geomspace(.003,100.,20):
        d=om/s
        B=np.diag(d/(2*np.sin(om)))
        assert min(np.linalg.eigvalsh(s*B))>.45
        assert max(np.linalg.eigvalsh(s*B))<.56
    X=np.linspace(-100,100,150001)
    f=lambda u: np.sinc(u/(12*np.pi))**12
    g=lambda u:(1-u*u)*f(8*u)
    assert np.min(f(np.linspace(-1.,1.,300)))>.9
    assert np.max(g(X)-np.where(abs(X)<1,1.,0.))<=1.e-6
    assert np.trapezoid(g(X),X)>.2
    for t in (.02,.05,.1):
        E=np.linspace(-1,2,60000)
        F=g(E/t)
        L=2*np.pi*np.trapezoid(F*np.sqrt(E+1),E)/t
        print('trial t',t,'free signed lower integral/t %.7g'%L)
        assert L>1.
def gram():
    # Scaling and spatial decay of matrix entries between packets.
    x=np.linspace(-25,25,1101)
    g=lambda X:np.exp(-X**2/2)/np.pi**.25
    y=x[None,:]
    A=np.exp(1j*(.25*(x[:,None]-y)**2+.01*np.sin(.07*(x[:,None]+y))))*g(y)
    vals=[]
    for k in range(31):
        u=A@np.exp(1j*k*x)
        vals.append(abs(g(x)@u)*(x[1]-x[0])**2)
    print('coherent overlaps at frequency offset 0 4 8 12',np.array(vals)[::4][:4])
    assert max(np.array(vals)*(1.+np.arange(len(vals)))**6)<1.e4
def highpass():
    for d in [.2,.03,.001,.00001]:
        a=d**1.5
        q=np.geomspace(d**4,10.,600)
        yr=np.geomspace(1,d**-2,500)
        r=yr[:,None]
        z=np.minimum(d**-2,1./q)+d**-2*np.minimum(1.,(a/q)**8)
        m=r*np.minimum(1.,((a+1./r)/q)**8)
        assert (m/z).max()<256
        assert (z[q>=d**(10/7)]*q[q>=d**(10/7)]).max()<2.0001
        print('dyadic d',d,'max weight ratio %.6g'%(m/z).max())
    # periodic low-pass kernel derivatives counteracted by high carrier frequencies
    n=256
    x=np.arange(n)/n
    D=2*np.pi*np.fft.fftfreq(n)*n
    C=np.exp(2*np.cos(2*np.pi*(x[:,None]-x[None,:]))) * (1+.2*np.cos(6*np.pi*x)[:,None])
    G=np.fft.fft(np.fft.ifft(C,axis=1),axis=0)
    for idx in [2,4,7]:
        keep=(abs(D)>=2*np.pi*idx)
        Z=G[keep,:][:,keep]
        assert norm(Z,2)<=(1+1e-10)*norm(G*(D[None,:]*D[:,None])**4,2)/(2*np.pi*idx)**8
if __name__=='__main__':
    weights()
    highpass()
    gram()
    for r in [8,32,128,256,512,1024]:
        quadrature(r)
    for r in [16,64,256,512,1024]:
        x=ray_phase(r,25)
        if r<=512: assert abs(x-ray_phase(r,20))<.04
    print('PASS')
