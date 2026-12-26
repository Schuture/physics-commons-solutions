"""Tests for the separated-profile obstruction.
Two exactly solvable layer profiles are used only as small numerical cases.
"""
import numpy as np
from numpy.linalg import norm
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.integrate import quad

def window(z):return (1-((z-.6)/.2)**2)**3

class Layers:
    def __init__(self,g,h,kind):
        # w= +/- h for the first-order system. V=h +/- h for the scalar.
        self.g=g; self.h=h; self.kind=kind; self.L=2*np.pi/g
    def discriminant(self,k):
        L=self.L/2
        h=self.h
        if self.kind=="dirac":
            z=np.sqrt(k*k-h*h+0j)
            return 1-2*k*k*(L*np.sinc(z*L/np.pi))**2
        a=np.sqrt(k*k-2*h+0j)
        b=np.asarray(k)+0j
        return np.cos(a*L)*np.cos(b*L)-(k*k-h)*L**2*np.sinc(a*L/np.pi)*np.sinc(b*L/np.pi)
    def v(self,k):
        return np.arccosh(np.maximum(1,abs(self.discriminant(k))))/self.L
    def lift(self,s):
        D=self.discriminant(1j*s)
        u=np.sqrt(D**2-1+0j)
        v=np.where(abs(D+u)>1,D+u,D-u)
        # The small amplitudes permit this branch on our test arc.
        return np.log(v*np.exp(-s*self.L))/self.L
    def dirac_linear(self,s):
        n=np.arange(1.,2000.,2)
        return np.sum((8*self.h**2/np.pi**2/n**2)*(2*s[...,None])/(4*s[...,None]**2+(n*self.g)**2),axis=-1)

def gaps(F,m=10,step=1200):
    x=np.linspace(0,F.g*(m+.5)/2,step*m+1)
    f=abs(F.discriminant(x))-1
    edges=np.flatnonzero((f[1:]>0)!=(f[:-1]>0))
    vals=[brentq(lambda k:abs(F.discriminant(k))-1,x[i],x[i+1]) for i in edges]
    if f[0]>0:vals=[0.]+vals
    if len(vals)%2:vals=vals[:-1]
    return list(zip(vals[::2],vals[1::2]))

def test(F):
    print("case",F.kind,"g",F.g,"h",F.h)
    seg=gaps(F)
    x,w=leggauss(192)
    # sine map avoids edge singularities
    c=np.cos(np.pi*x/2)
    k=[]
    wt=[]
    ratios=[]
    for a,b in seg:
        if b-a<1.e-7:continue
        p=.5*(b+a)+.5*(b-a)*np.sin(x*np.pi/2)
        k.extend(p)
        wt.extend(F.v(p)*w*(b-a)*np.pi/4*c)
        t=np.linspace(a+.01*(b-a),b-.01*(b-a),200)
        ratios.append(min(F.v(t)/np.sqrt((t-a)*(b-t))))
    k,wt=np.array(k),np.array(wt)
    print(" resolved gaps",len(ratios),"minimum height/semicircle",min(ratios))
    assert min(ratios)>1-1.e-4
    h=F.h
    s=.23
    u=F.lift(np.array(s)).real
    poisson=2/np.pi*sum(wt*s/(s*s+k*k))
    print(" positive-axis mass, truncated Poisson integral vs lift",sum(wt),poisson,u)
    assert poisson<=1.00001*u and poisson>.95*u
    if F.kind=="scalar":
        share=16/np.pi*sum(k*k*wt)/(2*h*h)
        print(" resolved fraction of scalar second moment",share)
        assert .80<share<1.001
        return
    share=4/np.pi*sum(wt)/(h*h)
    print(" resolved fraction of Dirac zeroth moment",share)
    assert .85<share<1.001
    angle=np.pi*(1-x)/2
    z=.6+.2*np.exp(1j*angle)
    s=-.5j*z
    arc=F.lift(s)
    lin=F.dirac_linear(s)
    density=window(z)*arc
    dweight=-.1j*np.pi*np.exp(1j*angle)*w
    integral=sum(dweight*density).real
    free=sum(dweight*window(z)*lin).real
    power=sum(4*h*h/n**2/np.pi**2*window(n*F.g)
              for n in np.arange(1,50,2) if .4<n*F.g<.8)
    pos=2*sum(wt*window(2*k)*((k>.2)&(k<.4)))
    error=abs(window(z)*(arc-lin))/h**4
    rough=max(abs(arc)*z.imag/h**2)
    print(" arc/real v weights",integral,pos,"linear power error",abs(free-power*np.pi),
          "max scaled difference",max(error),"crude H bound ratio",rough)
    assert abs(integral-pos)<1e-8
    assert abs(free-power*np.pi)<1.e-11
    assert max(error)<=32000 and rough<1.0001
    assert max(abs(arc-lin)*z.imag**3/h**4)<4.1

def covering():
    # Toy allowed sets near grid points. Check the two-axis coverage argument.
    for m in [20,71,205]:
        q=1/(m+.5)
        g=q/25
        err=.151*q
        E=np.linspace(.08,.10,30001)
        E3=q*round(.82/q)
        for z in (E3,.82):
            # General test using actual distances on the first two axes
            if abs(z/q-np.rint(z/q))>.151:continue
            E2=1-E-z
            d=lambda e: np.maximum(abs(e-q*np.rint(e/q))-err,0.)
            assert min(d(E)+d(E2))>=g
            print(" m",m,"minimum distance divided by g",min(d(E)+d(E2))/g,
                  "two proportions",np.mean(d(E)>=g/2),np.mean(d(E2)>=g/2))
    assert min(window(2*np.sqrt(np.array([.079,.1011]))))>.5
    assert 2*(.35*.5)+.01*.25<.5
    assert .079>.26**2 and .1011<.33**2
    assert .26**2*.005*1e4>np.pi/2
    assert .005*1.e7>32000 and .005*1000>np.pi
    assert 1.e7*1.e20*2e-140*(140*np.log(10))**6<1.e-80
    assert .16*(.04-1.e-80)/1000>4e-6

def comparison():
    # Transverse output of V for one axis at p=0 or p on the sphere.
    e=np.eye(3)
    N=2001
    g=np.linspace(.4,.8,N)
    rng=np.random.default_rng(956)
    eta=1.e-4
    b=eta*(rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(N)
    d=eta*(rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(N)
    R=np.diag([-1.,1.,1.])
    C=b[:,None,None]*R-d[:,None,None]*np.eye(3)
    fn=norm(C)
    assert norm(b)<=fn and norm(b)<=max(norm(C[:,:,i]) for i in range(3))
    # response sampled in bins of width <= eta; use larger eta for a small grid
    for eps in [.05,.02,.01]:
        edges=np.linspace(.4,.8,int(np.ceil(.4/eps))+1)
        tests=[]
        for j,(lo,hi) in enumerate(zip(edges,edges[1:])):
            subset=(g>=lo)&(g<hi if hi<.8 else g<=hi)
            m=.5*(hi+lo)
            p=np.array([-m/2,np.sqrt(1-m*m/4),0])
            v=np.array([p[1],-p[0],0])
            q=p[None,:]+g[subset,None]*e[0]
            vp=q[:,[1,0,2]]*[1,-1,0]
            vp/=np.linalg.norm(vp,axis=1)[:,None]
            assert np.max(abs((q*q).sum(axis=1)-1))<2*eps
            amp=np.einsum("ni,nij,j->n",vp,C[subset],v)
            ampe=C[subset,2,2]
            er=np.sqrt(norm(amp)**2+norm(ampe)**2)
            assert norm(b[subset])<=2*er
            tests.append(norm(b[subset])/er)
        print(" uncompressed comparison Frobenius",fn,"bin width",eps,"max ratio",max(tests))
if __name__=="__main__":
    for g,h in [(.6,.017),(.6,.006),(.2,.003),(.3,.004)]:
        test(Layers(g,h,"dirac"))
    test(Layers(.6,.009,"scalar"))
    covering()
    comparison()

