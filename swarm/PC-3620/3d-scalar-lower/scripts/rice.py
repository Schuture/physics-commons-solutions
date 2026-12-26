"""Numerical tests for strip energies, the auxiliary random edges, the
characteristic function, smoothed differentiation and level crossings.
The estimates at large n are tested separately in rice_bounds.py.
"""
from math import pi,exp,log,sqrt
from itertools import product
from energy_tilt import Model,tilted,np
from slit_action import ode
from scipy.integrate import quad
from scipy.special import j0,j1
rng=np.random.default_rng(20260903)

def ramp(n):
    l=.042+.286*np.arange(n)/n
    return (np.arange(n)+.5*l)/n,(np.arange(n)+1-.5*l)/n,l

def strips(n):
    a,b,l=ramp(n)
    s=Model(a,b,0)
    v=4*n*sum(tilted(s,0.)[4])
    target=-4/pi**2*np.log(np.sin(.5*pi*l)).mean()
    assert v<target<.558612+1.11/n
    t=Model(a,b,.5)
    m=2*sum(t.m-t.z)
    assert m<=.695*log(n/.021)/n
    if n<=16:
        p=ode(a,b,300)
        x,y=p[:n]**2,p[n:]**2
        k=Model(x,y,0)
        new=4*n*sum(tilted(k,0.)[4])
        assert new<=v+n*m*m+4.1*pi/300*m
        assert np.min(n*(y-x)-(1-l))>-.021 and np.max(n*(y-x)-(1-l))<.021
        lo=max(x[i]+x[j]+x[n-1-i-j] for i in range(n) for j in range(n-i))
        right=np.r_[0.,y]
        hi=min(right[i]+right[j]+right[n-i-j] for i in range(n+1) for j in range(n+1-i))
        center=1-.5/n
        assert n*max(lo-center,center-hi)<-.275
    print('n',n,'reference coefficient, strip comparison',v,target,'mean',m)
    for y in [0.01,.1,2.]:
        h=1.e-6
        def val(u,ell):
            A=np.cos(pi*(u-.5+1j*y))/np.sin(.5*pi*ell)
            # real part of principal inverse hyperbolic cosine
            return np.arccosh(A).real/pi-y
        assert max(abs(val(h,l)-val(-h,l))/(2*h))<1.e-6
        assert max(abs(val(1+h,l)-val(1-h,l))/(2*h))<1.e-6

def pair(i,j,a,b):
    T=np.array([a,b]).T
    M=T[j][None,:]-T[i][:,None]
    w=np.sqrt(M[0,0]*M[1,1]/(M[1,0]*M[0,1]))
    k=(w-1)/(w+1)
    Y=M/(1+k*np.array([[1,-1],[-1,1]]))
    A=Y[:,0];B=Y[0,:]/Y[0,0]
    assert abs(np.linalg.det(Y))<2.e-13
    assert A[0]>A[1] and B[1]>B[0]
    z=T[i][0]+A[0]*(T[i][1]-T[i][0])/(A[0]-A[1])
    u=T[j][0]-B[0]*(T[j][1]-T[j][0])/(B[1]-B[0])
    assert a[j]<z<b[j] and a[i]<u<b[i]
    for x,y in rng.random((20,2)):
        v=np.array([1-x,x])*A
        r=np.array([1-y,y])*B
        target=(1-y)*a[j]+y*b[j]-(1-x)*a[i]-x*b[i]
        assert abs(target-(sum(v)*sum(r)+k*(v[1]-v[0])*(r[1]-r[0])))<1.e-14
        assert (1-k)*sum(v)*sum(r)/target>=(1-k)/(1+k)-1.e-14
    return (1-k)/(1+k)

def edge():
    a,b,l=ramp(16)
    p=np.ones(8)
    for i in range(8):
        for j in range(i):
            t=pair(2*j,2*i,a,b)
            p[i]*=t;p[j]*=t
            assert t>=sqrt(1-.98**2/(2*i-2*j)**2)
    print('edge free probabilities at selected sites at least',p.round(5))
    assert min(p)>.64
    for trials in range(30):
        n=5
        r=rng.uniform(0,1,n)
        edges=[(i,j,rng.random()) for i in range(n) for j in range(i)]
        v=np.ones(n)
        for i,j,x in edges:
            v[i]*=x;v[j]*=x
        s=0.
        for mask in product([0,1],repeat=len(edges)):
            w=1.
            y=r.copy()
            for (i,j,x),m in zip(edges,mask):
                if m:
                    w*=1-x
                    y[i]=y[j]=1.
                else:w*=x
            s+=w*np.prod(y)
        assert s*s<=np.prod(1-v+v*r*r)+1.e-12
    x=np.cos(np.arange(20000)*pi/10000)
    for R in [3.6,5.5,8.1,24.,61.7]:
        for h in range(10):
            f=np.exp(rng.uniform(0,log(R),len(x)))
            f=f/f.mean()
            v=np.mean(f*x*x)-np.mean(f*x)**2
            assert np.mean(1/f)<=(R+1)**2/(4*R)
            assert v>=16*R/(pi**2*(R+1)**2)
            for u in [.05,.25,.5,1.,2.,10.]:
                y=abs(np.mean(f*np.exp(1j*u*x)))
                if u<=1.:assert 1-y*y+1.e-12>=v*np.sin(u)**2
                assert y<=1-(1-abs(j0(u)))/R+1.e-12
    print('edge expansion, iterated Cauchy and arcsine comparisons passed')

def rice():
    # Stationary phase quadrature, including all sine signs, to test
    # the indicator identity by a smoothed threshold for two gaps.
    n=2
    a,b,_=ramp(n)
    s=Model(a,b,.5)
    t=(np.arange(384)+.5)*2*pi/384
    p=np.array(np.meshgrid(t,t)).reshape(n,-1).T
    x=s.m+.5*s.g*np.cos(p)
    A=x[:,0];B=x[:,1]
    u=((A-a[1])*(A-b[1]))**.5
    v=((B-a[0])*(B-b[0]))**.5
    w=(B-A)/(u*v*np.sqrt(A*B));w/=sum(w)
    q=-np.cos(p)@s.g
    qp=2*np.sum(np.sin(p)*s.g*np.column_stack([u,v])*np.sqrt(x),axis=1)/(B-A)
    T=np.sum(a*a+b*b-2*x*x,axis=1)
    qpp=-2*(T-q*q)
    m=w@q
    assert abs(qpp@w)<1.e-10
    err=0.
    for sign in [-1,1]:
        r=sign*q
        for L in [.1,.2,.4,.6]:
            H=np.exp(-((r-L)/.04)**2/2)/(.04*sqrt(2*pi))
            from scipy.special import ndtr
            F=ndtr((r-L)/.04)
            e=abs(w@(H*qp**2+sign*F*qpp))
            err=max(e,err)
            assert abs(w@(F*(T-(w@T))))<=2*max(b)*abs(w@(F*(q-m)))+1.e-11
            assert (w@(H*abs(qp)))**2<=(w@H)*(w@(H*qp**2))+1.e-11
    print('level identity maximum error',err)
    assert err<1.e-9
    z=np.linspace(.65,100,2000)
    assert max(np.hypot(j0(z),j1(z)))<.95
    # Kernel with transform supported on [-1000,1000]
    kernel=lambda t:375/pi*np.sinc(250*t/pi)**4
    mass=quad(kernel,-.1,.1)[0]
    print('mass on [-.1,.1]',mass)
    assert .9999<mass<1
    for f in [0,100,800,1200,1600]:
        c=quad(kernel,-1.,1.,weight='cos',wvar=f,limit=800)[0]
        assert abs(c)<=1.00001
        if f>1000:assert abs(c)<1.e-6

if __name__=='__main__':
    for n in [1,3,7,16,70,300]:strips(n)
    edge()
    rice()
