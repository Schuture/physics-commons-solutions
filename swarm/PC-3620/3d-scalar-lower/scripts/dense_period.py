"""Small tests of continuation, averaging with fixed masses and rounding
in the near-minimal period construction. Numerical, not proof.
"""
from math import pi,log,sqrt,exp
from itertools import product
from slit_action import np,values,derivative
from energy_tilt import Model,profile
from scipy.integrate import quad
rng=np.random.default_rng(12709)

def grid(n,l=.105):
    j=np.arange(n,dtype=float)
    return (j+.5*l)/n,(j+1-.5*l)/n

def primitive(e,p):
    """F(e,p)= integral over its gap up to p of v(t) dt."""
    n=len(e)//2
    _,s,_,_=values(e,64,True)
    d=np.arccos(np.clip((p*p-s.m)*2/s.g,-1,1))
    nodes,w=np.polynomial.legendre.leggauss(64)
    out=0.
    v=0.
    for h,u in zip(nodes,w):
        phi=.5*(pi-d)*h+.5*(pi+d)
        x=s.m+.5*s.g*np.cos(phi)
        dx=x[:,:,None]-s.m+s.I
        G=np.prod((1-((1-s.I)*.5*s.g/dx)**2)**(-.5)*
                  np.where(s.I,1.,(x[:,:,None]-s.z+s.I)/dx),axis=2)/np.sqrt(x)
        dv=-u*.25*(pi-d)*(x-s.z)*G
        v+=dv
        out+=(p-np.sqrt(x))*dv
    return out,v

def close(n):
    a,b=grid(n)
    e=np.sqrt(np.r_[a,b])
    X,norm,err,rel,data=derivative(e)
    h=data[:n]
    mass=2*sum(data[n:])
    A=np.r_[-e[n:][::-1],e[:n]]
    B=np.r_[-e[:n][::-1],e[n:]]
    T=np.r_[-h[::-1],h]
    assert max(abs(np.r_[T-A,T-B]))<(20*mass)**(1/3)
    assert min(2*n*np.diff(h))>.5
    for i in range(2*n-1):
        L=B[i]-A[i]
        R=B[i+1]-A[i+1]
        d=(A[i+1]-B[i])/2
        q=T[i+1]-T[i]
        a0=quad(lambda r:(q-2*r)**2/r,d,d+min(L,R))[0]
        assert a0<pi*mass+1.e-10
    f=rng.uniform(-1.,1.,n)
    vel=X@f
    z,w=np.polynomial.legendre.leggauss(76)
    theta=(z+1)*pi/2
    p=.5*(e[:n]+e[n:])-.5*(e[n:]-e[:n])*np.cos(theta[:,None])
    weights=(pi/4)*(e[n:]-e[:n])*np.sin(theta[:,None])*w[:,None]
    t=2.e-7/n
    F,V=primitive(e,p)
    deriv=(primitive(e+t*vel,p)[0]-primitive(e-t*vel,p)[0])/(2*t)
    r=-deriv/V
    # A few outermost Gauss points are too near moving endpoints for the
    # difference formula. Use the known endpoint limits there.
    r[:2]=vel[:n];r[-2:]=vel[n:]
    assert max(abs(r.flat[:]))<1.01
    nu=V*weights
    assert abs(2*nu.sum()-mass)<1.e-11
    dr=np.gradient(r,axis=0)/np.gradient(p,axis=0)
    p=np.r_[-p[::-1],p].ravel()
    r=np.r_[-r[::-1],r].ravel()
    dr=np.r_[dr[::-1],dr].ravel()
    f=np.r_[-np.tile(f,(len(z),1))[::-1],np.tile(f,(len(z),1))].ravel()
    nu=np.r_[nu[::-1],nu].ravel()
    diff=p[:,None]-p
    denom=np.where(abs(diff)<1.e-15,1.,diff)
    kernel=nu[:,None]*nu/(2*pi*denom**2)
    def form(x,y,dx,dy):
        return np.sum(kernel*(x[:,None]-x)*(y[:,None]-y))+(nu*nu*dx*dy).sum()/(2*pi)
    # Probe with the functions x, a shifted square, cosine, and a weight
    # times the actual velocity. Also check the completed-square identity.
    err=0.
    for g,gp in [(p,1.),((p-.4)**2,2*(p-.4)),(np.cos(4*p),-4*np.sin(4*p))]:
        lhs=form(g,r,gp,dr)
        right=nu@((f-r)*g)
        err=max(err,abs(lhs-right)/mass)
        assert abs(form(g*r,g*r,gp*r+g*dr,gp*r+g*dr)-
                   form(g*g*r,r,2*g*gp*r+g*g*dr,dr)-
                   np.sum(kernel*r[:,None]*r*(g[:,None]-g)**2)-
                   np.sum(nu**2*r**2*gp**2)/(2*pi))<1.e-10
    assert err<.0008
    print('n',n,'weak velocity errors / mass',err,'infinity norm',norm,'slit spacings',np.round(2*n*np.diff(h),4))

def nominal(n,l):
    a,b=grid(n,l)
    ref=Model(a*n,b*n,0.)
    X,V,I0,G,weights,err=profile(ref,ref.z,0,m=50)
    F=lambda x:np.arccosh(np.maximum(1.,abs(np.sin(pi*x))/np.sin(pi*l/2)))/pi
    assert np.amax(V-F(X))<1.e-8
    v=values(np.sqrt(np.r_[a,b]))
    H=v[:n]
    A=-log(np.sin(pi*l/2))/pi
    assert np.max(v[n:])<10*(1+A)/n
    gaps=[]
    for i in range(1,n):
        x,w=np.polynomial.legendre.leggauss(64)
        theta=(x+1)*pi/2
        q=i+.5*l*np.cos(theta)
        h=np.prod((q[:,None]-ref.z)/np.sqrt(abs((q[:,None]-ref.a)*(q[:,None]-ref.b)))*
                  np.sign(q[:,None]-ref.a),axis=1)
        band=.25*pi*l*(w@(np.sin(theta)*h))
        assert 2*n*(H[i]-H[i-1])>=band-1.e-8 and band<=1.+1.e-8
        gaps.append(band)
        per=pi*.25*l*w@(np.sin(theta)*np.abs(np.cos(pi*q))/np.sqrt(np.sin(pi*l/2)**2-np.sin(pi*q)**2))
        assert abs(per-1)<1.e-7
    print('n',n,'width',l,'reference band integral range',min(gaps),max(gaps),'slit weight mid',n*n*v[n+n//2])
    # Single-gap comparison, including both neighboring cuts.
    r=1-l
    assert min(2*n*np.diff(H))>=2*sqrt(l)-l-1.e-10

def balance():
    for size in [80,160,400]:
        K=5
        m=rng.uniform(.5,1.5,size)
        t=np.cumsum(rng.uniform(1.23,1.65,size))
        if size==400:t=np.arange(1,401)*1.5
        idx=np.arange(size)
        coeff=np.minimum(1.,np.minimum(idx,size-1-idx)/K)
        delta=0.
        current=np.floor(t)
        jumps=[]
        for i in range(size):
            if coeff[i]>0:
                u=(1+np.floor(t[i])-t[i])/coeff[i]
                if u<=1.:jumps.append((u,i))
        err=abs(m@(current-t))
        best=current.copy()
        for u,i in sorted(jumps):
            current[i]+=1
            assert np.min(np.diff(current))>=1
            if abs(m@(current-t))<err:
                best=current.copy()
                err=abs(m@(current-t))
        assert err<=2*(K+1)*max(m)
        print('rounding',size,'bias',err,'local shift',max(abs(best-t)))
    for n in [50,120,500]:
        x=np.arange(n)+rng.uniform(0,.4,n)
        m=rng.uniform(.5,1.5,n)
        A=m[None,:]/((x[:,None]-x+np.eye(n))**2*pi)
        L=np.diag(A.sum(1))-A
        R=n//5
        f=rng.uniform(-1.,1.,n)
        f[1::2]=-f[::2]*m[::2]/m[1::2]
        f/=max(abs(f))
        r=np.linalg.solve(np.eye(n)+R*L,f)
        i=r.argmax()
        assert R*A[i]@(r[i]-r)<=2.
        assert np.max(abs(r))<=1.
        B=r.reshape(-1,2)
        mu=m.reshape(-1,2)
        avg=(B*mu).sum(1)/mu.sum(1)
        assert np.sum((B-avg[:,None])**2*mu)<=15*((m*r)@(L@r))
        print('discrete averaging',n,'peak ratio',max(abs(r)),'at max',R*A[i]@(r[i]-r))
    for J in [3,5,7]:
        R=3.
        x=np.arange(int(R*2**(J+1)))+.3
        chi=np.maximum(0.,1.-np.maximum(0.,np.log2(x/R))/J)
        E=0.
        for y,c in zip(x,chi):
            E+=np.sum(((chi[x>y]-c)/(x[x>y]-y))**2)
        assert E*J<10
        print('cutoff',J,'energy times number of annuli',E*J)

def costs():
    # Compare powers using logarithms. Do not construct the very large
    # dimension, height or interval lengths in the proof.
    for K in np.geomspace(1.e6,1.e40,100):
        assert 2*sqrt(1./K)+3/K<3./sqrt(K)
        assert 7-30/K > 6+5/K  # (1-3e)(1+10e)>(1+e)(1+5e)
        assert 7-30/K > 5+6/K  # next weaker comparison
        assert 12*pi*K**(-6)<.01
        assert K**(-2)<.01/K
        assert 100*K**(-4)<.01
    print('scale comparisons passed')

if __name__=='__main__':
    for n in [2,4,9]:close(n)
    for n in [4,10,31,120]:nominal(n,.08)
    balance()
    costs()

def extra():
    # Numerical comparisons in the torsion equation and edge estimates.
    for n,l in [(8,.18),(17,.27),(40,.25)]:
        a,b=grid(n,l)
        e=np.sqrt(np.r_[a,b])
        arr,s,_,_=values(e,48,True)
        m=4*sum(arr[n:])/pi
        E=Model(a*n,b*n,0.)
        X,Vel,*_=profile(E,E.z,0,m=32)
        x=.5*(a+b)
        pts=np.tile(np.sqrt(x),(1,1))
        _,v=primitive(e,pts)
        assert np.amin(v)>0
        Z=np.arccosh(1./np.sin(pi*l/2))/pi
        assert m<2*Z*log(2*n/l)/(pi*n)
        # f is the odd torsion pulled back to momentum.
        # Compare with its periodic majorant and evaluate at x by
        # interpolation on the energy quadrature nodes.
        for i in range(n):
            q=np.argsort(X[:,i])
            u=np.interp(n*x[i],X[q,i],Vel[q,i])
            assert .5*u/n < v[0,i]+1.e-7
        # Tail difference and pole bound
        assert max(np.diff(arr[:n]))<40*(1+Z)**2/n
        y=n*x
        assert max(.5/np.sqrt(y[n//2:])+n*m*.25/y[n//2:]**1.5)<3/sqrt(n)
        print('extra torsion tests',n,'mean',m,'vmax at midpoints',v.max(),'Z',Z)
    for _ in range(5000):
        d=rng.uniform(0.,.001)
        eta=rng.uniform(.002,.003)
        m=int(rng.integers(500,2000))
        n=int(m/eta)
        # m-1 distinct increments and /n displacement, using small d
        d*=eta**2
        assert (m-1)/(2*(m/(2*n*sqrt(1-eta))+3*d))>(1-10*eta)*n
        E=1-rng.integers(0,2)/n+rng.uniform(-1.,1.)*8*eta/n
        Lambda=1-.5/n
        assert abs(E-Lambda)/(1-d)<(.5+10*eta)/n
        assert 2*(.5-24*eta)/(1+d)/Lambda>1-100*eta
        assert (1+20*eta)/(1-2/n)<1+100*eta
    print('period and width arithmetic passed')
    for k in [1.e6,1.e12,1.e30]:
        # At formal scale R = exp(J^2), compare the logs divided by log R
        inv=np.longdouble(k)**(-200)
        W=1+np.longdouble(log(2))*inv
        eps=log(k)*inv**2
        assert W<=1.01
        assert 15*eps+W-.1<1-100*eps
        assert 31*eps+W+.1-1<1-100*eps
        assert 25*eps+W-.1<1-100*eps
    print('Caccioppoli powers passed')
if __name__=='__main__':extra()
