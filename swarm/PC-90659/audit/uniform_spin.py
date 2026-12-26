"""Uniform spin scaling, shell and graph tests. Only numerical."""
import numpy as np
from math import pi,sqrt,log,exp,atan
from scipy.special import expit
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from itertools import product
from loops import words,bridge_free
from flow import components
from graph import close
rng=np.random.default_rng(22920893)
def powers():
    # A=g^x and floor D=g^y.
    mins={}
    def save(name,x,req):
        assert x>=req-1e-10,(name,x,req)
        mins[name]=min(mins.get(name,1e99),x)
    for t in np.linspace(0.,.60,201):
        y=1.5-t/2
        assert abs(2*y+t-3)<1.e-13
        save('diagonal',.5-t/2,.2)
        save('monotone or two Wick',1-(t+y)/2,.10)
        save('three Wick',1.5-t-y/2,.3)
        save('L C U / two outer',2-t-y,.2)
        save('length three outer',2-.34-t/2-y,.16)
        save('counterterm one remainder',1.82-t/2-y,.32)
        save('counterterm both remainder',2.32-t-y,.52)
        save('high soft one remainder',1.16-(t+y)/2,.26)
        save('high soft both remainder',1.32-t-y/2,.12)
        save('soft correction',.755+min(.5,.66-t/2)-y/2,.505)
        save('soft trace gain',min(.5,.66-t/2)-.345,.015)
        save('thermal support change',2+1.5+t/2-min(.75,t if t<.60 else .75),3.05)
        for n in range(3,11):
            save('unmarked',n-max(n-5,0)*t,3.)
            save('marked',n+1.5-max(n-3,0)*t,4.5)
            save('open',n-(n-2)*t,2.4)
            save('prescribed',n-(n-1)*t,1.)
            if n>=4:save('two circles',n-.69-max(n-5,0)*t,3.31)
    print('minimum sampled exponents')
    for key,value in mins.items(): print(' ',key,round(value,6))
    # Test the sharper low path inequalities on unscaled sizes.
    for j in range(6000):
        g=10**rng.uniform(-10,-2)
        a=g**rng.uniform(0,.6)
        D=g**1.5/sqrt(a)
        d,u,w,f=D**rng.random(4)
        m=lambda x:x/max(a,sqrt(x))
        if d>u:d,u=u,d
        if f>w:f,w=w,f
        cost=g*sqrt(m(u)*m(w)/(d*f*min(u,w)))
        assert cost<=g/sqrt(a*d*f)*(1+1e-13)
        d,u,w,f=sorted((d,u,w,f))
        assert g*sqrt(m(u)*m(f)/(u*d))<=g/sqrt(D*a)*(1+1.e-12)
        def wick(ds):
            return (g**(len(ds)-1)*m(ds[0])*m(ds[-1])*np.prod([m(v)/v for v in ds[1:-1]])/
                    min(v*m(v) for v in ds))**.5
        assert wick([d,w,u])<=g/sqrt(a*D)*(1+1.e-12)
        assert wick([d,u,f,w])<=g**1.5/(a*sqrt(D))*(1+1.e-12)
    print('tested 6000 triangular and Wick costs')

def cuts():
    count=0
    for n in range(2,5):
        for word in words(pairs=n):
            if not bridge_free(word):continue
            u=(n,)+word[1:]
            E=list(zip(word,word[1:]+word[:1]))
            E1=list(zip(u,u[1:]+u[:1]))
            for flags in product((0,1),repeat=2*n):
                def low(n,es,fs,b):
                    s=sum(fs)
                    c=len(set(components(n,[e for e,v in zip(es,fs) if not v])))
                    r=s+1-c
                    return 1.5*r-s+b
                if not sum(flags):continue
                assert low(n,E,flags,1)>=min(1.5,(5-n)/2)
                assert low(n+1,E1,flags,1)>=(2-n)/2
                assert low(n,E[:-1],flags[:-1],0)>=(2-n)/2
                count+=1
    print('primitive graph cuts, closed, prescribed and open',count)
    count=0
    for n in range(4,8):
        for t in range(12):
            w=tuple(range(4))+tuple(range(4,n))+tuple(range(4,n))
            w=tuple(rng.permutation(w))
            v=tuple(rng.permutation(4))
            E=list(zip(w,w[1:]+w[:1]))+list(zip(v,v[1:]+v[:1]))
            if min(sum((i in S)!=(j in S) for i,j in E) for k in range(1,2**n-1)
                   for S in [[i for i in range(n) if k>>i & 1]])<4: continue
            for _ in range(500):
                fs=rng.integers(2,size=2*n)
                s=sum(fs)
                if not s:continue
                c=len(set(components(n,[e for e,f in zip(E,fs) if not f])))
                b=int(any(fs[:-4]))+int(any(fs[-4:]))
                assert b==2 or c<=n-3
                assert 1.5*(s+1-c)-s+b-int(s>=2)>=min(.5,(5-n)/2)
                count+=1
    print('two circle cuts',count)

def geo():
    maxmass=0.
    for j in range(1500):
        a=10**rng.uniform(-4,0)
        g=10**rng.uniform(-6,-1)
        A=max(a,g**.6)
        D=g**1.5/sqrt(A)
        d=D**rng.random()
        l=10**rng.uniform(-5,.3)
        t=10**rng.uniform(-5,.3)
        z=max(A,sqrt(d))
        lo=sqrt(max(a*a-2*d,0.))
        hi=sqrt(a*a+2*d)
        volume=(hi**3-lo**3)/3
        assert volume<=12*d*z
        assert hi-lo<=8*d/z
        # Intersection with ball of radius l centered at distance t
        w=0.
        for r1,r2 in ((lo,min(hi,l-t)),(max(lo,abs(l-t)),min(hi,t+l))):
            if r2<=r1:continue
            if r2<=l-t:w+= (r2**3-r1**3)/3
            else:w+=quad(lambda x:x*(l*l-(x-t)**2)/(4*t),r1,r2)[0]
        ratio=w/min(d*z,l**3,l*l*d/z)
        maxmass=max(maxmass,ratio)
        assert ratio<12
        # Rank bound and floor cost
        lo=sqrt(max(a*a-2*D,0.))
        hi=sqrt(a*a+2*D)
        assert D*(hi**3-lo**3)<=30*g**3
    print('cap bound max sampled ratio',maxmass)

def profile():
    # Positive-lune radial sums. m and B are computed from the actual lifted dispersion.
    x,w=leggauss(70)
    for g in (.02,.003):
        top=np.zeros(5)
        for a in (1.,.4,g**.3,sqrt(g),g**.6,g,g**1.3):
            A=max(a,g**.6)
            th=g**1.5
            D=th/sqrt(A)
            def sigma(p):
                y=np.maximum(1.e-10,p/a)
                return -(g*a/pi)*(1+(1-y*y)/(2*y)*np.log((1+y)/np.maximum(1.e-30,abs(1-y))))
            def E(p):
                t=(p*p-a*a)/2
                return (1-g**1.01)*t+sigma(p)+g*a/pi+np.where(t>0,1.,-1.)*np.maximum(0,D-abs(t))/4
            grid=np.unique(np.r_[0.,a,np.maximum(0,a+D/A*np.array([-80,-16,-4,-1,-.1,.1,1,4,16,80])),3.])
            pp=np.concatenate([(l+r)/2+(r-l)*x/2 for l,r in zip(grid[:-1],grid[1:])])
            ww=np.concatenate([w*(r-l)/2 for l,r in zip(grid[:-1],grid[1:])])
            assert min(abs(E(pp)))>=D*.24
            cost=ww@(pp**2*abs(expit(-E(pp)/th)-(pp<=a)))
            assert cost<=10*th*sqrt(A)
            for r in (g,sqrt(g),.7,3.,8.):
                # actual thermal static bubble
                p=pp[:,None]
                j=np.sqrt(np.maximum(0,p*p+r*r+2*p*r*x))
                B=(expit(-E(p)/th)-expit(-E(j)/th))/(E(j)-E(p))
                assert np.min(B)>=-1.e-12
                mass=ww@(pp**2*(B@w))
                assert mass<=30*A
                # positive lune and Fock logarithmic estimates
                y=r/2+a*x
                width=np.maximum(0,np.minimum(a*a-(y-r/2)**2,2*r*y))
                delta=r*y
                valid=y>0
                v=delta[valid]
                lo=abs(y[valid]-r/2)
                l=lo**2+(a*a-lo**2-width[valid]/2)
                d1=sigma(np.sqrt(l+2*v))-sigma(np.sqrt(l))
                assert min(d1)>=-1e-11
                ratio=d1/v*max(a,r)/(g*(1+abs(np.log(v))))
                assert max(ratio)<5.
                vals=a*np.dot(w[valid]*width[valid],(d1/v)**2)
                assert vals<40*r*g*g*(1+abs(log(g)))**2
                # Uniform joint covariance band cost at a≥sqrt(g)
                if a>=sqrt(g) and r<=1:
                    tr=g/r**2*a*np.dot(w[valid]*width[valid],(r*r/g/v+1/sqrt(g)))
                    assert tr<=20*(a+a*a*sqrt(g)/r)
                    assert tr*g**(2/3)/a<=40*g**(1/6)
                top=np.maximum(top,[mass/A,cost/(th*sqrt(A)),max(ratio),vals/(r*g*g*(1+abs(log(g)))**2),
                                    g**(2/3)*(1+a*sqrt(g)/r)/g**(1/6)])
        print('g, max static and floor ratios, Fock increment and square, covariance',g,top)
    # Each fixed a test compares the soft loss to its improved radial power.
    for _ in range(1200):
        g=10**rng.uniform(-14,-2)
        l=g**rng.uniform(.51,1)
        d=g**rng.uniform(-.1,1.5)
        x=max(g**.6,sqrt(d),g**rng.random())
        assert min(1,l*x/d)<=g**.255*min(1,d)**(-.5)*(1+1.e-12)
        a=g**rng.uniform(.5,2)
        H=sqrt(g)
        cost=quad(lambda r:r/g*a*a*min(1,a/r),0,H,points=[a])[0]+a**3/H
        assert cost<2*g
    print('small-radius transfer gain and omitted minority estimates passed')
if __name__=='__main__':
    powers()
    cuts()
    geo()
    profile()
    print("PASS (numerical only)")
