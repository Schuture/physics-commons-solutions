"""Checks of binary axis coding, random shifts, rate bounds and witnesses.
Small examples use shortened words and a much smaller repetition count.
"""
from math import sqrt,ceil,exp,pi,log,gcd
import numpy as np
rng=np.random.default_rng(241225)

def moment(c,p,k):
    return sum(a*(p*n-int(a<0))**k for n,a in c)
def join(c,d,i,j,reverse):
    c,d,i,j=(d,c,j,i) if reverse else (c,d,i,j)
    # disjointly place i copies of c to the left of j copies of d
    length1=max(n for n,_ in c)+4
    length2=max(n for n,_ in d)+4
    offset=i*length1
    for _ in range(100):
        yield [(l*length1+n,a) for l in range(i) for n,a in c]+[
              (offset+l*length2+n,a) for l in range(j) for n,a in d]
        offset*=2
def lists(p,k):
    c,d=[(2,1)],[(2,-1)]
    for r in range(k):
        x=moment(c,p,r)
        y=-moment(d,p,r)
        assert x>0 and y>0
        i,j=y//gcd(x,y),x//gcd(x,y)
        it1=join(c,d,i,j,True)
        it2=join(c,d,i,j,False)
        c=next(z for z in it1 if moment(z,p,r+1)>0)
        d=next(z for z in it2 if moment(z,p,r+1)<0)
        for z in [c,d]:
            assert min(np.diff([n for n,_ in z]))>=3
            assert all(moment(z,p,l)==0 for l in range(r+1))
    return c

def finite():
    for p,k in [(2,3),(5,3),(9,2),(32,2)]:
        c=lists(p,k)
        print('p, k, count and span, moments',p,k,len(c),max(n for n,_ in c),[moment(c,p,l) for l in range(k+1)])
    p=32
    w=np.r_[np.zeros(16,dtype=int),np.ones(16,dtype=int)]
    c=lists(p,2)
    block=max(n for n,_ in c)+5
    s=np.tile(w,block*2+10)
    t=s.copy()
    for cut in [8,24]:
        for n,a in c:
            m=cut+(n+block*(cut!=8))*p
            t[m:m+p]=np.roll(s[m:m+p],a)
    for i in (0,1):
        assert str(i)*17 in ''.join(map(str,t))
    for width in [1,2,4,6]:
        cv=lambda z:sum((1<<j)*np.roll(z,-j) for j in range(width))
        x,y=cv(s),cv(t)
        for u in set(x)|set(y):
            delta=(y==u).astype(int)-(x==u)
            z=np.flatnonzero(delta)
            for k in range(3):
                assert sum(int(delta[a])*int(a)**k for a in z)==0
            g=delta.copy()
            for _ in range(3):
                g=np.cumsum(g)
                assert g[-1]==0
            e=g
            for _ in range(3): e=e-np.roll(e,1)
            assert np.array_equal(e,delta)
            # average over three independent discrete uniform shifts
            for count in [2,5,9]:
                e=delta.astype(float)
                for _ in range(3):
                    e=np.mean([np.roll(e,k) for k in range(count)],axis=0)
                assert np.linalg.norm(e)<=(2/count)**3*np.linalg.norm(g)+1.e-11
    print('two colors, long runs, cylinders through width 6 and third primitives passed')

def rate():
    # intensity (1/32), volume pi/48 -> probability pi/1536 before isolation
    beta=pi/1536*exp(-36*pi/32)
    print('success per trial, negative log failure per octave lower',beta,2**20*beta)
    assert 2**20*beta>40
    s=sum(6*(1+j*2**(1+j/8))*2.**(-j) for j in range(700))
    print('unscaled deterministic derivative sum',s,'after normalization',s*2**(-20))
    assert s<200
    assert s*2**(-20)<12
    for j in [0,2,9,27,500,1000]:
        hlog=j+16
        power=(4*j+20)*(j+10+hlog)
        assert (j+.5)*hlog-power/2<=-j-1
        assert hlog-power<=-j-20-3*hlog
    for j in [65,100,300,1000]:
        for k in [64,65,j]:
            assert ceil(8*j/k)*k>=8*j
            assert 8*j/k<=j/8
    print('period estimates passed')
    # Finite precision diagnostic of the difference-of-iid lower bound
    for n in [2,4,16,64,256]:
        a=np.sum(rng.uniform(-1,1,(15000,n)),axis=1)
        b=np.sum(rng.uniform(-1,1,(15000,n)),axis=1)
        p=np.mean(abs(a-b)<1)
        print('number of increments, sqrt(n) times empirical overlap',n,p*sqrt(n))
        assert p*sqrt(n)>.08
    # Scalar derivative kernel in 3D and the threshold 2
    R=np.arange(5,16)
    for p in [1.6,2.,2.6,3.1]:
        vals=[]
        for k in R:
            r=2.**k
            w=np.arange(1,2**k)
            vals.append(np.sqrt((1.+(w**2*(1+w)**(-p)).sum())/r))
        rate=np.polyfit(R[-6:]*log(2),np.log(vals[-6:]),1)[0]
        print('p, rms scale exponent numerically',p,rate)
        if p>2: assert rate<-.15
        if p<2: assert rate>.10
def probe():
    # Occupancy agreement through 2m-1 and dependence at 2m.
    for m in (1,3,4,5,6):
        codes=np.arange(2**m)
        sign=(2*((codes[:,None]>>np.arange(m))&1)-1).prod(axis=1)
        a,b=1.,-.4
        P=lambda z:(1+z/2*sign)*2.**(-m)
        q=.5*(np.outer(P(a),P(a))+np.outer(P(b),P(b)))
        w=P((a+b)/2)
        e=q-np.outer(w,w)
        assert np.max(abs(e))>1e-8
        for j in range(m):
            assert np.max(abs(e[codes^(1<<j)]+e))<1e-15
    assert .85**3>.5
    assert (.05**3*4*pi/3)/2>1e-4
    b=2.**(-16)*1.e-4/(60*40000.**3)
    assert 2.**(-120)/6 < 1.e-32
    assert 2.**(-120)/6 < b/1000
    assert 2.**(-16)*1.e-4/(20*40000.**3)>=b
    print('one-member group coefficient floor',b)
    # Separation and direction of the change of phase at the two groups
    z=np.array([.75,0.,0.])
    p=rng.uniform(-.011,.011,(20000,3))-z
    u=rng.uniform(.12,.13,(20000,3))
    r=np.linalg.norm(p,axis=1)
    x=2*(1-r)
    slope=-12*x*(1-x)*(p*u).sum(axis=1)/r
    print('directional multiplier derivative, min',slope.min())
    assert np.min(slope)>.15
    v=rng.uniform(.10,.15,(2000,3))
    h=rng.uniform(.75,1.,(2000,3))
    t=1e-7
    lo=1.e5
    for d in list(np.ndindex(2,2,2))[1:]:
        b=lambda x:np.prod(np.where(np.array(d),x,1-x),axis=1)
        der=(b(v+t*h)-b(v-t*h))/(2*t)
        rel=der/b(v)
        assert min(rel)>1.
        lo=min(min(rel),lo)
    print('min relative derivative, all 7 product weights',lo)
    for n in [64,128,256]:
        assert 3*n/4>=(n-1)/2
        assert (n//8)**3/(n**3)>=8**-3
    print('bias and local derivative checks passed')
if __name__=='__main__':
    finite();rate();probe()
