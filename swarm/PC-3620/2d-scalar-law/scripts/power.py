"""Small tests of improved amplitude, triple sum and product constants.
Numerical checks only. Sampled moduli use many angles near degeneracies.
"""
from itertools import product
import numpy as np
from math import exp,log,sqrt,ceil,pi
rng=np.random.default_rng(3201)

def exponential():
    # Compare Rademacher and Gaussian quadratic exponential moments
    # by enumeration. Also test intermediate mixed moments.
    peak=0.
    for n in (2,4,6,10):
        for _ in range(8):
            a=rng.normal(size=(n,n))
            a=(a+a.T)*.5
            a-=np.diag(np.diag(a))
            a*=.301/np.linalg.norm(a,2)
            for t in (.1,-.4,1.,-1.5):
                old=0.
                for k in range(n+1):
                    s=np.array(list(product([-1.,1.],repeat=n-k)))
                    d=np.eye(k)-2*t*a[:k,:k]
                    fac=np.linalg.inv(d)
                    mu=2*t*s@a[k:,:k]
                    vals=t*np.sum((s@a[k:,k:])*s,axis=1)+.5*np.sum((mu@fac)*mu,axis=1)
                    new=np.mean(np.exp(vals))/np.sqrt(np.linalg.det(d))
                    assert new>=old*(1-1.e-10)
                    old=new
                ub=t*t*np.sum(a**2)/(1-2*abs(t)*np.linalg.norm(a,2))
                peak=max(peak,log(old)/ub)
                assert log(old)<=ub
    print('Gaussian replacement through dimension ten. Max ratio to exp bound',peak)

def polys(a,x):
    P=-256*x**4+32*(a*a+1)*x*x-(1-a*a)**2
    Q=-3072*x**6+832*(a*a-1)*x**4+(-48*a**4-32*a*a+80)*x*x+(a*a-1)**3
    return P,Q

def levels():
    n=100000
    phi=pi*(np.arange(n)+.02)/(2*n)
    x=np.cos(phi)
    mx=np.zeros(6)
    for a in [0.,.001,.02,.22,.49,.99,.99999,1.,1.1,2.,2.97,3.,3.00001,4.,4.99,5.,5.0001,6.]:
        P,Q=polys(a,x)
        err=P+256*(x*x-(a+1)**2/16)*(x*x-(a-1)**2/16)
        assert max(abs(err))<1e-8
        for p in np.geomspace(1.e-7,1.e6,19):
            m=2*pi*np.mean(abs(P)<=p)/sqrt(p)
            v=2*pi*np.mean(abs(Q)<=p)/p**(1./6)
            mx[:2]=np.maximum(mx[:2],[m,v])
            assert m<100 and v<30
        i=(P>0)&(abs(Q)>0)
        if np.any(i):
            l=max(abs(Q[i])/x[i]**3)
            mx[2]=max(mx[2],l)
            assert l<5e5
            # Mesh intervals of nearly constant P, |Q|, |X|
            ix=np.floor(np.log2(np.stack([P[i],abs(Q[i]),x[i]],axis=0)))
            starts=np.r_[0,np.where(np.any(np.diff(ix)!=0,axis=0))[0]+1]
            edge=np.r_[starts,len(ix[0])]
            p,q,w=2.**ix[:,starts]
            R=q/(w*w*p**1.5)
            ratio=abs(Q[i])/(x[i]**2*P[i]**1.5)/np.repeat(R,np.diff(edge))
            mx[3:]=np.maximum(mx[3:],[max(ratio),max(1./ratio),max(q/w**3)])
            assert max(ratio)<2.00001 and max(1./ratio)<12
            length=np.diff(edge)*pi/(2*n)
            assert max((length-pi/n)/np.sqrt(p))<150
            assert max((length-pi/n)/q**(1/6))<40
    print('P and Q sublevels, Q/|X|^3, curvature ratios, scaled Q',mx)

def graph():
    # Genuine near hits and perturbations of the two angle variables.
    mx=np.zeros(5)
    for N in (33,65,129,257,513):
        h=pi/N
        ph=np.arange(4*N)*h/2.
        x=np.cos(ph)
        theta=ph[None,:]
        L=log(N)
        for a in (.05,.28,.9,.999,1.05,2.96,3.01,4.9):
            P,Q=polys(a,x)
            z=8*a*x
            u=1-a*a-16*x*x
            idx=(P>.02)
            if not any(idx):continue
            dv=theta-.493
            diff=abs(z[idx,None]*np.cos(dv)-u[idx,None])
            for T in (1.,4.,16.):
                # Verify the graph estimate at a much thinner
                # tolerance than the analytic (T3).
                err=20*T/N**2
                ii,jj=np.where((diff<err)&(P[idx,None]>200*err))
                if len(ii):
                    f=(u[idx]/z[idx])[ii]
                    d=abs(np.arccos(f)-np.arccos(np.clip(np.cos(dv[0,jj]),-1,1)))
                    mx[0]=max(mx[0],max(d*np.sqrt(P[idx][ii])/err))
    assert mx[0]<2
    for _ in range(10000):
        n=float(rng.integers(8,200000))
        P=10.**rng.uniform(-2,2)
        v=10.**rng.uniform(-2,0)
        S=10.**rng.uniform(0,1.5)
        q=max(n**-1.5, S**3/n**2)*10.**rng.uniform(0,5)
        K=q/(v*v*P**1.5)
        b=.1*n**(-2/3)*K**(-1/3)
        rho=2*S/(n*n*sqrt(P))
        area=2*b*(2*K*b*b+rho)*n*n
        assert area<.40401
        L=min(150*sqrt(P),40*q**(1./6))
        if q>1.e7*v**3:continue
        count=2+8*sqrt(12*rho/K)*2*n/pi
        lim=2+100*sqrt(S)*v*sqrt(P)/sqrt(q)
        assert count<=lim
        total=(1+L/b)*lim/(sqrt(S)*n**.75)
        assert total<1.e6
        mx[1:]=np.maximum(mx[1:],[area,count/lim,total,L*K**(1/3)])
    print('Angle error ratio, area, line and total counts, length-curvature',mx)

def scales():
    for L in (225.,230.,400.,1150.,1500.,5000.,1.e5,1.e7):
        assert 1000*L**6<exp(min(700,L/4))
        assert log(2000.)-.5*L<log(.01)
        assert 4000./sqrt(1e12)<pi/8
        assert log(2000.)*3-.5*L<0
        assert (log(2e6)+1.5*L)/log(2)<4*L-2
        assert 20*150*216+40000+5000<1.e6
        assert 10**14+2.e11*L**4<1.e12*L**4
        assert 2*exp(-min(700,L/2))*300*L*L<.0001
        assert .301**2/.9999<.092
        assert log(2)+5.2*L<1.4**2*L/(4*.092)
        assert 1.4+.17/sqrt(L)+.001<1.42
        assert .3*(1+L)*2<=L
        assert .18*L/(L-1)<.2 and .2/.9999<.21
        if L>=1150:
            assert log(2)+12*L+log(100)<40*L-21*L
            assert log(3.e-7)+L-15*log(L)>log(14*L)
        if L>=1.e5:
            assert log(2)+12*L+log(100)<24*L-.21*300**2
    for B in [2,4,8,16,32,128,1024,32768,131072]:
        l=np.arange(B+1,2*B,2,dtype=float)
        vals=[sum((2*B-l)/l**2),sum((l-B)/l**2)]
        assert vals[0]<=(1-log(2))/2 and vals[1]<=.125
    assert .382**2*.154/2<.012-.0006
    assert .382**2/2<.08-.0006
    assert .0003**2*4>3.e-7
    geo=2*sqrt(.08)+4*sqrt(.012)/(sqrt(2)-1)
    print('Geometric coefficient and both amplitude bounds',geo,
          geo*24*exp(1/1152)+4.1,geo*exp(.5)+.1)
    assert geo<1.63
    assert geo*24*exp(1/1152)+4.1<46
    assert geo*exp(.5)+.1<2.8
    assert 46*pi*pi<500 and 2.8*pi*pi<28
    assert 1.43*sqrt(.7)*pi*pi<12
    for K,c in [(12,3.3e-4),(500,2.3e-6),(28,1.e-4)]:
        v=.00095*pi*pi/1.01**2/K**(4/3)
        assert v>c
        print('Width coefficient with K',K,v)
    assert (500/12)**2*2/3>1150
    assert 1e6/.012<1e8
    assert 7.3**2/(2*exp(1)*24**2)<.0175
    assert sqrt(22*2**.1)<5.
    assert 5*1.25*sqrt(2)*exp(1.5)<40
    assert 40/exp(1)<15
    for L in (1150.,1500.,1.e4,99999.,1.e5,1.e6,1.e12):
        if L<1.e5:
            logerr=log(60*24*1.e8)+5+7.5*log(L)+.0175*L-L/8
        else:
            logerr=log(60*1.e8)+12.5*log(L)+15*sqrt(L)-L/8
            for m in [3,5,17,L-1,L,L+1,5*L]:
                j=ceil(10*L/m) if m<=L else 10
                bound=exp(5*L/(j*m))*sqrt(2*j*2**(1/j))
                assert bound<=exp(.5)*5*max(1,sqrt(L/m))
        assert logerr<-35.
        if L in (1150.,1.e5):
            print('Log of degree sum at',L,logerr)
    print('New constant margins passed.')
if __name__=='__main__':
    exponential()
    levels()
    graph()
    scales()
