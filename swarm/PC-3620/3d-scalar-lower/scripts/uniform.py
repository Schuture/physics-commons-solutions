"""Small tests and scalar margins for UNIFORM.md. Run in submission/."""
from math import exp,cos,log,pi,sqrt,atanh
import numpy as np
from period_tuning import Spectrum,grid
from scipy.special import ndtr
from clip import K
rng=np.random.default_rng(416831)

def hilbert(n):
    a,b=grid(n,.853)
    for rep in range(3):
        if rep==0:
            a0=a-.0105/n
            b0=b+.0105/n
        elif rep==1:
            a0=a+rng.choice([-.0105,.0105],n)/n
            b0=b+rng.choice([-.0105,.0105],n)/n
        else:
            a0=a+rng.uniform(-.0105,.0105,n)/n
            b0=b+rng.uniform(-.0105,.0105,n)/n
        s=Spectrum(a0,b0,60)
        h=np.sqrt(s.m[:,None])*s.H
        indices=np.arange(1,n+1)
        X=n*s.m
        d=indices-indices[:,None]
        D=X-X[:,None]
        G=np.zeros(n)
        A=np.zeros(n)
        diag=np.eye(n)
        off=1-diag
        for t in s.nodes:
            def factor(t):
                x=s.m+.5*s.g*t
                ratio=.5*s.g/(x[:,None]-s.m+diag)
                return np.sqrt(s.m/x)*np.prod((1-(off*ratio)**2)**-.5,axis=1)
            g=factor(t)
            ratio=abs(np.log(g/factor(-t)))
            assert np.all(g<9.)
            assert np.all(ratio<=.52+1.1/indices+.7/np.minimum(indices,n+1-indices))
            G+=g/s.quad
            A+=.5*n*s.g*t*g/s.quad
        assert np.all(abs(A)<2.51)
        assert np.all(abs(A)<.37+2.2/indices+.49/(n+1-indices))
        assert np.max(abs(np.diag(h)-G))<1.e-10
        principal=off*np.sqrt(X[:,None]/X)*A/(D+diag)
        remainder=h-principal-np.diag(G)
        assert np.max(abs(remainder)*d*d/np.sqrt(1+abs(d)))<2.2
        skew=off/(d+diag)
        skew1=off/(D+diag)
        rank=off*A/np.sqrt(X)/(np.sqrt(X[:,None])+np.sqrt(X))
        assert np.max(abs(principal-skew1*A+rank))<1.e-13
        norm=lambda u:np.linalg.norm(u,2)
        assert norm(skew)<pi and norm(skew1-skew)<.072
        assert norm(remainder)<19.
        assert norm(rank)<=sqrt(log(n)+3)*(.37*sqrt(log(n)+3)+4.6)
        assert norm(h)<36+.37*(log(n)+3)+4.6*sqrt(log(n)+3)
        if rep==2:print('matrix n, diagonal max, first moment, residual norm, full norm',n,max(G),max(abs(A)),norm(remainder),norm(h))

def products(n):
    a,b=grid(n,.853)
    s=Spectrum(a+rng.uniform(-.0105,.0105,n)/n,b+rng.uniform(-.0105,.0105,n)/n,50)
    r=np.arange(n)
    diag=np.eye(n)
    off=1-diag
    d=r-r[:,None]
    D=n*(s.m-s.m[:,None])
    Tsum=0.
    for j in range(30):
        z=rng.uniform(-.5,.5,n)*n*s.g
        m=min(n-1,110)
        part=((abs(d)>20)&(abs(d)<=m))
        Y=np.sum(part*z/(d+diag),axis=1)
        terms=1+off*z/(D+diag)
        assert np.min(terms)>0.
        A=np.log(terms)
        rem=A-off*z/(d+diag)
        assert np.max(rem*d*d)<.010
        assert np.max(np.sum(part*rem,axis=1))<.002
        near=abs(z)*np.exp(np.sum(A*(abs(d)<=m),axis=1)+1.06)
        assert np.max(near*np.exp(-Y))<32.
        Tsum=max(Tsum,np.mean(np.exp(2*abs(Y))))
    for m in [1,2,10,50,100,210,2048,16384]:
        r=np.arange(1,m+1.)
        w=np.sqrt(r)/((20+r)*(21+r))
        w[-1]=sqrt(m)/(20+m)
        assert sum(w)<.355 and sum(w*(1+r)**.375)<13.
        z=.437*rng.uniform(-1.,1.,m)
        tilde=np.cumsum(z)/np.sqrt(r)
        assert abs(sum(z/(r+20))-w@tilde)<1.e-11
        assert exp(4*abs(w@tilde))<=(1-sum(w)/.355)+w@np.exp(1.42*abs(tilde))/.355+1.e-11
    print('far product statistics n, largest sampled mean exponential',n,Tsum)
    # Trigger a chord test for a bounded mean with disjoint conditioning.
    for b in [2.e3,1.e4,1.e10]:
        z=np.linspace(0,b,202)
        assert np.all(np.exp(.1*z/b)<=1+.106*z/b+1.e-13)

def gradient_tests():
    n=29
    k=np.sort(rng.uniform(.05,1.,n))
    z=rng.normal(size=n)+1j*rng.normal(size=n)
    for length in [.2,5.,123.]:
        h=np.floor(length*k).astype(int)
        M=sqrt(max(np.bincount(h,abs(z)**2)))
        G=np.exp(2j*np.linspace(0,length,6000)[:,None]*k)*z
        cost=np.linalg.norm(G,2)*sqrt(length/5999)
        assert cost<=4*sqrt(length)*M
    print('weighted Fourier synthesis, ratio to bound',cost/(4*sqrt(length)*M))
    # Approximate a modulated periodic function and test against the kernel
    for m in [1., 2., 8.]:
        x=np.linspace(-500*m,500*m,100001)
        y=K(x/m)/m
        err=abs(np.trapezoid(y*y,x)*m-4/(3*pi))
        assert err<1.e-7
        J=np.array([np.trapezoid(y[(abs(x)>=j*10*m)&(abs(x)<(j+1)*10*m)]**2,dx=x[1]-x[0])
                    for j in range(50)])
        assert np.sum(np.sqrt(J))<.80/sqrt(m)
        print('kernel scale, L2 check error',m,err)
    # Joint Gaussian estimate for correlated tests, nonconstant gradients.
    m=19
    U=rng.standard_normal((45,m))+1j*rng.standard_normal((45,m))
    g=rng.standard_normal((1600,m))
    h=rng.standard_normal((1600,m))
    X=np.cos(2*pi*ndtr(g))
    Y=np.cos(2*pi*ndtr(h))
    d=2*pi/np.sqrt(2*pi)*np.exp(-g*g/2)*h
    G=-np.sin(2*pi*ndtr(g))
    radius=np.sqrt(np.max(G**2@(abs(U)**2).T,axis=1))
    speeds=np.max(abs((G*d)@U.T),axis=1)
    cost=np.mean(np.max(abs((X-Y)@U.T),axis=1))
    assert cost<2*pi*sqrt(2*log(4*len(U)))*np.mean(radius)
    assert np.mean(speeds/radius)<2*sqrt(2*pi*log(4*len(U)))
    print('Gaussian path tests, mean norm, speed ratio',cost,np.mean(speeds/radius))

def constants():
    assert 4.2*sqrt(.584/.136)<8.9
    assert 4.2*sqrt(1.584/1.126)*2*.437/pi<1.4
    assert .437/.979<.447
    assert -.5*log(1-.437**2/.542**2)<.53
    for j in range(1,10000):
        assert .5*log((j+.0105)/(j-.8635))<=1.1/j
        x=j-.458
        A=.437/(x*x-.437**2)
        B=.437*A/x
        if j==1:
            assert A<4.26 and B<3.43
        else:
            assert A<.8/j**2 and B<.46/j**3 and -.5*log(1-(.437/x)**2)<.18/j**2
    assert 2*(.021*4.26+.042*3.43)+2*(.021*.8+.042*.46)*2/3<.52
    assert .53+.18*2/3<.7
    assert 8.9*.437*2/pi<2.5
    assert 8.9*.437**2/2*sqrt(1/.563)/(.979*.542)<2.2
    assert 2.2*2*sqrt(2)*3<19
    assert 2*.021/.979*pi*pi/6<.072
    assert 8.9+19+2.5*(pi+.072)<36
    assert 2.2*sqrt(1.5/.563)+.49*sqrt(1.65/.563)<4.6
    assert pi/(2*sqrt(20))<.355
    assert 2**.375*10<13
    assert 2*(1+exp(1+.66*1.42**2)*26/.71)<800
    assert .437*exp(.894*sum(1/j for j in range(1,21))+1.06+.002)<32
    assert 6*32*sqrt(1100)+1<6500
    assert 6+4*pi*pi/6<16
    assert 2*sqrt(2*pi*15)*pi/2<32
    assert (pi/2)*sqrt(2*pi)*sqrt(4*15)<32
    assert .02722*log(303)/311>.0005 and .02722*log(8)/16>.0005
    assert .0027*log(log(4))/log(4)>.0005 and .0027*log(8)/8>.0005
    for d in np.geomspace(303.,1.e100,3000):
        assert 2*d+log(1030*log(d)/4)>613
        assert log(1031*log(d)/4)<.03*d
        assert 10.075*sqrt((1+log(2.03)/log(d))/1030)<.333
    assert .853*3-2-2*sqrt(3)*pi/300-.006-1.e-6>.516
    assert -4/pi**2*log(cos(pi*.853/2))<.5977
    assert 2*10*160*sqrt(2*pi)<1.e4
    assert 10*160*sqrt(2*pi)<5000
    for L in np.geomspace(613.,1.e8,1200):
        assert L/2>=47.74*log(L)
        assert 36+.37*(L+3)+4.6*sqrt(L+3)<.63*L
        assert 15*L**9/15000/(181*L)**1.748>1000*L
        D=3601*L
        S=7*.437*exp(.894*(1+log(D))+1.06)
        R=8*D**.874*exp(1.06)
        assert .63*L*S<=L**3.45
        assert 36*sqrt(L*(1+L))*1.3*R<L**4.15
        assert 30*sqrt(L)<2*L
        assert 2+2*L**(4.15-7.95)+10*pi/sqrt(L)<4
        assert 300*5000*L**(3.45+2-7.95)<.18
        assert 300*4*L**(3.45+1-5.7)<.41
        assert 80*L**(1+5.7-7.95)<.03
        assert (1+8*13*L**(1+5.7-7.95))*14<16
        assert 20*sqrt(602)*L**(3.45+7.95+.5-12.95)<.65
        assert 4*sqrt(300)*L**(3.45+.5+4.15-12.95)<.05
        assert 4*2*6500*.63*L<.65*L**2.7
        assert 2*L**(37.1+4.15-47.74)<.01
        assert 2.392/L**(9.999**2/1.196-83.2)<.25
        assert sqrt(4/(3*pi))+14/L**1.5<.7
        assert 120*.7*L**(.5+2.7-8.4/2)<.06*sqrt(log(L))
        assert 4*130*L**(2.7+.5-37.1/2+14.35)<.86
        assert 125/sqrt(300)*L**(.5+12.95-41.6+27.8)<.8
        assert 21*L**(9.4-9.9)<1.
        assert 20*L**(9.9+37.1-47.74)<.2
        assert 2*10*3*L**(8.4+4.15-14.35)<.00065
        assert 100*8*L**(2*(8.4+4.15)+1-47.74)<1.e-15
        assert 10*7*L**(1+5.7-7.95)<.1
        assert 30*3000*L**(1-27.8+8.4)<.01
        assert 3000*36*16*L**(8.4-27.8+2*7.95)<.0004
    assert .516/1031>.0005
    print('shorter cells, group, kernel and spectral inequalities passed')

def middle():
    A=20.25
    B=20.251
    v=.5587
    y=.3332
    a=A*y*y/(2*v)-2
    assert a>.0119
    assert sqrt(2*B*y*(y+.00004)/v)<2.84
    assert log(6*300*B/4)+1.5*log(1.5/.0119)-1.5+8*.0119-16<-.9
    c=(.588-2*sqrt(3)*pi/300-1.e-10)/1.000671/B
    assert c>.02722
    assert .02722*.01*exp(.92)/2**.01>.00067
    print('middle window log margin, width coefficient and uniform lower coefficient',
          -log(6*300*B/4)-1.5*log(1.5/.0119)+1.5-8*.0119+16,c,.02722*log(303)/311)
    for d in np.linspace(8,335,1000):
        delta=2*exp(-d)
        n=A*(d+8)/delta**2
        m=.695*log(n/.021)/n
        assert n>7.e8
        assert m/delta<.00004 and n+1<B*(d+8)/delta**2
        assert v>.558612+1.11/n+n*m*m+4.1*pi*m/300
        assert y+.5*m/delta<(1-.5/n-1.5*m)/3
        t=n*y*delta/v
        p=300*(n+1)
        assert log(2*(1+p*sqrt(2*t*(v*t/n+m))))-t*y*delta/2<-.9
    # Sums at perturbed endpoints and individual errors in normalized energy.
    for n in [3,9,50,300]:
        r=.853
        a,b=grid(n,r)
        near=rng.choice([-1.,1.],(2,n))*pi/(600*n)
        A=n*(np.sqrt(a)+near[0])**2
        B=n*(np.sqrt(b)+near[1])**2
        assert max(abs(A-n*a))<.0105 and max(abs(B-n*b))<.0105
        B=np.r_[0.,B]
        hi=min(min(B[i]+B[:n-i+1]+B[n-i::-1]) for i in range(n+1))
        lo=max(max(A[i]+A[:n-i]+A[n-i-1::-1]) for i in range(n))
        G=.559-2*sqrt(3)*pi/300-3*pi*pi/(2*300**2*n)
        assert lo<=n-.559/2-G/2 and hi>=n-.559/2+G/2
        print('n, endpoint margins after spectral erosion',n,hi-lo-.006,G-.006)
if __name__=='__main__':
    for n in [2,7,31,80,256]:hilbert(n)
    products(200)
    gradient_tests()
    constants()
    middle()
