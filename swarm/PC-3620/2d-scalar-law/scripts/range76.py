"""Small-case checks of angular estimates, multiplicities and thresholds in polygon.md.
Separate from the two integer certificate calculations.
"""
from pathlib import Path
import mpmath as mp
from math import pi,sqrt,log,exp,ceil,sin
import numpy as np
rng=np.random.default_rng(49232)

def scales():
    assert 2/3*(76+log(7.8*sqrt(76)))>53.4
    assert 2/3*(76+log(7.8*sqrt(76)))+.0001<.71*76
    assert 2*log(1.e8/pi**2+1)<.61*53.4
    assert .916**2/(4*.0452)>4.64 and log(2)<.03*53.4
    assert (.916+.0001)/(1-9*pi*pi/100**2)<.926
    assert .926+.01/sqrt(53.4)<.93 and .93*pi*pi*sqrt(.71)<7.8
    for L in (53.4,54.,55.,57.,60.,62.8,70,100.,300.,500.):
        R=(140*L)**4
        h=pi*exp(-L)
        Q=10**3*sqrt(R)
        assert R>3.e15 and h*R<6.4e-8 and L*h*R<3.5e-6 and Q<2.e-5*R
        assert Q**2*h*h*R<4.1e-9
        assert 2*.00005**2*exp(L)/.18**2>14*L
        assert 2*.191*(1+L/2+.175)+.3*exp(-2*L)<.2*L<1.5*L/(2*pi)
        assert 2**(-.25)*(1+L/2)+2<.48*L
        assert .3*exp(-L)+.6*(1+L/2)+4.5*.30*sqrt(2)*.48*L<1.5*L
        assert 50<1.5*L
        assert 2/sqrt(.499*.99)<2.85 and pi*sqrt(2/.99)<4.6
        cn=2.85*.191/sqrt(2)*(1+L/2+3/16)+4.6*.22
        assert cn<.23*L and .2+.23*sqrt(.00002)<.21
        assert .21+.23*pi/2+400*h<.58
        assert .21+.46+400*h*sqrt(R+1)<.68
        assert .0021+.46+400*h*sqrt(R+1)<.47
        assert sqrt(.47*.58)<.525 and sqrt(.68*.58)<.64
        assert 4*L*sqrt(10*h)<1.e-7
        assert .525/140+2.e-7<.004
        assert 1+log(2001*R)<L
        assert 2.001+4.01*.501<10*(8*.999*.249*.249)
        assert 2.001+4.01*.501*300*R*h<3*(8*.499*.249*.999)
        assert 8.01e-6+40*R*h*h*Q**2<1.e-5
        assert 2*.64/140*8/7<.011
        err=11*(R+1)**2*h*h*.011+5.e-6*h*4*L
        assert 1.6e9*err<1.e-6
        tight=20*L/Q*.2
        loose=(22*R/Q**2+6*L**2/Q)*.2
        assert tight<4.e-9 and loose<4.6e-6
        assert 2*sqrt(2*tight*loose)<4.e-7
        assert 4*.18*2*sqrt(3)<2.5
        second=sqrt(2.5*L*sqrt(R)*h*3*L*R*h)
        assert second<1.e-8
        assert R**(-.5)+sqrt(2)*4.e6*err+4.e-7+second<1.e-6
        assert 1.e5>(1+1.01*.004)**2/(2.65e-5-1.01*.004**2)
        assert (3.9e-5-1.e-6)/sqrt(2)>2.65e-5
        if L==53.4:
            print('At minimum log N: Rh, commutator, two far sums and short estimates',R*h,1.6e9*err,tight,loose,second)
    t=np.linspace(.00001,1,10001)
    assert np.all(.3/np.sin(pi*t/2)<=.191*(1+.7*t*t)/t)
    assert pi*pi/(24-pi*pi)<.7
    y=np.linspace(0,.5,50001)
    assert np.all((1+.7*y*y)/np.sqrt(np.cos(pi*y/2)) <=1.+3*y*y+1.e-14)
    assert .0038*76**(-2/3)*exp(-4/3*(76-45.5))>4.5e-22
    assert 4.e-7*exp(-91/3)/(45.5+log(2))>4.5e-22
    assert 4*1.01*234**(2/3)/pi*exp(-76/3)*14<1.e-8
    print('Mesh, amplitudes, harmonic and energy estimates passed.')

def intervals():
    data=Path(__file__).resolve().parents[1]/'output/chords.txt'
    cuts={-1:[],1:[]}
    for l in data.read_text().splitlines():
        if l.startswith('Tail'):s=int(l.split()[2][2:])
        if l.startswith('Core'):
            cuts[s].append(tuple(map(int,l.split()[1].split('..'))))
    for s,ar in cuts.items():
        assert ar[0][0]==0 and ar[1][0]>=700
        assert all(r<l for (_,r),(l,_) in zip(ar,ar[2:]))
        print('Sign, intervals, second left endpoint and least skip-one separation',
            s,len(ar),ar[1][0],min(l-r for (_,r),(l,_) in zip(ar,ar[2:])))
    # Cutoff slopes and commutator at a sample of the actual interval ends.
    edges=np.unique(np.r_[np.array(cuts[-1]).ravel(),np.array(cuts[1]).ravel()])
    x=np.clip(edges[:,None]+np.linspace(-2,2,17),0,500001)
    x=np.unique(x)*1.e-6
    def vec(s):
        a,b=np.array(cuts[s]).T*1.e-6
        left=(x[:,None]-a[None,:]-.1e-6)/.9e-6
        left[:,0]=1
        right=(b[None,:]-x[:,None]-.1e-6)/.9e-6
        u=np.clip(np.minimum(left,right),0,1)
        return u/np.linalg.norm(u,axis=1)[:,None]
    v1=vec(1);v2=vec(-1)
    # Use the distances of the two normalized factors.
    d=np.linalg.norm(np.diff(v1,axis=0),axis=1)+np.linalg.norm(np.diff(v2,axis=0),axis=1)
    ix=np.diff(x)>1.e-13
    slopes=np.max(d[ix]/np.diff(x*x)[ix])
    assert slopes<1.6e9
    # Check integrated Schur estimates in a finite case.
    worst=0.
    for _ in range(80):
        n=28
        J=rng.uniform(1,100.,size=n)
        r=J.max()
        a=rng.uniform(0,1,(n,n))
        a=a+a.T
        Z=np.array([np.linalg.norm(a[:,J>=t],2)*t**.25 for t in J]).max()
        norm=np.linalg.norm(a*np.maximum(J[:,None],J[None,:])**2,2)
        worst=max(worst,norm/(r**1.75*Z))
        assert norm<=2*8./7*Z*r**1.75
    print('Max slope wrt x^2 and finite integrated norm ratio',slopes,worst)

def geom():
    mp.mp.dps=110
    peak=np.zeros(6)
    for L in (53.4,54.5,61,72,82):
        n=int(mp.floor(mp.exp(L)/4))*4+1
        h=mp.pi/n
        R=mp.mpf(140*mp.log(n))**4
        Q=10**3*mp.sqrt(R)
        g=mp.mpf('1.e-6')*h*h
        r=mp.sqrt(1+mp.mpf('.259')*h*h)
        root=lambda j:mp.exp(mp.j*j*h)
        def v(j):
            z=r*root(j)
            return g*mp.mpc(mp.nint(z.real/g),mp.nint(z.imag/g))
        def d(p):return (abs(p)**2-1)/h**2
        count=np.zeros(3,int)
        for trial in range(800):
            j=int(n*rng.uniform())
            t=j*h
            a=mp.mpf(str(rng.choice([-.5,.5,0.,.00075,rng.uniform(-.49,.49)])))
            u=R*h*mp.mpf(str(rng.uniform(-.49,.49)))+1j*a
            e=root(j)
            p=v(j)+h*e*u
            kind=trial%3
            if kind==0:
                l=int(Q*rng.uniform(-1,1))
                if not l:l=1
                i=int(R*rng.uniform(-.7,.7)/abs(l)) or 1
            elif kind==1:
                i=int(rng.choice([-23,-3,-1,1,5,101]))
                l=int(R*rng.uniform(-.6,.6)/abs(i))
                if abs(l)<Q:continue
            else:
                i=int(rng.choice([-23,-5,-1,1,7,111]))
                l=n+i-2*int(.5*R*rng.uniform(.0001,.9)/abs(i))
            if (i-l)%2==0:l+=1
            pout=p-v(j+i)-v(j+l)
            S=max(1+abs(d(pout)),1+abs(d(p)))
            if S>R+1:continue
            count[kind]+=1
            if kind==2:
                assert (n-abs(i-l))*abs(i)<3*R
                assert abs(.3/(n*mp.sin((i-l)*h/2)))<.1*h
                peak[0]=max(peak[0],float((n-abs(i-l))*abs(i)/R))
                continue
            assert abs(i*l)<=10*S
            u2=(pout+v(j+i+l))/(h*e)
            dv=abs(abs(u2)**2-abs(u)**2)
            bound=11*(S*h)**2+5.e-6*h
            # The change of squared offset is computed also from the difference of energies.
            z=u2-u
            v0=-4*r*mp.sin(i*h/2)*mp.sin(l*h/2)/h
            mid=mp.exp(mp.j*(i+l)*h/2)
            diff=z-v0*mid
            assert abs(diff)<=4.e-6*h
            de=(abs(r+h*u)**2-abs(-r*root(i+l)+h*u2)**2)/h**2
            change=abs(u2)**2-abs(u)**2
            total=h*(de+change)/(2*r)
            tm=mp.sin((i+l)*h/2)*mp.im(diff/mid)
            calc=v0*(total-tm)/mp.cos((i+l)*h/2)+mp.re(mp.conj(diff)*(u+u2))
            assert abs(change-calc)<mp.mpf('1.e-67')
            assert dv<=bound
            peak[1]=max(peak[1],float(dv/bound))
            peak[2]=max(peak[2],float(abs(i*l)/S))
            if kind==0:
                D1=(abs(r+h*u)**2-1)/h**2
                D2=(abs(-r*root(i+l)+h*u2)**2-1)/h**2
                err=abs(D1+D2-mp.mpf('.518')-2*(a-i)*(a-l))
                peak[3]=max(peak[3],float(err))
                assert err<mp.mpf('8.01e-6')+40*R*h*h*Q**2
            else:
                # Large separation of one index, both signs of the other.
                ds=abs(d(pout)-d(p-v(j+i)-v(j+l+1)))
                assert ds>.85*abs(i)
                assert abs(d(pout)+d(p))>.8*abs(i*l)
                peak[4]=max(peak[4],float(abs(i)/ds))
                peak[5]=max(peak[5],float(abs(i*l)/abs(d(pout)+d(p))))
                assert abs((pout+v(j+i+l))/h)<.51
                jin=j+n+i+l
                assert abs((pout-v(jin-l)-v(jin-i))-p)<mp.mpf('1e-70')
        assert min(count)>0
    print('Short, offset, index product, center error and two separation ratios',peak)

def far():
    # Check square-root cancellation of the two Schur bounds, and reverse
    # multiplicity, on a smaller version with exact real momenta.
    n=100000001
    h=pi/n
    R=10000;Q=300
    v=lambda j:np.sqrt(1+.259*h*h)*np.exp(1j*j*h)
    peak=np.zeros(3)
    for a in (-.5,-.1,0.,.2,.5):
        for b in (-.49,.1,.45):
            p=v(0)+h*(b*h*R+1j*a)
            J=1+abs((abs(p)**2-1)/h**2)
            z=0.;z1=0.;t0=0.
            for i in (-7,-2,-1,1,3,10):
                l=np.r_[np.arange(-R,-Q),np.arange(Q+1,R+1)]
                w=p-v(i)-v(l)
                D=(abs(w)**2-1)/h**2
                t0=max(t0,np.sum(1/(1+abs(D)))/(1+3*log(n)/abs(i)))
                keep=(abs(D)<=R)&((l-i)%2==1)
                L=l[keep]
                if len(L):
                    ck=abs(.3/(n*np.sin((L-i)*h/2)))
                    z+=np.sum(ck/(1+abs(D[keep])))
                    z1+=np.sum(ck/np.maximum(J,1+abs(D[keep])))
                    e=w[keep]+v(i+L)
                    assert max(abs(e))<.51*h
            peak=np.maximum(peak,[t0,z/(22*R/Q**2+6*log(n)**2/Q),z1/(20*log(n)/Q)])
    assert max(peak)<1
    print('One-lag sums, unrestricted row and high input row ratios',peak)

def near():
    # Radius-dependent sharpening of the absolute count and the Schur sums.
    peak=np.zeros(4)
    for n in (129,257,513):
        h=pi/n
        l=np.arange(1,n,2)
        rl=2*sqrt(1+.259*h*h)*np.cos(l*h/2)
        g=.30/(n*np.sin(l*h/2))
        early=l<=n/2
        L=log(n)
        assert np.sum(g[~early]/np.sqrt(rl[~early]))<.22
        assert np.sum(g[early]/np.sqrt(rl[early]))<=.191/sqrt(2)*(1+L/2+3/16)
        a=np.exp(1j*h*np.arange(2*n))
        q=rl[:,None]*a[None,:]*np.exp(.5j*h*l[:,None])
        bound=lambda t:2*np.sum(g)+.3/n+sqrt(t+.00002)*(2.85*np.sum(g[early]/np.sqrt(rl[early]))+4.6*np.sum(g[~early]/np.sqrt(rl[~early])))
        for rad in (.99,1.,1.01):
            for angle in (.0,.34,.5,.59):
                p=rad*np.exp(1j*h*angle)
                ds=abs((abs(p-q)**2-1)/h**2)
                d0=abs((rad**2-1)/h**2)
                for T in (0,.0001,.1,1.,6.,16.):
                    # The low part of the count test uses only small angles.
                    assert (T+.00002)*h*h/(.99*sqrt(2))<.01
                    num=np.sum(ds<=T,axis=1)
                    b=2+np.where(early,2.85,4.6)*np.sqrt((T+.00002)/rl)
                    c=g@num+.3/n*(d0<=T)
                    assert np.all(num<=b) and c<=bound(T)
                    peak[0]=max(peak[0],max(num/b));peak[1]=max(peak[1],c/bound(T))
                v=np.sum(g[:,None]/(1+ds))+.3/n/(1+d0)
                v2=np.sum(g[:,None]*(ds>=16)/(1+ds))+.3/n/(1+d0)*(d0>=16)
                peak[2]=max(peak[2],v/L)
                peak[3]=max(peak[3],v2*4/L)
    assert peak[2]<.58 and peak[3]<.68
    print('Peak one-lag and summed count ratios, full and scaled tail sums per log N',peak)

if __name__=='__main__':
    scales()
    near()
    intervals()
    geom()
    far()
