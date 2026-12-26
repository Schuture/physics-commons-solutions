"""Finite checks of high/low energy stability estimates and scale constants.
All Galerkin calculations are floating-point experiments.
"""
from clip import filter_orbit,pi,log,sqrt,rng
import numpy as np
from scipy.linalg import eigh

def young():
    # Test the estimate of a short integral by a dyadic decomposition.
    N=2**12
    t=np.arange(N)/N
    for q in range(1,9):
        n=10*q
        h=n/3
        z=np.exp(1j*(np.sin(15*t)*2+np.sin(t*2**q)))
        R=(rng.random(N)-.5)*np.exp(2j*n*t)
        dt=h/N
        K=H=0.
        I=np.cumsum(np.r_[0,R])*dt
        for d in 2**np.arange(13):
            K=max(K,np.max(abs(I[d::d]-I[:-d:d]))*sqrt(n/(d*dt)))
            H=max(H,np.max(abs(z[d::d]-z[:-d:d]),initial=0)*sqrt(n/(d*dt)))
        prev=z[0]*I[-1]
        for j in range(1,13):
            step=N//(2**j)
            val=z[::step]@np.diff(I[::step])
            assert abs(val-prev)<=.5*K*H*h/n+1.e-12
            prev=val
        assert abs(R@z*dt-prev)<1.e-11
        assert abs(prev)<=K*sqrt(h/n)+12*K*H*h/n
    print('dyadic integral samples passed')
    x=np.linspace(-1.,1.,20001)
    chi=lambda t:np.where(abs(t)<.5,np.cos(.5*pi*np.sin(pi*t)**2),0.)
    w=chi(x)
    dx=x[1]-x[0]
    v=np.gradient(w,dx)
    assert max(abs(v))<10 and max(abs(np.gradient(v,dx)))<100
    assert max(abs(np.sum([chi(x+j*.5)**2 for j in range(-2,3)],axis=0)-1))<1.e-10

def check_spectral():
    n,P,N,M=8,192.,8192,3.
    s,x,q,D=filter_orbit(n,N,P,1.,M)
    qhat,Dhat=(np.fft.fft(z)/N for z in (q,D))
    m=np.arange(-140,141)
    freq=m*2*pi/P
    ij=m[:,None]-m
    H=np.diag(freq*freq)+qhat[ij]
    E=Dhat[ij]
    assert np.amax(abs(E[np.ix_(abs(freq)<=1/(4*M),abs(freq)<=1/(4*M))]))<1.e-10
    a,V=eigh(H)
    b,U=eigh(H+E)
    mask=b<=1.2
    print('first six Galerkin edges before and after',a[:6],b[:6])
    print('max shifts n*|db| below 1.2',max(abs(a[mask]-b[mask]))*n)
    sup=np.max(abs(Dhat))
    max_ratio=0
    for i in np.where(mask)[0]:
        u=U[:,i]
        v=V[:,i]
        # Identity using the shifted test energy
        dot=np.vdot(v,u)
        matrix=np.vdot(v,E@u)
        assert abs((b[i]-a[i])*dot-matrix)<1.e-12
        est=sup*np.sum(abs(u))*np.sum(abs(v))
        assert abs(matrix)<=est+1.e-13
        max_ratio=max(max_ratio,abs(matrix)/(est+1.e-30))
        if b[i]<1/(100*M*M):
            high=(abs(freq)>1/(4*M))
            assert np.linalg.norm(u*high)<=20*M*M*max(abs(q+D))
            assert np.linalg.norm(v*high)<=20*M*M*(max(abs(q))+abs(a[i]-b[i]))
            # Zero low-low and cross estimates. The high-high term has to
            # be removed once when bounding by norms of D applied to u,v.
            left=np.linalg.norm(u*high)*np.linalg.norm(E@v)
            right=np.linalg.norm(v*high)*np.linalg.norm(E@u)
            extra=max(abs(D))*np.linalg.norm(u*high)*np.linalg.norm(v*high)
            assert abs(matrix)<=left+right+extra+1.e-14
        if b[i]>.01:
            k=sqrt(b[i])
            for sign in [1,-1]:
                z=u*(1-sign*freq/k)
                r=sign*k*P/(2*pi)+m
                # Quasiperiodic translation of the demodulated envelope
                for j in range(9):
                    L=2**j
                    shell=(abs(r)>=L)&(abs(r)<2*L)
                    h=P/(4*L)
                    multiplier=np.exp(2j*pi*r*h/P)-1.
                    translate=np.linalg.norm(z*multiplier)
                    assert np.linalg.norm(z*shell)<=translate/sqrt(2)+1.e-13
                    assert np.sum(abs(z*shell))<=sqrt(4*L)*translate+1.e-13
    print('max pairing divided by Fourier bound',max_ratio)
    # Short free windows, separation into at most two intervals
    for w in [.05,.002,.0005]:
        for energy in [0.,.01,.41,.96]:
            inside=abs(freq**2-energy)<=w
            u=rng.normal(size=len(m))*inside
            if np.sum(inside)==0:continue
            u=u/np.linalg.norm(u)
            M0=P/16.
            norm=0.
            for sign in [1,-1]:
                rep=(freq>=0) if sign>0 else (freq<0)
                v=rep*u
                dist=freq-sign*sqrt(energy)
                assert np.linalg.norm(v*dist)<=sqrt(w)*np.linalg.norm(v)+1.e-9
                S=np.exp(1j*x[:,None]*dist)@v
                norm+=np.mean(abs(S*D)**2)
                block=N//16
                local=np.max((D**2).reshape(-1,block).mean(axis=1))
                assert np.mean(abs(S*D)**2)<=2*local*(1+M0**2*w)*np.linalg.norm(v)**2+1.e-10
            assert np.linalg.norm(E@u)**2<=2*norm+1.e-10

def numerical_constants():
    # Both the earlier and final exponents of CLIP.md in log scale.
    for L in np.geomspace(1.e12,1.e190,100):
        assert 1e8*log(L)<L/100
        assert 5000**2/(4*12)>500000
        assert 10005*sqrt(log(3*L))/sqrt(1.e10*log(L))<.11
    V=-4/pi**2*log(np.cos(.76*pi/2))
    print('reference variance coefficient at .76',V)
    assert V<.41
    for L in np.geomspace(2.e7,1.e190,1000):
        l=log(L)
        assert 1.e4*l<L/100
        assert (2*5000**2/2.28**2)-20/L>2.e6
        assert 120000/L<.01
        assert 5*(1+L**(-4))*np.exp(.01)<L
        assert 32*(1+1/L)<L
        assert 2.e5<L and 1.e6/1000>100
        assert log(2)+100*L-500*L<-50
        assert 2000*sqrt(L)<L
        assert log(3e7)<2*l
        assert 37**2/(2*.41)>1600+1
        assert 134**2/11>1601
        assert 84-200/2<-10
        assert 84-5000/2<-1600
        assert 84-1600/2<-710
        assert -700+2*310+5<-70
        assert 100*L**(-8)<.001 and 2/sqrt(l)<1
        assert 5000*l-L/16<-L/20
        assert 100*L**(-8)<.01
        assert 200*L**(-9)<.01
    for d in np.geomspace(1.e7,1.e190,1000):
        assert 2*d+log(1.5001e4*log(d))<3*d
        assert 39.01*sqrt(log(3*d)/(1.5e4*log(d)))<.33
        assert 137.01*sqrt(log(3*d)/(1.9e5*log(d)))<.33
        assert .185/15001>1.2e-5 and .185/190001>9.7e-7
    # C18 using the norm of a smooth cutoff improves the range.
    for d in np.geomspace(29500.,1.e190,1000):
        L=2*d
        assert 1300*log(L)<L/4
        assert 2*d+log(200001*log(d))<3*d
        assert 39.01*sqrt(log(3*d)/(15500*log(d)))<.33
        assert 137.01*sqrt(log(3*d)/(2.e5*log(d)))<.33
        assert .185/15501>1.19e-5 and .185/200001>9.2e-7
        assert log(6)+240000/L+20/L**1.0<log(L)
        assert 1.e6/1000>100 and 2*5000**2/2.28**2-20/L>2.e6
        assert 400*100<L and 20*sqrt(1000*L)<L**1.2
        assert log(3.e7)<2*log(L)
        assert 2*sqrt(3*(1+200*sqrt(log(L))))<=L
        assert 2/sqrt(log(L))<=1
        assert 84-1020/2<-425 and 84-800<-710
        assert log(8)-419*log(L)<-418*log(L)
        assert 1020+215<1300 and 4+3-430<-414 and 405-414<-8
    assert 74/(.41*pi)*sqrt(pi*.41/(4*.39*.126))<200
    intervals=np.r_[np.geomspace(log(4),8,1000),np.geomspace(8,4000,1000),
                    np.geomspace(4000,29500,1000)]
    for d in intervals:
        c=.00227/d if d<8 else .029/(d+20*(d<4000))
        assert c*log(d)>1.e-5
    assert .00227*log(log(4))/8>1.e-5
    assert .029*log(8)/4020>1.e-5
    assert .029*log(29500)/29500>1.e-5
    print('improved clipping threshold and full contrast range constants passed')
    # Low-frequency separation and local averaging, normalized scales
    assert 1/(1/16-1/100)<20
    assert .125-3*(.005+.005)>.09
    assert 2*.095/1.01>.185
    assert 3*.33/.999<1
    print('large logarithm tests and final factors passed')

def translated():
    # C11 simultaneously for all translates in the L2 norm.
    m=2048
    N=70
    dx=N/m
    x=np.arange(m)*dx
    rng=np.random.default_rng(1004)
    for j in range(5):
        R=rng.normal(size=m)*np.exp(1j*2*x)
        Z=np.exp(1j*(np.sin(x*2*pi/N)+np.sin(7*x*2*pi/N)))
        norm=lambda v:np.linalg.norm(v)*sqrt(dx)
        K=H=0.
        c=np.cumsum(np.r_[0.,R,R])*dx
        for d in 2**np.arange(11):
            K=max(K,np.max(abs(c[d:d+m]-c[:m]))*sqrt(N/(dx*d)))
            H=max(H,norm(Z-np.roll(Z,-d))*sqrt(N/(dx*d)))
        for d in 2**np.arange(11):
            I=np.cumsum(np.r_[0.,Z*R,Z*R])*dx
            v=I[d:d+m]-I[:m]
            assert norm(v)<=K*norm(Z)*sqrt(dx*d/N)+10*K*H*dx*d/N+1.e-10
    print('translated envelope estimate passed')

if __name__=='__main__':
    young()
    check_spectral()
    numerical_constants()
    translated()
