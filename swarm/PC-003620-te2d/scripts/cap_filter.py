"""Diagnostics for the deterministic, gap-sized common-gap correction.
Small grids and finite differences are used here only as tests.
"""
from math import pi,sqrt,ceil,log10,log,exp
from collections import Counter
import numpy as np
from clipping import setup, phases, discrepancy
rng=np.random.default_rng(273648)
tau=2*pi
worst={}

def test(key,x,y,tol=1.e-13):
    if x>y*(1+1.e-10)+tol: raise AssertionError((key,x,y))
    if y>1.e-25: worst[key]=max(worst.get(key,0.),float(x/y))

def counts():
    for n in (29,101,321,513):
        e,v,g,h=setup(n)
        k=np.arange(len(v))
        sep=k[None,:]-k[:,None]
        D=v[:,None]-v
        pc=np.unique(D,return_counts=True)[1]
        assert pc.max()==2*n and np.sort(pc)[-2]<=2
        for rho in [.05,.17,.38]:
            near=((abs(np.sin(h*sep))<=rho)&(sep!=0))
            q=g*D[near]
            test('omitted pairs',len(q),20*(rho+1/n)*n*n)
            z=np.unique(D[near],return_counts=True)[1]
            test('omitted norm squared (Parseval)',sum(z*z)/(4*n*n),20*(rho+1/n))
            widths=[1.,9.,100.]
            for T in widths:
                for p in e[:15]+rng.random(15)*h*h:
                    m=np.sum(np.abs(abs(p-q)**2-1)<=T*h*h)/(2*n)
                    test('omitted near-circle row',m,100*sqrt(T*(rho+1/n)))
        # Projection of the differences between the indices of J
        # on the normal of a transverse arc I.
        for B in (16,28,44):
            w=tau/B
            I=(k*B//(2*n)).astype(int)
            for i in range(B):
                a=tau*(i+.5)/B
                A=k[I==i]
                if len(A)>1:
                    Z=D[np.ix_(A,A)]
                    assert len(np.unique(Z[Z!=0]))==len(A)*(len(A)-1)
                    test('normal derivatives',g*np.max(abs((Z*np.exp(-1j*a)).real)),2*w*w)
                for j in range(B):
                    J=k[I==j]
                    d=abs(np.sin(a-tau*(j+.5)/B))
                    if len(J)<2 or d<.7:continue
                    q=D[np.ix_(J,J)]; z=(g*q*np.exp(-1j*a)).real
                    low=abs(h*d*(J[:,None]-J))/3.
                    test('transverse projection minimum',max((low[q!=0]/abs(z[q!=0])).ravel()),1)
                    mass=(1/(1+(z[q!=0]/w**2)**2)).sum()/(2*n)**2
                    test('inverse-square projection sum',mass,10*w**3/d)
    print('Exact nearest-grid coincidences and thin arc estimates passed.')

def multiplicity():
    # Covering of the allowed transfers, using the same square size as
    # for the rectangular filters. A spatial hash counts all overlaps.
    for B in [128,256,512,1024]:
        a=(np.arange(B)+.5)*tau/B
        unit=np.exp(1j*a)
        w=tau/B
        for d in [.12,.37,.6,.8]:
            q=unit[:,None]-unit
            m=abs(np.sin(a[:,None]-a))>=d
            q=q[m]
            pts=np.floor(q.real/(20*w)).astype(int)*100000+np.floor(q.imag/(20*w)).astype(int)
            k=np.unique(pts,return_counts=True)[1]
            test('rectangle overlap count',9*k.max(),1.e6/d)
            if 20*w<d*d*.1:
                test('lower radius of filter support',d/2,np.min(abs(q))-20*w)
                test('upper radius of filter support',np.max(abs(q))+20*w,2-d*d/8)
    print('Overlapping frequency rectangles passed.')

def torus():
    # Use coarser grid rounding for finite Fourier transforms. A complete
    # computation of the product, clipping, derivative pairing and means.
    n=61
    e,v,g,h=setup(n,(1/176)/(pi/n)**2)
    side=1024
    k=np.fft.fftfreq(side)*side
    grid=k[:,None]+1j*k
    fft=lambda a: np.fft.fft2(a,norm='forward')
    inv=lambda a: np.fft.ifft2(a,norm='forward')
    sq=lambda a: np.mean(abs(a)**2)
    B=24; w=tau/B
    def arc(j,style,A):
        a=(j+.5)*w
        t=np.arange(2*n)
        idx=t[t*B//(2*n)==j]
        y=np.zeros((side,side),complex)
        z=phases(n,style)
        np.add.at(y,(v[idx].real.astype(int)%side,v[idx].imag.astype(int)%side),
                   z[idx]/sqrt(2*n))
        S=inv(y)
        test('partial mass',sq(S),w)
        test('fourth moment',sq(abs(S)**2),2*w*w)
        cap=S/np.maximum(1,abs(S)/A)
        f=abs(S-cap)**2
        test('cap bound',max(abs(cap).ravel()),A)
        test('one-sided error',f.mean(),2*w*w/(A*A))
        test('cap L2',sqrt(sq(f)),2*w)
        q=g*(grid*np.exp(-1j*a)).real
        deriv=sqrt(np.sum(abs(q*fft(f))**2))
        test('Lipschitz contraction',deriv,1.1*sqrt(np.sum(abs(q*fft(abs(S)**2))**2)))
        test('cap derivative',deriv,4*w**3)
        return S,cap,f,a
    def low(L):
        return np.maximum(0.,1.-abs(k)/L)
    for L in [4,11,40,79]:
        m=2*low(2*L)-low(L)
        assert np.min(m)>-1.e-14 and max(m)<=1+1.e-15
        assert np.max(abs(m[abs(k)<=L]-1))<1.e-12
        assert max(m[abs(k)>=2*L])==0.
        test('filter kernel integral',np.sum(abs(np.fft.ifft(m))),3)
    for phase in ('coherent','fourth','iid'):
        A=.32
        X,Y,f,a=arc(0,phase,A)
        Z,U,y,b=arc(6,phase,A)
        q=g*(grid*np.exp(-1j*a)).real
        test('transverse product integral',np.mean(f*abs(Z)**2),100*(w**3/A**2+w**2.5))
        test('two capped factors',sq(X*Z.conj()-Y*U.conj()),400*(w**3/A**2+w**2.5))
        F=fft(f)
        G=fft(abs(Z)**2)
        G[0,0]=0
        est=np.sqrt(np.sum(abs(F)**2*(1+(q/w**2)**2))*np.sum(abs(G)**2/(1+(q/w**2)**2)))
        target=abs(np.mean(f*(abs(Z)**2-sq(Z))))
        test('weighted Bessel bound',target,est)
        # A smaller than universal support rectangle also suffices here.
        L=ceil(1.4*w/g)
        c=(np.exp(1j*a)-np.exp(1j*b))/g
        m=2*low(2*L)-low(L)
        M=np.outer(np.roll(m,round(c.real)),np.roll(m,round(c.imag)))
        Z0=fft(X*Z.conj())
        assert np.sum(abs((M-1)*Z0)**2)<1.e-18
        Z1=inv(M*fft(Y*U.conj()))
        test('filtered cap maximum',abs(Z1).max(),9*A**2)
        test('filtered L2 error',sq(Z1-X*Z.conj()),sq(X*Z.conj()-Y*U.conj()))
        print('Finite torus',phase,'cross correlation %.4g'%target,
              'bound %.4g'%est,'filtered error %.4g'%sqrt(sq(Z1-X*Z.conj())))
    print('Clipping, pairing and filters passed.')

def weight():
    for h in [.045,.024,.015]:
        for c in [.5,.125,.01]:
            g=c*h*h
            for width in [1.1,2.,4.]:
                for t in [.35,.6,.99,1.73,1.9]:
                    p=np.array([t,0.])
                    d=.3
                    # Count reciprocal points by intersecting two annuli,
                    # within a rectangle deduced from both energies.
                    y=sqrt(1-t*t/4)
                    r=3*width*h*h/min(t,y)
                    xx=(np.arange(-ceil(r/g),ceil(r/g))+.13214)*g+t/2.
                    yy=(np.arange(-ceil(2*r/g),ceil(2*r/g))-.3245)*g+y
                    y2=yy[None,:]**2
                    x=xx[:,None]
                    count=0.
                    for u in range(0,len(x),25):
                        A=1+abs(x[u:u+25]**2+y2-1)/h**2
                        B=1+abs((x[u:u+25]-t)**2+y2-1)/h**2
                        mask=(A<=2*width)&(B<=2*width)
                        count+=np.sum(1/(A*B)*mask)
                        test('Jacobian on intersection',d/5,t*np.min(yy))
                    test('weighted translated count',2*count,4000*c**(-2)*d**(-1)*(1+log(2*width))**2)
    print('Translated two-annulus weights passed.')

def constants():
    # Work in base 10 logarithms, rounded up on the right sides.
    d=-200.; w=-9999.; T=100.; R=50000.
    L=1.e8
    assert log10(pi)-L/log(10)<w
    assert R+2*(log10(pi)-L/log(10))<2*d-100.
    assert 3.4-T/4<-15 and 3.4+(T+d)/2<-15
    assert 5.-R/4<-15 and 20010.-R/2<-15
    assert 7+w/4.-.75*d+30.-d<-15
    assert 20010.+log10(L)+8.-L/(2*log(10))<-15
    print('Displayed powers at the threshold passed.')

if __name__=='__main__':
    for n in (9,13,29,61):
        for sty in ('coherent','fourth','iid','ones'):
            test('correction identity',discrepancy(n,sty),2.e-11)
    counts()
    multiplicity()
    torus()
    weight()
    constants()
    for key,val in sorted(worst.items()):
        print('%-38s maximum ratio %.6g'%(key,val))
    print('PASS')

