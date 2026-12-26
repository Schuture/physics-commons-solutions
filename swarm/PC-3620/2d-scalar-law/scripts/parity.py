"""Small numerical checks for fourth-root phases and products on consecutive blocks.
These tests are separate from the two integer certificates."""
import itertools as it
import numpy as np
from math import sqrt, log, pi, ceil, exp, factorial
from scipy.integrate import quad
from polygon_algebra import G_matrix

rng=np.random.default_rng(637201)
A=.3

def block_test():
    worst=0.
    for n,b in [(5,2),(5,4),(9,3),(13,5),(29,10),(57,13),(101,20)]:
        G,_=G_matrix(n)
        v=np.exp(1j*pi/n*np.arange(2*n))*sqrt(1+.259*(pi/n)**2)
        # Deterministic antipodes even in case of rounding ties.
        v[n:]=-v[:n]
        rows=np.arange(2*n)
        terms=[]
        mask=set()
        for l in range(1,n,2):
            g=G[0,(l+n)%(2*n)]
            extra=0
            for j in range(n):
                k=j+l
                edge=(min(j,k%n),max(j,k%n))
                assert edge not in mask
                mask.add(edge)
                part=-1 if j//b!=k//b or k>=n else j//b
                extra+=part==-1
                terms.append((l,j,k,part,g))
            assert extra<=min(n,l*ceil(n/b))
        assert len(mask)==n*(n-1)//2
        for trial in range(5):
            x=3*(rng.normal()+1j*rng.normal())
            osc=np.exp(1j*np.real(x*np.conjugate(v)))
            root=rng.choice([1.,1j],n)
            t=rng.choice([-1.,1.],n)
            U=np.vstack([np.diag(root*osc[:n]),np.diag(np.conj(root)*osc[n:])])
            eta=np.r_[t*root,t*root.conjugate()]
            M=(G*eta[:,None])*eta.conj()[None,:]
            B=.5*(U.conj().T@G@U).real-A/n*np.eye(n)
            assert np.max(abs(B.diagonal()))<1.e-12
            assert np.linalg.norm(B,2)<=A+A/n+1.e-12
            assert np.linalg.norm(M@M-np.eye(2*n)*A**2)<1.e-10
            H=np.zeros(ceil(n/b))
            coeff=np.zeros_like(B)
            cross=0.
            abs_sum=0.
            for l,j,k,part,g in terms:
                u=g*eta[j]*eta[k]
                assert abs(M[j,(k+n)%(2*n)]-u)<1.e-12
                y=2*np.real(u*osc[j]*osc[k])
                coeff[j,k%n]=coeff[k%n,j]=y/(2*t[j]*t[k%n])
                abs_sum+=2*g*g
                if part<0:cross+=y
                else:H[part]+=y
            p=t@B@t+A/n
            assert abs(H.sum()+cross+A/n-p)<1.e-10
            assert np.max(abs(coeff-B))<1.e-10
            assert abs(abs_sum-n*(A*A-(A/n)**2))<1.e-10
            assert np.linalg.norm(B,'fro')**2<=abs_sum+1.e-10
            assert abs(.5*np.vdot(osc.conjugate(),M@osc.conjugate())-A+A/n-p)<1.e-10
            for r in range(len(H)):
                mask1=(rows%n//b==r)&((rows%n)%2==0)
                eta1=eta*(-1.)**mask1
                # Any even-odd pair within that block reverses sign.
                H1=np.zeros_like(H)
                for l,j,k,part,g in terms:
                    if part>=0:
                        H1[part]+=2*np.real(g*eta1[j]*eta1[k]*osc[j]*osc[k])
                H1[r]*=-1
                worst=max(worst,float(np.max(abs(H1-H))))
                assert worst<1.e-11
    print('Complex phases, quadratic forms, angular entries and parity flips, max flip error',worst)

def means():
    # Exhaust phase choices at fixed points. Directly check the expectation,
    # bounded differences and concentration moment estimate before sampling.
    for n in [5,9,13]:
        G,_=G_matrix(n)
        for x in [.0,.5,2.]:
            alpha=rng.uniform(-x,x,n)
            g=np.zeros((n,n))
            for j in range(n):
                for l in range(1,n,2):
                    g[j,(j+l)%n]=G[0,(l+n)%(2*n)]
            vals=[]
            Z=np.array(list(it.product([0,1],repeat=n)))
            vals=np.zeros(len(Z))
            for j,k in np.argwhere(g):
                c=np.cos(alpha[j]+(1 if k>j else -1)*alpha[k]+.5*pi*(Z[:,j]+Z[:,k]))
                vals+=2*g[j,k]**2*c*c
            assert abs(vals.mean()-.5*n*(A**2-(A/n)**2))<1.e-10
            for j in range(n):
                assert np.max(abs(vals-vals[np.arange(len(Z))^(1<<j)]))<=.18+1.e-10
            for T in [.01,1.,10.,30.]:
                assert log(np.exp(T*(vals-vals.mean())).mean()) <= n*.18**2*T**2/8
    for b in [2,3,4,5,6]:
        eta=np.array(list(it.product([1.,1j,-1.,-1j],repeat=b)))
        for x in [0.,.55,1.8]:
            osc=np.exp(1j*rng.uniform(-x,x,b))
            s=0.;H=0.
            for j,k in it.combinations(range(b),2):
                if (k-j)%2==1:
                    g=.19/(k-j)
                    val=2*g*np.real(eta[:,j]*eta[:,k]*osc[j]*osc[k])
                    H+=val
                    s+=2*g*g
            assert abs(np.mean(H**2)-s)<1.e-11
            sign=np.sign((eta[:,0]*(1-1j)).real)
            for t in [.01,.1,.5]:
                assert log(np.mean(np.exp(t*(H**2-s))))<=b**6*t*t/8
                assert np.allclose(np.sort((sign*H)[sign<0]),np.sort((sign*H)[sign>0]))
    print('Sampled means, concentration and all fourth roots on blocks through length six passed.')

def corr(y):
    # 3 times the autocorrelation of (1-2 abs(x))_+.
    z=abs(y)*2
    if z>=2:return 0.
    if z>=1:return (2-z)**3/4
    return 1-1.5*z*z+.75*z**3

def sinc_tests():
    def g(x):return max(1-2*abs(x),0.)
    for y in np.linspace(-1,1,101):
        val=3*quad(lambda x:g(x)*g(x-y),-.5,.5,points=[0.,y,y-.5,y+.5])[0]
        assert abs(val-corr(y))<1.e-10 and 1-6*y*y<=val+1.e-10<=1.000001
    largest=[0.,0.]
    for A0 in (2,4,16,64):
        den=quad(lambda t:corr(t/A0)*exp(-.5*t*t),0,A0,points=[A0/2],epsabs=1.e-11)[0]
        assert den>=sqrt(pi/2)*(1-6/A0**2)
        for x in np.linspace(-4,5,20):
            for v in (0.,.2,.9,1.):
                def integrand(t):
                    return corr(t/A0)*exp(-.5*(1-v)*t*t)
                opts={'limit':150,'epsabs':1.e-10,'points':[A0/2]}
                p=quad(lambda t:integrand(t)*np.sin(x*t)/t,0.,A0,**opts)[0]
                deriv=quad(lambda t:integrand(t)*np.cos(x*t),0.,A0,**opts)[0]
                assert abs(p)<=pi/2+1.e-8 and deriv>=-1.e-8
                if v==1:
                    direct=1.5*A0*quad(lambda z:g(z)*np.cos(z*A0*x),-.5,.5,
                                            points=[0.],limit=250)[0]**2
                    assert abs(direct-deriv)<1.e-8
                largest[0]=max(largest[0],abs(p))
        for m in [3,7,10,100]:
            a=rng.uniform(-1,1,m)
            h=a/max(np.linalg.norm(a),2*A0)
            r=h.sum()
            u=np.dot(h,h)
            val=lambda t:np.prod(1+1j*t*h)
            for t in np.linspace(.001,A0,100):
                diff=(val(t)-np.exp(1j*t*r+t*t*u/2))*exp(-.5*t*t)
                rat=abs(diff)/(t**3*max(abs(h)))
                largest[1]=max(largest[1],rat)
                assert rat<2
            # Numerically integrate the polynomial, then inspect its linear part.
            t0=.000001
            def poly(t,scale):
                return corr(t/A0)*exp(-.5*t*t)*np.prod(1+1j*t*h*scale).imag/t
            lin=quad(lambda t:poly(t,t0)/t0,0.,A0,points=[A0/2])[0]/den
            assert abs(lin-r)<1.e-8
    print('Sine integral maximum and normalized product error',np.array(largest))

def constants():
    assert .92*pi*pi*sqrt(.7)<7.8 and .93*pi*pi*sqrt(.7)<7.8
    assert 2*(135+log(7.8*sqrt(135)))/3>=93
    assert .90**2/(4*.0452)>4.47 and 4.47>4.40
    assert .0451/(1-.0001)<.0452
    assert (.90+.0001)/(1-3*sqrt(2)*pi/1000)<.92
    assert 2*log(1.e9/pi**2+1)<93*.40 and log(2)<93*.07
    assert 2*.00005**2*exp(93)/.18**2 > 14*93
    assert .4**1.5*.2**1.5 *1.e6/.09<3.e5
    assert 30*3.e5*1.01<1.e7
    assert 1.25*sqrt(2)*exp(1)*5*exp(.5)<40
    assert 40/exp(1)<15
    for L,t,K,amp in [(600,.02,155,15.5),(1000,.125,28,2.8),
                       (12000,1,6.1,.615),(6.e7,64,3.75,.3795)]:
        B=ceil(L**2)
        assert B<2*L**2 and B**1.5<=1.01*L**3 and log(B)<2.001*log(L)<sqrt(L)
        assert 1+log(B)/2<2*log(B)/3
        assert .18*(1.001*(1+.5*log(B))+B/(B-1))<.15*log(B)
        assert -3*9+81*.16<-14
        assert 2.5e-9*exp(min(600,L))/B**5>14*L
        assert log(.4*B*log(B)/.30)+.0-L/2<-80
        assert 40*t/sqrt(L)<=.5
        assert (7.5/L+15*t/(2*sqrt(L)))<1/6
        bd=log(2.e7/t)+7.5*log(L)+15*t*sqrt(L)-L/6
        assert bd<log(1.e-10)
        extra=3.02*sqrt(2.001*log(L)/L)
        base=sqrt(.0901)*(exp(t*t/2)/t if t<=1 else sqrt(pi/2)/(1-6/t**2))
        assert base+extra+.00005<amp and amp*pi*pi<K
        print('Threshold, product parameter, log moment bound, maximum coefficient of sqrt(N)',
              L,t,bd,base+extra+.00005)
    for K,c in [(7.8,.0127),(234,1.35e-4),(6.1,.0176),(3.75,.033)]:
        gain=.01999*pi*pi/(1.00001**2*K**(4/3))
        assert gain>c
        print('K and width coefficient',K,gain)
    assert 1.35e-4/16>=8.e-6
    assert .0195*pi**2/(1.01**2*3.75**(4/3))>.032 and .3798*pi**2<3.75
    print('Amplitude, degree summation, contrast and period constants passed.')

if __name__=='__main__':
    block_test()
    means()
    sinc_tests()
    constants()
