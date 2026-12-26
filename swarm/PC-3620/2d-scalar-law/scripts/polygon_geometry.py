"""Numerical checks of the planar reduction and of the explicit constants.
This is supplementary. The integer certificates are primary.py and chords.cpp."""
import numpy as np
import math
import itertools
import mpmath as mp
rng=np.random.default_rng(74011)
A=.30
k=.259
pi=np.pi

def check_rounding(N):
    h=pi/N
    theta=h*np.arange(2*N)
    r=np.sqrt(1+k*h*h)
    V=r*np.column_stack((np.cos(theta),np.sin(theta)))
    mesh=1.e-6*h*h
    v=np.rint(V/mesh)*mesh
    v[N:]=-v[:N]
    eta=np.tile(rng.choice([-1.,1.],N),2)
    def g(d):
        d=d%(2*N)
        ans=np.zeros_like(d,dtype=float)
        ok=d%2==1
        ans[ok]=A*np.sin(pi*d[ok]/2)/(N*np.sin(h*d[ok]/2))
        return ans
    # Enumerate all nonconstant chords including the negatives.
    ell=np.arange(1,N,2)
    a,b=np.meshgrid(np.arange(2*N),ell)
    a=a.ravel();b=(a+b.ravel())%(2*N)
    G=g(np.arange(2*N)[None,:]-np.arange(2*N)[:,None]-N)
    q=v[a]+v[b]
    c=eta[a]*eta[b]*g(b-a)
    assert len(q)==N*(N-1)
    for _ in range(4):
        w=rng.normal(size=2)*100
        z=eta*np.exp(1j*(v@w))
        P=c@np.exp(1j*(q@w))+A/N
        assert abs(P-(z.conj()@G@z/2-A+A/N))<1.e-9
        assert abs(P.imag)<1.e-9
    # Sign decoupling. Check the uniform moment bound on all 2^9 signs.
    if N<=9:
        zz=np.exp(1j*(v@w))
        U=zz[:,None]*np.tile(np.eye(N),(2,1))
        B=(U.conj().T@G@U).real/2-A/N*np.eye(N)
        assert abs(np.diag(B)).max()<1.e-9
        assert np.linalg.norm(B,2)<.5
        e=np.array(list(itertools.product([-1.,1.],repeat=N)))
        lin=np.sum(e*(e@B),axis=1)
        for t in [.01,.1,.4,1.2]:
            assert np.exp(t*lin).mean()<=np.exp(.73*N*t*t)
    # Row counting at and away from resonance.
    L=math.log(N)
    row_peak=0.
    for norm in [0.,.002,.4,.5,.9,1.,1.1,1.8,2.99,3.99]:
        alpha=rng.random()*2*pi
        d=np.abs((np.sum((norm*np.array([np.cos(alpha),np.sin(alpha)])-q)**2,axis=1)-1)/h**2)
        for T in [1.,2.,8.,64.,1./h**2,3./h**2]:
            mass=abs(c[d<=T]).sum()
            row_peak=max(row_peak,mass/(L*np.sqrt(T)))
            assert mass<50*L*np.sqrt(T)
    primary=bad=short=0
    n0=rng.integers(2*N)
    e=V[n0]/r
    f=np.array([-e[1],e[0]])
    for x in [-.5,-.49,-.1,0.,.01,.25,.5]:
        for y in [-2.5,0.,.1,2.,5.]:
            R=6
            if 1+y*h*h<=0:continue
            p=np.sqrt(1+y*h*h)*(e*np.cos(x*h)+f*np.sin(x*h))
            xi=p-v[n0]
            p2=p-q
            low=abs((np.sum(p2**2,axis=1)-1)/h**2)<=R
            for it in np.flatnonzero(low):
                i=(a[it]-n0+N-1)%(2*N)-N+1
                j=(b[it]-n0+N-1)%(2*N)-N+1
                out=(n0+N+i+j)%(2*N)
                xi2=p2[it]-v[out]
                if i*j==0:
                    primary+=1
                    assert np.linalg.norm(xi-xi2)<1.e-12
                    assert abs(eta[n0]*G[n0,out]*eta[out]-c[it])<1.e-11
                    continue
                value=abs(math.cos((j-i)*h/2))
                assert abs(i*j)*value<=200*R
                if value<.25:
                    short+=1
                    assert N-min(abs(j-i),2*N-abs(j-i))<=600*R
                    assert abs(c[it])<=h
                else:
                    bad+=1
                    assert max(abs(i),abs(j))<=800*R
                    assert abs(i*j)<=800*R
                    assert np.linalg.norm(xi2-xi)<1.e3*R*h*h
                    assert (out+N-i-j)%(2*N)==n0
                    z=float(f@xi/h)
                    x0=np.linalg.norm(xi)/h
                    si=1 if z>=0 else -1
                    val=2*k+2*(x0-si*i)*(x0-si*j)
                    D1=(np.linalg.norm(V[n0]+xi)**2-1)/h**2
                    D2=(np.linalg.norm(V[out]+xi2)**2-1)/h**2
                    assert abs(D1+D2-val)<1.e8*R**2*h+1.e-5
    print('N',N,'peak scaled row mass',round(row_peak,5),'shared,near,short',primary,bad,short)
def check_taylor():
    mp.mp.dps=95
    N=10**27+1
    h=mp.pi/N
    r=mp.sqrt(1+mp.mpf('.259')*h*h)
    phase=mp.exp(1j*(N//7)*h)
    v=lambda j:r*phase*mp.exp(1j*j*h)
    eps=mp.mpf('1e-6')*h*h
    def w(j):
        return eps*mp.mpc(mp.nint(v(j).real/eps),mp.nint(v(j).imag/eps))
    peak=mp.mpf(0)
    for i,j in [(1,2),(-1,2),(-4,-3),(-121,78),(31,164),(1000,-999)]:
        for x in [-.499,.0,.1,.49999]:
            p=mp.sqrt(1+3*h*h)*phase*mp.exp(1j*x*h)
            pp=p-w(i)-w(j)
            xi=p-w(0)
            xip=pp+w(i+j)
            X=abs(xi)/h
            a=(abs(v(0)+xi)**2-1)/h**2
            b=(abs(-v(i+j)+xip)**2-1)/h**2
            sig=1 if (xi/phase).imag>=0 else -1
            peak=max(peak,abs(a+b-2*mp.mpf('.259')-2*(X-sig*i)*(X-sig*j)))
            assert abs(abs(xip)/h-X)<3e6*h
    assert peak<mp.mpf('1e-5')
    print('High precision Taylor test, maximum error',mp.nstr(peak,6))
def test_schur():
    worst=0
    for _ in range(40):
        d=np.concatenate((rng.uniform(-1,1,4),rng.choice([-1,1],12)*rng.uniform(150,500,12)))
        U=rng.normal(size=(16,16))
        O=(U+U.T)*.06
        J=np.sqrt(1+abs(d))
        V=O/J[:,None]/J
        A=np.diag(d/J**2)+V
        # Weighted row and column norms and Schur complement bounds.
        x=1/J
        Q=V[:,4:]
        alpha=np.max((abs(Q)@x[4:])/x)
        beta=np.max((abs(Q).T@x)/x[4:])
        assert np.linalg.norm(Q,2)**2<=(1+1.e-7)*alpha*beta
        C=A[:4,4:]
        H=A[4:,4:]
        g=np.min(abs(np.linalg.eigvalsh(A[:4,:4])))
        k=np.linalg.norm(C,2)
        b=np.linalg.norm(np.linalg.inv(H),2)
        e=g-k*k*b
        if e>0:
            true=np.linalg.norm(np.linalg.inv(A),2)
            est=(1+k*b)**2*max(b,1./e)
            worst=max(worst,true/est)
            assert true<=est*(1+1.e-6)
    print('Weighted row and Schur complement checks passed, peak ratio',worst)
def constants():
    for L in [225,232,250,500,13500,1e5,1e8,1e20]:
        logh=np.log(pi)-L
        logR=24*np.log(10)+4*np.log(L)
        assert logh+2*logR<-30*np.log(10)
        assert 100*L*np.exp(-logR/4)<1.00001e-4
        assert np.exp(-logR/2)+1.e12*np.exp(2*logR+logh)<1.e-15
        assert 5*L+2*np.log(1.e7)<5.2*L
        assert np.log(2)+5.2*L<16*L/(4*.73)
    assert .00005-4.1e-6>4.e-5
    assert 4.e-5/50-1.e-15>7.e-7
    assert (7.e-7-1.e-15)/np.sqrt(2)>4.e-7
    assert (1+3.e-4)**2/(4.e-7-3.e-8)<1.e7
    assert 8*.301**2<.73
    for z in [340.,350.,1000.,20250.,1.e6,1.e20]:
        log_n0=2./3*(math.log(35)+.5*math.log(z)+z)
        assert 225<=log_n0 and log_n0+.01<.7*z
        assert 4.1*math.sqrt(.7)*pi**2<35
    assert .00095*pi**2/(1.01**2*35**(4./3))>8.e-5
    assert .00095*pi**2/(1.01**2*5000**(4./3))>1.e-7
    assert 35*math.sqrt(20250)<5000
    # Constants in C3, C4 and the dyadic mixture, using the stated extrema.
    R=180
    assert .382*1.42*((3+8.7+1/(R-1))*R/(4*(R-1))+(3+8.7)/(4*R)+.35+8.7*R/(4*(R-1)**2))<2
    assert .382*1.42*1.00001*(R/(8*(R-1)**2)+.7*R/(4*(R-1))+(R+1)*(.5/R**2+.25/R))<.25
    assert .171+2*np.sqrt(.252/7)<.56 and .171+2*np.sqrt(1.26/8)<1
    assert .382*(1.03+.36*(3*16+14)/180)<.45
    assert 1.1*(.00305/64+.00005)<.00011
    assert 1/1.002+1.1*(.00305/64+.00005)<.99999
    assert 1.001*(.45+.01)/.48+.00011<.99999
    assert 1.001*(1.11+.01)/1.2+.00011<.99999
    assert .382*(.56+2.05+.056+(.18+(1+.7*11)/14+(1.875+.175*20)/4)*74/700)<1.11
    print('Cutoff, tail and scaling constant tests passed.')
if __name__=='__main__':
    for N in (9,41,161,641):
        check_rounding(N)
    check_taylor()
    test_schur()
    constants()
