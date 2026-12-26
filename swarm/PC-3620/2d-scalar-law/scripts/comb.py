"""Tests for commensurate one-dimensional gaps and period estimates.
Quadrature and floating point continuation are checks only.  In the
examples the period used for rounding may be far shorter than the
one in the quantitative conclusion.
"""
import numpy as np
from numpy import pi
import scipy.linalg as la
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.fft import dct
rng=np.random.default_rng(31084)
def gaps(m):
    h=1/(m-.5)
    return ((np.arange(m)+.5)[:,None]+np.array([-.299,.299]))*h

def kr(e,alls=False,N=64):
    m=len(e)
    c=e.mean(1);a=np.diff(e,axis=1).ravel()*.5
    ids=np.arange(m)
    # Midpoint quadrature in the Dirichlet angles.
    mu=c[:,None]+a[:,None]*np.cos(pi*(np.arange(N)+.5)/N)
    def weights(t,d):
        # t shape m,M
        den=t[:,:,None]-c[None,None,:]
        num=t[:,:,None]-d[None,None,:]
        den[ids,:,ids]=1
        num[ids,:,ids]=1
        a2=np.broadcast_to(a,den.shape).copy()**2
        a2[ids,:,ids]=0
        A=np.prod(abs(num)/np.sqrt(den**2-a2),axis=2)
        z=(t-d[:,None])[:,:,None]/num
        z[ids,:,ids]=1
        M=(A/np.sqrt(t))[:,:,None]*z
        return A,M.mean(1).T
    Ac,Mc=weights(mu,c)
    kap=la.solve(Mc,np.ones(m))
    if not alls:return kap
    b=la.solve(Mc.T,-np.mean((mu-c[:,None])*Ac/np.sqrt(mu),axis=1))
    def poly(t,j):
        mask=ids!=j
        return (t-c[j])*(1+(b[mask]/(t-c[mask])).sum())+b[j]
    d=np.array([brentq(poly,*e[j],args=(j,),xtol=1e-15) for j in ids])
    A,M=weights(mu,d)
    Ae,_=weights(e,d)
    assert np.max(abs(np.mean(A*(mu-d[:,None])/np.sqrt(mu),axis=1)))<1e-12
    assert np.max(abs(M@kap-1))<1e-10
    beta=abs(e-d[:,None])*Ae**2/(4*a[:,None]*e)
    Z=e[:,None,:]-d[None,:,None]
    V=Z[ids,ids,:][:,None,:]/Z
    D=la.solve(M,(V*beta[:,None,:]).transpose(1,0,2).reshape(m,-1))
    prob=abs(e[:,::-1]-d[:,None])/(2*a[:,None])
    F=(V*prob[:,None,:]).sum(2).T
    C=np.eye(m)-F
    K=(a**2-(d-c)**2)[:,None]/np.prod(Z,axis=2)
    K[ids,ids]=0.
    assert np.max(abs(C-K.T))<2e-12
    weighted=1+ids
    wc=np.sqrt(weighted[:,None]/weighted)
    assert np.max(np.sum(abs(C)*wc,axis=1))<.94
    assert np.max(np.sum(abs(M),axis=1)*np.sqrt(weighted/(m-.5)))<310
    assert beta.min()>1/(13*m/(m-.5))
    assert min(Ae.ravel())>.4 and A.max()<8
    # Fundamental integral on the gaps in momentum coordinates.
    t=np.sqrt(mu); low=np.sqrt(e[:,0]); high=np.sqrt(e[:,1])
    # v is the imaginary part of the momentum primitive at sqrt(mu);
    # integrate the density with the cosine series of its derivative.
    theta=pi*(np.arange(N)+.5)/N
    Y=(mu-d[:,None])*A/(2*t)
    coef=dct(Y,type=2,axis=1)/N
    js=np.arange(1,N)
    v=(coef[:,1:]/js)@np.sin(js[:,None]*theta)
    ratio=v/np.sqrt((high[:,None]-t)*(t-low[:,None]))
    assert ratio.min()>.99999 and ratio.max()<3
    # The moment at infinity is the integral of v/pi on both semicircles.
    s=(v*a[:,None]*np.sin(theta)/t).mean(1).sum()
    assert abs(s-(c-d).sum())<1e-10
    assert abs(s-b.sum())<1e-10
    E=np.sqrt(e)
    H=abs(e-d[:,None])*Ae/a[:,None]*np.sqrt(E.sum(1,keepdims=True)/(2*E))
    assert H.min()>.99999 and H.max()<3
    L=np.eye(m)
    assert np.all(C>-1e-12)
    unit=(prob/beta)[:,:,None]*la.solve(F,M)[:,None,:]
    sol=unit.reshape(-1,m)
    assert np.max(abs(D@sol-L))<5e-10
    assert np.max(abs(sol).sum(1))<9e4
    return kap,D,sol,H,ratio,A,C,b
def derivative():
    for m in (1,2,3,8,16,29):
        e=gaps(m)+rng.uniform(-.00095,.00095,(m,2))/(m-.5)
        kap,D,S,H,ratio,A,C,b=kr(e,True)
        step=1.e-5/m
        jac=[]
        for i in range(2*m):
            inc=np.zeros_like(e);inc.flat[i]=step
            jac.append((kr(e+inc)-kr(e-inc))/(2*step))
        err=np.max(abs(D-np.array(jac).T))
        print('m, Jacobian error, endpoint min and max, max A, C row sum, right inverse row sum',m,err,H.min(),H.max(),A.max(),C.sum(1).max(),abs(S).sum(1).max())
        assert err<2e-7
        # Identity for the antisymmetric polynomial B in normalized form.
        for _ in range(8):
            z=rng.uniform(-1.,2.)+.65j;w=rng.uniform(-1.,2.)+.6j
            nodes=np.r_[0.,e.ravel()]
            def R(x):return np.prod(x-nodes)
            def Rp(x):return R(x)*np.sum(1./(x-nodes))
            B=lambda z,w:(Rp(z)+Rp(w))/(z-w)-2*(R(z)-R(w))/(z-w)**2
            assert abs(B(z,w)+B(w,z))<1.e-10*(1+abs(B(z,w)))
        # Continuation with a shorter illustrative period.
        P=1.e5*m
        target=np.rint(P*kap/pi)*pi/P
        def flow(t,y):
            return kr(y.reshape(-1,2),True)[2]@(target-kap)
        ode=solve_ivp(flow,[0,1],e.ravel(),method='DOP853',rtol=1e-10,atol=1e-13)
        assert ode.success
        end=ode.y[:,-1].reshape(-1,2)
        moved=abs(end-e).max()*(m-.5)
        err=np.max(abs(kr(end)-target))
        print('  displacement / h and final frequency error',moved,err)
        assert moved<.0009 and err<1e-10

def sums():
    from math import sqrt,log,exp
    a=.30;b=.8
    G=lambda t: (1+t)/np.sqrt(1+2*t)-1
    r2=1/4+1/9
    assert sum(1/k**2 for k in range(2,11))+.1<.65
    assert 1/2**1.5+2/sqrt(2)<1.77
    # Integral of a semicircle against a reciprocal-square denominator
    th=(np.arange(800)+.5)*pi/800
    for z in np.linspace(.01,2.5,50):
        integral=np.mean((z*np.sin(th)/(1+z+z*np.cos(th)))**2)
        assert abs(integral-G(z))<1.e-12 and 0<=G(z)<=z*z/2
    nearp=G(.75);nearm=G(.75*(1+sqrt(6))/2)
    assert nearp<.107 and nearm<.212
    rest=a*a/(2*(1-a)**2)*(2*.65+.5*(1/(2*(1-b))+1))
    neg=1/32+.09/4
    pos=nearp+nearm+rest
    assert rest<.281 and neg<.054 and .107+.212+.281+.054<2/3
    N=2000; k=np.arange(1,N+1)
    l=np.sqrt(k-b);r=np.sqrt(k-.5+a); v=(r-l)/2
    mx1=mx2=0.
    for i in range(100):
        dist=np.maximum(l-r[i],l[i]-r)
        dist[i]=np.inf
        mx1=max(mx1,np.sum(G(v/dist)))
        mx2=max(mx2,np.sum(G(v/(l+l[i]))))
    print('two slit sums over 2000 intervals, sampled maxima vs proven bounds',mx1,pos,mx2,neg)
    assert mx1<pos and mx2<neg
    assert sqrt(.2/.8)>=.5
    assert .8<sqrt(2./3.) and 3*sqrt(4./3.)<3.5
    logratio=-log(1-.36)+.36/.91*.65
    assert logratio<.72 and 3.5*exp(.72)<8
    assert 8/sqrt(.2)<18 and .6**2/.4**2<=2.25
    assert .8*.4/4>1/13
    mat=.09*(sqrt(2)+1)/(.4*.998)+.09*(2*.65+1.77)/(.7*.999)
    assert mat<.94
    assert 1/(1-.94)<17 and 18*(1+2.25*7)<310
    assert 13*sqrt(4/3)*17*310<9e4
    assert 9e4*pi/(4e8)<.001
    assert logratio/4<.178 and 1.2*(1+.178/.644)<1.54
    assert 2*(1-1/1800)**2/1.54**2>.84 and .84*1.2>1
    assert log(8.e9)<23
    assert 2*sqrt(4/3)*exp(1.5)*.8<9
    for m in (900,1000,2000,10**6,10**10,10**40):
        t=log(m)
        h=1/(m-.5)
        assert .135*h*(6+t)<.06/sqrt(m)
        assert (.225+.06)<.29
        assert 4*1.2*(1+.29/sqrt(1.2*(23+3*t)))**2<5.2
    print('slit, phase, martingale and matrix constants',logratio,mat,13*sqrt(4/3)*17*310)
    # Density of a comb, no spectrum in its reflected sum window.
    for m in (2,7,14):
        e=gaps(m)+rng.uniform(-.001,.001,(m,2))/(m-.5)
        n=np.arange(m+1)
        lo=np.r_[0.,e[:,1]]
        hi=np.r_[e[:,0],3.]
        assert np.all((hi[:,None]+hi[None,:]<=1-.096/(m-.5)+1e-13)|(lo[:,None]+lo[None,:]>=1+.096/(m-.5)-1e-13))
    for t in np.linspace(log(2.),200.,10000):
        L=log(2.)+t
        delta=exp(-t)
        m=np.ceil((200+36*L)/delta**2)
        assert m>=900 and log(m)<4+2.2*L
        assert 5.2*(23+3*log(m))<delta**2*m
        assert .192/(1+delta)/(m-.5)>=7.e-4*delta**2/L
        if t<36.5:
            assert .192*exp(-2*t/3)/(1+delta)/(201+36*L)>3.3e-15
    assert .0098*56**(-2./3)*exp(-4*(56-36.5)/3)>3.3e-15
    assert .192*exp(-2*36.5/3)/1.001/(201+36*(36.5+log(2)))>3.3e-15
    print('endpoint, continuation, concentration and sum margins passed')

def periods():
    assert np.sqrt(11200*1.e-6)+56000*1.e-6<.2
    assert 28000*1.e-8<.05 and 4*1.e-4<.09
    assert .49*1e-6/(2*pi)>5.e-8
    worst=0
    for P in (.3,1.,5.,30.,70.,100.):
        a=np.arange(-130,131)
        ct=0
        for shift in (0.,.5):
            diag=(2*pi*(a+shift)/P)**2
            off=1e-4*rng.uniform(-1,1,len(a)-1)
            ct+=np.count_nonzero(la.eigvalsh_tridiagonal(diag,off)<=1)
            assert np.count_nonzero(diag<=2)<=1+P*np.sqrt(2)/pi
        assert ct<=2*P+2
        worst=max(worst,ct/(2*P+2))
    print('max sampled periodic and antiperiodic count ratio',worst)
    for m in [3,10,50]:
        starts=.3+.4*(np.arange(m)+.2)/m
        widths=.4*rng.uniform(.1,.7,m)/m
        y=starts[:,None]+widths[:,None]*(np.arange(1000)+.5)/1000
        areas=[]
        for i in range(m):
            areas.append(np.mean(np.minimum(y[i]-starts[i],starts[i]+widths[i]-y[i]))*widths[i])
        assert abs(np.sum(areas)-np.sum(widths**2)/4)<1.e-10
        assert np.sum(widths)<=np.sqrt(m*np.sum(widths**2))
    print('gap area and thickened set bounds passed')
if __name__=='__main__':
    derivative()
    sums()
    periods()
