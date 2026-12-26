"""Short-ring, large-spin estimates. Numerical tests only."""
from math import comb,pi
from functools import reduce
import numpy as np
from scipy.special import eval_legendre
from scipy.linalg import eigh
from scipy.integrate import quad
from uv_checks import heisenberg
rng=np.random.default_rng(20261225)
def walk(n):
    freq=np.fft.fftfreq(n)
    d=2*abs(np.sin(pi*freq))
    a=np.eye(n)[0]-np.eye(n)[n//2]
    a=np.fft.fft(a)/np.sqrt(n)
    l2=(abs(a[1:])**2/d[1:]).sum()/2
    l1=quad(lambda t:np.linalg.norm(a*np.exp(-d*t)),0,40*n,epsrel=1.e-10)[0]
    print("walk",n,l1/np.sqrt(n),l2/np.log(n))
    assert l1<5*np.sqrt(n) and l2<4*np.log(n)
def main(b,n):
    S=b/2
    N=b*n//2
    H=heisenberg(S,n).toarray().real
    D=np.arange(len(H))
    down=(D[:,None]//(b+1)**np.arange(n-1,-1,-1))%(b+1)
    sig=(-1)**np.arange(n)
    z=S-down
    mag=z.sum(1)
    X=z@sig/N
    def get(j):
        i=np.where(mag==j)[0]
        mat=H[np.ix_(i,i)]
        e,v=eigh(mat)
        vec=np.zeros(len(H))
        vec[i]=v[:,0]
        return e[0],vec
    e0,f=get(0)
    H-=np.eye(len(H))*e0
    ix=np.where(mag==0)[0]
    H0=H[np.ix_(ix,ix)]
    plus=np.zeros_like(H)
    for i in range(n):
        j=np.where(down[:,i]>0)[0]
        plus[j-(b+1)**(n-1-i),j]=np.sqrt(down[j,i]*(b+1-down[j,i]))
    pp=plus[:,ix].T@plus[:,ix]
    l,C=eigh(pp)
    l=np.rint((np.sqrt(1+4*np.maximum(l,0))-1)/2).astype(int)
    assert np.max(abs(C.T@pp@C-np.diag(l*(l+1))))<1.e-9
    ks=2.9
    e,u=eigh(H0)
    w=np.exp(ks*X[ix])*f[ix]
    jt=np.fft.fftfreq(n)
    d=2*abs(np.sin(pi*jt))
    def coh(x):
        v=np.arange(b+1)
        return reduce(np.kron,(-1.0)**(down0[np.newaxis,:]*(sig[:,np.newaxis]==1))*np.sqrt([comb(b,j) for j in v])*x[:,None]**v[None,:])
    down0=np.arange(b+1)
    ones=np.ones(n)*1j
    m0=coh(ones)
    gs=[]
    for j in range(min(3,N)+1):
        val,g=get(-j)
        energy=val # H has been shifted
        gs.append(g)
        start=(np.eye(n)[0]-np.eye(n)[n//2])*.19
        for t in (.0,.1,.32):
            h=np.fft.ifft(np.exp(-t*d)*np.fft.fft(start)).real
            x=h*sig
            v=np.exp(z@x)*g
            v/=np.linalg.norm(v)
            ev=v@(H@v)
            m=v**2@z
            assert ev+1.e-9>=.5*np.linalg.norm(m+np.roll(m,1))**2
            err=S*(S+1)*(np.cosh(x-np.roll(x,1))-1).sum()
            assert ev<=energy+err+1.e-9
            assert np.linalg.norm(np.fft.ifft(d*np.fft.fft(m*sig)))<=np.sqrt(max(0,2*energy))+5*S*np.linalg.norm(h)+1.e-7
        if j:
            old=gs[-2]
            h0=(m0@g)/(m0@old)
            assert abs(h0.real)<1.e-8
            for a in range(8):
                y=.1*rng.random(n)*np.exp(2j*pi*rng.random(n))
                x=coh(1j*(1+y)/(1-y))
                h1=(x@g)/(x@old)
                assert abs((h1-h0)/(h1+h0))<=np.max(abs(y))+1.e-7
            gj=g
            for a in range(j):
                gj=plus@gj
                gj/=np.linalg.norm(gj)
            y=eval_legendre(j,X)*f
            assert (y@(H@y))>=energy*(gj@y)**2-1.e-9
            print("b,n,j,n*sector,rotor,overlap",b,n,j,n*energy,2*j*(j+1),abs(gj@y)/np.linalg.norm(y))
    theta=np.linspace(0,pi,301)
    grid=[]
    for tau in [.06,.17,.35]:
        psi=u@(np.exp(-n*tau*e/2)*(u.T@w))
        W=np.bincount(l,weights=(C.T@psi)**2,minlength=N+1)
        def angular(x):
            return np.polynomial.legendre.legval(np.cos(x),W)
        K=angular(theta)
        assert K.min()>0
        for v in (.01,.44,1.):
            assert (np.abs(angular(theta+1j*v))/K).max()<=np.exp(v*v/(8*tau))+1.e-7
        assert (np.diff(np.log(K),n=2)/((pi/300)**2)).min()>=-1/(4*tau)-1.e-7
        # lower envelope for each 1-P_j on a hemisphere
        half=theta[:151]
        prior=np.sin(half)*np.exp(-half**2/(8*tau))
        for j in range(1,min(N,3)+1):
            g=1-np.abs(eval_legendre(j,np.cos(half)))
            g=np.minimum.accumulate(g[::-1])[::-1]
            for weights in (K[:151],K[::-1][:151]):
                prob=weights*np.sin(half)
                assert g@prob/prob.sum()+1.e-10>=g@prior/prior.sum()
        grid.append(W[1]/(3*W[0]))
    print("angular Legendre ratios",b,n,np.round(grid,6))
if __name__=="__main__":
    for n in [4,8,64,1024]:
        walk(n)
    for b,n in [(1,4),(2,4),(3,4),(4,4),(1,6),(2,6),(1,8)]:
        main(b,n)
    for j in (1,2,3,6):
        for a in (.01,.001,.0001):
            x=np.linspace(0,pi/2,40001)
            e=1-abs(eval_legendre(j,np.cos(x)))
            e=np.minimum.accumulate(e[::-1])[::-1]
            y=np.sin(x)*np.exp(-x*x/(8*a))
            print("j,tau,angular cost/tau,predicted",j,a,(y@e)/(y.sum()*a),2*j*(j+1))

