"""Numerical angular checks. All sizes in this script are below theorem scale."""
import numpy as np
from numpy import pi
from scipy.linalg import eigvalsh, eigh
rng=np.random.default_rng(12947)
def data(n):
    m=np.arange(2*n)
    t=.3*(-1.)**m*np.sign(np.cos(m*pi/n))
    k=(n-1)//2
    tp=t.copy()
    tp[[k-1,k+1,-k-1,1-k]]-=.3
    assert np.allclose(tp,tp[-m])
    te=(np.roll(tp,1)+np.roll(tp,-1))/2
    ideal_e=np.where(te<0,-.3,.3)
    assert np.all(ideal_e>=te) and np.sum(ideal_e<0)==n-1
    assert np.allclose(te[k-2:k+4],[-.45,.3,-.3,0,.15,-.3])
    assert np.allclose(tp[k-2:k+4],[.3,-.6,.3,0,-.3,.3])
    return t,tp,te,ideal_e

def circ(t):
    m=np.arange(len(t))
    return np.fft.ifft(t)[m[:,None]-m]

def major(y,u,R,tau,c=0):
    y=y-c
    theta=tau/(1+tau)
    return np.maximum(0,(y+(1+1/tau)*R**2/u-u*(1-theta/4))/(y*y-u*y+R**2/tau+theta*u*u/4))
def jacobi_test(n):
    t,tp,te,ideal_e=data(n)
    m=np.arange(2*n)
    E=np.stack((np.cos(m*pi/n),np.sin(m*pi/n)),axis=1)
    U=circ(tp)
    Z=circ(te)
    assert np.max(np.abs(U*(E@E.T)-Z))<2e-15
    delta_t=np.fft.ifft(tp-t)
    assert np.max(abs(delta_t))<=.6/n+1e-15
    assert np.max(abs(np.fft.ifft(te-np.roll(t,-1))))<=3/n
    r=.259
    slack=[1.,1.,1.,1.]
    ratios=[]
    for b in [0,.008,.053,.1,.245,.373,.5,.73,.95,1.25]:
        a=rng.uniform(-pi,pi)
        y=r+2*b*np.cos(m*pi/n-a)
        for j,(J,g,u,c,C) in enumerate([(U,t,.23,.15,.45),(Z,ideal_e,.22,.075,.375)]):
            M=np.diag(y)+J
            ref=np.diag(y)+circ(g)
            lam=eigvalsh(M)
            assert lam[n-2]<-.0409 and lam[n-1]>u,(n,b,lam[n-2:n])
            sl=[lam[n-1]-u,-.0409-lam[n-2]]
            assert eigvalsh(ref-M)[0]>-2e-14
            costs=[major(y,u,C,.35,c),major(-y,.0409,.3,.92)]
            for sign,T,mm in zip([1,-1],[M,ref],costs):
                lo=eigvalsh(np.diag(mm)-sign*np.linalg.inv(T),subset_by_index=[0,0])[0]
                assert lo>-1e-11
                ratios.append(lo)
            for i in (0,1):slack[2*j+i]=min(slack[2*j+i],sl[i])
    print('N',n,'positive and negative gap slacks TM,TE',np.round(slack,8),'min majorant slack',round(min(ratios),9))

def raw(n):
    t=data(n)[0]
    te=(np.roll(t,1)+np.roll(t,-1))/2
    # b is the hopping size. Count in the finite periodic hopping matrix.
    m=np.arange(2*n)
    for b in [0,.30,1,4]:
        D=.259+(pi*b/n)**2+2*b*np.cos(m*pi/n-.531)
        lam=eigvalsh(circ(te)+np.diag(D))
        print('uncorrected TE N',n,'b',b,'negative count relative to N-1',np.sum(lam<0)-n+1,'middle two',np.round(lam[n-2:n],6))

def cuts():
    # Test the half-line comparisons including the finite tail recursion.
    worst=1e30
    least=1.
    for u in [.23,.22]:
        a=.259-u
        p=.3+a
        n=.3-a
        for b in np.geomspace(1e-7,1e8,200):
            R=2*b*b/n/(1+np.sqrt(1+4*b*b/(p*n)))
            def prev(x,v):return b*b/(n+v+b*b/(p+x))
            assert abs(prev(R,0)/R-1)<1e-12
            for t in np.linspace(0,.99,80)*R:
                assert (R-prev(t,0))/(R-t)<=R/(p+R)+1e-12
                least=min(least,(1-R/(p+R)))
            z=.999*R
            pair=(p+prev(z,.30),a+z) if u==.23 else (a+prev(prev(z,.15),0),a+.15+z)
            worst=min(worst,pair[0]*pair[1]/b**2)
            assert pair[0]*pair[1]>b**2
    print('Schur determinant lower ratio on grid',round(worst,8),'min contraction margin',least)

def det_and_lift(n):
    t,tp,te,_=data(n)
    m=np.arange(2*n)
    # The shifted list need not be even. Its circulant is complex Hermitian.
    phase=np.exp(-1j*m*pi/n)
    target=circ(np.roll(t,-1))
    assert np.max(abs(target-np.outer(phase,phase.conj())*circ(t)))<1e-13
    assert np.max(abs(target.imag))>1e-5
    assert np.max(abs(target-target.conj().T))<1e-13
    for corr,base in [(tp,t),(te,np.roll(t,-1))]:
        assert np.max(abs(circ(corr)-circ(base)))<3/n
        G=circ(corr)
        arg0=.578
        for x in [.000004,.01,.15,.25,.395,.45,.499999]:
            v=np.exp(1j*m*pi/n)
            r=np.sqrt(1+.259*(pi/n)**2)
            h=pi/n
            p=r*v+h*x*np.exp(1j*arg0)
            y=(abs(p)**2-1)/h**2
            q=p/abs(p)
            assert np.max(abs(q-v))<2*h
            J=1+abs(y)
            total=np.sum(1/J)
            assert total<100*(1+np.log(n)/x)
            E=(G-circ(base))/np.sqrt(np.outer(J,J))
            assert max(abs(eigvalsh(E)))<3*total/n
            D=circ(base)+np.diag(y)
            ev=eigvalsh(D)
            if n>500:
                assert ev[n-2]<0<ev[n-1]
    print('complex shift, entry, weight and rank tests N',n,'passed')

if __name__=='__main__':
    cuts()
    for n in (41,81,129):jacobi_test(n)
    raw(257)
    for n in (17,41,129):det_and_lift(n)
