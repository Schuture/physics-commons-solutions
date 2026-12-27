"""Small tests for the all-time spectral and pinching arguments."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from test_chain import spins, hamiltonian, hs, norm, in_sector

def spectral(H,Z,T):
    E,U=eigh(H)
    w=E[:,None]-E[None,:]
    prob=(U.T@Z@U)**2/len(E)
    assert abs(prob.sum()-1)<1.e-12
    kern=np.sinc(w*T/(2*np.pi))**2
    mean=(kern*prob).sum()
    assert 1.+1.e-12>=mean>=np.trace(prob)-1.e-14
    # Integral formula for the positive triangular time average.
    if T<=2:
        F=quad(lambda t:2*(1.-t)*np.sum(prob*np.cos(w*T*t)),0,1,
               limit=400,epsabs=1.e-11)[0]
        assert abs(mean-F)<1.e-10
    assert (prob*w*w).sum()<=4.+1.e-10
    return w,prob,mean

def sum_rule(h):
    n=len(h); H=hamiltonian(h)[0]; E,U=eigh(H)
    diag=(U**2).T@spins(n)
    G=diag.T@diag/len(E)
    assert np.max(abs(G.sum(axis=0)-1))<1.e-11
    assert np.min(np.diag(G))>=1./n-1.e-13
    # Bound with an actual measured exterior tail, including negative cross terms.
    margin=10.
    for j in range(n):
        for r in range(n):
            inside=abs(np.arange(n)-j)<=r
            tail=np.abs(G[j,~inside]).sum()
            estimate=(max(0.,1.-tail))**2/inside.sum()
            assert G[j,j]>=estimate-1.e-12
            if r>0: margin=min(margin,G[j,j]-estimate)
            Q=diag[:,inside].sum(axis=1)
            assert Q@Q/len(E)<=inside.sum()+1.e-11
        for T in [.007,.5,22.,1234.]:
            _,_,avg=spectral(H,np.diag(spins(n)[:,j]),T)
            assert avg>=G[j,j]-1.e-12
    print("n",n,"min pinched weight %.8g, margin %.8g"%(min(np.diag(G)),margin))

def cut_test():
    # An exact integral in the middle four sites with the two cuts restored.
    h=np.array([23.1,61.,-17.,-16.88,42.,-35.4])
    Z=np.diag(spins(len(h))[:,2]); H=hamiltonian(h)[0]
    B=hamiltonian(h[1:-1])[0]; E,U=eigh(B)
    q=U@np.diag(np.diag(U.T@np.diag(spins(4)[:,1])@U))@U.T
    assert norm(q@B-B@q)<1.e-10
    Q=np.kron(np.eye(2),np.kron(q,np.eye(2)))
    M=spins(6).sum(axis=1)==0
    best=[0.,0.]
    for mask in (M,np.ones_like(M,dtype=bool)):
        a,z,x=[in_sector(y,mask) for y in (H,Z,Q)]
        d=hs(z-x); eps=hs(a@x-x@a)
        for T in [.002,.05,.4,1.,4.,10.,365.]:
            w,p,mean=spectral(a,z,T)
            high=p[abs(w)>1./T].sum()
            bound=(d+T*eps)**2
            assert max(high,1-mean)<=bound+1.e-10
            best[0]=max(best[0],high/bound)
            best[1]=max(best[1],(1-mean)/bound)
    print("max fraction of spectral leakage %.6g, triangular loss %.6g"%tuple(best))

def scalar_tests():
    # Triangular kernel and smoothed spectral upper bounds.
    r=np.linspace(-30.,30.,50001)
    F=np.sinc(r/(2*np.pi))**2
    assert np.all((F>=0)&(F<=1))
    assert np.all(1-F<=r**2+1.e-12)
    assert np.all(1-F<=2*(1-np.sinc(r/np.pi))+1.e-12)
    # Cesaro vs Fejer. Integrate one elementary spectral line.
    for x in [.01,1.,5.,112.]:
        I=quad(lambda t:2*t*np.sinc(t*x/np.pi),0.,1.)[0]
        assert abs(I-np.sinc(x/(2*np.pi))**2)<1.e-10
    print("Fejer kernel and weighted Cesaro identities passed")

if __name__=="__main__":
    for h in [np.array([-.3,.4]),np.array([-.1,.45,.14,.81]),
              np.array([.03,-.15,1.,1.16,-.27,1.1]),
              np.array([45.,11.,21.1,21.,13.,47.2])]:
        sum_rule(h)
    cut_test()
    scalar_tests()

