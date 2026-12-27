"""Bilinear crossing and invariant line tests from 4T.3."""
import numpy as np
from stealth import J,C,rotation,lattice,conjugated,monodromy
rng=np.random.default_rng(240724)
for p in [.002,.135,.487]:
    e=np.array([np.cos(p/2),np.sin(p/2)])
    L=C@np.array([[-1j,-1j*np.exp(-1j*p)],[1j*np.exp(1j*p),1j]])@np.linalg.inv(C)
    Q=2*np.outer(e,e)
    assert np.linalg.norm(J@L-Q)<1.e-14
    # Angle averages for complex rays along a rotation.
    v=rng.normal(size=(2,25))+1j*rng.normal(size=(2,25))
    n=int(np.ceil(30/p))
    U=rotation(np.arange(n)*p)@v
    rel=np.abs(np.einsum('a,nab->nb',e,U))**2
    err=np.max(abs(2*rel.mean(axis=0)/np.sum(abs(v)**2,axis=0)-1))
    print("rotation average p error bound",p,err,1/(n*np.sin(p)))
    assert err<=1/(n*np.sin(p))
    Z=rng.normal(size=(32,2,2))
    K=Z@np.transpose(Z,(0,2,1))
    K/=np.sqrt(np.linalg.det(K))[:,None,None]
    H=K.mean(axis=0)
    assert np.linalg.det(H)>=1.
    S=H/np.sqrt(np.linalg.det(H))
    v=np.array([np.sqrt(S[0,0]),(S[1,0]+1j)/np.sqrt(S[0,0])])
    assert abs((v[0].conj()*v[1]).imag-1)<1.e-10
    assert np.linalg.norm(S-np.outer(v,v.conj()).real)<1.e-10
for b in (0.,.005):
    a=.005;N=128;p=.378;W=-.012
    A=rng.uniform(.0051,.0099,N)
    h=2.e-5
    def M(A):
        U=conjugated(A,lattice(A),b,p,W)
        return (C@U@np.linalg.inv(C)).real
    P=M(A)
    E=np.eye(N)[N//2]*h
    V=M(A+E)
    D=(V-M(A-E))/(2*h)
    F=np.transpose(P,(0,2,1))@J@D
    g=np.array([np.cos(p/2),np.sin(p/2)])
    F*=p/W**2
    F[N//2]-=2*np.outer(g,g)
    err=np.linalg.norm(F,axis=(1,2)).sum()
    print('b, scaled derivative discrepancy sum',b,err)
    assert err<.30
    x=np.array([1.+0j,.1+1j]);y=np.array([1.,-.2+1.2j])
    first=x@J@y
    s=0j
    for m,v in zip(P,V):
        s+=x@m.T@J@(v-m)@y
        x=m@x;y=v@y
    error=abs(x@J@y-first-s)
    print('telescoping error',error)
    assert error<1.e-11
print('All section-variation tests passed.')
