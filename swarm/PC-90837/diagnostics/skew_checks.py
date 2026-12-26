import numpy as np
from scipy.linalg import eigh
from triplet_checks import low
from doubling_checks import basis
def norm2(x):
    return np.vdot(x,x).real
def tryit(cap,n):
    E1,v,rv,iv,w=low(cap,n,1)
    from math import comb
    mult=np.prod(np.sqrt(np.array([comb(cap,j) for j in range(cap+1)])[rv]),axis=1)
    W=(cap+1)**(n//2)
    C=np.zeros(W*W);C[iv]=v*mult*(-1.)**rv[:,::2].sum(1);C=C.reshape(W,W)/np.linalg.norm(C)
    T=basis(cap/2)
    Sz=(T[3]/1j).real
    Splus=(T[1]/1j+T[2]).real
    def site(X,x):
        return np.kron(np.kron(np.eye((cap+1)**x),X),np.eye((cap+1)**(n//2-x-1)))
    J=sum(site(Splus,x) for x in range(n//2))
    G=(J@C+C@J.T)/np.sqrt(2)
    A=(J@G+G@J.T)/np.sqrt(2)
    F=[C,G,A]
    for m in F:assert np.isclose(norm2(m),1.)
    L=site(Sz,n//2-1)
    R=site(Sz,0)
    def skew(r,T):
        e,q=eigh(r)
        s=(q*np.sqrt(np.maximum(e,0)))@q.T
        return norm2(T@s-s@T)/2
    def diff(F):
        d=len(F)
        e=sum(norm2(L@Y+Y@R) for Y in F)/d
        p=sum((L@Y+Y@R).ravel()@X.ravel()*((L@Y+Y@R).ravel()@X.ravel()) for X in F for Y in F)/d
        a=skew(sum(Y@Y.T for Y in F)/d,L)
        b=skew(sum(Y.T@Y for Y in F)/d,R)
        return e,p,a+b,e-p-a-b
    e,p,r,ex=diff(F)
    print(cap,n,'physical skew',e,'required',p,8/(3*n**2),'purification',r,'slack',ex,'total bound',3*n/2*(e-r))
    assert np.isclose(p,8/(3*n**2))
    return F
if __name__=='__main__':
    for cap,n in [(1,4),(1,6),(1,8),(1,12),(1,16),(1,18),(2,4),(2,6),(2,8),(2,10),(2,12),(3,4),(3,6),(3,8),(4,4),(4,6),(4,8),(5,6)]:
        tryit(cap,n)
