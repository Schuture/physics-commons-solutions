"""Real twist expectations, root multiplicities and heat-pair sign tests."""
import numpy as np
from math import pi,comb
from winding_checks import ground
def poly(cap,n,r,chi,k):
    N=cap*n//2
    q=2*pi*k/n
    even=np.arange(n)%2==0
    a=np.arange(n)
    neel=cap*(a%2)
    positions=(r-neel)@a
    m=r[:,even].sum(1)
    P=np.bincount(m,weights=chi*np.cos(q*positions),minlength=N+1)
    assert np.max(abs(P-(-1)**(k*cap)*P[::-1]))<1.e-9
    assert np.max(abs(np.bincount(m,weights=chi*np.sin(q*positions))))<1.e-9
    return P
def test(cap,n):
    r,p,E,g=ground(cap,n)
    psi=p/np.prod(np.sqrt([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    psi/=np.linalg.norm(psi)
    S=cap/2
    a=np.arange(n)
    N=cap*n//2
    chi=psi**2
    z=S-r
    near=np.roll(z,-1,1)*z
    phases=z@a
    stag=z@((-1.)**a)
    for k in range(n//2+1):
        P=poly(cap,n,r,chi,k)
        q=2*pi*k/n
        ans=chi@np.cos(q*phases)
        assert abs(ans-(1j**(cap*k)*P.sum()).real)<1.e-10
        coeff=np.polynomial.polynomial.polyder(P)
        err=np.max(abs(abs(np.roots(P))-1))
        print("cap,L,k",cap,n,k,"Z",round(ans,11),"min slope proxy",round(coeff.sum(),10),"circle defect",err)
        if k*cap%2==0:
            assert ans.real*(-1)**(k*cap//2)>0
            assert 1-ans.real**2<=(-E)*(1-np.cos(q))*2/(3*g)+1.e-10
        else:
            assert abs(ans.real)<1.e-10 and abs(coeff.sum())>1.e-8
        if N<=12: assert err<1.e-4
        for u in (.07,.33,.68):
            ph=np.exp(1j*(q*phases+u*stag))
            v=ph*chi; F=v.sum()
            if abs(F)<1.e-9: continue
            # X_i=Sz_i per strand in the physical eigenbasis. diagonal entries here aggregate by site
            A=z*((-1.)**a)
            B=(v@A)/F
            G=(A.T*v)@A/F-np.outer(B,B)
            assert np.abs(B-B.mean()).max()<1.e-8
            assert np.max(abs(G.imag))<2.e-7
            assert np.min(G.real)>-2.e-8
            assert np.max(abs(G@((-1.)**a)))<1.e-7
def Bsign(cap,n):
    # at a simple real root for S half K odd, test the sign of all mixed gradients
    r,p,E,g=ground(cap,n)
    S=cap/2
    psi=p/np.prod(np.sqrt([comb(cap,j) for j in range(cap+1)])[r],axis=1)
    chi=(psi/np.linalg.norm(psi))**2
    z=S-r
    a=np.arange(n)
    v=chi*np.exp(-1j*(2*pi/n*z@a))
    G=-1j*((v@z)*((-1.)**a))
    print("simple zero, cap,n",cap,n,"derivative range",min(G.real),max(G.real))
    assert np.max(abs(G-G.mean()))<1.e-10 and abs(G.mean())>1.e-7
if __name__=='__main__':
    for cap,n in [(1,4),(1,6),(1,8),(1,12),(2,4),(2,6),(2,8),(2,10),(3,6),(4,4),(4,6),(6,4)]:
        test(cap,n)
        if cap%2:Bsign(cap,n)


def split_test():
    # Two dimers give a double zero. The middle, missing Heisenberg bond would split it.
    from functools import reduce
    from doubling_checks import basis
    spin=[s/1j for s in basis(.5)[1:]]
    sing=np.array([0.,1.,-1.,0.])/np.sqrt(2)
    psi=np.kron(sing,sing)
    def R(t):return np.array([[np.cos(t/2),-np.sin(t/2)],[np.sin(t/2),np.cos(t/2)]])
    I=np.eye(2)
    U=lambda angles:reduce(np.kron,[R(t) for t in angles])
    V=U([0,pi,0,pi])
    assert abs(psi@V@psi)<1.e-12
    for i,j in ((0,1),(1,2),(2,3),(3,0)):
        B=.5*np.eye(16)-2*sum(reduce(np.kron,[a if r in (i,j) else I for r in range(4)]) for a in spin)
        assert np.max(abs(B.imag))<1.e-12
        B=B.real
        def eval_B(theta):
            W=U([theta if a==i else 0 for a in range(4)])
            return psi@V@(W@B@W.T)@psi
        vals=np.array([eval_B(x) for x in np.linspace(0,2*pi,101)])
        assert vals.max()<1.e-11
        assert abs(eval_B(pi)-psi@B@V@psi)<1.e-12
        c=-.5*(eval_B(0)+eval_B(pi))
        deriv=psi@V@reduce(np.kron,[np.array([[0,-1],[1,0]])*.5*(-1)**r if r in (i,j) else I for r in range(4)])@psi
        assert abs(deriv-.5*c)<1.e-12
        print("double-root dimer test, link",i,j,"heat range",vals.min(),vals.max(),"mixed",deriv)
if __name__=='__main__':split_test()
