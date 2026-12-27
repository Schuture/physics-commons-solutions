"""Bounds from rare intervals, local current identities and Abel smoothing."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from math import log,exp,sqrt
from test_patch import pe,gate,eye,X,Y,Z,inner,support
from test_chain import spins,hamiltonian,norm,hs

def embed(A,j,n):
    m=int(np.log2(len(A)))
    return np.kron(np.eye(2**j),np.kron(A,np.eye(2**(n-j-m))))

def forward(H):
    E,Q=eigh(H)
    w=E[:,None]-E[None,:]
    def at(O,t):
        return Q@((Q.conj().T@O@Q)*np.exp(1j*t*w))@Q.conj().T
    return at

def cut_check():
    # Four label spins and two outside spins. Use box-local rotations.
    h=np.array([0.,7.,15.,-30.,65.,0.])
    H=hamiltonian(h)[0]
    _,V=eigh(hamiltonian(h[1:-1])[0])
    V=V[:,np.argmax(abs(V),axis=1)]
    assert np.min(np.abs(np.diag(V)))>.9
    V=embed(V*np.sign(np.diag(V)),1,6)
    H0=pe(H,range(5))
    def truncate(B):
        R=V.T@B@V
        A=gate(R,4,1)
        L=pe(A,range(4)); D=A-L
        assert norm(L@D-D@L)<1.e-9
        assert support(D,range(2,6))<1.e-10
        return A,L,norm(R-A)
    A,L,e=truncate(H); A0,L0,f=truncate(H0)
    assert norm(L-L0)<1.e-11
    full,small=forward(H),forward(H0)
    O=embed(X,0,6)
    q=0.
    for t in [.01,.5,3.,30.,120.]:
        diff=norm(full(O,t)-small(O,t))
        bound=2*t*(e+f)
        assert diff<bound+1.e-10
        q=max(q,diff/bound)
    print("cut comparison, two residuals %.5g %.5g, max fraction %.6g"%(e,f,q))

def continuity():
    rng=np.random.default_rng(44001)
    n=6; h=rng.uniform(-8,8,n)
    H=hamiltonian(h)[0]
    B=(np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z))/4
    dots=[embed(B,i,n) for i in range(n-1)]
    z=[embed(Z,i,n) for i in range(n)]
    q=[a*b/2.+(dots[i] if i<n-1 else 0.) for i,(a,b) in enumerate(zip(h,z))]
    assert norm(sum(q)-H)<1.e-11
    def gen(A,B):
        return 1j*(A@B-B@A)
    E,V=eigh(H); w=E[:,None]-E[None,:]
    for msg,den,cur,b in [
         ('spin',z,[gen(dots[i],z[i+1]) for i in range(n-1)],1.),
         ('energy',q,[gen(q[i],q[i+1]) for i in range(n-1)],10.)]:
        zero=0*H
        for i,a in enumerate(den):
            assert norm(gen(H,a)-((cur[i-1] if i>0 else zero)-(cur[i] if i<n-1 else zero)))<1.e-11
        for t in [.05,2.,11.]:
            av=t*np.sinc(t*w/(2*np.pi))*np.exp(.5j*t*w)
            ints=[]
            for i,J in enumerate(cur):
                I=(V.T@J@V)*av
                right=V.T@sum(den[i+1:])@V
                change=right*(np.exp(1j*t*w)-1)
                assert norm(change-I)<1.e-10
                assert norm(I)<=2*b*(n-i-1)+1.e-11
                assert hs(I)<=2*b*sqrt(n-i-1)+1.e-11
                ints.append(I)
            Ia=sum(ints)
            assert abs(hs(Ia)**2-sum(inner(x,y) for x in ints for y in ints))<1.e-9
        # Abel smoothing using both spectral and integrated-current forms.
        J=sum(cur)
        p=np.abs(V.T@J@V)**2/len(E)
        eta=1.32
        g=np.sum(p*eta/(eta**2+w*w))
        qint=quad(lambda t:.5*eta**2*np.exp(-eta*t)*np.sum(p*(t*np.sinc(w*t/(2*np.pi)))**2),
                  0,50./eta,limit=500,epsabs=1.e-10)[0]
        assert abs(qint-g)<1.e-8
        print(msg,"continuity, trace and Abel tests passed, weighted current %.7g"%g)

def probability():
    # Stylized fixed-W constants to avoid huge asymptotic thresholds.
    for z in [.02,.03,.04]:
        k=2.
        p=k/(4*z); a=4/p
        assert 0<a<.5
        for d in [500,2500,10000,2000000]:
            n=4*int(log(d)/(16*z))
            assert d//n>=d/(2*n) and d**-.5<=exp(-2*z*n)
            assert -k*n<=4*k-p*log(d)+1.e-10
            fail=(1.-exp(-2*z*n))**(d//n)
            assert fail<=exp(-sqrt(d)/(2*n))+1.e-13
        for t in [2.,5.,20.,1.e6]:
            r=np.ceil((1+t)**a)
            assert t**3*r**(-p)<=1.
            assert t**3*r**(1-p)<=r
            assert t**2*r**(-p)<=1/t**2
    print("geometric search, spatial tails and time exponents passed")

if __name__=='__main__':
    cut_check()
    continuity()
    probability()
