"""Diagonal perturbations. Tests for the derivatives used in two separated
regions, second-order response, recovery of a quadratic expectation, and
the distant one-spin test. All finite-dimensional and illustrative.
"""
from fractions import Fraction as Rat
from itertools import product
import numpy as np
from scipy.linalg import eigh, norm
from test_chain import spins, hamiltonian
from test_noise import fourier

def remote():
    h=np.array([-8.,5.,1.5,-1.4,1.2,2.2,2.55,-3.,4.,.55,-.55,2.])
    m=len(h)
    def H(y):
        diag=h.copy(); diag[0]+=y
        return np.diag(diag)+.5*(np.eye(m,k=1)+np.eye(m,k=-1))
    s=spins(m)
    rows=np.array([(1<<m)-1 ^ (1<<(m-i-1)) for i in range(m)])
    wt=(s<0).sum(1)
    # The test uses vacuum all down. Fourier weight counts bit positions.
    bs=np.r_[len(s)-1,rows]
    assert (s[bs[1:]]>0).sum()==m
    assert np.all(s[rows,np.arange(m)]>0)
    low=wt<=2
    assert (m+1)*sum(low)/len(s)<.5
    def L(x):
        return fourier(np.where(low,fourier(x),0))/len(x)
    data=[]
    for t in [-.3,-.1,.1,.2,.8]:
        e,u=eigh(H(t))
        v,w=u[:,0],u[:,-1]
        assert min(v[0]**2,w[1]**2)>.9
        assert min(abs(v))>0.
        data.append((e,v,w))
        val=np.zeros(len(s))
        val[rows]=w/v
        x=val.copy()
        for j in range(60):
            x[bs]=val[bs]+L(x)[bs]
        q=x-L(x)
        assert norm(q[bs]-val[bs])<=1.e-12*norm(val)
        assert norm(q[rows]*v-w)<1.e-9
        assert norm(fourier(q)[low])/len(s)<1.e-12*norm(val)
        assert abs(q).max()<2*abs(val).max()
    ts=[-.3,-.1,.1,.2,.8]
    for i,j in zip(range(4),range(1,5)):
        e,v,w=data[i]
        d,V,W=data[j]
        dv,dw=(d[[0,-1]]-e[[0,-1]])/(ts[j]-ts[i])
        assert abs(dv-v[0]*V[0]/(v@V))<1.e-12
        assert abs(dw-w[0]*W[0]/(w@W))<1.e-12
        assert dv>.9 and abs(dw)<.125 and dv-dw>.7
    print("one-particle secants and diagonal interpolation passed")
    return H(0.)

def responses(B):
    # Compare a direct second derivative and the Cauchy transform on
    # the tensor product. Take remote v,w in the one-particle subspace.
    t=np.array([-1.4,.7,2.25])
    A=hamiltonian(t)[0]
    n=len(A)
    F=np.diag(spins(3)@np.array([.3,-.5,.7]))
    e,U=eigh(A);g,V=eigh(B)
    v,w=V[:,0],V[:,-1]
    # Work with a moderate ratio in the same problem by using w - its
    # very small far tail if necessary. Here the exact ratio is tested.
    Q=np.diag(w/v)
    D=np.kron(F,Q)
    E=(e[:,None]+g[None,:]).flatten()
    X=np.kron(U,V)
    Z=X.T@D@X
    F0=U.T@F@U
    choose=[1,2,4,7]
    signs=[1,-1,-1,1]
    mu=[]; m0=0.
    for a,sg in zip(choose,signs):
        idx=len(g)*a
        m=E-E[idx]
        mask=m!=0.
        full=np.sum(Z[mask,idx]**2/m[mask])
        target=np.sum(F0[:,a]**2/((e-e[a])+(g[-1]-g[0])))
        assert abs(full-target)<1.e-10
        mu.extend(zip(e-e[a],sg*F0[:,a]**2))
        m0+=sg*F0[a,a]**2
    for x in np.linspace(-8,8,20):
        z=x+.1j
        pos=sum(c/(u-z) for u,c in mu if c>0.)
        neg=sum(-c/(u-z) for u,c in mu if c<0.)
        assert min(pos.imag,neg.imag)>=0.
        G=(pos-neg)/((pos+1j)*(neg+1j))
        assert abs(G)<=2.
    assert abs(sum(c for x,c in mu if x==0.)-m0)<1.e-13
    # Test via actual second differences also, with a moderate observable.
    Z0=U.T@F@U
    d=2.e-5
    sec=eigh(A+d*F,eigvals_only=True)+eigh(A-d*F,eigvals_only=True)-2*e
    pred=[]
    for i,x in enumerate(e):
        keep=e!=x
        pred.append(2*sum(Z0[keep,i]**2/(x-e[keep])))
    assert norm(sec/d**2-pred)<.0003
    print("tensor Hessian identity, analytic bound, atom, second differences passed")

def separations():
    rng=np.random.default_rng(974)
    # A localized change at one end and a remote discrepancy.
    L=np.diag([1.,-1.])
    for a in (.1,.3):
        U=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
        Y=U.T@L@U
        dy=Y[0,0]-Y[1,1]
        Z=np.kron(Y,Y-Y[1,1]*np.eye(2))
        assert abs(np.diag(Z)@np.array([1,-1,-1,1])-dy**2)<1.e-13
        for r in (1.e-5,1.e-8):
            X=Z+r*np.diag(rng.uniform(-1.,1.,4))
            assert abs(np.diag(X)@np.array([1,-1,-1,1])-dy**2)<=4*r
    # Two sums and two second moments fix unordered pairs exactly.
    pairs=set()
    for i in range(-8,9):
        for j in range(i,9):
            t=(i+j,i*i+j*j)
            assert t not in pairs
            pairs.add(t)
    # Profile margins. The two-center estimates below use log_W units.
    a=Rat(1,10**8); s=Rat(1,10**10)
    assert 100*s*a<Rat(1,10**10)
    assert Rat(1,10**5)>Rat(1,10**6)>Rat(1,10**7)>Rat(1,10**8)
    assert Rat(1,16*100*16)>Rat(1,10**5)
    for r in [2,4,8,16,32,64]:
        for D in range(1,200*r):
            if D>8*r: assert 3*r<D-3*r
            else: assert D+r+2*r<12*r
    print("separated slope product, four-term uniqueness and scale margins passed")

if __name__=="__main__":
    responses(remote())
    separations()
