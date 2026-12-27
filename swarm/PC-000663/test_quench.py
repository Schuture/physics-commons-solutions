"""Checks for longitudinal product quenches, projector packing and the
simultaneous high-moment estimate.
"""
from math import log,exp,ceil
from itertools import product
import numpy as np
from scipy.linalg import eigh,expm
from test_chain import norm,spins,hamiltonian,exchange
from test_noise import P

def current():
    rng=np.random.default_rng(20261223)
    for n in (4,6):
        z=spins(n)
        h=rng.uniform(-5.,5.,n)
        H=hamiltonian(h)[0]
        for i in range(n-1):
            Y=(P([0]*i+[1,2]+[0]*(n-i-2))-P([0]*i+[2,1]+[0]*(n-i-2)))/2
            C=1j*(H@Y-Y@H)
            flip=z[:,i]!=z[:,i+1]
            assert np.max(abs(abs(C.diagonal())-flip))<1.e-11
            assert norm(C)<abs(h[i]-h[i+1])+6.
            E,U=eigh(H)
            assert abs(np.diag(U.T@C@U)).max()<1.e-11
            p=(abs(U)**2).max(axis=1)
            assert np.max(p[flip])<=1.-1/(4*norm(C)**2)
            assert max(abs(C.diagonal()))<=3*norm(C)*max(np.sqrt(1-p))
    print("current commutator, diagonal and concentration cost passed")

def packing():
    # Non-overlapping one-site label projectors transformed by small gates,
    # with possible longer tails. Evaluate the loss using the full expansion.
    n=7; N=2**n; z=spins(n)
    H=hamiltonian(np.arange(n,dtype=float))[0]
    k=(z@((-1.)**np.arange(n))).argmax()
    T=expm(.23j*(exchange(n,0)+exchange(n,2)+exchange(n,4)))
    X=expm(1.e-6j*(exchange(n,1)+exchange(n,3)))
    U=X@T
    ball=[];long=[]
    for i in [0,2,4]:
        p=np.diag(z[:,i]==z[k,i]).astype(float)
        B=T@p@T.conj().T
        E=U@p@U.conj().T-B
        ball.append(B);long.append(E)
    loss=min(1.-abs(B[k,k]) for B in ball)
    total=0.;upper=0.
    for flags in product([0,1],repeat=len(ball)):
        q=np.eye(N); a=1.
        for i,flag in enumerate(flags):
            if flag:
                q=q@long[i];a*=norm(long[i])*(1-loss)**(-3)
            else:q=q@ball[i]
        total+=abs(q[k,k])
        upper+=a*(1-loss)**flags.count(0)
        assert abs(q[k,k])<=a*(1-loss)**flags.count(0)+1.e-13
    assert total<=upper+1.e-12
    assert upper<(1-loss/2)**len(ball)
    print("projector expansion and loss after covering nearby cores passed")

def tails():
    # Dyadic distance bounds and costs in the simultaneous probability estimate.
    for W in [2.e4,1.e6,1.e10]:
        for k in [.02,1.e-20/W,1.e-20/W**2]:
            assert k*1.e-4<=.02*1.e-4
            assert 4*2*log(2)*k/1000<.006*k
            # p/ell asymptotically; log costs besides O(ell log ell).
            a=.002*log(W)/k
            assert .019*k*a<.00004*log(W)
            assert a*k>.0019*log(W)
            assert .15/21>.006
            assert .00004*log(W)<.0001*log(W)
        # Error for spectator projection via exponential tilt.
        R=10**6
        assert (log(W)/1600)*R/2>500*log(W)/2
        assert exp(-2*.4/16)<.953
        assert (1-1/(2*W))**(2*ceil(W)-1)<.5
        assert 1.e-6/(2000*R*2)>1.e-20
        assert 4*log(2)/1.e6<.00001
    # Fixed W, very large log disorder. Net log cardinality is o(logW) as W grows.
    assert 4*(4.e6+1)*(.001+.001)<.0005*1.e10
    print("powers, resonant blocks and product-net margins passed")

def longnet():
    # Directional detector bound for Hamming leakage, relative to a
    # computational reference vector outside a possibly entangling block.
    n=7
    rng=np.random.default_rng(59)
    U=expm(1j*exchange(n,1)*1.21)
    v=expm(.003j*sum(exchange(n,i) for i in range(n-1)))@U
    z=spins(n)
    for k in rng.choice(len(z),12):
        d=(z[:,3:]!=z[k,3:]).sum(axis=1)
        g=np.exp(.4*d)
        t=norm(g[:,None]*v/g)
        assert t<=np.exp(.003*4*np.exp(1.6))
        for b in [1,2,3,4]:
            assert sum(abs(v[d>=b,k])**2)<=np.exp(-.8*b)*t**2
    print("exponential Hamming leakage passed")

if __name__=="__main__":
    current()
    packing()
    tails()
    longnet()

