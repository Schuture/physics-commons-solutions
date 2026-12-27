"""Small-matrix and finite-combinatorics checks for conditional phase averaging."""
from math import ceil,cosh,sinh,exp,log
from itertools import product
from functools import reduce
import numpy as np
from scipy.linalg import eigh, expm
from scipy.integrate import quad
from test_chain import norm,spins,exchange,hamiltonian
from test_noise import P,twirl

def affine():
    rng=np.random.default_rng(665)
    n=5
    H=hamiltonian(rng.uniform(-7,7,n))[0]
    H=H+twirl(P([1,2,1,1,3]),n)/90
    E,U=eigh(H)
    gap=min(np.diff(E))
    # repeated coordinates via padding the same central Pauli
    V=[twirl(P([0,3,3,3,0]),n)]*2
    V+= [twirl(P([1,2,3,3,0]),n),twirl(P([0,2,1,0,3]),n)]
    D=np.array([np.diag(U.conj().T@v@U).real for v in V])
    assert np.max(abs(D[0]-D[1]))<1.e-13
    for eps in [.002,.005,.01]:
        for _ in range(20):
            x=rng.uniform(-1.,1.,len(V))*gap*eps
            A=sum(a*v for a,v in zip(x,V))
            b=norm(A)
            e,u=eigh(H+A)
            d=E+x@D
            u=u*np.exp(-1j*np.angle(np.diag(U.conj().T@u)))[None,:]
            assert max(abs(e-d))<2*b*b/gap
            assert norm(U-u)<2*(2**(n/2))*b/gap
            for t in [2,30,1.6e4]:
                a=(u*np.exp(-1j*t*e))@u.conj().T
                c=(U*np.exp(-1j*t*d))@U.conj().T
                assert norm(a-c)<4*(2**(n/2))*b/gap+2*t*b*b/gap
    for t in [.4,4.,20.]:
        q=t*(D[:,4]-D[:,5]-D[:,10]+D[:,9])
        calc=np.prod([quad(lambda x:np.cos(x*z)/2.,-1.,1.,epsabs=1.e-12)[0] for z in q])
        assert abs(calc-np.prod(np.sinc(q/np.pi)))<1.e-11
        assert abs(calc)<=min(1.,1/abs(q[0]))**2+1.e-11
    print("affine energies and evolution, repeated slopes and Fourier factors passed")

def tilt():
    n=6; bits=spins(n)
    rng=np.random.default_rng(32)
    for theta in [-.25,0,.25]:
        v=np.sqrt(np.prod((1+bits*theta)/2,axis=1))*np.exp(.3j*bits.sum(axis=1))
        U=expm(1j*exchange(n,0)*2.3)
        G=[]
        for k in [.0005,.002,.001]:
            C=k*sum(exchange(n,i) for i in range(1,n-1))
            U=U@expm(1j*C)
            G.append(k)
        w=abs(U.conj().T@v)**2
        for size in [1,2,4]:
            for sig in product([-1,1],repeat=size):
                f=bits[:,2:2+size]@sig
                r=np.exp(.4*f)
                D=(r[:,None]/r) * U.conj().T
                B=exp(exp(1.6)*sum(G)*size)
                assert norm(D)<=B
                p=sum(w[f==size])
                assert p<=B**2*np.exp(-.8*size)*sum(r*r*abs(v)**2)
                assert p<exp(-.30*size)
    print("imaginary spin tilt and transverse product cylinder weights passed")

def forest():
    rng=np.random.default_rng(663)
    N=2
    prob=rng.random((N,N)); prob/=np.sum(prob)
    v=np.sqrt(prob)*np.exp(2j*np.pi*rng.random((N,N)))
    # Each weight is dominated by two iid vertex assignments.
    pt=list(product(range(N),repeat=4))
    weights=[]; good=[]; patterns=[]; signed=[]; coefficients=[]
    for x,y,u,w in pt:
        a=v[x,u]*v[y,w]*np.conj(v[x,w]*v[y,u])
        b=(prob[x,u]*prob[y,w]+prob[x,w]*prob[y,u])/2
        assert abs(a)<b+1.e-14
        weights.append(abs(a)); coefficients.append(a)
        good.append((x!=y and u!=w))
        patterns.append(set((N*j+k) for j in [x,y] for k in [u,w]))
        signed.append((np.array([1,-1])[x]-np.array([1,-1])[y])
                      *(np.array([1,-1])[u]-np.array([1,-1])[w]))
    weights=np.array(weights)
    assert sum(weights)<1+1.e-15
    assert sum(weights[np.logical_not(good)])<=prob.sum(axis=1).max()+prob.sum(axis=0).max()
    for vertex in range(4):
        assert sum(weights[i] for i,p in enumerate(patterns) if vertex in p)<=4*prob.max()
    t=1.92
    exact=0j
    for ix in product(range(len(pt)),repeat=4):
        edges=[set() for _ in ix]
        for a,i in enumerate(ix):
            for b,j in enumerate(ix):
                if a!=b and patterns[i]&patterns[j]:edges[a].add(b)
        s=sum(signed[i] for i in ix)
        if any(not edges[a] and good[i] for a,i in enumerate(ix)):
            assert s!=0
        else:
            # At least half the terms must be paid for after rooting
            # a spanning tree in each nontrivial connected component.
            paid=0; visited=set()
            for a in range(len(ix)):
                if a in visited:continue
                comp={a}; queue=[a]
                while queue:
                    for b in edges[queue.pop()]:
                        if b not in comp: comp.add(b); queue.append(b)
                paid+=max(len(comp)-1,1)
                visited.update(comp)
            assert paid>=len(ix)//2
        exact+=np.prod([coefficients[i] for i in ix])*np.sinc(t*s/np.pi)
    def moment(z):
        w=v*np.exp(1j*z*t*np.array([[1,-1],[-1,1]]))
        return np.trace(np.linalg.matrix_power(w@w.conj().T,2)).real**4
    assert abs(exact-quad(moment,-1,1,epsabs=1.e-13)[0]/2)<1.e-10
    print("rectangle weights, graph charging and integrated fourth moment passed")

def exponents():
    for L in [1.e4,1.e6,1.e10]:
        p=ceil(200*L)
        assert .03*p>=6*L
        assert .004*p<.81*L
        assert 2/3-1/2-log(16)/L>.15
        assert 4*(2/1.e4)*log(2)<.00056
        assert .15*64>9.5
        assert -.8+log(cosh(.8)+.25*sinh(.8))<-.35
        assert .03*9<.30
        assert .01-1+2/3<-.2
        assert .01-.5+(.5*4.e6*log(2))/max(L,1.e9)<-.2
        assert exp(log(4)/1.e6-.0005)<exp(-.00049)
    print("marker, exponent, moment and net margins passed")
if __name__=='__main__':
    affine()
    tilt()
    forest()
    exponents()

