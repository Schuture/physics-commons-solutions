"""Numerical checks on dyads, the phase obstruction, and the cluster expansion."""
import numpy as np
import math
from itertools import product
from scipy.linalg import expm
from functools import reduce
from uv_checks import heisenberg, uv
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def vec(z): return np.einsum("i,ijk->jk",z,P)
def ph(z): return z/abs(z)
def adj(z): return z.conj().T
rng=np.random.default_rng(34731)
L=4
def phase_torus():
    spin=np.zeros((L,4,2),complex)
    spin[:,:,0]=1
    for j,(a,b) in enumerate([(0,0),(0,1),(1,1),(1,0)]):
        spin[a,b]=np.array([1,np.sqrt(2)*1j**j])/np.sqrt(3)
    u,v=[ph((np.roll(spin,-1,axis=d).conj()*spin).sum(-1)) for d in [1,0]]
    F=u*np.roll(v,-1,axis=1)/np.roll(u,-1,axis=0)/v
    signs=(-1)**np.arange(L)[:,None]
    print("one-plaquette example")
    for n in range(1,7):
        ratio=np.prod(np.exp(1j*n/2*signs*np.angle(F)))/np.prod(u**(n*signs))
        print("2S",n,"ratio",ratio)
        assert abs(ratio-(-1)**n)<1e-13
def random():
    a=rng.normal(size=2)+1j*rng.normal(size=2)
    return a/np.linalg.norm(a)
def cross(z):
    return np.array([-z[1].conj(),z[0].conj()])
def raw(z):
    return np.einsum("i,kij,j->k",z.conj(),P,z).real
def deformation():
    e=0
    for _ in range(100):
        q=raw(random())
        V=.04*np.cross(q,rng.normal(size=3))
        r=np.linalg.norm(V); D=expm(.5*vec(np.cross(q,V)))
        qc=np.cosh(r)*q+1j*np.sinh(r)/r*V
        e=max(e,np.linalg.norm(D@vec(q)@np.linalg.inv(D)-vec(qc)))
    print("Pauli deformation max error",e)
    assert e<1e-13

def test_gate():
    for n in [1,2]:
        tau=.025
        dim=2**(4*n)
        G=np.zeros((dim,dim))
        a=np.arange(dim)
        for x in range(L):
            for j,k in product(range(n),repeat=2):
                j=L*n-1-(x*n+j)
                k=L*n-1-(((x+1)%L)*n+k)
                flag=((a>>j)^(a>>k))&1
                G[a,a^(flag<<j)^(flag<<k)]-=tau/n
        K=expm(G)
        u=[random() for _ in range(L)]
        v=[random() for _ in range(L)]
        v[0]=cross(u[0])+.1*u[0]; v[0]/=np.linalg.norm(v[0])
        def h(spin,x):
            return spin if x%2==0 else cross(spin)
        def ket(spin):
            o=[h(spin[x],x) for x in range(L) for _ in range(n)]
            return reduce(np.kron,o)
        exact=adj(ket(v))@K@ket(u)
        def sym(spin):
            def f(a):
                return np.array([math.sqrt(math.comb(n,j))*a[0]**(n-j)*a[1]**j for j in range(n+1)])
            return reduce(np.kron,[f(h(spin[x],x)) for x in range(L)])
        H=heisenberg(n*.5,L).toarray()+L*(n*.5)**2*np.eye((n+1)**L)
        comp=adj(sym(v))@expm(-2*tau/n*H)@sym(u)
        angles=(n+1)
        result=0
        for j in range(angles):
            z=.2*np.exp(2j*np.pi*j/angles)
            leaves=[]
            phase=1
            for x in range(L):
                p=ph(adj(v[x])@u[x])**((-1)**x)
                A=np.outer(h(u[x],x),h(v[x],x).conj())/p
                if x==0: A+=z*np.eye(2)
                leaves.extend([A]*n)
                phase*=p**n
            result+=phase*np.trace(K@reduce(np.kron,leaves))/angles
        print("2S",n,"gate",exact,"spin/swap error",abs(comp-exact),"extra angle error",abs(result-exact))
        assert max(abs(comp-exact),abs(result-exact))<1.e-12
def leading_bond():
    worst=0
    for _ in range(5000):
        a,b,c,d=[random() for j in range(4)]
        if min(abs(adj(b)@a),abs(adj(d)@c))<.25: continue
        r=np.outer(a,b.conj())/(adj(b)@a)
        t=np.outer(cross(c),cross(d).conj())/(adj(cross(d))@cross(c))
        gap=np.trace(r@t).real
        q=[raw(x) for x in [a,b,c,d]]
        r2=[np.linalg.norm(q[i]-q[i+1])**2 for i in (0,2)]
        x2=np.linalg.norm(q[0]-q[2])**2
        worst=max(worst,(x2/8-gap)/sum(r2))
    print("first-order swap worst observed negative correction in units of vertical square",worst)
    assert worst<1000
if __name__=='__main__':
    phase_torus()
    deformation()
    test_gate()
    leading_bond()
