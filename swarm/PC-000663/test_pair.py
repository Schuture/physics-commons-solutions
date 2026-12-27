"""Four localized orbitals, overlap products, Schur complement and the spin test."""
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from itertools import combinations
from math import exp,log,pi
from test_chain import spins,hamiltonian,exchange,norm
from test_transport import forward

def one(x,eps):
    n=len(x)
    a=np.diag(x-eps*np.r_[.5,np.ones(n-2),.5])
    return a+.5*eps*(np.eye(n,k=-1)+np.eye(n,k=1))

def pair(K,eps):
    n=len(K); basis=list(combinations(range(n),2))
    a=np.arange(len(basis)); I=np.eye(n)
    # Antisymmetric basis from ordered pairs
    W=np.zeros((n*n,len(basis)))
    for j,(u,v) in enumerate(basis):
        W[n*u+v,j]=1/np.sqrt(2)
        W[n*v+u,j]=-1/np.sqrt(2)
    P=np.array([int(y==x+1) for x,y in basis])
    H=W.T@(np.kron(K,I)+np.kron(I,K))@W+eps*np.diag(P)
    return H,W,basis,P

def hamiltonians():
    x=np.array([-.12,.9,.51,-.91,.11,.22,.81])
    W=30; eps=1/W; n=len(x)
    K=one(x,eps)
    A,U,b,p=pair(K,eps); s=spins(n)
    H=hamiltonian(W*x)[0]/W
    H-=np.eye(2**n)*H[-1,-1]
    for cnt,M in [(1,K),(2,A)]:
        idx=np.where((s==1).sum(axis=1)==cnt)[0]
        assert norm(H[np.ix_(idx,idx)]-M)<1.e-10
    print("one- and two-particle matrices match the full spin Hamiltonian")

def continued(K,lam,eps):
    a=lam-np.diag(K)
    a=a.copy()
    for i in range(len(a)-2,-1,-1): a[i]-=(.5*eps)**2/a[i+1]
    return a

def slow():
    # Use moderate W with a visible eigenvalue splitting at d=3,4.
    x=np.array([-.22,.28,-.57,.64,.0,-.31,-.42,.85,-.81,.26,-.19,.47])
    for d in [3,4]:
        y=np.insert(x,6,.47) if d==4 else x
        eps=.04
        K=one(y,eps); n=len(K)
        A,U,b,P=pair(K,eps)
        e,V=eigh(K); ee,VV=eigh(A)
        ai=np.array([4,3]); bj=np.array([4+d,5+d])
        a=np.argmax(abs(V[ai,:]),axis=1); h=np.argmax(abs(V[bj,:]),axis=1)
        assert len(set(a)|set(h))==4
        u=[V[:,a[i]]/np.sign(V[ai[i],a[i]]) for i in range(2)]
        v=[V[:,h[i]]/np.sign(V[bj[i],h[i]]) for i in range(2)]
        L=[continued(K,e[k],eps) for k in a]
        R=[continued(K[::-1,::-1],e[k],eps)[::-1] for k in h]
        left,right=ai[0],bj[0]
        tail=u[0][right-1]
        assert abs(tail)>(.1*eps)**(d-1)
        def B(x,y):
            out=np.zeros_like(A)
            for q,(i,j) in enumerate(b):
                if (x in [i,j])!=(y in [i,j]):
                    a=(set([x,y])^set([i,j]))
                    out[b.index(tuple(sorted(a))),q]=1.
            return out
        BL,BR=B(left-1,left),B(right,right+1)
        E=np.zeros((2,2)); delta=np.zeros_like(E); Pairs={}
        for i,j in np.ndindex(2,2):
            for z in range(left,right):
                factor=(u[i][left]/u[0][left]*v[j][right]*
                        np.prod(L[0][z+1:right]/R[j][z+1:right])*
                        np.prod(L[0][left+1:z+1]/L[i][left+1:z+1]))
                assert abs(u[i][z]*v[j][z+1]/tail-factor)<1.e-9
                assert abs(u[i][z+1]*v[j][z]/tail-factor*(eps/2)**2/
                           (L[i][z+1]*R[j][z]))<1.e-9
            s=b.index((ai[i],bj[j]))
            w=np.sqrt(2)*U.T@np.kron(u[i],v[j]); w/=w[s]
            z=e[a[i]]+e[h[j]]; f=P*w
            assert norm(np.diag(A@w-z*w-eps*f))<1.e-10
            if i+j==0: assert np.linalg.norm(f)>.8*abs(tail)
            else: assert np.linalg.norm(f)<.24*abs(tail)
            q=np.arange(len(w))!=s
            C=A[np.ix_(q,q)]; g=A[s,q]
            D1=np.array([int(ai[i] in p)+int(bj[j] in p) for p in b])
            assert D1[s]==2 and D1[q].max()==1
            G=np.linalg.inv(np.eye(len(C))*z-C)
            gap=np.min(abs(z-np.linalg.eigvalsh(C)))
            assert norm(G)<=1/gap+1.e-6
            assert np.linalg.norm(G@g-w[q]-eps*G@f[q])<1.e-9
            S=z-A[s,s]-g@G@g
            diff=-eps*(f@f)-eps**2*(f[q]@G@f[q])
            assert abs(S-diff)<1.e-10
            r=np.argmin(abs(ee-z)); E[i,j]=ee[r]
            wave=VV[:,r]*np.sign(VV[s,r]); Pairs[i,j]=wave
            assert wave[s]>.88
            delta[i,j]=ee[r]-z
            assert delta[i,j]<max(-1.01*diff,1.e-11)+1.e-12
            ab=.001*gap
            def val(t): return z+t-A[s,s]-g@np.linalg.solve((z+t)*np.eye(len(C))-C,g)
            assert abs((val(ab)-val(-ab))/(2*ab)-(1+(G@g)@(G@g)))<1.e-5
            # Compressed diagonal entry at positive imaginary part.
            eta=.1*eps*tail**2
            M=(z+1j*eta)*np.eye(len(C))-C
            w1=1j*eta*w[q]-eps*f[q]
            sh=1j*eta*(w@w)-eps*(f@f)-w1@np.linalg.solve(M,w1)
            assert abs(sh-((z+1j*eta)-A[s,s]-g@np.linalg.solve(M,g)))<1.e-11
        J=np.trace(delta)-delta[0,1]-delta[1,0]
        assert .5*eps*tail**2<J<2*eps*tail**2
        f=VV.T@BL@VV; g=VV.T@BR@VV
        t=pi/J
        i=np.argmax(abs(VV.T@Pairs[(1,0)])); j=np.argmax(abs(VV.T@Pairs[(0,1)]))
        phases=np.exp(1j*(ee[:,None]-ee[None,:])*t)
        mat=((phases*f)@g-g@(phases*f))[i,j]
        assert abs(mat)>1.45
        print("d=%d, tail %.6g, shift %.8g, shift/(eps tail^2) %.6g, swap commutator %.6g"%
              (d,tail,J,J/(eps*tail**2),abs(mat)))

def translate():
    n=5; center=2
    x=np.array([.18,.63,.02,-.35,.25])
    Z=np.diag(spins(n)[:,center])
    bonds=[center-1,center]; V=[2*exchange(n,k) for k in bonds]
    times=np.array([1.,2.])
    a=x[center]-x[np.array([center-1,center+1])]
    coeff=(1-np.cos(np.outer(times,a)))/a[None,:]
    assert np.max(abs(coeff[1]/coeff[0]-4*np.cos(a/2)**2))<1.e-12
    R=np.linalg.inv(coeff)
    last=100.
    for eps in [.02,.01,.005,.001,.0001]:
        H=eps*hamiltonian(x/eps)[0]
        A=forward(H)
        B=np.array([(A(Z,t)+A(Z,-t)-2*Z)/(2*eps) for t in times])
        err=max(norm(z-v) for z,v in zip(np.einsum('ij,jkl->ikl',R,B),V))
        assert err<=100.*eps and err<last
        last=err
    print("two-shift reconstruction of a swap, last error %.7g"%last)
    # Positive-density times for any relative phase separated by J.
    T=np.linspace(0.,1.,10001)
    for J in np.geomspace(50.,1000.,100):
        assert np.mean(abs(1.-np.exp(1j*J*T))>=1.5)>.3

def scalar():
    L=lambda s:.5*((1-s)*log(1-s)+(1+s)*log(1+s))-1
    assert L(.06)<-.995 and L(.6)>-.81
    r=.005; eps=1.e-6
    for x in np.linspace(-.06,.06,20):
        v=quad(lambda u:.5*(abs(u-x)+2*eps)**r,-1,1,points=[x],epsabs=1.e-12)[0]
        assert v<exp(-.97*r)
    wt=lambda t:1+4*(abs(t)<eps)
    b=(1-r)**-1
    for x in np.linspace(.61,.91,18):
        for g in [-10.,-.1,-eps,-eps*.1,-eps**2,eps**2,eps,2.]:
            j=x+eps-.25*eps**2/g
            u=quad(lambda v:.5*max(1.e-100,abs(j-v))**(-r)*wt(j-v),
                   -1,1,points=[j-eps,j,j+eps],epsabs=1.e-10)[0]
            assert u<exp(.85*r)*wt(g)
            assert u<b+4*eps**(1-r)*b+1.e-12
    # Test right-to-left recursion and the determinant estimate used for upper tails.
    rng=np.random.default_rng(441)
    for i in range(400):
        x=rng.uniform(-1,1,20); eps=.01; y=rng.uniform(-.06,.06)
        K=one(x,eps); a=continued(K,y,eps)
        assert abs(np.prod(a)-np.linalg.det(y*np.eye(len(K))-K))<1.e-12
        for m in [1,2,5,10]:
            p=np.prod(abs(a[1:m+1])); c=1+eps/abs(a[m+1])
            assert p<=np.prod(abs(y-x[1:m+1])+2*eps)*c+1.e-14
    print("drift, scalar integration, continued-fraction products and density bounds passed")

if __name__=='__main__':
    hamiltonians()
    scalar()
    slow()
    translate()
