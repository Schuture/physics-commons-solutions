"""Independent checks for diagonal high-weight noise and swap lemma."""
from itertools import product
from math import comb, exp,log,pi
import numpy as np
from scipy.linalg import eigh,expm,norm
from test_noise import P,fourier
from test_chain import spins,exchange,hamiltonian

def overlap(x,y,sites):
    n=round(np.log2(len(x)))
    order=list(sites)+[i for i in range(n) if i not in sites]
    def vectors(u):
        return u.reshape([2]*n).transpose(order).reshape(1<<len(sites),-1)
    X,Y=vectors(x),vectors(y)
    p,q=np.sum(X*X,axis=1),np.sum(Y*Y,axis=1)
    r=np.sum(X*Y,axis=1)
    det=np.maximum(p*q-r*r,0.)
    W=X[:,:,None]*Y[:,None,:]-Y[:,:,None]*X[:,None,:]
    a=.5*np.sum(W**2)
    assert abs(a-sum(det))<1.e-13
    Tv=.5*sum(abs(p-q))
    sg=np.where(r>=0,1.,-1.)
    delta=2*Tv+2*np.sqrt(len(p)*a)
    assert norm(sg[:,None]*X-Y)**2<=delta+1.e-12
    assert norm(sg[:,None]*Y-X)**2<=delta+1.e-12
    assert sum(abs(r))>=1.-delta/2.-1.e-12
    return np.sqrt(a)

def swaps():
    # An internal pair encoded in a Bell degree of freedom, surrounded
    # by product labels. Omit one gate each side at every possible cut.
    rng=np.random.default_rng(4566)
    n=8
    L=1<<n
    v,w=np.eye(L)[[0b11010010,0b11001010]]
    x,y=(v+w)/np.sqrt(2),(v-w)/np.sqrt(2)
    z=spins(n)
    for _ in range(4):
        u=rng.normal(size=L);u/=norm(u)
        r=rng.normal(size=L);r-=r@u*u;r/=norm(r)
        for i in range(1,n-1):overlap(u,r,range(i))
    for h in [.05,.21]:
        gates=[]
        for i in range(n-1):
            A=exchange(n,i)*z[:,i,None]
            assert norm(A+A.T)<1.e-14
            gates.append(expm(h*A))
        for cut1,cut2 in product(range(3),range(4,7)):
            a,b=x,y
            for i in [3,2,4,1,5,0,6]:
                if i not in (cut1,cut2):
                    a,b=gates[i]@a,gates[i]@b
            assert overlap(a,b,range(1,7))<1.e-14
        a,b=x,y
        for i in [3,2,4,1,5,0,6]:
            a,b=gates[i]@a,gates[i]@b
        v0=overlap(a,b,range(1,7))
        assert v0<=2*(exp(h)-1)**3*exp(4*h)
        # Tensor expansion restricted by disconnected cuts: three gates
        # must be used to get out to either exterior.
        print("wedge projection",h,"value",format(v0,'.7g'),"bound",format(2*(exp(h)-1)**3*exp(4*h),'.7g'))

def extension():
    # Exact high-weight interpolation by Neumann iteration.
    for m,r in [(8,2),(11,2),(14,3),(16,2)]:
        n=2**m; wt=np.fromiter((int(x).bit_count() for x in range(n)),int,n)
        z=wt<=m//16
        p=wt<=r
        b=sum(z)*sum(p)/n
        assert b<.5
        def low(v):
            return fourier(np.where(p,fourier(v),0.))/n
        g=z.astype(float)
        for _ in range(30):g=z*(1+low(g))
        s=g-low(g)
        assert abs(s).max()<=2
        assert max(abs(s[z]-1))<1.e-12
        assert max(abs(fourier(s)[p]/n))<1.e-12
        assert max(abs(low(g)))<=b*abs(g).max()+1.e-12
        print("exact-on-ball Fourier correction",m,r,"outside sup",format(abs(s[~z]).max(),'.7g'))

def hessian():
    rng=np.random.default_rng(604)
    for n in [2,3,4]:
        N=2**n
        # For an isolated real pair the sign swaps it exactly in
        # the two-dimensional subspace. Tilt into remote levels.
        u=np.eye(N); u[:2,:2]=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
        D=np.arange(N,dtype=float);D[1]=.43
        signs=np.where(np.arange(N)%2==0,1.,-1.)
        for eps in [0.,.003,.02]:
            a=rng.normal(size=(N,N))
            R=expm(eps*(a-a.T)/np.sqrt(N))
            U=R@u
            H=(U*D)@U.T
            V=U.T@(signs[:,None]*U)
            def deriv(k):
                return 2*sum(V[k,j]**2/(D[k]-D[j]) for j in range(N) if j!=k)
            v=deriv(1)-deriv(0)
            gap=min(np.diff(D))
            err=norm(signs*U[:,0]-U[:,1])
            assert abs(v-4*V[0,1]**2/(D[1]-D[0]))<=4*err**2/gap+1.e-13
            def f(t):return np.diff(eigh(H+t*np.diag(signs),eigvals_only=True)[:2])[0]
            h=2.e-4
            assert abs((f(h)+f(-h)-2*f(0))/h**2-v)<2.e-5
            # Express second derivative in individual Pauli variables.
            S=np.array([[(-1.)**int(i&j).bit_count() for i in range(N)] for j in range(N)])
            coeff=S@signs/N
            Hs=np.array([U.T@(s[:,None]*U) for s in S])
            B=np.zeros((N,N))
            for k in [0,1]:
                for j in range(N):
                    if k!=j:B+=2*(2*k-1)*np.outer(Hs[:,k,j],Hs[:,k,j])/(D[k]-D[j])
            assert abs(np.max(abs(B)))>=abs(v)/sum(abs(coeff))**2-1.e-12
            assert abs(coeff@B@coeff-v)<1.e-12
    print("sign exchange, Hessian, remainder and coordinate bound passed")


def sections():
    import sympy as s
    x,y,u,z=s.symbols("x y u z")
    A=s.Matrix([[0,2,0],[2,3,-1],[0,-1,2]])
    B=s.diag(1,-2,1)
    C=s.diag(1,1,-1)
    H=A+x*B
    p=(z*s.eye(3)-H-y*C).det()
    def subst(q):
        return sum((v*H**i for (i,),v in s.Poly(q.subs(y,0),z).terms()),s.zeros(3))
    F,G=subst(-p.diff(y)),subst(p.diff(z))
    R=s.kronecker_product(F,G)-s.kronecker_product(G,F)-u*s.kronecker_product(G,G)
    S=R.subs(u,s.Rational(1,9)).det(method="domain-ge")
    assert s.degree(S,x)<=2*3**3
    for t in [-2,-1,0,1,2]:
        M=np.array(H.subs(x,t),float)
        d,V=eigh(M)
        r=np.diag(V.T@np.array(C,float)@V)
        g=np.prod(np.eye(3)+(d[:,None]-d[None,:]),axis=1)
        num=np.prod((r[:,None]-r[None,:]-1/9)*g[:,None]*g[None,:])
        assert abs(num-float(S.subs(x,t)))<1.e-10*(1+abs(num))
    # A smooth ordered difference over disjoint admissible sets has
    # small slope only on pieces of short total extent.
    b=.06
    t=np.linspace(-1.,1.,10001)
    f=.3*t+.9*b*np.sin(15*t)
    q=abs(.3+15*.9*b*np.cos(15*t))<=.14
    block=np.diff(np.r_[False,q,False].astype(int))
    for l,r in zip(np.where(block==1)[0],np.where(block==-1)[0]):
        assert t[r-1]-t[l]<=4*b/.3
    print("mixed derivative coarea determinant and slope section bound passed")

def powers():
    from fractions import Fraction as Q
    for s in [Q(1,10**10),Q(1,10**80)]:
        K=100;A=s*Q(1,10**8)/(4*K)
        x1=4*A/10**6;y1=x1/(10**30*K**2)
        x2=y1/10**12;y2=x2/(10**30*K**2)
        assert 3*x1<A
        assert 10*x2<y1/1000
        assert s*y2/8<10*x2
        for x,y in [(x1,y1),(x2,y2)]:
            assert y/20>y/50>y/100
            assert x/(40*1600)>y/20
            assert x/(2*16*4*1600)>y/20
            assert y/8-s*y/8>y/20
            assert 10*x>4*x
    print("both scale margins passed")

if __name__=="__main__":
    swaps()
    extension()
    hessian()
    sections()
    powers()

