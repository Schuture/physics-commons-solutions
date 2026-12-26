"""Numerical checks for the many-interval argument of Appendix S."""
from spin import *
from scipy.linalg import expm
from scipy.integrate import quad

print('entropy step    N  k  b    2k(a_k-a_2k)   upper    excess')
for N in [16,18]:
    rng=np.random.default_rng(N+24)
    for trial in range(3):
        if trial==0:
            v=ground(N)[1]
        elif trial==1:
            v=randmat(rng,2**N,1).flatten()
            perm=np.r_[np.arange(1,N),0]
            w=v.reshape([2]*N)
            for _ in range(1,N):
                w=w.transpose(perm)
                v=v+w.reshape(-1)
            v=v/np.linalg.norm(v)
        else:
            v=np.zeros(2**N)
            v[0]=v[-1]=np.sqrt(.5)
        def S(X):
            if len(X)>N//2:
                return S(list(set(range(N)).difference(X)))
            return ent(reduce(v,N,sorted(X)))
        def I(X,Y):
            return S(X)+S(Y)-S(X+Y)
        n=4
        for k in [1,2]:
            b=n//k
            r=b//2
            P=3*n+r
            def arc(p,j):
                return list(range(p,p+j))
            def union(p,j):
                return sum([arc(p+3*b*i,j) for i in range(k)],[])
            X=union(r,b)
            D=union(2*r+b,b)
            L=arc(P,N-P)
            A=union(0,r)
            B=union(r+b,r)
            G=A+B+arc(3*n,r)
            left=2*S(X)-S(A+B)
            right=I(X,D+L)+I(D,L)+I(A,B)
            assert left<=right+1.e-9
            assert abs(S(X)-S(D))<1.e-9
            assert abs(S(A)-S(B))<1.e-9
            assert abs(right-left-(S(L)+2*S(A)-S(G)))<1.e-8
            print(f'   case {trial} {N:6} {k} {b:2}    {left:10.7f}  {right:10.7f} {right-left:10.7f}')
print('Scaled convolution, Fourier profile at positive arguments')
def phi(z):
    j=np.arange(1,201)
    return np.prod(np.sinc(z/np.pi/j**1.5)**2)
for k in [1,2,4,8,16]:
    def F(z):
        return phi(z)**k
    a=quad(F,0,25,epsabs=1.e-16)[0]
    vals=[quad(F,z,25,epsabs=1.e-24)[0]/(2*a) for z in [0,1,2,3]]
    assert abs(vals[0]-.5)<1.e-9
    for i,val in enumerate(vals):
        assert 0<=val<=np.exp(-k*i**(2/3)/4)
    print(k,' '.join(f'{x:.3e}' for x in vals))
print('projective expansion of a multi-cut interaction  N, time, commutator norm and two upper bounds')
for n in [6,8]:
    h=H(n).toarray()
    c=[1,n//2+1]
    L=[j for j in range(n) if j not in c]
    d=2**len(L)
    e=2**len(c)
    perm=bits(n)[:,L+c]@(2**np.arange(n-1,-1,-1))
    g=np.argsort(perm)
    full=h[np.ix_(g,g)]
    # Remove the cut bonds so the two sites of C are isolated.
    def pair(i,j):
        ij=np.r_[i,j,[x for x in range(n) if x not in [i,j]]]
        p=bits(n)[:,ij]@(2**np.arange(n-1,-1,-1))
        Q=np.kron(H(2).toarray()/2,np.eye(2**(n-2)))
        return Q[np.ix_(p[g],p[g])]
    h0=full-sum(pair((i+j)%n,i) for i in c for j in [-1,1])
    for t in [.005,.032]:
        U=expm(1j*t*full)
        U0=expm(1j*t*h0)
        V=U@U0.conj().T
        W=(V-np.eye(d*e)).reshape(d,e,d,e)
        projective=sum(opnorm(W[:,i,:,j]) for i in range(e) for j in range(e))
        Z=np.linalg.qr(randmat(rng,d*e,d*e))[0]
        temp=Z.reshape(d,e,d,e).transpose(1,3,0,2)
        K=np.zeros_like(Z)
        for i in range(e):
            for j in range(e):
                C=np.kron(np.eye(d),np.outer(np.eye(e)[i],np.eye(e)[j]))
                A=U@np.kron(temp[i,j],np.eye(e))@U.conj().T
                K+=A@C-C@A
        a1=opnorm(K)
        a2=2*(2*projective+projective**2)
        a3=2*(2+projective)*e*e*t*opnorm(full-h0)
        assert a1<=a2+1.e-10 and a2<=a3+1.e-10
        print(n,t,f'{a1:.6g} <= {a2:.6g} <= {a3:.6g}')
print('PASS')

