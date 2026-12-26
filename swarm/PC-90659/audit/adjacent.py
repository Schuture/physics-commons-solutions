"""All-orders collapsed-root counts and joint low/high Wick identity."""
import numpy as np
from itertools import product
from math import prod, factorial
from graph import close

rng=np.random.default_rng(90125763)

def rooted():
    # Each marked token can be left as a counterterm (1 position)
    # or expanded to an adjacent internal pair (2 positions).
    for m in range(1,9):
        for n in range(0,9):
            sign=(-1)**(n+m+1)
            c=rng.normal(size=m)+1j*rng.normal(size=m)
            s=rng.normal(size=m)+1j*rng.normal(size=m)
            total=0.j
            for w in product((0,1),repeat=m):
                k=sum(w)
                multiplicity=n+sum(1+j for j in w)
                total+=(-1)**(n+m+k+1)*multiplicity/(n+m+k)*prod(-s[i] if j else c[i] for i,j in enumerate(w))
            close(total,sign*np.prod(c+s))
    print("rooted expansion degrees through 24 passed")
def finite():
    # Real Fourier covariance, strictly triangular in the joint energy ordering.
    top=0.
    mse=0.
    for rep in range(100):
        k=13
        p=np.sort(rng.choice(k,size=8,replace=False))
        q=(p[:,None]-p[None,:])%k
        w=rng.uniform(.01,2,size=k)
        w=(w+w[(-np.arange(k))%k])*.5
        modes=np.stack([np.exp(2j*np.pi*j*np.arange(k)/k) for j in range(k)])*np.sqrt(w/k)
        J=rng.normal(size=len(p))+1j*rng.normal(size=len(p))
        G=J*J
        c=rng.uniform(-1,1,size=len(p))
        C=np.diag(G*c)
        order=rng.integers(0,5,size=len(p))
        order[-2:]=5
        mask=(order[:,None]<order[None,:])
        V=1j*J[:,None]*modes[:,q]*J[None,:]
        A=np.einsum('a,aij->ij',rng.normal(size=k),V)
        LV=V*mask
        UV=V*mask.T
        L=A*mask
        U=A*mask.T
        adj=(LV@UV).sum(axis=0)
        adj1=(LV@V).sum(axis=0)
        adj2=(V@UV).sum(axis=0)
        close(adj,adj1)
        close(adj,adj2)
        D=np.diag(G*(c+(w[q]*mask@G)))
        close(C-adj,D)
        Wick2=L@U-adj
        close(C-L@U,D-Wick2)
        middle=(LV@A@UV).sum(axis=0)
        Wick3=L@A@U-adj1@U-L@adj2-middle
        close(-L@C-C@U+L@A@U, Wick3+middle-L@D-D@U)
        h=np.zeros_like(A)
        b=w[q]@abs(G)**2
        for i,j in product(range(len(p)),repeat=2):
            for a,t in product(range(len(p)),repeat=2):
                if q[i,a]==q[j,t] and mask[i,a] and mask[j,t]:
                    h[i,j]+=w[q[i,a]]*G[a]*G[t]
            top=max(top,abs(h[i,j])/np.sqrt(b[i]*b[j]))
        close(middle,-A*h)
        assert top<1+1e-12
        # restriction to low endpoints in the three-factor expression
        a=A[:-2,:-2]; l=L[:-2,:-2]; u=U[:-2,:-2]
        r=A[:-2,-2:]; t=A[-2:,:-2]; B=A[-2:,-2:]
        rhs=l@a@u+l@r@t+r@t@u+r@B@t
        close(rhs,(L@A@U)[:-2,:-2])
        mse=max(mse,float(np.max(np.abs(rhs-(L@A@U)[:-2,:-2]))))
    print("joint low/high contractions and residual, 100 samples, max Cauchy ratio",top,"max block error",mse)
if __name__=='__main__':
    rooted();finite()
    print("PASS (numerical only)")
