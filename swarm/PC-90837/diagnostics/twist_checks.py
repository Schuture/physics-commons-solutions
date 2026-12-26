"""Numerical tests for the classical half-turn comparison, including signed lifts."""
from math import pi,exp,log,sqrt
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.linalg import eigvalsh
from itertools import product
rng=np.random.default_rng(24286)
def rotors():
    # SO(3) Haar quadrature in zyz coordinates.
    t=np.arange(40)*2*pi/40
    u,w=np.polynomial.legendre.leggauss(30)
    a,b,c=np.meshgrid(t,np.arccos(u),t,indexing="ij")
    W=np.broadcast_to(w[None,:,None]/2/len(t)**2,a.shape).ravel()
    g=Rotation.from_euler('ZYZ',np.column_stack([a.ravel(),b.ravel(),c.ravel()])).as_matrix()
    # orthonormal symmetric traceless matrices
    E=np.eye(3)
    Y=[np.diag([1,-1,0])/sqrt(2),np.diag([1,1,-2])/sqrt(6)]
    Y.extend((np.outer(E[i],E[j])+np.outer(E[j],E[i]))/sqrt(2) for i in range(3) for j in range(i))
    Y=np.array(Y)
    def norm(m):return np.linalg.norm(m,2)
    rows=[np.eye(3),np.diag([1,0,0]),np.diag([.8,-.6,.4])]
    for scale in [.1,1.,6.,15.]:
        sup=0.
        least=1000.
        overlap=1.
        for A in rows:
            tau=np.linalg.norm(A,ord='nuc')*scale
            v=Rotation.from_rotvec([.35,-.14,.3]).as_matrix()
            M=A@v
            p=np.exp(np.sum(M*g,axis=(1,2))*scale-tau)
            p/=p@W
            h=Rotation.from_rotvec(np.array([.1,.35,.15])/sqrt(1+tau)).as_matrix()
            r=np.exp(np.sum(M*(g@h),axis=(1,2))*scale-tau)
            r/=r@W
            overlap=min(overlap,np.minimum(p,r)@W)
            sup=max(sup,max(p)/(1+tau)**1.5)
            b1=np.einsum("x,xij->ij",W*p,g)
            b2=np.einsum("x,xij,bjk,xlk->bil",W*p,g,Y,g,optimize=True)
            b2=np.einsum("bil,ail->ab",b2,Y)
            least=min(least,(1.-max(norm(b1),norm(b2))**2)*(1+tau))
        print("scale",scale,"tested representation contraction slack",least,"overlap",overlap,"sup factor ratio",sup)
        assert least>1.e-4 and overlap>.5 and sup<30.
def signed():
    n=6
    t=9
    k=n*t
    def row(i,j):return (i%n)+n*(j%t)
    def matrix(bc):
        d=np.zeros((k*2,k))
        for i,j in product(range(n),range(t)):
            p=row(i,j)
            d[p,p]=d[k+p,p]=-1
            d[p,row(i+1,j)]=1
            d[k+p,row(i,j+1)]=(bc if j==t-1 else 1.)
        return d.T@d+.4*np.eye(k)
    for holes in (np.ones(k,bool),rng.random(k)<.75):
        A,B=[matrix(s)[np.ix_(holes,holes)] for s in (1,-1)]
        assert min(eigvalsh(A)[0],eigvalsh(B)[0])>.39
        U,V=[np.eye(len(x))-x/9 for x in [A,B]]
        dif=[abs(np.trace(np.linalg.matrix_power(U,j))-np.trace(np.linalg.matrix_power(V,j))) for j in range(1,18)]
        print("retained sites",sum(holes),"short trace discrepancy",max(dif[:t-1]),"long",max(dif[t-1:]))
        assert max(dif[:t-1])<1.e-12
        def J(x):
            return np.linalg.slogdet(x)[1]
        C=[np.linalg.cholesky(np.linalg.inv(x)) for x in (A,B)]
        f=.5*J(A)+J(C[0])+2*J(C[1])
        print("mixed normal determinant residual",abs(f+J(B)))
        assert abs(f+J(B))<1.e-10
def torus():
    # Discrete area approximation with six directions includes the specified half-turn.
    q=np.r_[np.eye(3),-np.eye(3)]
    R=np.diag([-1.,-1.,1.])
    for w in (2,3,4):
        words=np.array(list(product(range(len(q)),repeat=w)))
        rows=q[words]
        s=np.argmax((q@R)@q.T,axis=1)
        perm=s[words]@(6**np.arange(w-1,-1,-1))
        for b in [.4,1.,1.6]:
            x=(rows*np.roll(rows,1,axis=1)).sum(axis=(1,2))
            y=rows.reshape(len(rows),-1)
            T=np.exp(b*(.5*x[:,None]+.5*x+y@y.T))/6**w
            T=T/np.linalg.norm(T,ord=np.inf)
            frac=[]
            for h in [2,4,8,16,32]:
                T=T@T
                T/=np.linalg.norm(T,ord=np.inf)
                frac.append(np.trace(T[perm])/np.trace(T))
                # nonconstant nonnegative half-tests, reflected norm comparison
                A=np.diag(np.exp(.4*rows[:,0,1]))
                val=np.trace(A@T@T[perm])
                lim=sqrt(np.trace((A@T)@(T@A))*np.trace(T@T))
                assert 0<=val<=lim+1.e-12
            print("quadrature torus width",w,"coupling",b,"twisted ratios",np.round(frac,8))
            assert np.all(np.array(frac)<=1.+1.e-12)
if __name__=='__main__':
    rotors();signed();torus()
