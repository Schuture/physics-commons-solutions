"""Real angular shears and real eigenspaces for any nontrivial twist.
Full-Hilbert-space tests in small volume. No spin sectors presupposed."""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix,eye,kron
from doubling_checks import basis
from math import comb,pi

def ht(b,n,angles,weights):
    a=[(-1j*x) for x in basis(b/2)[1:]]
    l=[]
    for j in range(n):
        l.append([kron(kron(eye((b+1)**j),csr_matrix(x)),eye((b+1)**(n-1-j)),format="csr") for x in a])
    y=sum(t[1] for t in l)
    K=0
    for j in range(n):
        u,v,w=l[j];x,z,h=l[(j+1)%n]; p=angles[j]
        K=K+weights[j]*(v@z+np.cos(p)*(u@x+w@h)+np.sin(p)*(u@h-w@x))
    return K.real.toarray(),y

def product_rows(b,n,t):
    # t: real array of one angle per strand
    W=np.array([1.])
    for j in range(n):
        z=np.array([1.])
        for u in t[j*b:j*b+b]:
            l=[-np.sin(u),np.cos(u)] if j%2 else [np.cos(u),-np.sin(u)]
            z=np.convolve(z,l)
        W=np.kron(W,z/np.sqrt([comb(b,r) for r in range(b+1)]))
    return W

def evaluate(b,n,theta,weights,rng,samples=27):
    K,Y=ht(b,n,theta*np.ones(n)/n,weights)
    E,V=eigh(K,subset_by_index=(0,3))
    A=V[:,:2]
    assert E[2]>E[1]+1.e-10
    yerr=np.linalg.norm(Y@A)
    assert yerr<1.e-7
    s=np.array([1.+0j])
    for j in range(n):
        l=np.array([np.sqrt(comb(b,r))*((-1)**(1+j)*1j)**r for r in range(b+1)])
        s=np.kron(s,l)
    values=s@A
    M=np.vstack((values.real,values.imag))
    d=abs(np.linalg.det(M))
    assert d>1.e-7
    T=''
    if np.ptp(weights)==0.:
        perm=np.arange(len(s)).reshape([b+1]*n)
        B=A[np.rollaxis(perm,n-1).ravel()]
        R=M@(A.T@B)@np.linalg.inv(M)
        assert np.linalg.norm(R-np.diag([1.,-1.]))<1.e-7
        T=' T signs verified'
    signs=[];mins=[]
    for index in range(samples):
        angles=rng.uniform(-pi,pi,b*n)
        a=product_rows(b,n,angles)@A
        tests=[]
        for j in range(n*b):
            new=angles.copy();new[j]+=pi/2
            c=product_rows(b,n,new)@A
            tests.append(a[0]*c[1]-a[1]*c[0])
        signs.extend(np.sign(tests))
        mins.append(min(abs(np.array(tests))))
    assert np.ptp(signs)==0 and min(mins)>1.e-14
    print(b,n,'twist',round(theta,4),'D21,D10',round(E[2]-E[1],7),round(E[1]-E[0],7),
          'test det, min |Wronskian|, Y residual',d,min(mins),yerr,T)

def deformations():
    # example with missing sites and a quadratic repeated zero
    # clockwise Néel basis representation: first 3x3 matrix products across A,B, a singlet.
    # choose 5 of 6 physical spinors up, final one variable.
    from winding_checks import ground,states
    b,n=1,6
    r,p,E,g=ground(b,n)
    v=np.zeros(2**n)
    v[r@(2**np.arange(n-1,-1,-1))]=p*(-1.)**r[:,::2].sum(1)
    # t=0 gives up on even, -pi/2 gives up on odd
    t=np.array([0,-pi/2]*3)
    def derivatives(h):
        rows=[]
        from itertools import combinations
        for m in range(5):
            layer=[]
            for X in combinations(range(n),m):
                z=h.copy();z[list(X)]+=pi/2
                layer.append(product_rows(b,n,z)@v)
            rows.append(max(map(abs,layer)))
        return np.array(rows)
    a=t.copy();a[-1]+=.88
    print('repeated zeros before and after adding last strand',derivatives(a),derivatives(t))
    assert np.max(derivatives(a)[:2])<1.e-10 and derivatives(a)[2]>1.e-4
    assert np.max(derivatives(t)[:3])<1.e-10 and derivatives(t)[3]>1.e-4
    # deformation of active pair: common factors x+y+cxy, angular coordinates.
    for c in [-3.,0.,1.,9.]:
        x=.013
        y=-x/(1+c*x)
        assert abs(x+y+c*x*y)<1.e-15
    print('deformation denominators and cancellations verified')

if __name__=="__main__":
    rng=np.random.default_rng(5220);deformations()
    for b,n in [(1,4),(1,6),(1,8),(2,4),(2,6),(3,4),(4,4)]:
        for p in [.23,1.4,pi,5.4]:
            evaluate(b,n,p,np.ones(n),rng)
        evaluate(b,n,pi,rng.random(n)+.5,rng)

