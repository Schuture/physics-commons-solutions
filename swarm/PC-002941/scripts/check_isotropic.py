"""Small finite tests for the random scaffold, circle divergence, sampling,
and low-cutoff displacement solve. The torus has a longitudinal choice of
the initial current at the kept modes, and a finite saturated packing.
"""
import numpy as np
from scipy.spatial import Voronoi, ConvexHull, cKDTree
import itertools
from math import pi
rng=np.random.default_rng(29416100)

def torus(d,L):
    # Parking plus a final farthest-hole fill to get a 1-net.
    x=np.zeros((L**d*3,d))
    n=0
    for p in rng.uniform(0,L,size=(3000,d)):
        h=(p-x[:n]+L/2)%L-L/2
        if n and np.min((h*h).sum(1))<=1:continue
        x[n]=p
        n+=1
    shifts=np.array(list(itertools.product((0,-1,1),repeat=d)))*L
    while True:
        v=Voronoi((x[None,:n,:]+shifts[:,None]).reshape(-1,d))
        cells=[v.vertices[v.regions[r]] for r in v.point_region[:n]]
        far=np.array([y[((y-p)**2).sum(1).argmax()] for y,p in zip(cells,x)])
        dist=np.linalg.norm(far-x[:n],axis=1)
        if dist.max()<=1:break
        x[n]=far[dist.argmax()]%L
        n+=1
    vol=np.array([ConvexHull(y).volume for y in cells])
    x=x[:n]
    tree=cKDTree(x,boxsize=L)
    edges=tree.query_pairs(2.5,output_type='ndarray')
    edges=edges[np.lexsort(edges.T[::-1])]
    print('sites, edges, separation, covering radius, volume error',n,len(edges),
           tree.query(x,k=2)[0][:,1].min(),dist.max(),vol.sum()-L**d)
    assert abs(vol.sum()-L**d)<1e-8 and tree.query(x,k=2)[0][:,1].min()>1.
    return x,vol,edges

def round_mass(x,vol,edges):
    n=len(x)
    B=np.zeros((n,len(edges)))
    B[edges[:,0],np.arange(len(edges))]=1
    B[edges[:,1],np.arange(len(edges))]=-1
    rho=int(np.ceil(np.max((1+.5*np.abs(B).sum(1))/vol)))
    parent=[None]*n
    order=[0]
    for v in order:
        for j in np.flatnonzero(B[v]):
            w=edges[j].sum()-v
            if w!=0 and parent[w] is None:
                order.append(w)
                parent[w]=j
    assert len(order)==n
    F=rng.uniform(-.5,.5,size=B.shape[1])
    for v in order[:0:-1]:
        j=parent[v]
        F[j]=(F[j]-B[v,j]*(rho*vol[v]+B[v]@F)+.5)%1.-.5
    M=B@F+rho*vol
    err=np.max(abs(M-np.rint(M)))
    print('rho, count range, integrality error, flow magnitude',rho,M.min(),M.max(),err,max(abs(F)))
    assert err<1e-8 and M.min()>.999 and max(abs(F))<=.5
    M=np.rint(M).astype(int)
    # Apply independent circulations around disjoint stars of triangles.
    old=F.copy()
    basis=[]
    lookup={tuple(e):i for i,e in enumerate(edges)}
    for s,t in edges:
        for u in range(t+1,n):
            if (s,u) in lookup and (t,u) in lookup:
                a,b,c=lookup[s,t],lookup[t,u],lookup[s,u]
                if any(set(h)&{a,b,c} for h in basis):continue
                basis.append([a,b,c]);break
        if len(basis)==3:break
    assert len(basis)==3
    for idx in basis:
        F[idx]=(F[idx]+np.array([1,1,-1])*rng.random()+.5)%1-.5
    assert np.max(abs(np.exp(2j*pi*(B@(F-old)))-1))<1e-10
    return M

def frames(n,d):
    U,R=np.linalg.qr(rng.standard_normal((n,d,d)))
    return U*np.sign(np.diagonal(R,axis1=1,axis2=2))[:,:,None]
def anchors(x,M):
    d=x.shape[1]
    n=int(np.ceil(M.max()**(1/d)))
    a=np.linspace(-.23/np.sqrt(d),.23/np.sqrt(d),n)
    p=np.array(list(itertools.product(a,repeat=d)))
    U=frames(len(x),d)
    return np.concatenate([site+p[:k]@R for site,k,R in zip(x,M,U)])

def F0(t):
    return np.sinc(t/(2*pi))*np.exp(-.5j*t)
def F1(t):
    # integral of s exp(-i*s*t) ds
    q=t/2
    D=np.where(abs(q)<1e-3,-q/3+q**3/30,(np.cos(q)-np.sinc(q/pi))/np.where(q!=0,q,1))
    return .5*(F0(t)+1j*np.exp(-1j*q)*D)
def run(d,L):
    print('d and period',d,L)
    x,V,e=torus(d,L)
    y=anchors(x,round_mass(x,V,e))
    n=len(y)
    sigma=np.min(cKDTree(y%L,boxsize=L).query(y%L,k=2)[0][:,1])
    print('anchor count, separation',n,sigma)
    a=(sigma/10)**2
    U=frames(n,d)
    Q=np.eye(d)-d*U[:,:,:,None]*U[:,:,None,:]
    assert abs(Q.sum(1)).max()<1e-12
    assert abs((Q@Q).sum(1)-d*(d-1)*np.eye(d)).max()<1e-12
    b=rng.uniform(1.2,1.8,n)
    h=rng.uniform(-.001,.001,(n,d))
    z=U.repeat(4,axis=1)
    dz=a*z*np.tile([1,-1,1,-1],d)[None,:,None]
    z=np.sqrt(a)*z*np.tile([1,1,-1,-1],d)[None,:,None]+dz*b[:,None,None]
    # Toroidal test cutoff keeps zero and the first axial frequencies.
    q0=2*pi/L
    q=np.vstack([np.zeros((1,d)),np.eye(d),-np.eye(d)])*q0
    P=np.exp(1j*y@q.T)
    J=-1j*q*P.conj().mean(0)[:,None]/q0**2
    gram=P.conj().T@P/n
    eig=np.linalg.eigvalsh(gram)
    print('sampling eigenvalues extrema, ||1-gram||',eig[0],eig[-1],max(abs(eig-1)))
    assert eig[0]>.5 and eig[-1]<1.5
    frozen=np.array([0,n//4,n-1])
    def calc(w):
        v=(P@w).real
        u=z+(v+h)[:,None,:]
        return u
    def step(w):
        u=calc(w)
        out=w+J
        for j,Q1 in enumerate(q):
            t=u@Q1
            f=F0(t)
            out[j]-=P[:,j].conj()@np.einsum('ijk,ij->ik',u,f)/(n*4*d)
        return out
    w=J.copy()
    for _ in range(18):
        w=step(w)
    u=calc(w)
    residual=max(abs(np.mean((P[:,j].conj()[:,None]*np.exp(-1j*(u@r))))) for j,r in enumerate(q) if j)
    print('fixed residual, Fourier gap, displacement bound, gradient bound',
          np.max(abs(w-step(w))),residual,np.linalg.norm(w,axis=1).sum(),q0*np.linalg.norm(w[1:],axis=1).sum())
    assert residual<1e-12 and q0*np.linalg.norm(w[1:],axis=1).sum()<.25
    # Differentiate in a uniform change of all b and in the field coefficients.
    # Hold three clusters fixed by replacing their displacement derivative.
    for fixed in (False,True):
        jac=np.eye(len(q)*d,dtype=complex)
        t0=np.zeros((len(q),d),complex)
        for j,Q1 in enumerate(q):
            l=u@Q1
            g0=F0(l);g1=F1(l)
            A=(g0.mean(1)[:,None,None]*np.eye(d)
               -1j*np.einsum('ijk,ij->ik',u,g1)[:,:,None]*Q1[None,None,:]/(4*d))
            B=(np.einsum('ijk,ij->ik',dz,g0)-1j*np.einsum('ijk,ij->ik',u,g1*(dz@Q1)))/(4*d)
            if fixed:A[frozen]=0;B[frozen]=0
            t0[j]=-P[:,j].conj()@B/n
            jac[d*j:d*j+d]-=np.einsum('ik,ilr->lkr',P*P[:,j].conj()[:,None],A).reshape(d,-1)/n
        dw=np.linalg.solve(np.eye(len(jac))-jac,t0.ravel()).reshape(-1,d)
        spectral=np.linalg.norm(jac,ord=2)
        ratio=np.max(np.abs(P@dw))/(q0*a*a)
        print('fixed, coefficient derivative norm, velocity / (K*a^2)',fixed,spectral,ratio)
        assert spectral<.5 and ratio<10
        if fixed:continue
        # Small columns, no common shift here.
        C=np.zeros((len(q),d,len(frozen),d),complex)
        for j,Q1 in enumerate(q):
            l=u[frozen]@Q1
            A=(F0(l).mean(1)[:,None,None]*np.eye(d)
               -1j*np.einsum('ijk,ij->ik',u[frozen],F1(l))[:,:,None]*Q1[None,None,:]/(4*d))
            C[j]=-A.transpose(1,0,2)*P[frozen,j].conj()[None,:,None]/n
        C=C.reshape(len(jac),-1)
        delta=np.kron(P[frozen],np.eye(d))@np.linalg.solve(np.eye(len(jac))-jac,C)
        print('terminal correction Jacobian max row sum, forward determinant',
              abs(delta).sum(1).max(),np.linalg.det((np.eye(len(delta))+delta).real))
        assert abs(delta).sum(1).max()<.25

if __name__=='__main__':
    run(2,11);run(3,7)
