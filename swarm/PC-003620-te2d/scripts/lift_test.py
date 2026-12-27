"""Direct finite lift identity tests on coarse lattices. No gap inferred here."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import norm
from angular_test import data,circ
def sparse(edges,m,n):
    i,j,a=zip(*edges)
    return coo_matrix((a,(i,j)),shape=(m,n)).tocsr()
def trial(n,pol):
    rng=np.random.default_rng(n)
    h=np.pi/n
    ring=np.arange(2*n)
    v=np.stack((np.cos(h*ring),np.sin(h*ring)),axis=1)*np.sqrt(1+.259*h*h)
    gamma=.22*h*h
    ij=np.rint(v/gamma).astype(int)
    v=ij*gamma
    t=data(n)[1]
    G=circ(t)
    phases=rng.choice([-1,1],size=n)
    phases=np.r_[phases,phases]
    G*=np.outer(phases,phases)
    k=np.array([.137,.321])
    def pts(a):
        I=np.arange(-a,a+1)
        return np.stack(np.meshgrid(I,I),axis=2).reshape(-1,2)
    def tup(z):return tuple(z.tolist())
    def d(a):return (np.sum((gamma*(a+k))**2,axis=-1)-1)/(h*h)
    def polfac(p,q):
        if pol=='TM':return 1.
        a,b=p+k,q+k
        return (a@b)/(np.linalg.norm(a)*np.linalg.norm(b))
    R=1.
    p=pts(int(1.3/gamma)+1)
    p=p[np.abs(d(p))<=R]
    index={tup(z):j for j,z in enumerate(p)}
    X=.54
    q=pts(int(h/gamma)+2)
    q=q[np.linalg.norm((q+k)*(gamma/h),axis=1)<=X]
    labels=[(j,tup(z)) for j in range(2*n) for z in q]
    loc={a:i for i,a in enumerate(labels)}
    m,g=len(p),len(labels)
    Z=np.array([np.array(x)+ij[j] for j,x in labels])
    wt=lambda x:np.clip((X-np.linalg.norm((np.array(x)+k)*gamma/h))/(X-.5),0,1)
    # Physical convolution with every label combination counted.
    i,j=np.triu_indices(2*n)
    use=j-i!=n
    i,j=i[use],j[use]
    shifts=ij[i]+ij[j]
    coeff=G[i,(j+n)%(2*n)]
    edges=[]
    for l,z in enumerate(p):
        edges.append((l,l,d(z)+G[0,0]))
        src=z-shifts
        for ab in np.flatnonzero(abs(d(src))<=R):
            e=index[tup(src[ab])]
            edges.append((l,e,coeff[ab]*polfac(z,src[ab])))
    kg=sparse(edges,m,m)
    ins=[]; top=[]; err=[]
    for l,(j0,x) in enumerate(labels):
        z=Z[l]
        a=index.get(tup(z))
        if a is not None:
            ins.append((l,a,wt(x)))
        top.append((l,l,d(z)))
        # whole shared angular matrix
        for j1 in range(2*n):
            r=loc[j1,x]
            c=G[j0,j1]*polfac(z,Z[r])
            top.append((l,r,c))
            b=index.get(tup(Z[r]))
            if a is None and b is not None:
                err.append((l,b,c*wt(x)))
        if a is None:continue
        src=z-shifts
        for ab in np.flatnonzero(abs(d(src))<=R):
            b=index[tup(src[ab])]
            u=(i[ab]-j0+n-1)%(2*n)-n+1
            w=(j[ab]-j0+n-1)%(2*n)-n+1
            if u*w==0:continue
            c=coeff[ab]*polfac(z,src[ab])
            j1=(j0+n+u+w)%(2*n)
            y=tup(src[ab]-ij[j1])
            good=max(abs(u),abs(w))<=n//3 and (u-w)%2==1
            if good and (j1,y) in loc:
                r=loc[j1,y]
                top.append((l,r,c))
                assert tuple(ij[j1]+np.array(y))==tup(src[ab])
            err.append((l,b,c*((wt(y) if good else 0)-wt(x))))
    kg=kg.tocsr()
    T=sparse(top,g,g)
    E=sparse(ins,g,m)
    H=sparse(err,g,m)
    W=diags(1/np.sqrt(1+abs(d(p))))
    V=diags(1/np.sqrt(1+abs(d(Z))))
    defect=V@T@V@E-E@W@kg@W
    discrepancy=norm(defect-V@H@W)
    assert discrepancy<1e-12 and norm(T-T.T)<1e-12 and norm(kg-kg.T)<1e-12
    print(pol,'N',n,'physical low/labels',m,g,'nonzero lifted',T.nnz,'embedding diagonal min and max',np.round([(E.T@E).diagonal().min(),(E.T@E).diagonal().max()],4),'error of identity',discrepancy)
if __name__=='__main__':
    for n in (9,13,17,21):
        for pol in ('TM','TE'):trial(n,pol)
