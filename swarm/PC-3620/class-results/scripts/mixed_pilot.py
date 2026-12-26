"""Two-scale plane-wave Schur tests at fixed design energy 1.
Strong scalar waves, weak quadrature tensor envelopes, three axes plus body diagonals.
"""
from maxwell_pilot import np,norm,product,data,eye,U,Z,add,join
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import eigvalsh, block_diag
from itertools import product
def proj(n):
    n=np.array(n)
    return np.outer(n,n)/(n@n)
carriers={tuple(s*u):1. for u in U for s in [-1,1]}
carriers.update({n:np.sqrt(27/8) for n in product([-1,1],repeat=3)})
zz=tuple(Z)
def four():
    t=np.zeros((3,3)); count=0
    for u,v,w in product(carriers,repeat=3):
        y=tuple(-(np.array(u)+np.array(v)+np.array(w)))
        z=tuple(np.array(u)+v)
        if y in carriers and z!=zz:
            count+=1
            t+=np.prod([carriers[q] for q in (u,v,w,y)])*proj(y)@proj(z)@proj(u)
    assert norm(t-t[0,0]*eye)<1.e-8
    return t,count
C4,count=four()
def lin(a):return sum(c*c*proj(n)@a@proj(n) for n,c in carriers.items())
def design(d,k,scalar=1.,two=True):
    b=d*d
    a,Q,W0,T,F=data(b,0)
    u=d*scalar
    B=join(W0,{zz:-u*u*lin(eye)})
    G=T.copy()
    V={tuple(k*np.array(q)):c*u*eye for q,c in carriers.items()}
    M={}
    for i,j in product(range(3),repeat=2):
        if i==j:continue
        for p,c in a[i].items():
            for q,v in a[j].items():
                m=np.add(p,q)
                add(G,m,.5*q[j]**2*c*v*(np.outer(eye[i],eye[j])+np.outer(eye[j],eye[i])))
                for s in [-1,1]:
                    add(M,m+s*k*U[i],-s*k/(2*u)*c*q[j]*v*np.outer(eye[j],eye[j]))
    corr={zz:(11*u*u/k**2*eye-C4*u**4).astype(complex)}
    for p,c in B.items():add(corr,p,-u*u*lin(c))
    slow=join(B,G,corr if two else {})
    return Q,W0,slow,V,M
def frame(p):
    a=p/norm(p)
    b=np.cross(a,np.eye(3)[np.argmin(abs(a))])
    b/=norm(b)
    return np.c_[b,np.cross(a,b)]
def schur(p,slow,F={},M={},m=3,extra=False):
    S=[q for q in product(range(-2,3),repeat=3) if abs(norm(p+q)-1)<1.e-10]
    op=join(slow,F,M)
    steps=set([zz]+list(op))
    if extra:
        for u in F:
            for v in F:steps.add(tuple(np.add(u,v)))
    Q=sorted({tuple(np.add(q,s)) for q in S for s in steps}-set(S))
    n=len(S)
    D={q:i for i,q in enumerate(S+Q)}
    rows=[];cols=[];values=[]
    ix,iy=np.indices((m,m))
    def put(i,j,x):
        rows.extend((i*m+ix).ravel());cols.extend((j*m+iy).ravel());values.extend(np.asarray(x).ravel())
    for q,j in D.items():
        a=p+q
        put(j,j,a@a-1 if m==1 else (a@a-1)*eye-np.outer(a,a))
        for v,c in op.items():
            i=D.get((q[0]+v[0],q[1]+v[1],q[2]+v[2]))
            if i is not None:put(i,j,c)
    H=coo_matrix((np.array(values,dtype=complex),(rows,cols)),shape=(m*len(D),)*2).tocsc()
    H.eliminate_zeros()
    assert np.max(abs((H-H.getH()).data),initial=0)<1.e-10
    s=n*m
    if m==1:
        H00=H[:s,:s].toarray()
        H01=H[:s,s:].toarray()
        R=H[s:,s:]
    else:
        L=block_diag(*[frame(p+q) for q in S])
        R0=block_diag(*[(p+q).reshape(3,1) for q in S])
        J=H[:s,:s].toarray()
        A=H[:s,s:].toarray()
        H00=L.T@J@L
        H01=np.c_[L.T@J@R0,L.T@A]
        import scipy.sparse as sp
        R=sp.bmat([[sp.csc_matrix(R0.T@J@R0),sp.csc_matrix(R0.T@A)],
                       [sp.csc_matrix(A.conj().T@R0),H[s:,s:]]],format='csc')
    Y=splu(R).solve(H01.conj().T)
    B=H00-H01@Y
    assert norm(B-B.conj().T)<1.e-8
    return eigvalsh(B),len(D)
def pilot(p,d,k,u):
    q,w,b,v,m=design(d,k,u)
    val,_=schur(p,q,m=1)
    target=np.repeat(val,2)
    a=schur(p,w)[0]
    z,n=schur(p,b,v,m,extra=True)
    bad=schur(p,design(d,k,u,False)[2],v,m,extra=True)[0]
    err=lambda x:max(abs(x-target))/d**4
    print('K %d d %.4g  plane waves %d target levels %d scaled errors raw %.6g omit %.6g full %.6g'%(
        k,d,n,len(target),err(a),err(bad),err(z)))
    return err(z)
if __name__=='__main__':
    print('C4',C4[0,0],'paths',count)
    for p in [np.ones(3)/np.sqrt(3), np.array([.5,.5,np.sqrt(.5)]),np.array([1.,0.,0.])]:
        print('p',p)
        for k in [10,20,40,80]:
            d=(.4/k)**1.25
            r=pilot(p,d,k,.23)
        assert r<.12
    print('PASS pilot only')
