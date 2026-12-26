"""Arithmetic-grid proof. Discrete separation, gradient elimination and fast-mode tests.
All Fourier products needed through second order have ample padding on the tested low modes.
"""
import numpy as np
from scipy.linalg import block_diag
from scipy.sparse import coo_matrix, bmat, block_diag as spdiag, eye as speye
from scipy.sparse.linalg import splu
from itertools import product
from numpy.linalg import norm
rng=np.random.default_rng(8156)
eye=np.eye(3)
def X(v):
    a,b,c=v
    return np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
def curl_spectrum():
    n=4
    base=np.arange(n)
    I=np.eye(n)
    # Includes a direction with a kernel
    B=[]
    for j in range(3):
        if j==0:A=np.diag(np.arange(n))
        else:
            d=np.fft.fftfreq(n)*n+rng.random()
            A=np.fft.ifft(1j*d[:,None]*np.fft.fft(I,axis=0),axis=0)-np.diag(.1*rng.normal(size=n))
        B.append(A)
    D=[np.kron(np.kron(A if i==0 else I,A if i==1 else I),A if i==2 else I) for i,A in enumerate(B)]
    x,y,z=D
    C=np.block([[x*0,-z,y],[z,x*0,-x],[-y,x,x*0]])
    a=np.linalg.eigvalsh(C.conj().T@C-np.eye(len(C)))
    b=np.sort([s for q in product(*(np.linalg.svd(A,compute_uv=False)**2 for A in B))
               for s in (-1,sum(q)-1,sum(q)-1)])
    print("three-axis spectrum error",max(abs(a-b)))
    assert max(abs(a-b))<1.e-12

nu=np.array(list(product(range(-3,4),repeat=3)))
positions={tuple(p):j for j,p in enumerate(nu)}
p=nu*1.47+np.array([.24,.12,-.08])
U=np.flatnonzero(norm(p,axis=1)<=2)
L=np.ravel(3*U[:,None]+np.arange(3)[None,:])
zz=np.setdiff1d(np.arange(3*len(nu)),L)
Z=speye(3*len(nu),format='csr')[:,zz]
def mat1(a):return spdiag(a,format="csr")
def compress(A):
    return A.tocsr()[L,:][:,L].toarray()
def adj(A):return A.conjugate().T
def schur(T):
    V=T.tocsr()[L,:][:,zz]
    f=splu((Z.T@T@Z).tocsc()).solve(adj(V).toarray())
    return compress(T)-V@f
def lowmul(A): # infer a multiplication operator on low Fourier data
    vals={}
    err=0
    for j,u in enumerate(U):
        for k,v in enumerate(U):
            s=tuple(nu[u]-nu[v])
            mat=A[3*j:3*j+3,3*k:3*k+3]
            if s in vals:err=max(err,norm(vals[s]-mat))
            vals[s]=mat
            err=max(err,norm(mat-mat.T))
    return err

def mul(B): # Fourier coefficient dictionary with matrix values.
    pairs=[(positions[tuple(q+d)],j,A) for j,q in enumerate(nu)
            for d,A in B.items() if tuple(q+d) in positions]
    out=[]
    for i,j,A in pairs:
        A=np.asarray(A)
        r,c=A.shape
        out.extend((r*i+l,c*j+k,A[l,k]) for l,k in zip(*np.nonzero(A)))
    ii,jj,aa=zip(*out)
    return coo_matrix((aa,(ii,jj)),shape=(r*len(nu),c*len(nu))).tocsr()
def matrices(a):
    W={tuple(v):a*(.32+.15j)*np.array(v) for v in np.eye(3,dtype=int)}
    W.update({tuple(-np.array(v)):w.conj() for v,w in W.items()})
    w=mul({q:b[:,None] for q,b in W.items()})
    H={q:1j*1.47*np.outer(b,q) for q,b in W.items()}
    V=mul({q:u.trace()*eye-2*u for q,u in H.items()})
    vH=mul({q:u.trace()*eye-u for q,u in H.items()})
    cross=mul({q:X(b) for q,b in W.items()})
    C=mat1([1j*X(y) for y in p])
    T=C@C-speye(len(nu)*3)
    Helm=mat1([(y@y-1)*eye for y in p])
    grad=mat1([1j*y[:,None] for y in p])
    G=mat1([np.linalg.inv((y@y-1)*eye-np.outer(y,y)) if norm(y)>2 else eye*0 for y in p])
    kap=speye(len(nu)*3)-grad@adj(grad)
    A=grad@adj(w)
    L1=cross@C-C@cross
    V2=adj(cross)@cross
    assert norm((L1-V-A-adj(A))[:,L].toarray())<1.e-12
    P=T+L1+V2
    S=schur(P)
    approx=compress(T+L1+V2-L1@G@L1)
    R=compress(A@Z@Z.T@A-A@G@V-.5*A@G@adj(A))
    J=compress(-.5*kap@w@adj(w))
    A0=compress(A)
    B=np.eye(len(L))+A0+A0@A0+R+J
    D=V2+V@A+adj(A)@V+adj(A)@A-.5*(Helm@w@adj(w)+w@adj(w)@Helm)
    K=[]
    for k in range(3):
        z=vH@mat1([eye[k,:,None]]*len(nu))@adj(w)
        K.append(z-adj(z))
    mult=D-sum(K[k]@mat1([1j*y[k]*eye for y in p]) for k in range(3))
    # remainder is multiplication, not necessarily symmetric until combined with W_1
    err=norm(compress(D)-adj(compress(D)))
    assert err<1.e-11
    goal=compress(T+V+D-V@G@V)
    e1=norm(S-approx)/a**3
    e2=norm(adj(B)@S@B-goal)/a**3
    inv_ratio=norm(B-np.eye(len(L)),2)/a
    print("a",a,"expansion, change error / a^3",e1,e2,"||B-I||/a",inv_ratio)
    assert max(e1,e2)<1.e3 and inv_ratio<30
    return K,D

def fast(a,t,K,D):
    alpha=a/np.sqrt(t)*2.
    W0=W1=exact=0.
    rep=0;shifts=[]
    for i in (0,1):
        b=i+1
        ei=np.outer(eye[i],eye[i])
        S=mat1([ei]*len(nu))
        for k in range(3):
            if i==k:continue
            for sig in (1,-1):
                r=b*(eye[i]+sig*eye[k])
                shifts.extend([tuple(r),tuple(-r)])
                F=(.25*K[i]-.5*sig*K[k])*(b/(alpha**2*t))
                A=S@F@mat1([np.diag(np.arange(3)>i)]*len(nu))
                Y=A+adj(A)
                def G0(n):return -np.outer(n,n)/(n@n)
                def G1(n,y):return -(np.outer(n,y)+np.outer(y,n)+2*(n@y)*G0(n))/(n@n)
                def G(n,y):
                    v=n+t*y
                    return (t*t*eye-np.outer(v,v))/(v@v-t*t)
                g1=mat1([G1(r,y) for y in p])
                W1+=2j*alpha**2*t*compress(S@g1@Y-Y@g1@S)
                for sign in (-1,1):
                    n=sign*r
                    X=S+sign*1j*Y
                    g=mat1([G(n,y) for y in p])
                    g0=mat1([G0(n)]*len(nu))
                    exact+=alpha**2*compress(adj(X)@g@X)
                    W0+=alpha**2*compress(adj(X)@g0@X)
                    for y in p[norm(p,axis=1)*t<.2]:
                        rep=max(rep,norm(G(n,y)-G0(n)-t*G1(n,y))/(t*t*(1+y@y)))
    assert len(set(shifts))==16
    err=norm(exact-W0-W1)/(t*alpha)**2
    M=compress(D)+W0+W1
    me=lowmul(M)
    print("t",t,"shifted inverse max normalized Taylor error",rep,"Schur residual/(alpha*t)^2",err,
           "multiplication defect",me)
    assert rep<20 and err<1000 and me<1.e-12 and norm(M-adj(M))<1.e-12

if __name__=="__main__":
    curl_spectrum()
    print("blocks low, total",len(U),len(nu))
    for a in [.032,.016,.008]:
        K,D=matrices(a)
    for t in [.036,.018,.009]:
        fast(a,t,K,D)

