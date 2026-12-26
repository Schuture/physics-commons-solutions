"""Integer-spin Kennedy--Tasaki bases, identities and sign obstructions."""
import numpy as np
from scipy.linalg import expm
from diffusion_checks import ops
from functools import reduce
from itertools import permutations

def tensor(*x):
    return reduce(np.kron,x)

def close(x,y=0):
    err=np.max(np.abs(np.asarray(x)-y))
    assert err<3.e-9,err

def comm(x,y):
    return x@y-y@x

def local(S):
    X,Y,Z=A=ops(S)
    U,V,W=R=np.array([expm(1j*np.pi*x) for x in A])
    C=np.array([-X,-1j*Y@W,-Z@W])
    D=np.array([U@X,-1j*U@Y,Z])
    close(D,-C@R)
    d=2*S+1
    k=S*(S+1)*d/3
    h=-sum(tensor(c,b) for c,b in zip(C,D))
    G=np.eye(d*d)-.5*tensor(np.eye(d)-W,np.eye(d)-U)
    close(h,G@sum(tensor(x,x) for x in A)@G)
    ob=np.zeros(4)
    for c in (C,D):
        close(c@c,A@A)
        close(np.einsum('aij,bji->ab',c,c),k*np.eye(3))
        for i,j,l in permutations(range(3)):
            close(c[i]@c[j]+c[j]@c[i],c[l])
            close(comm(c[l],comm(c[i],c[j])),2*(A[j]@A[j]-A[i]@A[i]))
            M=comm(c[i],comm(c[i],c[l]))
            B=c[i]@c[i]
            close(M,2*(B@c[l]+c[l]@B)-c[l])
        for u in [np.array([0,0,1.]),np.ones(3)/np.sqrt(3)]:
            x=sum(a*b for a,b in zip(u,c))
            g=sum(u[i]*comm(c[(i+1)%3],c[(i+2)%3]) for i in range(3))
            ob[0 if u[0]==0 else 1]=np.linalg.norm(comm(x,g))
        ob[2:]=np.linalg.norm(comm(A[0]@A[0],A[1]@A[1])),np.linalg.norm(comm(A[2]@A[2],comm(c[0],c[1])))
    print("S",S,"commutator obstructions",np.round(ob,5))
    if S>=2:assert min(ob)>1
    cols=[]
    # Real D2 character basis
    for i in range(S):
        for e in (-1,1):
            cols.append((np.eye(d)[i]+e*np.eye(d)[d-1-i])/np.sqrt(2))
    cols.append(np.eye(d)[S])
    P=tensor(np.array(cols),np.array(cols))
    M=P@h@P.T; M-=np.diag(np.diag(M))
    print("D2 largest off-diagonal",round(M.real.max(),8))
    if S==1:close(M.real.max())
    else:assert M.real.max()>.1
    return A,R,h

def check(S,n):
    A,R,h=local(S)
    X,Y,Z=A
    d=2*S+1;I=np.eye(d);Id=np.eye(d**n)
    def one(i,K):
        return tensor(*(K if j==i else I for j in range(n)))
    H=sum(one(i,X)@one((i+1)%n,X) for i in range(n) for X in A)
    U=Id
    for i in range(n):
        for j in range(i+1,n):
            U=U@(Id-2*one(i,(I-R[2])/2)@one(j,(I-R[0])/2))
    Ht=U@H@U
    for i in range(n-1):
        p=[i,i+1]+[x for x in range(n) if x not in (i,i+1)]
        O=Ht.reshape((d,)*(2*n)).transpose(p+[n+j for j in p])
        close(np.einsum("abcb->ac",O.reshape(d*d,-1,d*d,d**(n-2)))/d**(n-2),h)
    m=S-np.arange(d)
    L=(I+R[2])/2-1j*(I-R[2])/2
    close(L@Y@L.conj().T,-1j*Y@R[2])
    for axis in range(3):
        # Map code Z,X to physical b,a. Use exponentials to keep global phases consistent.
        if axis==2:Q=I
        elif axis==0:Q=expm(-1j*np.pi/2*Y)
        if axis==1:
            # First map +Z to +Y, then +X to +Z by a rotation about Y
            Q=L@expm(-1j*np.pi/2*Y)@expm(1j*np.pi/2*X)
            close(Q@Z@Q.conj().T,-1j*Y@R[2])
        if axis==0:close(Q@Z@Q.conj().T,X)
        V=tensor(*(Q@np.diag((-1.)**(m*((i%2==0)+S*(i if axis!=2 else n-1-i)))) for i in range(n)))
        p=V.conj().T@Ht@V
        close(p.imag)
        off=p.real-np.diag(p.real.diagonal())
        print("S,n,axis,largest off-diagonal",S,n,axis,off.max())
        close(off.max())
        # The realigned off-diagonal block has equal positive singular values.
        B=tensor(Q,Q)
        om=(B.conj().T@h@B).reshape((d,)*4).transpose(0,2,1,3).reshape(d*d,d*d)
        a=np.where((np.eye(d).reshape(-1)==0))[0]
        f=np.linalg.svd(om[a,:][:,a],compute_uv=False)
        close(f[:2],S*(S+1)*d/3);close(f[2:])
        # Explicit change by a permutation
        labels=np.indices((d,)*n).reshape(n,-1).T
        a=m[labels]
        parity=np.cumsum(a[:,::-1] if axis!=2 else a,axis=1)
        parity=parity[:,::-1] if axis!=2 else parity
        out=S-a*(-1.)**(parity-a)
        idx=out.astype(int)@(d**np.arange(n-1,-1,-1))
        W=tensor(*(np.diag((-1.)**m) if i%2==0 else I for i in range(n)))
        close(p,(W@H@W)[idx,:][:,idx])
if __name__=="__main__":
    check(1,4);check(2,4)
    for S in (3,4,5,6):local(S)

