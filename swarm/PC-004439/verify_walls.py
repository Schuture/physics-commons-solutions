#!/usr/bin/env python3
"""Small-chain numerical checks for adjoining intervals with frozen boundary spins."""
from verify_hierarchy import np,pi,Id,X,Z,tensor,configs,unitary,eigen,gap,norm,linear_sum_assignment
from verify_hierarchy import filter_loss
import itertools
seed=443912
rng=np.random.default_rng(seed)

def embedded(n,sub,u):
    k=len(sub)
    axes=np.argsort(sub+tuple(i for i in range(n) if i not in sub))
    perm=np.r_[axes, axes+n]
    return np.kron(u,np.eye(2**(n-k))).reshape([2]*2*n).transpose(perm).reshape(2**n,2**n)
def actives(n,walls):
    edges=(-1,)+walls+(n,)
    return [tuple(range(a+1,b)) for a,b in zip(edges[:-1],edges[1:]) if b>a+1]
def local(h,j,g,sub,sig):
    a,b=sub[0],sub[-1]
    q=h[a:b+1].copy()
    if a>0: q[0]+=sig[a-1]*j[a-1]
    if b+1<len(h): q[-1]+=sig[b+1]*j[b]
    return unitary(q,j[a:b],g[a:b+1])
def columns(z,v,basis):
    diag=np.diag(basis)
    ii,jj=linear_sum_assignment(abs(z[None,:]-diag[:,None]))
    return z[jj],v[:,jj]

def build(h,j,g,walls):
    n=len(h)
    sw=[]
    V=np.eye(2**n,dtype=complex)
    for t in actives(n,walls):
        edges=tuple(sorted(set(walls).intersection((t[0]-1,t[-1]+1))))
        A=np.zeros_like(V)
        for s in configs(len(edges)):
            diag=tensor([((Id+x*Z)/2 if x else Id) for x in s]) if edges else np.eye(1)
            ctrl=embedded(n,edges,diag)
            _,w=eigen(local(h,j,g,t,dict(zip(edges,s))))
            A+=ctrl@embedded(n,t,w)
        V=V@A
        sw.append(A)
    return V,sw

if __name__=="__main__":
    mx=np.zeros(5)
    for rep in range(6):
        n=7
        h=rng.uniform(-pi,pi,n)
        j=rng.uniform(.1,.9,n-1)
        g=rng.uniform(.04,.23,n)
        walls0=(1,3,5)
        walls1=(1,5)
        g[list(walls0)]=0
        V,blocks=build(h,j,g,walls0)
        U=unitary(h,j,g)
        E=V.conj().T@U@V
        e1=norm(E-np.diag(np.diag(E)),2)
        e2=max(norm(a@b-b@a,2) for a,b in itertools.combinations(blocks,2))
        X1=embedded(n,(1,),X)
        Y=V@X1@V.conj().T
        A=blocks[0]@blocks[1]
        e3=norm(Y-A@X1@A.conj().T,2)
        assert max(e1,e2,e3)<1e-11
        sub=(2,3,4)
        W=np.zeros_like(V)
        gnew=g.copy()
        gnew[3]=1e-7
        gap0=1.
        for ss in configs(2):
            sig=dict(zip(walls1,ss))
            ctrl=embedded(n,walls1,tensor([(Id+x*Z)/2 for x in ss]))
            u0=local(h,j,g,sub,sig)
            u1=local(h,j,gnew,sub,sig)
            z,q=eigen(u0)
            y,v=eigen(u1)
            gap0=min(gap0,gap(z))
            assert gnew[3]<gap(y)/4
            y,v=columns(y,v,np.diag(z))
            v*=np.exp(-1j*np.angle(np.diag(q.conj().T@v)))
            S=v@q.conj().T
            assert norm(S-np.eye(8),2)<=3*np.sqrt(8)*gnew[3]/gap(y)
            W+=ctrl@embedded(n,sub,S)
        q=W@V
        U1=unitary(h,j,gnew)
        E1=q.conj().T@U1@q
        e4=norm(E1-np.diag(np.diag(E1)),2)
        assert e4<1e-10
        assert max(abs(np.diag(E1)-np.diag(E)))<=gnew[3]+1e-13
        z0=np.diag(E)
        z1=np.diag(E1)
        ix=np.arange(2**n)
        flip=ix^(1<<(n-1-2))
        phase=z0[flip]*z0.conj()
        phase1=z1[flip]*z1.conj()
        assert min(abs(1-phase))>=gap0-1e-13
        e5=max(abs(phase1-phase))/(2*gnew[3])
        assert e5<=1+1e-6
        for count in (3,17,90003):
            assert max(abs(filter_loss(phase,count)-filter_loss(phase1,count)))<=4*gnew[3]/gap0+1e-10
        mx=np.maximum(mx,[e1,e2,e3,e4,e5])
    print("seed",seed)
    print("diagonalization, commutation, reduced support, joined diagonalization, ratio change")
    print(np.array2string(mx,precision=6))
    print("conditional eigenbases and filter bounds pass")
