"""Local Yang-Baxter identity, fused quotient, and reflection estimates."""
import numpy as np
from spin import *
from twist import twist

P=np.eye(4)[[0,2,1,3]]
F=np.array([[0,1],[1,0]])
def loc(z):
    return np.array([[1-z,0,0,0],[0,z,1,0],[0,1,z,0],[0,0,0,1-z]],dtype=complex)
def site(z,i):
    A=np.kron(np.eye(2),loc(z))
    return A if i==2 else np.kron(P,np.eye(2))@A@np.kron(P,np.eye(2))
def aux_transpose(x):
    n=len(x)//2
    return x.reshape(n,2,n,2).transpose(2,1,0,3).reshape(2*n,2*n)
def quotient(z):
    a,b,c=1-z,z,1+z
    R=np.zeros((6,6),complex)
    R[0,0]=R[5,5]=-a
    r=np.sqrt(2)
    for sign,idx in [(1,[1,2]),(-1,[4,3])]:
        R[np.ix_(idx,idx)]=np.array([[c,r*sign],[-r*sign,-b]])
    return R
def half(n,z):
    L=loc(z).reshape(2,2,2,2).transpose(0,2,1,3)
    M=np.eye(2).reshape(2,2,1,1)
    for i in range(n):
        M=np.einsum('abij,bckl->acikjl',M,L).reshape(2,2,2**(i+1),2**(i+1))
    return M
def reflect(n,z,ang):
    m=n//2
    x,y=half(m,z),half(m,1-z.conjugate())
    M=np.einsum('abij,cdjk->acbdik',x,y).reshape(4,4,2**m,2**m)
    d,Q=np.linalg.eigh(P@loc(2*z.real-1))
    assert np.min(d)>0
    Q=(Q*np.sqrt(d))@Q.conj().T
    kraus=np.einsum('ac,cdeh,db->abeh',Q,M,np.linalg.inv(Q))
    out=np.zeros((2**n,2**n),complex)
    for i in range(4):
        for op in kraus[i]:
            out+=np.kron(op,op.conj())*np.exp(1j*ang*(i.bit_count()-1))
    rev=(bits(m)[:,::-1]@(1<<np.arange(m-1,-1,-1))) ^ ((1<<m)-1)
    idx=(np.arange(1<<n)&~((1<<m)-1)) | rev[np.arange(1<<n)%(1<<m)]
    T0=twist(n,z,np.r_[ang,np.zeros(n-1)])
    full=T0@T0.conj().T
    err=opnorm((full-np.take(np.take(out,idx,axis=0),idx,axis=1)))/opnorm(full)
    v=(ground(n)[1]*marshall(n))[idx].reshape(2**m,2**m)
    assert opnorm(v-v.T)<1e-10
    assert np.min(np.linalg.eigvalsh(v))>0
    return err
def main():
    rng=np.random.default_rng(98770)
    # columns are auxiliary vectors in the quotient basis, then invariant sum
    change=np.kron(np.array([[1,0,0,0],[0,1/np.sqrt(2),0,1],
                             [0,-1/np.sqrt(2),0,1],[0,0,1,0]]),np.eye(2))
    checks=[]
    for l in range(25):
        u,v=rng.normal(size=2)+1j*rng.normal(size=2)
        R=np.kron(P@loc(u-v),np.eye(2))
        err1=R@site(u,1)@site(v,2)-site(v,1)@site(u,2)@R
        err2=aux_transpose(loc(u))-np.kron(F,np.eye(2))@loc(1-u)@np.kron(F,np.eye(2))
        Y=np.linalg.inv(change)@site(u,1)@site(u+1,2)@change
        err3=Y[:6,:6]-u*quotient(u)
        err4=Y[:,6:]-(1-u*u)*np.eye(8)[:,6:]
        errs=[opnorm(x) for x in [err1,err2,err3,err4]]
        for side in [-.5,.5]:
            z=side+1j*u.imag
            U=z/(1-z*z)*quotient(z)
            if side>0: U=aux_transpose(U)
            errs.append(opnorm(U@U.conj().T-np.eye(6)))
        checks.append(errs)
    print('Max errors in local identities: Yang-Baxter, crossing, quotient, invariant, left, right')
    print(np.array2string(np.max(checks,axis=0),precision=3))
    assert np.max(checks)<1e-10
    print(' N     max inversion ratio   max reflected norm error')
    for n in [4,6,8]:
        errs=[]; ratios=[]
        for z in [.27-.4j,.1+.25j,.332+.15j,.43+1.6j]:
            inv=opnorm(T(n,z)@T(n,z+1)/(1-z*z)**n-np.eye(2**n))
            ratios.append(inv/(3*abs(np.tan(z*np.pi/2))**n))
            for ang in [0,1.24]:
                errs.append(reflect(n,z,ang))
        print(f"{n:2d}    {max(ratios):14.9f}        {max(errs):14.5g}")
        assert max(errs)<1e-10 and max(ratios)<1+1e-10
    print('PASS')
if __name__=='__main__':
    main()
