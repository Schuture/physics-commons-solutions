"""Fourier slab solver for all in-plane Maxwell polarizations at oblique incidence.
This is a separate numerical Galerkin check of Section 7B. No parity reduction.
"""
import numpy as np
from scipy.linalg import expm,solve
from scipy.special import j1,hyp0f1
from stack import grid,star,shiftsign,transfer_scattering,volume,odd_modes,combined,empty
pi=np.pi

def oblique(d,H,k,s):
    s=np.array(s)
    m=grid(d,H)
    zp=np.argmin(np.sum(m*m,axis=1))
    order=np.r_[zp,np.arange(zp),np.arange(zp+1,len(m))]
    m=m[order]
    G=2*pi*m+k*s
    ht=d-1
    n=ht*len(m)
    q=np.linalg.norm(G,axis=1)
    alpha=np.sqrt(np.maximum(q**2-k*k,0.))
    tau=np.sqrt(1.-s@s)
    assert min(q[1:])>k and tau>0
    U=G/np.where(q>0,q,1.)[:,None]
    if np.max(abs(s))==0:U[0,0]=1.
    if d==3:Q=np.stack((U,np.stack([-U[:,1],U[:,0]],axis=-1)),axis=-1)
    else:Q=U.reshape(-1,1,1)
    # World to polarizations component matrix
    S=np.einsum('iaj,ih->iahj',Q,np.eye(len(m))).reshape(n,n)
    ds=np.zeros((n,len(m)))
    ds[::ht]=np.diag(q/k)
    Hm=np.repeat(q*q/k**2,ht)
    Hm[::ht]=0.
    def gen(eps):
        A=np.eye(n)-ds@solve(eps,ds.T,check_finite=False,assume_a='pos')
        B=np.diag(Hm)-S.T@np.kron(eps,np.eye(ht))@S
        return k*np.block([[np.zeros_like(A),A],[B,np.zeros_like(B)]])
    y=-np.repeat(alpha/k,ht).astype(complex)
    y[::ht]=k/np.where(alpha>0,alpha,1.)
    y[0]=1j/tau
    if d==3:y[1]=1j*tau
    B=np.diag(np.abs(y)**-.5)
    V=y[:,None]*B
    P=np.block([[B,B],[V,-V]])
    Pi=np.linalg.inv(P)
    sig=np.repeat(1.-2*(m.sum(1)%2),ht)
    return m,sig,P,Pi,gen

def rows(d,H,k,r,lam,s,ns=32,ell=1.):
    m,sig,P,Pi,gen=oblique(d,H,k,s)
    def slab(rad,dz):
        q=2*pi*np.linalg.norm(m[:,None,:]-m[None,:,:],axis=2)*rad
        if d==2:
            f=2*rad*np.sinc(q/pi)
        else:f=pi*rad**2*np.where(q>0,2*j1(q)/np.where(q>0,q,1.),1.)
        W=Pi@gen(np.eye(len(m))+lam*f)@P
        if rad==0.:
            assert np.max(abs(W-np.diag(np.diag(W))))<1.e-7
            z=np.diag(np.exp(dz*np.diag(W)[:len(W)//2]))
            return 0*z,z,z,0*z
        return transfer_scattering(expm(W*dz))
    gap=slab(0.,ell/2-r)
    T=gap
    chunks=[slab(r*np.sqrt(1-((j+.5)*2/ns-1)**2),2*r/ns) for j in range((ns+1)//2)]
    for j in range(ns):T=star(T,chunks[min(j,ns-j-1)])
    T=star(T,gap)
    return (T,shiftsign(T,sig)),P
def section(L,R,P,ht):
    A,B,C,D=L
    E,F,G,H=R
    u=solve(np.eye(len(A))-D@E,np.column_stack((C[:,:ht],D@F[:,:ht])),check_finite=False)
    v=E@u
    v[:,ht:]+=F[:,:ht]
    W=P@np.vstack((u,v))
    # The slice coordinates already rotate each G to its own frame.
    return W

def Jm(n):
    z=np.zeros((n,n));A=np.eye(n)
    return np.block([[z,A],[-A,z]])

def test():
    rng=np.random.default_rng(713)
    for d,H in [(2,6),(3,2)]:
        ht=d-1
        for ang in [.01,.37,1.07,1.47]:
            s=np.sin(ang)*(np.array([1.]) if d==2 else np.array([.8,.6]))
            M,P=rows(d,H,.86,.226,7.,s)
            n=len(P)//2
            word=rng.integers(2,size=11)
            T=combined(M,word)
            r=T[0][:ht,:ht];t=T[2][:ht,:ht]
            one=np.linalg.norm(r.conj().T@r+t.conj().T@t-np.eye(ht))
            data=[]
            for l in [0,5,6,11]:
                U=section(combined(M,word[:l]),combined(M,word[l:]),P,ht)
                V=U[np.r_[:ht,n:n+ht]]
                B=U@np.linalg.inv(V)
                J=B.conj().T@Jm(n)@B
                data.append((V,J))
            V0,J0=data[0];V1,J1=data[1];V2,J2=data[2];V3,J3=data[3]
            A=V2@np.linalg.inv(V1)
            two=np.linalg.norm(A.T@J2@A-J1)
            three=max(np.linalg.norm(J0-Jm(ht)),np.linalg.norm(J3-Jm(ht)))
            A=V3@np.linalg.inv(V0)
            ids=np.r_[:ht,n:n+ht]
            P0=P[ids][:,ids]
            T0=np.linalg.inv(P0)@A@P0
            four=np.linalg.norm(np.linalg.inv(T0[:ht,:ht].conj().T)-t)
            print('d, angle, max flux and t errors, interior form change, power eigenvalues',d,ang,max(one,two,three,four),np.linalg.norm(J1-J0),np.linalg.eigvalsh(t.conj().T@t))
            assert max(one,two,three,four)<1.e-8
if __name__=='__main__':
    test()
    print('oblique finite scattering checks passed')
