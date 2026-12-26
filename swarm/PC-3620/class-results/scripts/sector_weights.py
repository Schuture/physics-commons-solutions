"""Finite tests for the high radial factors, trace norm bounds and inertia count."""
import os
for item in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
from scipy.linalg import norm,block_diag,svdvals
rng=np.random.default_rng(23636)
def hs2(A):return (abs(A)**2).sum(axis=(-1,-2))
def make(n):
    V=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    V+=V.T.conj()
    return V/norm(V,2)
def data(n,angle,d):
    x=np.array([np.cos(angle),np.sin(angle),0])
    e=rng.normal(size=(n,3))
    e/=np.linalg.norm(e,axis=1,keepdims=True)
    p=x+e*.004
    p/=np.linalg.norm(p,axis=1,keepdims=True)
    Ls=(1,1024,8192)
    J=np.repeat(np.arange(3),n//3)
    offsets=(rng.uniform(.55,.92,n)*rng.choice([-1.,1.],n))*np.array(Ls)[J]*d
    p=p*np.sqrt(1+offsets[:,None])
    return p,make(n),[np.nonzero(J==i)[0] for i in range(3)],np.array(Ls)*d,offsets
def weights(s,p,V,off,d,t):
    D=np.eye(len(p))*(off+s@(2*p.T))[:,None,:]-d*V
    E,U=np.linalg.eigh(D)
    low=(abs(E)<=d)
    R=U.swapaxes(-1,-2).conj()/np.sqrt(abs(E)+t)[:,:,None]
    return E,R,low,U
def trace_factor(A):return np.linalg.svd(A,compute_uv=False).sum(axis=-1)
def trial(d,eta):
    # A cube inscribed in the averaging ball, with positive normalized quadrature.
    n=9
    t=eta*d
    Y=np.log(2/d)
    s=np.stack(np.meshgrid(np.linspace(-3.,3.,31),np.linspace(-3.,3.,31),np.linspace(-2.,2.,5),indexing='ij'),axis=-1).reshape(-1,3)*d
    p,V,I,L,fx=data(n,0,d)
    q,T,J,H,fy=data(n,1.33,d)
    X,R,A,U=weights(s,p,V,fx,d,t)
    Z,S,B,W=weights(s,q,T,fy,d,t)
    lo=R*A[:,:,None]
    hi=R*(~A)[:,:,None]
    lo2=S*B[:,:,None]
    one=[]
    ratio=[]
    for i,r in zip(I,L):
        Vl=lo[:,:,i]
        low=np.linalg.norm((Vl.swapaxes(-2,-1).conj()@Vl).mean(axis=0),2)
        high=max(np.linalg.norm(hi[:,:,i],2,axis=(1,2)))**2
        one.append([low*r*r/(d*Y),high*r])
        if r>100*d:
            s0=2200
            mask=A[s0]
            Wj=U[s0,:,mask].T
            # geometric expansion at each low eigenvalue
            for u,l in zip(Wj.T,X[s0,mask]):
                val=V@u
                u0=0*val[i]
                for m in range(15):
                    u0+=d/fx[i]*((l-2*p[i]@s[s0])/fx[i])**m*val[i]
                assert norm(u[i]-u0)<2.e-10
        for j,h in zip(J,H):
            M=make(len(i))+.1*make(len(i))
            LR=Vl@M@lo2[:,:,j].swapaxes(-1,-2).conj()
            HR=hi[:,:,i]@M@S[:,:,j].swapaxes(-1,-2).conj()
            joint=hs2(LR).mean()
            ratios=[joint*r**2*h**2/(d**2*Y**2*hs2(M)),
                    hs2(HR).mean()*r*h/(Y*hs2(M)),
                    trace_factor(LR).mean()*r*h/(d*Y*trace_factor(M))]
            ratio.append(ratios)
            F=np.linalg.svd(M)
            C=Vl@(F.U*np.sqrt(F.S))
            G=(np.sqrt(F.S)[:,None]*F.Vh)@lo2[:,:,j].swapaxes(-1,-2).conj()
            assert trace_factor(LR).mean()<=np.sqrt(hs2(C).mean()*hs2(G).mean())*(1+1.e-10)
    print('delta %.3g t/d %.3g max rescaled one-sided low, high'% (d,eta),np.max(one,axis=0))
    print('    joint HS, high-low HS, low nuclear estimates scaled without constants',np.max(ratio,axis=0))
    assert np.max(one)<10 and np.max(ratio)<10
    # Direct incidence count on a single sector for transverse parameters in the lower-bound disk.
    transverse=np.array([.3,-1.1])*d
    n0=np.array([1.,0.,0.])
    A0=np.diag(fx+2*p[:,1:]@transverse)-d*V
    H=np.sqrt(2*p[:,0])
    def nu(z):return np.linalg.eigvalsh((z*np.eye(n)-A0)/H[:,None]/H[None,:])
    r=10*d
    length=(np.clip(nu(t/3),-.5*r,.5*r)-np.clip(nu(-t/3),-.5*r,.5*r)).sum()
    count=(abs(fx)<d).sum()
    print('    integrated crossing count divided by minimum',length/(count*2*t/9))
    assert length>=count*2*t/9

def inertia():
    ratios=[]
    for k in range(400):
        d=18
        t=rng.uniform(.01,.2)
        V=make(d)
        U=make(d)
        a=rng.uniform(-1,1,d)
        T=np.sqrt(abs(a)+t)
        C=V*rng.random()
        B=U*rng.random()
        if k%2==0:
            # Include models with a forced gap, as well as cases with arbitrary mixing.
            C=np.diag(np.sign(a)*(abs(a)<t)*1.05)
            B*=.01
        H=np.diag(a)+T[:,None]*(C+B)*T
        left=(abs(a)<t/3).sum()
        true=(abs(np.linalg.eigvalsh(H))<=t).sum()
        right=2*4*trace_factor(C)+2*16*hs2(B)
        ratios.append((left-true)/right)
        assert left<=true+right
    print('mixed rank inequality maximum excess / upper',max(ratios))
if __name__=='__main__':
    for d,eta in [(1.e-6,.05),(1.e-8,.01),(1.e-7,.03)]:
        trial(d,eta)
    inertia()
    print('PASS')
