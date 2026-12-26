"""Variance and trace concentration tests on small stable positive matrices."""
import numpy as np
from itertools import product
from scipy.linalg import eigh,expm
from uv_checks import heisenberg
def block(D,h,k):
    t=D.diagonal()
    I=np.where(h==k)[0]
    X=D[np.ix_(I,I)]
    e,p=eigh(X)
    return e,p,I,t[I].sum()
def testone(D):
    N=int(np.log2(len(D)))
    h=np.arange(len(D))
    r=h[:,None]>>np.arange(N)&1
    k=N//2
    occ=r.sum(1)
    T=D.diagonal()[occ==k].sum()
    D=D/T
    e,p,I,T=block(D,occ,k)
    bad=sum(D.diagonal()[abs(occ-k)==1])
    puritydef=1-e[-1]
    assert puritydef <= 5*N*bad**.25+1.e-11
    print("bits,central defect,neighbor trace",N,puritydef,bad)
    # Test the compression using each of the two choices for output bit 0.
    slacks=[]
    for flip in [0,1]:
        for pos in range(N):
            sel0=(r[:,pos]==flip)
            A=I[sel0[I]]
            B=I[~sel0[I]]
            U=A^(1<<pos)
            V=B^(1<<pos)
            J=np.r_[A,B]
            M=D[np.ix_(J,J)]
            na=len(A)
            M11=M[:na,:na];M22=M[na:,na:]
            amax=eigh(M11,eigvals_only=True)[-1]
            bmax=eigh(M22,eigvals_only=True)[-1]
            assert amax+bmax-e[-1]<=5*bad**.25+1.e-11
            for d in [.003,.1,.8,1.]:
                weights=np.r_[np.ones(na),np.sqrt(d)*np.ones(len(B))]
                K=M*np.outer(weights,weights)
                ee,v=eigh(K)
                w=v[:,-1]
                s=np.linalg.norm(w[:na]);t=np.linalg.norm(w[na:])
                assert min(s,t)>1.e-9
                u=w[:na]/s;v=w[na:]/t
                a=u@M11@u
                b=v@M22@v
                c=u@M[:na,na:]@v
                P=v@D[np.ix_(V,V)]@v
                Q=u@D[np.ix_(U,U)]@u
                v1=ee[-1]*s*s;v2=ee[-1]*t*t/d
                variance=v1*(a-v1)
                assert abs(variance-d**2*v2*(b-v2))<1.e-10
                assert abs(variance-(a*b-c**2)*d*d*v1*v2/ee[-1]**2)<1.e-10
                assert abs(ee[-1]-v1-d*v2)<1.e-10
                slacks.append(2*np.sqrt(P*Q*a*b)-(a*b-c*c))
                assert -1.e-10<=variance<=d/2*np.sqrt(P*Q*a*b)+1.e-10
                assert amax-v1<=3*bad**.25+1.e-9
    print("  minimum compression slack",min(slacks))
    assert min(slacks)>-1.e-11
def main():
    rng=np.random.default_rng(921)
    for n in [4,6,8]:
        H=heisenberg(.5,n).toarray().real
        r=np.arange(1<<n)[:,None]>>np.arange(n)&1
        s=(-1.)**r[:,::2].sum(1)
        H=H*np.outer(s,s)
        for t in [.83,4.,15.]:
            D=expm(-t*H)
            y=np.exp(r@rng.normal(size=n)*.4)
            testone(D*np.outer(y,y))
if __name__=='__main__':main()
