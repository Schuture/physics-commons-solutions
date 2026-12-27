#!/usr/bin/env python3
"""Checks for separating and labelling whole initial components."""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
from numpy.linalg import norm, det, eigvalsh
from scipy.linalg import expm
from math import comb, factorial, pi, log
from itertools import combinations, permutations
from verify_hierarchy import configs,unitary,kick,bare,eigen,tensor,gap
from verify_rank import direct

seed=443940
rand=np.random.default_rng(seed)

def slope(d):
    x=np.abs(d[:,None,:]-d[None,:,:]).max(axis=2)
    return x[np.triu_indices(len(x),k=1)].min()

def vel_gram():
    r=np.zeros(7)
    for n in (1,2,3,4):
        bits=configs(n)
        D=2**n
        for _ in range(6):
            h=rand.uniform(-pi,pi,n)
            j=rand.uniform(-1,1,n-1)
            g=rand.uniform(.025,.27,n)
            U=unitary(h,j,g)
            z,V=eigen(U)
            d=(abs(V)**2).T@bits
            # Preservation of any witness by padding, even a zero kick.
            pad=unitary(np.r_[h,.79],np.r_[j,0.0],np.r_[g,0.0])
            b,W=eigen(pad)
            dn=(abs(W)**2).T@configs(n+1)
            r[0]=max(r[0],(slope(dn)-slope(d)),(gap(b)-gap(z)))
            ev=np.sort(np.sum((d[:,None,:]-d[None,:,:])**2,axis=2).ravel())
            probe=np.array([V@np.diag(col)@V.conj().T for col in d.T])
            E=np.eye(D)
            L=sum((np.kron(A,E)-np.kron(E,A.T))@(np.kron(A,E)-np.kron(E,A.T)) for A in probe)
            ew=eigvalsh(L)
            r[1]=max(r[1],np.max(np.abs(ew-ev)))
            # The ratio of consecutive coefficients is the inverse sum.
            hi=np.poly(-ew[D:])[::-1]
            tr=hi[1]/hi[0]
            r[2]=max(r[2],abs(tr/sum(1/ev[D:])-1))
            r[3]=max(r[3],tr*ev[D]/D**2,1/(tr*ev[D]))
            assert slope(d)**2<=ev[D]+1e-12 and ev[D]<=n*slope(d)**2+1e-12
            # One linear combination separates, check the union bound.
            u=rand.uniform(-1,1,(4000,n))
            vals=np.sort(u@d.T,axis=1)
            a=np.diff(vals,axis=1).min(axis=1)
            s=slope(d)/(2*D**2)
            r[4]=max(r[4],np.mean(a<s)/.25)
            pos=np.argmax(a)
            v=u[pos]
            delta=a[pos]
            assert delta>=s
            A=sum(x*y for x,y in zip(v,probe))
            # All spectral-sign changes under a small rotation + shift.
            k=np.diag(rand.uniform(-1,1,D))
            k+=rand.uniform(-1,1,(D,D))
            k=(k+k.T)*.5
            w=expm(1j*k*delta/(100*D*n))
            Ap=w@A@w.conj().T+np.diag(rand.uniform(-1,1,D))*delta/200
            vp,B=np.linalg.eigh(Ap)
            ui,C=np.linalg.eigh(A)
            diff=norm(Ap-A,2)
            assert diff<delta/8
            r[5]=max(r[5],max(np.abs(ui-vp))/diff)
            for row in bits.T:
                q=(B*row)@B.conj().T-(C*row)@C.conj().T
                r[6]=max(r[6],norm(q,2)*delta/(8*D*diff))
    print("padding error, joint gap pencil error, trace ratio error, inverse and slab ratios, level and sign ratios",r)
    assert max(r[:3])<1e-8 and max(r[3:])<1.0001

def determinant():
    r=np.zeros(6)
    for n in (1,2,3,4,5):
        D=2**n
        g=rand.uniform(.04,.41,n)
        j=rand.uniform(-1,1,n-1)
        b=configs(n)
        # Integer weights with every one-spin change ordered before any two.
        w0=2**n+2**np.arange(n)
        w=b@w0
        order=np.argsort(-w)
        pre=order[:n+1]
        assert np.all(np.sum(b[pre[1:]]<0,axis=1)==1)
        H=np.column_stack((np.ones(D),b))
        K=tensor(map(kick,g))*bare(np.zeros(n),j)
        piv=np.prod(np.cos(g)**b,axis=1)*bare(np.zeros(n),j)
        expected=np.prod(np.cumprod(piv[pre]))*det(H[pre])
        assert abs(round(det(H[pre])))==2**n
        for p in range(1,n+2):
            sel=pre[:p]
            r[0]=max(r[0],abs(np.prod(piv[sel])-det(K[np.ix_(sel,sel)])))
        z,V=eigen(K*bare(rand.uniform(-pi,pi,n),np.zeros(n-1)))
        d=(abs(V)**2).T@b
        A=np.column_stack((np.ones(D),d))
        L=n+1
        G=np.array([[z[i]*np.poly(-np.delete(z,i))[p-1] for i in range(D)] for p in range(1,L+1)])
        # Cauchy-Binet and a maximizing minor.
        W=G@A
        rows=list(combinations(range(D),L)) if n<=4 else [tuple(pre)]
        if n<=4:
            m=0.
            exp=0.j
            for q in rows:
                dd=det(A[list(q)])
                m=max(m,abs(dd))
                exp+=det(G[:,list(q)])*dd
            r[1]=max(r[1],abs(exp-det(W))/max(1,abs(det(W))))
            r[2]=max(r[2],abs(det(W))/(m*D**L*factorial(L)*D**(L*L)))
        if n<4:
            # Use the extremal Fourier coefficient as a direct test.
            deg=sum(range(1,n+2))
            f=sum(np.cumsum(w[pre]))
            size=2*deg*max(abs(w))+1
            if n<3:
                def poly(t):
                    return det(np.vstack([direct(K*np.exp(1j*w*t),H,p) for p in range(1,L+1)]))
            else:
                def poly(t):
                    zz,v=eigen(K*np.exp(1j*w*t))
                    Gt=np.array([[zz[i]*np.poly(-np.delete(zz,i))[p-1] for i in range(D)] for p in range(1,L+1)])
                    return det(Gt@((abs(v)**2).T@H))
            found=sum(poly(t)*np.exp(-1j*f*t) for t in np.arange(size)*2*pi/size)/size
            r[3]=max(r[3],abs(found-expected))
        # Assign the n+1 reserved levels to the all-plus and single-minus codes.
        idx=np.where((b<0).sum(axis=1)<=1)[0]
        idx=idx[np.argsort(np.r_[0,np.where(b[idx[1:]]<0)[1]+1])]
        sums=0
        best=0
        for perm in permutations(range(L)):
            s=b.copy()
            s[idx[list(perm)]]=b[idx]
            prod=np.prod((s*d).sum(axis=0))
            sg=(-1)**sum(i>j for i,j in combinations(perm,2))
            sums+=sg*prod
            best=max(best,abs(prod))
        ant=(-2)**n*det(A[idx])
        r[4]=max(r[4],abs(sums-ant)/max(1,abs(ant)))
        r[5]=max(r[5],abs(ant)/(factorial(L)*best+1.e-300))
    print("prefix, minor expansion errors, minor ratio, Fourier and antisymmetry errors, assignment ratio",r)
    assert max(r[[0,1,3,4]])<1e-7 and max(r)<1.00001

def large_assignment():
    r=np.zeros(4)
    for n in (13,14):
        D=2**n
        b=configs(n)
        for trial in range(4):
            # Real traceless contractions including collinear columns.
            A=rand.uniform(-1,1,(D,n)) if trial%2==0 else np.tile(rand.uniform(-1,1,(D,1)),(1,n))
            A=(A-A.mean(axis=0))/2
            v2=np.min((A**2).mean(axis=0))
            u=v2/4
            k=int(np.floor(u*D/(4*n)))
            assert k>0
            lab=np.full(D,-1)
            unused=np.ones(D,dtype=bool)
            free=np.ones(D,dtype=bool)
            pairs=[]
            for i in range(n):
                hi=np.flatnonzero((A[:,i]>=u)&unused)[:k]
                lo=np.flatnonzero((A[:,i]<=-u)&unused)[:k]
                assert len(hi)==len(lo)==k
                unused[np.r_[hi,lo]]=False
                bit=1<<(n-1-i)
                plus=np.flatnonzero((b[:,i]==1)&free&free[np.arange(D)^bit])[:k]
                assert len(plus)==k
                minus=plus^bit
                free[np.r_[plus,minus]]=False
                lab[hi]=plus
                lab[lo]=minus
                pairs.append((hi,lo))
            lab[unused]=np.flatnonzero(~np.isin(np.arange(D),lab))
            for i,(hi,lo) in enumerate(pairs):
                sig0=(A*b[lab]).mean(axis=0)
                lab[hi],lab[lo]=lab[lo].copy(),lab[hi].copy()
                sig1=(A*b[lab]).mean(axis=0)
                r[0]=max(r[0],max(abs(np.delete(sig1-sig0,i))))
                r[1]=max(r[1],4*k*u/D/abs(sig1[i]-sig0[i]))
                if abs(sig1[i])<abs(sig0[i]):
                    lab[hi],lab[lo]=lab[lo].copy(),lab[hi].copy()
            assert len(set(lab))==D
            r[2]=max(r[2],2*k*u/D/min(abs((A*b[lab]).mean(axis=0))))
            r[3]=max(r[3],u**2/(4*n*min(abs((A*b[lab]).mean(axis=0)))))
    print("simultaneous swaps error and lower bound ratios",r)
    assert r[0]<1e-11 and max(r)<1.001

def scales():
    for alpha in (.2,.51,.91,.99):
        b=(1+1/alpha)/2
        th=1-alpha*b
        K=max(10.,3/th)
        t=1e6
        assert (K*th>1 and K*b>7 and K*log(t)<t)
        # Ratio of required log scale factors as t grows, independent of constants.
        v=(2*log(t)+log(1+log(t)))/t**.01
        assert v>0
    print("exponents at tail test points ok")

if __name__=="__main__":
    print("seed",seed)
    vel_gram()
    determinant()
    large_assignment()
    scales()
