"""Exceptional points for individual exchanges of spin labels, floating point."""
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import root,linear_sum_assignment
from itertools import product
from test_chain import spins,hamiltonian,norm

def data(h,j,s):
    n=len(h)
    states=spins(n)
    label=np.array([*s[:j],1,-1,*s[j:]])
    sector=np.where(states.sum(axis=1)==sum(s))[0]
    h=np.array(h,dtype=complex); h[j]=0.
    M=hamiltonian(h)[0][np.ix_(sector,sector)]
    D=np.diag(states[sector,j]/2)
    paired=[label,label.copy()]; paired[1][j:j+2]*=-1
    idx=np.array([int(np.where((states[sector]==a).all(axis=1))[0][0]) for a in paired])
    rest=np.array([i for i in range(len(D)) if i not in idx],dtype=int)
    return M,D,idx,rest

def point(h,j,s):
    M,D,i,q=data(h,j,s)
    d=np.diag(M)[i]; y=d[1]-d[0]+1j
    v=np.mean(d)
    f=M[np.ix_(i,q)]
    def fun(x):
        a=x[0]+1j*x[1]; z=x[2]+1j*x[3]
        H=M+a*D
        G=np.linalg.inv(z*np.eye(len(q))-H[np.ix_(q,q)])
        A=z*np.eye(2)-H[np.ix_(i,i)]-f@G@f.T
        B=np.eye(2)+f@G@G@f.T
        det=np.linalg.det(A)
        dot=B[0,0]*A[1,1]+B[1,1]*A[0,0]-2*B[0,1]*A[0,1]
        return np.array([det.real,det.imag,dot.real,dot.imag])
    A=root(fun,[y.real,y.imag,v.real,v.imag],tol=1.e-13)
    assert np.max(abs(fun(A.x)))<1.e-8
    return A.x[0]+1j*A.x[1],A.x[2]+1j*A.x[3]

def identities():
    # Hole to particle relation and 1/t field correction
    for n in [3,4,5]:
        h=[0.,4.,18.,96.,701.][:n]
        u=point(h,0,[1]*(n-2))[0]
        h[-1]-=1
        v=point(h,0,[-1]*(n-2))[0]
        assert abs(u-v-1)<1.e-9
    for side in ['right','left']:
        p=[0.,4.,20.]
        S=[1]
        for t in [300.,1500.,7500.]:
            for s in [1,-1]:
                if side=='right':
                    q=p.copy(); q[-1]+=.5*s
                    exact=point(p+[t],0,S+[s])[0]
                    est0=point(q,0,S)[0]
                    q[-1]-=.25/t
                    est=point(q,0,S)[0]
                else:
                    exact=point([t]+p,1,[s]+S)[0]
                    est0=point(p,0,S)[0]-.5*s
                    est=est0+.25/t
                assert abs(exact-est)<1.5/t**2
                if t==7500.: assert abs(exact-est)<.15*abs(exact-est0)
    print("translated all-hole identity and both endpoint expansions passed")

def loops():
    # Choose a contour with every bare cluster separated; loop one root only.
    for h,j in [([0.,4.,28.],0),([168.,0.,4.,28.],1),
                ([0.,4.,23.,110.],0),([0.,3.,11.,43.,175.],0)]:
        n=len(h)
        tags=list(product([-1,1],repeat=n-2))
        pts=[point(h,j,s)[0] for s in tags]
        sep=min(abs(a-b) for i,a in enumerate(pts) for b in pts[i+1:])
        assert sep>1.e-8
        if n<=4:
            for a in pts:
                r=min(.09,.28*sep)
                theta=np.linspace(0,2*np.pi,161)
                xy=a+r*np.exp(1j*theta)
                w=np.array(h,dtype=complex); w[j]=xy[0]
                b=eigvals(hamiltonian(w)[0]); old=b.copy()
                for z in xy[1:]:
                    w[j]=z
                    e=eigvals(hamiltonian(w)[0])
                    rows,cols=linear_sum_assignment(abs(old[:,None]-e[None,:]))
                    old=e[cols]
                perm=np.argmin(abs(old[:,None]-b[None,:]),axis=1)
                assert (perm!=np.arange(len(b))).sum()==2
        print("length %d, edge %d, %d roots, minimum separation %.7g"%(n,j,len(pts),sep))
    # Transpositions produce the connected components of each magnetization.
    for n in range(2,9):
        S=spins(n); N=len(S); labels=np.arange(N)
        for i,j in enumerate(S):
            for k in range(n-1):
                if j[k]!=j[k+1]:
                    l=i^(3<<(n-k-2))
                    labels[labels==labels[l]]=labels[i]
        assert len(set(labels))==n+1
        for k in range(-n,n+1,2):
            mask=S.sum(axis=1)==k
            assert len(set(labels[mask]))==1
            h=np.arange(n)+.13
            E=np.diag(hamiltonian(h)[0])
            assert abs(E[mask].mean()-k*h.sum()/(2*n)-(k*k-n)/(4*n))<1.e-11
    print("exchange graph and exact sector mean formulas through 8 spins passed")

if __name__=='__main__':
    identities()
    loops()
