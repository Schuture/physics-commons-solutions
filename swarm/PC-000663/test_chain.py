"""Independent full-spin tests of the normal form and local memory calculation.

No randomness is read from outside this program. NumPy/SciPy double precision.
The small sizes and W in this test exercise the identities and inequalities.
They are not intended to reach the asymptotic sufficient disorder threshold.
"""
import numpy as np
from scipy.linalg import expm, eigh
from itertools import combinations, product
from math import comb
from numpy.linalg import norm as _norm

def norm(A):
    return _norm(A, ord=2)

def spins(n):
    return np.array(list(product([1,-1], repeat=n)))

def exchange(n, i):
    s = spins(n)
    mask = s[:,i]!=s[:,i+1]
    col = np.where(mask)[0]
    row = col ^ (3 << (n-2-i))
    H = np.zeros((2**n,2**n))
    H[row,col] = .5
    return H

def hamiltonian(h):
    n = len(h)
    s = spins(n)
    D = s@h/2 + (s[:,1:]*s[:,:-1]).sum(axis=1)/4
    bonds = [exchange(n,i) for i in range(n-1)]
    return np.diag(D) + sum(bonds), D, bonds

def detuning(h, s, i):
    return (h[i]-h[i+1]) + ((s[:,i-1] if i else 0.) -
                    (s[:,i+2] if i+2<len(h) else 0.))/2 + np.zeros(len(s))

def dimer(h, e):
    n = len(h)
    U = np.eye(2**n)
    if e is None: return U
    s = spins(n)
    delta = detuning(h,s,e)
    rows = np.where((s[:,e]==1)&(s[:,e+1]==-1))[0]
    cols = rows ^ (3 << (n-e-2))
    # Label eigenstates by the closest original energy.
    theta = np.arctan2(1.,delta[rows])
    theta[delta[rows]<0] -= np.pi
    a, b = np.cos(theta/2), np.sin(theta/2)
    U[rows,rows] = a
    U[cols,cols] = a
    U[rows,cols] = -b
    U[cols,rows] = b
    return U

def g(T,x):
    y=1+x*x
    return (1-np.sinc(T*np.sqrt(y)/np.pi))/y

def filter_value(T,x):
    return 1-np.sinc(T*x/np.pi)

def in_sector(A,M):
    return A[np.ix_(M,M)]

def hs(A):
    return np.sqrt(np.vdot(A,A).real/len(A))

def sector_loss(A, Z, t):
    E,U = eigh(A)
    return np.sum((U.T @ Z @ U)**2 * filter_value(t,E[:,None]-E[None,:]))/len(E)

def solve(D,V):
    gap = D[:,None]-D[None,:]
    A = np.zeros_like(V)
    nz = np.abs(V)>0
    assert np.all(gap[nz]!=0)
    A[nz] = V[nz]/gap[nz]
    assert norm(A+A.T)<1.e-12
    assert norm(A@np.diag(D)-np.diag(D)@A+V)<1.e-12
    return A

def improve(D,V):
    # Stable evaluation by commuting with V only.
    A=solve(D,V)
    x=norm(A)
    assert x<.12
    P=np.zeros_like(V)
    B=V
    for k in range(1,25):
        B=(A@B-B@A)/k
        P+=k*B/(k+1)
    G=expm(A)
    assert norm(P-(G@(np.diag(D)+V)@G.T-np.diag(D)))<1.e-9
    assert norm(P) <= 2*x*np.exp(2*x)*norm(V)+1.e-16
    diag=np.diag(P)
    return D+diag,P-np.diag(diag),G,x,norm(P)

def local_gaps(h, length=5):
    # Nonzero ternary directions of short interval hull modulo sign.
    n=len(h)
    dirs = []
    for a in range(n):
        for end in range(a,min(a+length,n)):
            if a==end:
                v=np.zeros(n,dtype=int); v[a]=1; dirs.append(v)
            else:
                for t in product([-1,0,1],repeat=end-a-1):
                    for sign in [-1,1]:
                        v=np.zeros(n,dtype=int)
                        v[a:end+1]=[1,*t,sign]
                        dirs.append(v)
    return np.sort(np.abs(np.array(dirs)@h))

def single_run(h,e,j):
    n=len(h); s=spins(n)
    M=(s.sum(axis=1)==0)
    H,d,bonds=hamiltonian(h)
    Z = np.diag(s[:,j].astype(float))
    U = dimer(h,e)
    G0 = U.T @ (np.diag(d)+(0. if e is None else bonds[e])) @ U
    D = np.diag(G0)
    assert norm(G0-np.diag(D))<1.e-9
    assert np.max(np.abs(D-d)) <= .5 + 1.e-10
    assert norm(U.T@U-np.eye(2**n))<1.e-12
    V = U.T@sum((B for i,B in enumerate(bonds) if i!=e),start=np.zeros_like(H))@U
    assert np.max(np.abs(np.diag(V)))<1.e-14
    # Every initial transition changes a spin outside the dimer.
    ii,kk=np.where(abs(V)>1.e-15)
    free=np.ones(n,dtype=bool)
    if e is not None: free[e:e+2]=False
    assert np.all((s[ii][:,free]!=s[kk][:,free]).any(axis=1))
    directions=local_gaps(h)
    m=directions[int(e is not None)]
    if e is not None: assert abs(directions[0]-abs(h[e]-h[e+1]))<1.e-8
    if len(ii): assert np.min(abs(D[ii]-D[kk])) >= m-6
    assert np.all((s.sum(axis=1)[ii]-s.sum(axis=1)[kk])==0)
    Z0=U.T@Z@U
    Q0=np.diag(np.diag(Z0)); R0=Z0-Q0
    incident = e is not None and j in [e,e+1]
    if incident:
        x=detuning(h,s,e)
        anti=s[:,e]!=s[:,e+1]
        assert abs(hs(in_sector(R0,M))**2 - np.mean((anti/(1+x*x))[M]))<1.e-12
    else: assert norm(R0)<1.e-12
    # Filter on the isolated dimer part and the canonical expectation.
    for T in [.01, .48, 10, 53.]:
        F=0.
        if incident: F=np.mean((anti*g(T,x))[M])
        loss0=sector_loss(in_sector(np.diag(D),M),in_sector(Z0,M),T)
        assert abs(F-loss0)<1.e-9
    diffs = []
    rotation = np.eye(len(D))
    Vlist=[norm(V)]
    exps=[]
    D0=D.copy()
    for k in range(3):
        D,V,G,xA,y=improve(D,V)
        exps.append(xA)
        rotation=G@rotation
        diffs.append(y); Vlist.append(norm(V))
        assert norm(rotation@U.T@H@U@rotation.T - np.diag(D)-V)<1.e-8
        assert norm(V)<=2*y+1.e-15
    Zr=rotation@Z0@rotation.T
    eps=norm(Zr-Z0)
    assert eps <= 2*sum(exps)+1.e-13
    assert norm(np.diag(D-D0)+V) <= sum(diffs)+1.e-12
    ms=hs(in_sector(R0,M))
    max_dev=0.
    for T in [.002,.48,1.,6.,100.,1.e4,1.e7]:
        F=0.
        if incident: F=np.mean((anti*g(T,x))[M])
        mu = sector_loss(in_sector(H,M),in_sector(Z,M),T)
        # Residual commutator, quadratic observable comparison, dimer frequencies.
        bound=(6*T*norm(V)+2*eps**2+4*eps*ms+
            64*ms*norm(np.diag(D-D0)+V))
        assert abs(mu-F)<=bound+1.e-8, (mu,F,bound)
        max_dev=max(max_dev,abs(mu-F))
    return m,Vlist,exps,max_dev

def check_boundary():
    # Four internal sites embedded in a six-site exact balanced chain.
    h=np.array([311.,-3767.,1718.,1717.75,-532.,389.])
    H,_,_=hamiltonian(h)
    n=4; e=1
    Hb,db,bonds=hamiltonian(h[1:-1]); U=dimer(h[1:-1],e)
    D=np.diag(U.T@(np.diag(db)+bonds[e])@U)
    V=U.T@(bonds[0]+bonds[2])@U
    G=U.copy()
    for step in range(3):
        D,V,A,x,y=improve(D,V); G=G@A.T
    embed=lambda O:np.kron(np.eye(2),np.kron(O,np.eye(2)))
    fieldext=np.diag(spins(6)[:,[0,5]]@h[[0,5]]/2)
    bonds_ext=H-embed(Hb)-fieldext
    s=spins(6); M=s.sum(axis=1)==0
    for j in range(4):
        Q=G@np.diag(spins(4)[:,j])@G.T
        qe=embed(Q)
        err=norm(H@qe-qe@H)
        ext=norm(bonds_ext@qe-qe@bonds_ext)
        assert err<=2*norm(V)+ext+1.e-10
        assert norm(fieldext@qe-qe@fieldext)<1.e-11
        for t in [0.,.015,.37,4.]:
            q0=in_sector(qe,M)
            u=expm(1j*t*in_sector(H,M))
            assert norm(u@q0@u.conj().T-q0)<=t*err+1.e-10
    print("balanced-sector embedding, exterior commutator and time bound passed")

def canonical():
    for L in range(2,13,2):
        S=spins(L); S=S[S.sum(axis=1)==0]
        for i in range(L-1):
            assert np.mean(S[:,i]!=S[:,i+1]) == L/(2*(L-1))
        assert len(S)==comb(L,L//2)
    print("canonical probabilities for even lengths 2 through 12 passed")

def main():
    canonical()
    examples = [(np.array([-84.,561.,-955.,-1250.]),None,2),
        (np.array([-750.,211.,210.875,600.]),1,0),
        (np.array([-750.,211.,210.875,600.]),1,1),
        (np.array([410.,410.,1536.,-1073.]),0,0),
        (np.array([-906.,280.,280.6,1700.,-2350.,3250.]),1,2),
        (np.array([-906.,280.,280.6,1700.,-2350.,3250.]),1,5)]
    print("n dimer probe short_gap  offdiagonal norms (4)  generator norms (3)  max_dimer_deviation")
    for h,e,j in examples:
        m,v,x,di=single_run(h,e,j)
        print(len(h),e,j," ".join("%.5g"%z for z in [m,*v,*x,di]))
    check_boundary()
if __name__=='__main__':
    main()
