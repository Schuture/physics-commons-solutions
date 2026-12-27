"""Tests with arbitrary contiguous fixed fields, a separator and a tunable probe."""
import itertools
import numpy as np
from numpy.linalg import eigh,eigvalsh,norm
from scipy.optimize import brentq
from test_chain import spins,hamiltonian

def low(n):
    return np.kron(np.eye(2**(n-1)), np.array([[0.,0.],[1.,0.]]))

def check_transport():
    h=[.17,-.51,.2]
    r=len(h)
    for s in [1,-1]:
        sign = lambda j: np.flatnonzero(spins(r+1)[:,-1]==j)
        F=hamiltonian(h[:-1]+[h[-1]+s/2])[0]
        x,B=eigh(F)
        for T in [100.,1000.,10000.]:
            e,U=eigh(hamiltonian(h+[T])[0])
            A=U[:,s*e>0]
            assert max(abs(e[s*e>0]-s*T/2-x)) < 1/T
            P=sign(s); Q=sign(-s)
            L=low(r) if s==-1 else low(r).T
            assert norm(A[Q]-s*L@A[P]/(2*T),2) < 6/T**2
            assert norm(A.T@low(r+1)@A-s*A[P].T@low(r)@A[P]/(2*T),2) < 6/T**2
            # Images of all positive-core-charge eigenvectors have a nonzero component.
            u=(spins(r+1)==1).sum(axis=1)
            core=np.rint(u@(A*A))-int(s==1)
            sizes=norm(A.T@low(r+1)@A[:,core>0],axis=0)
            assert np.min(sizes)>1e-4/T
        print("end transfer",s,"minimum t-scaled norm",round(T*np.min(sizes),7))

def degeneracy():
    n=5
    s=spins(n)
    I=np.flatnonzero((s==1).sum(axis=1)==2)
    rev=(s[I,None]==s[I][None,:,::-1]).all(axis=-1).astype(float)
    x,O=eigh(rev)
    u,v=O[:,x<0],O[:,x>0]
    def matrices(t):
        H=hamiltonian([t,0,0,0,t])[0]
        A=H[np.ix_(I,I)]
        return H,eigh(u.T@A@u),eigh(v.T@A@v)
    def diff(t):
        _,(a,U),(b,V)=matrices(t)
        return a[2]-b[3]  # 2*6+3=15
    t=brentq(diff,-1.75,-1.65)
    L,(a,U),(b,V)=matrices(t)
    E=a[2]
    A=np.zeros((2**n,2))
    A[I]=np.column_stack((u@U[:,2],v@V[:,3]))
    assert norm((L-E*np.eye(len(L)))@A)<2e-10
    reach=low(n)@A
    assert np.linalg.svd(reach,compute_uv=False)[-1]>.005
    J=np.flatnonzero((s==1).sum(axis=1)==1)
    mu,M=eigh(L[np.ix_(J,J)])
    coeff=M.T @ reach[J]
    k=np.argmax(norm(coeff,axis=1))
    R=np.outer(coeff[k],coeff[k])/16
    assert np.linalg.matrix_rank(R,tol=1e-11)==1
    assert norm(R-np.trace(R)/2*np.eye(2))>.001
    print("anchored doublet",round(t,10),round(E,9),"residue eigenvalues",eigvalsh(R).round(9))
    return [t,0.,0.,0.,t], E,A,E-mu[k],R

def effective(h,E,A,s,z):
    """Effective first and second order matrix on A, spin probe down."""
    n = len(h)
    h0 = h[:-1]+[h[-1]-s/2]  # induces h in the frozen sector
    H = hamiltonian(h0+[0.,z-s/2])[0]
    idx=np.flatnonzero(spins(n+2)[:,-2]==s)
    jdx=np.flatnonzero(spins(n+2)[:,-2]==-s)
    H0=H[np.ix_(idx,idx)]; H1=H[np.ix_(jdx,jdx)]
    V=H[np.ix_(idx,jdx)]
    K=s*V@V.T
    S=low(n)
    cross=np.kron(S,np.array([[0,1.],[0,0.]]))
    F=s*np.eye(len(K))/4-np.diag(spins(n+1)[:,-2:].sum(axis=1))/8+s*(cross+cross.T)/4
    assert norm(K-F)<1e-12
    Y=np.kron(A,np.array([[0.],[1.]]))
    e=E-z/2
    assert norm(H0@Y-e*Y)<2e-10
    ev,U=eigh(H0)
    keep=abs(ev-e)>1e-9
    R=(U[:,keep]/(e-ev[keep]))@U[:,keep].T
    P=V@(H1-e*np.eye(len(K)))@V.T
    return Y.T@K@Y,Y.T@(P+K@R@K)@Y,H,idx

def check_probe():
    h,E,A,z0,R=degeneracy()
    for s in [1,-1]:
        _,D,_,_=effective(h,E,A,s,z0+1e-6)
        assert norm(-1e-6*D-R)<1e-4
        h0=[1.25,-.67]
        a,V=eigh(hamiltonian(h0)[0])
        z=3.75
        for j,E0 in enumerate(a):
            B,D,H,idx=effective(h0,E0,V[:,j:j+1],s,z)
            errors=[]
            for T in [40.,80.,160.]:
                e=s*T/2+E0-z/2
                pred=e+B[0,0]/T+D[0,0]/T**2
                spec=eigvalsh(H+T/2*np.diag(spins(4)[:,-2]))
                errors.append(min(abs(spec-pred)))
            assert errors[-1]<10/160**3
            if errors[0]>1e-10:
                assert errors[-1]<.04*errors[0]
        print("probe second order and signed residue",s,"passed")

def graph_coeff(x,lo,hi,labels,order,boundary=0):
    n=len(x)
    H=hamiltonian(np.zeros(n))[0]+np.diag(spins(n)[:,-1])*boundary/4
    d=spins(n)@x
    mask=np.ones(len(d),dtype=bool)
    for i in range(n):
        if i<lo or i>=hi: mask &= spins(n)[:,i]==labels[i]
    P,Q=np.flatnonzero(mask),np.flatnonzero(~mask)
    den=(spins(n)[Q,None]-spins(n)[P])@x
    A,B,C,D=[H[np.ix_(r,s)] for r,s in [(P,P),(P,Q),(Q,P),(Q,Q)]]
    X=[np.zeros_like(C)]
    K=[np.diag(spins(n)[P,lo:hi]@x[lo:hi]),A]
    for m in range(1,order):
        rhs=C if m==1 else D@X[-1]-X[-1]@A-sum(X[j]@B@X[m-1-j] for j in range(1,m-1))
        X.append(-rhs/den)
        K.append(B@X[-1])
    def center(F): return F-np.trace(F)/len(F)*np.eye(len(F))
    return np.array([center(F) for F in K]),d,H,P

def graph_check():
    x=np.array([.72,.31,.62,.33,.39,.55,.68])+np.sqrt(np.arange(2,9))*.001
    signs=np.array([1,-1,1,-1,1,-1,-1])
    K,d,H,P=graph_coeff(x,0,2,signs,5)
    for m in [1,2,3]:
        sub,*_=graph_coeff(x[:2+m],0,2,signs[:2+m],m)
        assert np.allclose(sub[:m+1],K[:m+1],atol=1e-7,rtol=1e-8)
    pert=np.min(abs(d[P,None]-np.delete(d,P)))
    z=pert/100
    spec=eigvalsh(np.diag(d)+z*H)
    got=spec[np.argsort(np.min(abs(d[P,None]-spec),axis=0))[:len(P)]]
    q=np.tensordot(z**np.arange(len(K)),K,axes=1)
    err=norm(np.sort(got-got.mean())-np.sort(np.linalg.eigvals(q)))
    assert err<1e-10
    # Sending a far variable to infinity leaves only its boundary Ising shift.
    y=x[:5].copy()
    e=[]
    for t in [1e3,1e5]:
        y[-1]=t
        L,*_=graph_coeff(y,0,2,signs[:5],7)
        M,*_=graph_coeff(y[:-1],0,2,signs[:4],7,signs[4])
        e.append(norm(L-M))
    assert e[-1]<.05*e[0]+1e-8
    print("graph tail",f"{err:.3g}","boundary limit differences",[float(f"{a:.3g}") for a in e])

# Polynomial critical-value method for a nontrivial minimizer on a box.
def algebra_check():
    import sympy as sy
    y,z,d,b=sy.symbols("y z d b")
    P=(y-z)**2+z**4
    value=P+d*y**6
    eq=sy.diff(value,y)/(6*d)
    M=sy.zeros(5)
    for i in range(5):
        rem=sy.rem(y**i*value,eq,y)
        for j in range(5):
            M[i,j]=sy.expand(rem).coeff(y,j)
    expr=sy.cancel((b*sy.eye(5)-M).det())
    num=sy.fraction(expr)[0]
    while num.subs(d,0)==0:
        num=sy.expand(num/d)
    assert num.subs(d,0).subs(b,z**4).expand()==0
    assert num.subs(d,0).subs(b,0).expand()!=0
    print("critical polynomial at vanishing regularizer",sy.factor(num.subs(d,0)))
    # Interpolation and sublevel on a product cube.
    grid=np.linspace(.25,.75,401)
    V=np.vander(np.array([.25,.5,.75]),increasing=True)
    C=np.array([[.25,-1,1.],[-1,2,0],[1,0,0.]])
    Y=V@C@V.T
    assert np.max(abs(C))<=norm(np.linalg.inv(V),np.inf)**2*np.max(abs(Y))
    vals=(grid[:,None]+grid[None,:]-.5)**2
    for delta in [.01,.001,.0001]:
        assert np.mean(abs(vals)<=delta) < 3*delta**.25
    print("multivariate sublevel and interpolation passed")
if __name__ == "__main__":
    check_transport()
    check_probe()
    graph_check()
    algebra_check()
