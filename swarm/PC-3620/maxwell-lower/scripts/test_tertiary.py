"""Check the two-step off-diagonal gauge at and near secondary and tertiary
resonance. We work with a constant core, so derivatives of its envelope vanish.
Each triple is in units kappa, k=sqrt(T'), normalized amplitude a.
"""
import numpy as np

def norm(A):
    return np.linalg.norm(A,2)
def diag(A):
    return np.diag(np.diag(A))
def off(A):
    return A-diag(A)
def inv(M,kappa,k,j):
    u=np.zeros((2,2),dtype=complex)
    u[0,1]=M[0,1]/(2j*(j*kappa-k))
    u[1,0]=M[1,0]/(2j*(j*kappa+k))
    return u

def experiment(kappa,k,a):
    # In coordinates (kv-iv',kv+iv')/sqrt(2), strong test with amplitude a
    A=np.diag([1j*k,-1j*k])
    C=1j*a/(2*k)*np.array([[1.,1.],[-1.,-1.]])
    F={1:C/2,-1:C/2}
    U={j:inv(off(M),kappa,k,j) for j,M in F.items()}
    rb={j:np.zeros_like(A) for j in (-2,0,2)}
    for i in F:
        for j in U:
            rb[i+j]+=off(F[i]@U[j])-U[j]@diag(F[i])
    V={j:inv(M,kappa,k,j) for j,M in rb.items()}
    def apply(P,x):
        return sum(np.exp(1j*j*x)*M for j,M in P.items())
    def residual(P,x):
        f=apply(F,x);u=apply(P,x)
        derivative=sum(2j*kappa*j*np.exp(1j*j*x)*M for j,M in P.items())
        return (A+f)@(np.eye(2)+u)-derivative-(np.eye(2)+u)@(A+diag(f+f@u))
    W={**U,**V}
    s=np.arange(32)*np.pi/16
    r=[residual(U,x) for x in s]
    third=norm(sum(np.exp(-3j*x)*M for M,x in zip(r,s))/len(r))
    last=max(norm(residual(W,x)) for x in s)
    check=max(norm(residual(U,x)-apply(rb,x)+apply(U,x)@diag(apply(F,x)@apply(U,x))) for x in s)
    assert check<1e-13
    assert last < 1e3*a**2.5
    return max(map(norm,r)),third,last
for k,K in [(0.81,0.27),(0.81,0.270001),(0.81,0.386),(0.81,0.5),(0.57,0.54)]:
    print("k =",k," kappa =",K, " k-3*kappa =",k-3*K)
    for a in [3e-4,1.5e-4,7.5e-5]:
        assert abs(k-2*K)>=np.sqrt(a)
        r,third,last=experiment(K,k,a)
        print("  a {:.3g}  r1/a^2 {:.5g}  harmonic3/a^3 {:.5g}  r2/a^2.5 {:.5g}".format(a,r/a**2,third/a**3,last/a**2.5))
        if K==.27:
            assert third>1e-3*a**3

