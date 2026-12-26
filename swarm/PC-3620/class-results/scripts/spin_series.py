"""Test formal elimination modulo products of two matrix remainders."""
import os
for s in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(901938)
def bracket(S,B):
    s,r=S
    a,b=B
    return np.array([s@a-a@s,s@b-b@s+r@a-a@r])
def rotate(H,j,S):
    A=H.copy()
    for m in range(8-j):
        B=H[m].copy()
        for i in range(1,(7-m)//j+1):
            B=bracket(S,B)/i
            A[m+i*j]+=B
    return A
def multiply(P,Q):
    return [sum(P[j]@Q[l-j]-Q[l-j]@P[j] for j in range(l+1)) for l in range(8)]
def test(k):
    n=6
    A=np.zeros((8,2,2*n,2*n))
    p=np.arange(n)*.16
    v=np.repeat(p*p+1.9*p,2)
    A[0,0]=np.diag(v)
    L=np.eye(n,k=1)
    A[1,0]=np.kron(.075*(L+L.T),np.eye(2))
    for i in range(2,8):
        W=rng.normal(size=A[i,1].shape)
        A[i,1]=(W+W.T)*.003*[1,1,k*k,k,1,1,1,1][i]
    F=A.copy()
    X=np.zeros_like(F)
    X[0,0]=np.diag(np.repeat(np.array([1.,.8,.4,.25,.01,0.]),2))
    walks=[]
    for j in range(1,8):
        for r in range(1,n):
            walks.append((r/4**(j-1),j,r))
    delta=v[:,None]-v
    d=np.repeat(np.abs(np.arange(n)[:,None]-np.arange(n)),2,axis=0)
    d=np.repeat(d,2,axis=1)
    back=[]
    for _,j,r in sorted(walks,reverse=True):
        S=np.divide(F[j],delta,where=(d==r),out=np.zeros_like(F[j]))
        F=rotate(F,j,S)
        back.append((j,-S))
    assert norm(F*(d!=0))<1.e-12
    for j,S in back[::-1]:
        X=rotate(X,j,S)
    Y0=np.array(multiply(A[:,0],X[:,0]))
    Y1=np.array(multiply(A[:,0],X[:,1]))+np.array(multiply(A[:,1],X[:,0]))
    Y2=np.array(multiply(A[:,1],X[:,1]))
    err=norm(Y0)+norm(Y1)
    assert err<1.e-11
    full=np.array(multiply(A.sum(axis=1),X.sum(axis=1)))
    assert norm(full-Y2)<1.e-11
    print('kappa %.3g degree 7 identity error %.5g omitted order4 / kappa^4 %.5g'%(k,err,norm(Y2[4])/k**4))
    for delta in [.03,.003,.0003]:
        val=lambda T:np.einsum('n,nab->ab',delta**np.arange(8),T)
        G=val(A.sum(axis=1))
        M=val(X.sum(axis=1))
        C=G@M-M@G
        U=val(Y2)
        ratio=norm(U)/(delta*(k+delta))**4
        print('  delta %.4g quadratic error ratio %.5g full norm %.5g'%(delta,ratio,norm(C)))
        assert ratio<.1
        assert norm(C-U)<1.e-13+delta**8
if __name__=='__main__':
    for k in [.15,.03,.005]:test(k)
    # Log arithmetic in the two splits for three pairs, setting M=1
    # only in the threshold, which makes the ratio being checked largest.
    for Y in np.geomspace(np.log(4),1.e7,140):
        d=np.log(2)-Y
        j=np.ceil(Y)
        D=np.log(10.)+d+90*np.log(Y)
        q=40*np.log(10.)+7*np.log(Y)+D
        assert 7*np.log(j)+D<=q-24*np.log(10.)
        assert 10*np.log(10.)+5*np.log(j)+d-q<=-25*np.log(10.)
        assert -25*j*np.log(10.)<=-10*Y
        D=3*np.log(10.)+.5*d
        q=40*np.log(10.)+D
        assert 7*np.log(8.)+D<=q-24*np.log(10.)
        assert 10*np.log(10.)+5*np.log(8.)+d-q<=-20*np.log(10.)+.5*d
    print('three-pair exponent checks passed')
    print('PASS')
