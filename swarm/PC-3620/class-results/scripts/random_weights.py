"""Trace exponential supermartingale and empirical bound uniform over envelopes."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import expm
from sphere_average import unit,gram
rng=np.random.default_rng(526312)
def herm(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    x+=x.conj().T
    return x/norm(x,2)
def positive(x):
    d,Q=eigh(x)
    return (Q*np.maximum(d,0))@Q.T.conj()
def tr(A):
    return np.trace(A).real
def test_matrix():
    worst=np.zeros(6)
    for i in range(120):
        n=7
        A=(.025+.175*rng.random())*herm(n)
        B=2*herm(n)
        x=.5*rng.random()
        b,V=eigh(B+x*A)
        eb=np.exp(b)
        G=V.conj().T@A@V
        X=G@G
        fpp=(abs(G)**2*np.exp((b[:,None]+b)/2)*np.sinc((b[:,None]-b)/(2j*np.pi))).sum().real
        # divided differences of the exponential on two copies of the spectrum
        c=np.exp((b[:,None]+b)/2)*np.sinc((b[:,None]-b)/(2j*np.pi)).real
        gp=np.sum(c*X.conj()*G).real
        g=np.sum(np.diag(X).real*eb)
        g0=tr(A@A@expm(B))
        e=1.e-5
        fd=(expm(B+(x+e)*A)-expm(B+(x-e)*A))/(2*e)
        assert abs(fpp-tr(fd@A))<2.e-8
        assert abs(gp-tr(fd@A@A))<2.e-8
        assert fpp<=g*(1+1.e-12)
        assert abs(gp)<=norm(A,2)*g*(1+1.e-12)
        assert g<=np.exp(norm(A,2)*x)*g0
        rem=tr(expm(B+A)-(np.eye(n)+A)@expm(B))
        assert rem<=g0
        w=rng.random(4);w/=w.sum()
        R=[]
        for j in range(len(w)):
            v=herm(n)
            R.append(v@v*rng.random())
        M=sum(a*r for a,r in zip(w,R))
        Y=[.1*(r-2*M) for r in R]
        assert max(norm(y,2) for y in Y)<=.2
        assert norm(sum(a*y@y for a,y in zip(w,Y))-.01*sum(a*r@r for a,r in zip(w,R)))<1.e-12
        total=sum(a*tr(expm(B+y)) for a,y in zip(w,Y))
        assert total<=tr(expm(B))
        worst=np.maximum(worst,[fpp/g,abs(gp)/norm(A,2)/g,g/g0,rem/g0,total/tr(expm(B)),abs(gp-tr(fd@A@A))])
    print('max fpp/g %.6f gp ratio %.6f growth %.6f remainder %.6f trace ratio %.6f derivative error %.2g'%tuple(worst))
def sample():
    n=36
    x=rng.normal(size=(n,3))*[6,4,12]
    G=gram(x)
    u=rng.normal(size=(n,2))+1j*rng.normal(size=(n,2));G+=u@u.conj().T
    G/=norm(G,2)
    q=unit(300)*2
    F=np.exp(1j*x@q.T)
    M=G*((F.conj()@F.T)/len(q))
    eig=[]
    for m in [10,50,200]:
        # t=1/m in this model and the weights are G*m shifted
        selected=rng.integers(0,len(q),m)
        X=F[:,selected]
        H=G*(X.conj()@X.T)
        for L in [.01,.2,.8]:
            S=positive(H-2*m*M-L*np.eye(n))
            val=tr(S)
            assert val<=10*np.exp(-L/10)*tr(expm((H-2*m*M)/10))
            assert np.linalg.eigvalsh(2*m*M+L*np.eye(n)+S-H).min()>-1.e-12
            acc=[]
            for b in [rng.uniform(-1,1,n) for _ in range(20)]+[np.exp(1j*x@q[i]) for i in selected[:4]]:
                V=b[:,None]*G*b.conj()[None,:]*m
                empirical=tr(H@V)
                estimated=tr((2*m*M+L*np.eye(n))@V)+m*val
                assert empirical<=estimated+1.e-10
                t0=sum(np.sum(abs(G)**2*(b[:,None]*b.conj()[None,:])*X[:,i,None]*X[:,i].conj()[None,:]).real*m for i in range(m))
                assert abs(t0-empirical)<1.e-8
                acc.append(empirical/estimated)
            print('m %3d L %.2g excess %.5f ratio %.5f'%(m,L,val,max(acc)))
def union():
    for d in [.5,.25,.01,1.e-4,1.e-5]:
        Y=np.log(2/d)
        p=int(np.ceil(40*Y))
        num=int(np.ceil(1/d**2))+1
        J=int(np.ceil(160*Y/np.log(2)))
        assert num*(2000*np.exp(-100*Y)*d**(-2)+(J+2)*4.**(-p)+1000*d**38)<d**10
        print('union delta %.4g layers %d tests %d'%(d,J,num))
if __name__=='__main__':
    test_matrix();sample();union();print('PASS')
