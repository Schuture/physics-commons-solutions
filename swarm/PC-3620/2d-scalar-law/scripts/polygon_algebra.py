"""Numerical tests of the angular reduction, inverse comparison and tail estimates.
No numerical result is used in the proof."""
import numpy as np
from numpy import pi
import math
from scipy.linalg import eigvalsh
A=.3
k=.259
rng=np.random.default_rng(865)
def G_matrix(N):
    h=pi/N
    j=np.arange(2*N)
    v=A*(-1.)**j*np.sign(np.cos(j*h))
    c=np.fft.ifft(v)
    row=np.zeros_like(j,dtype=float)
    l=j[1::2]-N+1
    # l odd in [2-N,N]. Pull out the antipodal shift.
    assert len(l)==N and np.all(l%2)
    row[(l+N)%(2*N)]= A*np.sin(l*pi/2)/(N*np.sin(l*h/2))
    assert abs(c-row).max()<1e-12
    G=row[(j[None,:]-j[:,None])%(2*N)]
    assert np.linalg.norm(G@G-np.eye(len(j))*A*A,ord=np.inf)<1e-11
    return G,v
def transfer(N,b,z):
    G,v=G_matrix(N)
    m=np.eye(2)
    for d in v[:N]:
        m=np.array([[(-z-d)/b,-1],[1.,0]])@m
    r=np.arcsinh(np.sqrt(A*A-z*z+0j)/(2*b))
    sc=(N if z==A else np.sinh(N*r)/np.sinh(r))
    target=(-z*sc-A*np.cosh(N*r)/np.cosh(r))/b
    assert abs(np.trace(m)-target)<1.e-8*max(1,abs(target))
    return np.trace(m)/2
def majorizer(y,u,t):
    r=t/(1+t)
    den=y*y-y*u+A*A/t+r*u*u/4
    q=(y-u*(1-r/2))/den
    val=2*q-y*q*q+((1-y*q)**2+A*A*q*q+t*(1-(y-u/2)*q)**2+(A*A/t)*q*q)/u
    assert np.max(abs(val-(y+(1+1/t)*A*A/u-u*(1-r/4))/den))<1.e-9
    return np.maximum(0,val)
def algebra():
    nmat=0
    for N in [5,9,17,53,101]:
        h=pi/N
        G,v=G_matrix(N)
        for b in [.17,.52,4.,9.]:
            for z in [.12,.25,.30,.32,.65]:
                transfer(N,b,z)
        for x in [0.,.002,.08,.18,.25,.39,.44,.48,.5]:
            for theta in [0,.1,h/2,.71]:
                D=k+x*x+2*np.sqrt(1+k*h*h)*(x/h)*np.cos(np.arange(2*N)*h-theta)
                M=np.diag(D)+G
                a=eigvalsh(M)
                inv=np.linalg.inv(M)
                for s,t in [(1,.36),(-1,.92)]:
                    u=min(.27,.999*(s*a)[s*a>0].min())
                    v=majorizer(s*D,u,t)
                    assert min(eigvalsh(np.diag(v)-s*inv))>-1.e-8
                    nmat+=1
    # Test the sign-dependent inertia criterion on finite Hermitian matrices.
    for _ in range(50):
        n=12
        H=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        M=H+H.conj().T
        inv=np.linalg.inv(M)
        e=np.linalg.eigvalsh(M)
        B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        B+=B.conj().T
        m=[np.maximum(0,s*inv.real.diagonal()+abs(inv-np.diag(inv.diagonal())).sum(axis=1)) for s in [1,-1]]
        rt=np.sqrt(m)
        ks=[(r[:,None]*abs(B))*r for r in rt]
        B*=.97/max(np.linalg.eigvalsh(u)[-1] for u in ks)
        for u in [M+B,M-B]:
            assert np.array_equal(e<0,np.linalg.eigvalsh(u)<0)
    print(nmat,'one-sided inverse tests. Transfer and finite inertia checks passed.')
def count_tests():
    # p is the smaller absolute angular distance. Both branches, actual weight.
    # The sums for the infinite tail are sampled only up to p,q <= 4096.
    total=0
    for x in [0.,.08,.37,.499999,.500003]:
        for s in [1,-1]:
            v=[];w=[]
            for i in range(-1500,1501):
                if i==0:continue
                j=np.arange(abs(i)+1,4097,2)*s*np.sign(i)
                v.append(s*(.518+2*(x-i)*(x-j)))
                w.append(.191/abs(i-j))
            v=np.concatenate(v);w=np.concatenate(w)
            for D in [65536,131072,1048576,4194304]:
                pick=v>D
                assert (w[pick]/v[pick]).sum()*np.sqrt(D)< (2 if s>0 else .25)
                R=np.sqrt((D-7)/2)
                for k0 in [0,1,2,4,6,10,13,16,18,21]:
                    T=min(D,6*2**k0)+8
                    B=1+.25*np.log1p(2*T)
                    if s>0:
                        if T<=R/2:
                            b=.56+B+(.17+(1+np.log(R))/14)*T/R
                        else:
                            b=1+(2+T/(4*R))*B+(.18+(1+np.log(2*R))/16)*T/R
                    else:b=1.03+.36*T/R
                    m=w[(v>=D-6)&(v<=D+T-8)].sum()
                    assert m<=b*.382
                    total+=1
            del v,w
    print(total,'hyperbola interval mass tests and finite parts of the tail sums passed.')
if __name__=='__main__':
    algebra()
    count_tests()
