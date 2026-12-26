"""Weighting an angularly adjacent pair by the momentum normal to a separating plane.
We solve for simultaneous levels and check both mixed secants and weighted Bessel bounds.
The scales here are enlarged to be numerically resolvable.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.linalg import block_diag,norm
from scipy.optimize import brentq
from sector_curved import frame, rotation
rng=np.random.default_rng(127495)
def herm(n):
    x=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    x=x+x.conj().T
    return x/norm(x,2)
U=np.array([1.,0.,0.])
V=np.array([0.,1.,0.])
N=np.array([0.,0.,1.])
M=250.
a=np.array([.6,-.48,.64])
nodes,weights=np.polynomial.legendre.leggauss(4)

def run(delta,psi,m,offset=None):
    o=np.zeros(3) if offset is None else np.array(offset)
    assert o[0]==0.
    c,h=np.cos(psi),np.sin(psi)
    e=c*U+h*V
    y=rng.normal(size=3)*delta
    def s(x,z):
        return np.sqrt(1-z*z)*e+z*N-(1+x)*U-o

    def setup(sgn):
        d=np.array([1.e-11,M*delta*.3,M*delta*2,.003,.026])
        b=rng.uniform(-1.,1.,len(d))*np.sqrt(d)
        P=np.c_[np.sqrt(1-d*d-b*b),b,sgn*d]
        P*=1+rng.uniform(-.1,.1,(len(d),1))*delta
        d=P[:,2].copy()
        B0=P[:,1].copy()
        P+=o
        strip=np.diag(np.repeat((abs(d)<=M*delta)*1.,m))
        G=herm(len(P))
        frames=[frame(p) for p in P]
        if m==2:G=np.kron(G,np.eye(3))
        split=.03*herm(len(P)*m)
        def pot(S):
            if m==1:return G
            f=block_diag(*[rotation(p,S)@g for p,g in zip(P,frames)])
            return f.T@G@f
        def op(P):
            return np.diag(np.repeat(P,m))
        Z=op(d)
        B=op(B0)
        assert np.allclose(np.diag(B),np.repeat(B0,m))
        A=op(P[:,0])
        eye=np.eye(len(P)*m)
        def F(w):
            x,z=w
            S=s(x,z)
            # expanded form to avoid cancellation on small levels
            g=P[:,0]-1-x
            t=np.sqrt(1-z*z)
            kinetic=op((2*t*c+g)*g+2*t*h*B0+B0**2+2*z*d+d*d+2*(P+S)@y)
            return kinetic-delta*(pot(S)+split)+sgn*M*delta*(a@S)*strip
        def sec(w,W):
            x,z=w
            X,Z1=W
            t,T=np.sqrt(1-z*z),np.sqrt(1-Z1*Z1)
            k=-(z+Z1)/(t+T)
            X0=A-((x+X)*.5+1)*eye
            K=2*(X0+(c*(t+T)*.5+y[0])*eye)+sgn*M*delta*(a@U)*strip
            L=2*(Z+k*(c*X0+h*B+(e@y)*eye)+y[2]*eye)+sgn*M*delta*((N+k*e)@a)*strip
            if m==2:
                def secpart(D):
                    R=0.
                    for q,f in zip(nodes,weights):
                        S=.5*((1+q)*s(*w)+(1-q)*s(*W))
                        j=1.e-5j*D
                        R+=.5*f*(pot(S+j)-pot(S-j))/(2.e-5j)
                    return R
                K=K-delta*secpart(U)
                L=L-delta*secpart(N+k*e)
            return K,L
        def point(w,i):
            vals,vects=np.linalg.eigh(F(w))
            v=vects[:,i]
            x,z=w
            t=np.sqrt(1-z*z)
            S=s(x,z)
            # test the two substitutions in the radial part
            E=delta*(pot(S)+split)-sgn*M*delta*(a@S)*strip-op(2*(P+S)@y)+vals[i]*eye
            D=A-(1+x)*eye
            Q=2*z*Z+Z@Z+B@B
            J=np.diag(1/np.diag(2*t*c*eye+D))
            T=J@(-2*t*h*B-Q+E)
            H=J@(-c*Q+h*B@T+c*E)
            assert norm((D-T)@v)<1.e-12 and norm((c*D+h*B-H)@v)<1.e-12
            assert norm(H@v)<10*norm(Z@v)+100*delta
            K,L=sec(w,w)
            return vals[i],np.array([(-v.conj()@K@v).real,(v.conj()@L@v).real]),v
        return F,sec,point,2*A,sgn*2*Z+M*delta*(a@N)*strip
    F,L,P,A,C=setup(1)
    G,R,Q,B,D=setup(-1)
    wdiag=np.diag(np.kron(C,B)+np.kron(A,D))
    assert min(wdiag)>M*delta
    sol=[]
    vz=[]
    je=[]
    maxerr=0.
    for i in range(len(A)):
        for j in range(len(B)):
            w=np.zeros(2)
            for _ in range(9):
                f,u,g=P(w,i)
                q,v,r=Q(w,j)
                mat=np.array([u,v])
                if max(abs(f),abs(q))<2.e-17:break
                w-=np.linalg.solve(mat,[f,q])
            if max(abs(f),abs(q))>2.e-17:
                def eliminate(z):
                    w[:]=(0.,z)
                    for _ in range(12):
                        f=np.linalg.eigvalsh(F(w))[i]
                        q=np.linalg.eigvalsh(G(w))[j]
                        if abs(f+q)<2.e-18:break
                        w[0]+=(f+q)*.25
                    return f-q
                eliminate(brentq(eliminate,-.03,.03,xtol=2.e-17))
                f,u,g=P(w,i)
                q,v,r=Q(w,j)
                mat=np.array([u,v])
            maxerr=max(maxerr,abs(f),abs(q))
            sol.append(w)
            vz.append(np.kron(g,r.conj()))
            je.append(np.linalg.det(mat))
    Z=np.array(vz).T/np.sqrt(je)
    gram=Z.conj().T@(wdiag[:,None]*Z)
    err=norm(gram-np.eye(len(je)),2)
    assert err<.1 and np.max(abs(np.array(sol)))<.02
    assert maxerr<1.e-11
    mx=0.
    sres=0.
    for i in range(1,len(sol)):
        j=rng.integers(i)
        w,W=sol[i],sol[j]
        K1,L1=L(w,W)
        K2,L2=R(w,W)
        dx,dz=w-W
        sres=max(sres,norm(F(w)-F(W)+dx*K1-dz*L1),norm(G(w)-G(W)+dx*K2-dz*L2))
        DEL=np.kron(L1,K2.conj())-np.kron(K1,L2.conj())
        mx=max(mx,abs(Z[:,i].conj()@DEL@Z[:,j]))
    ratios=[]
    for _ in range(100):
        f=rng.standard_normal(len(wdiag))+1j*rng.standard_normal(len(wdiag))
        ratios.append(norm(Z.conj().T@f)**2/(norm(f/np.sqrt(wdiag))**2))
    print('delta %.2g angle %.2g m %d pairs %d Wmax/Wmin %.4g max|z| %.3g root-error %.3g'%(
        delta,psi,m,len(sol),max(wdiag)/min(wdiag),max(abs(np.array(sol)[:,1])),maxerr))
    print('  weighted Gram error %.6g max Bessel ratio %.7g mixed determinant %.2g secant residual %.2g'%(
        err,max(ratios),mx,sres))
    assert max(ratios)<2. and mx<1.e-5 and sres<1.e-12
if __name__=='__main__':
    for m in (1,2):
        for d,p in ((1.e-6,5.e-5),(1.e-8,1.e-6)):
            run(d,p,m)
    print('PASS')
