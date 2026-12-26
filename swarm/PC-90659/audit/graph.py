"""Small direct matrix tests for the graph-state and exchange calculations.
The toy uses finite one- and three-dimensional momentum sets. In particular
the periodic example checks signs and spin factors without using a continuum
limit. No numerical result is part of the proof.
"""
from itertools import combinations, product
from math import sqrt, pi
from functools import reduce
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.hermite_e import hermegauss

rng=np.random.default_rng(9065907)
dot=lambda X,Y: np.sum(X*Y)
def close(a,b,tol=2e-10):
    a,b=np.asarray(a),np.asarray(b)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    diff=np.max(abs(a-b))
    assert diff<=tol*(1+np.max(abs(a))+np.max(abs(b))),(diff,a,b)
    return diff

def point(a): return tuple(int(x) for x in a)
def norm2(x):return sum(t*t for t in x)
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def real_matrix(A):
    close(A.imag,0)
    return A.real.copy()
def real_basis(modes):
    def col(x):
        return (np.array(modes)==x).all(axis=1).astype(complex)
    L=[]
    for p in modes:
        if p==neg(p):L.append(col(p))
        if p>neg(p): L.extend([(col(p)+col(neg(p)))/sqrt(2),(col(p)-col(neg(p)))/(1j*sqrt(2))])
    Q=np.array(L).T
    close(Q.conj().T@Q,np.eye(len(modes)))
    return Q
def sym_func(S,f):
    vals,U=np.linalg.eigh((S+S.T)/2)
    return (U*f(vals))@U.T

class Model:
    def __init__(self,dim=1,HF=1,cut=4,g=.081,active2=1,lam=.03):
        self.g,self.active2,self.lam=g,active2,lam
        grid=list(product(range(-int(sqrt(cut)),int(sqrt(cut))+1),repeat=dim))
        self.h=h=[p for p in grid if norm2(p)<=HF]
        self.p=p=[p for p in grid if HF<norm2(p)<=cut]
        self.n=n=len(h)
        self.m=m=len(p)
        self.dim=dim
        self.length=n*m
        self.Qh=Qh=real_basis(h)
        self.Qp=Qp=real_basis(p)
        self.R=R=np.kron(Qp,Qh.conj())
        Q=np.zeros((n+m,n+m),complex)
        Q[:n,:n]=Qh
        Q[n:,n:]=Qp
        self.modes=[]
        allm=h+p
        ks={minus(a,b) for a,b in product(allm,repeat=2)}
        for k in sorted(ks):
            if k<=neg(k):continue
            U=np.array([[minus(a,b)==k for b in allm] for a in allm]).astype(float)
            for u in [(U+U.T)/sqrt(2),(U-U.T)/(1j*sqrt(2))]:
                self.modes.append((k,real_matrix(Q.conj().T@u@Q)))
        self.data={}
        self.sigma={a:-sum(self.v(minus(a,i)) for i in h) for a in allm}
        self.T=np.zeros((m*n,m*n))
        self.D=np.zeros(m*n)
        self.trans={}
        self.ring=0.
        for a in p:
            for i in h:
                self.trans.setdefault(minus(a,i),[]).append(i)
        for k,L in self.trans.items():
            ids=[p.index(plus(i,k))*n+h.index(i) for i in L]
            l=len(L)
            I=np.eye(l)
            D=np.array([(norm2(plus(i,k))-norm2(i))/2+lam for i in L])
            self.D[ids]=D
            v=self.v(k) if norm2(k)>=active2 else 0.
            s=sym_func(np.diag(D**2)+4*v*np.outer(np.sqrt(D),np.sqrt(D)),np.sqrt)/np.sqrt(np.outer(D,D))
            T=np.linalg.solve(s+I,s-I)
            A=np.linalg.solve(I-T@T,T)
            N=T@A
            B=A-N
            b=B.sum(axis=1)
            A0=2*v/(D[:,None]+D[None,:])
            self.T[np.ix_(ids,ids)]=T
            close(A,A0*(1-b[:,None]-b[None,:]))
            close(T*D+D[:,None]*T,2*v*np.outer((I-T).sum(1),(I-T).sum(1)))
            assert np.all(A>=-1e-13) and np.all((b>=-1e-13)&(b<=0.5+1e-13))
            assert np.linalg.eigvalsh(A0-A).min()>-2e-12
            assert np.linalg.eigvalsh(N).min()>-2e-12
            self.data[k]=(D,A,N,b,A0)
            self.ring-=v*T.sum()
        self.D=np.diag(real_matrix(R.conj().T@np.diag(self.D)@R)).reshape(m,n)
        self.T=real_matrix(R.conj().T@self.T@R)
        I=np.eye(n*m)
        self.A=np.linalg.solve(I-self.T@self.T,self.T)
        self.N=self.T@self.A
        self.B=self.A-self.N
        self.Q=np.zeros((n*m,n*m))
        for k,U in self.modes:
            if norm2(k)<active2:continue
            C=U[n:,:n]
            self.Q+=self.v(k)*np.outer(C.ravel(),C.ravel())
        W=I-self.T
        close(self.D.ravel()[:,None]*self.T+self.T*self.D.ravel(),2*W@self.Q@W)
        close(-np.trace(self.Q@self.T),self.ring)
    def v(self,k):
        return self.g/norm2(k) if norm2(k)>0 else 0.
    def bC(self,C):
        return (self.B@C.ravel()).reshape(C.shape)
    def expansion(self,X,Y,k,U):
        n=self.n
        C,P,H=U[n:,:n],U[n:,n:],U[:n,:n]
        B=self.bC(C)
        K=np.linalg.solve(np.eye(n)+Y.T@X/2,Y.T)
        ell=lambda A: np.trace(K@A)
        F=X@C.T@X
        M=P@X-X@H
        x=dot(C,X)
        Tr=np.trace
        d0=-2*x*x+4*x*ell(C)-2*ell(C)**2+Tr(K@C@K@C)
        r=(dot(C,F)+2*(x-ell(C))*ell(F)-ell(F)**2/2+
           2*ell(X@H@H-C@C.T@X-P@X@H)-ell(X@C.T@F)+
           Tr(K@C@K@F)+.25*Tr(K@F@K@F)+ell(M)**2-.5*Tr(K@M@K@M))
        return d0,r
    def words(self):
        # Wick contractions of the three indicated quadratic terms in real space.
        n,m=self.n,self.m
        out=np.zeros(3)
        for kind,cov in enumerate([self.A,self.N]):
            root=sym_func(cov,lambda x: np.sqrt(x.clip(min=0)))
            X=root.reshape(m,n,m*n).transpose(2,0,1)
            for k,U in self.modes:
                C,P,H=U[n:,:n],U[n:,n:],U[:n,:n]
                v=self.v(k)
                if kind==0:
                    out[0]+=.5*v*np.sum(C*(X@C.T@X))
                    out[2]-=v*np.sum(C*(X@self.bC(C).T@X))
                else:
                    out[1]+=v*np.sum(X*(X@(H@H)-(C@C.T)@X-P@X@H))
        return out
    def sums(self):
        raw=np.zeros(3)
        bare,missing,both=0.,0.,0.
        for k,L in self.trans.items():
            D,A,N,b,A0=self.data[k]
            v=self.v(k)
            for ii,i in enumerate(L):
                a=plus(i,k)
                raw[1]+=(self.sigma[a]-self.sigma[i])*N[ii,ii]
                for jj,j0 in enumerate(L):
                    j=neg(j0)
                    q=minus(a,j)
                    raw[1]-=self.v(minus(i,j0))*N[ii,jj]
                    raw[0]+=.5*self.v(q)*A[ii,jj]
                    bp=self.data[neg(q)][3][self.trans[neg(q)].index(i)]
                    bq=self.data[q][3][self.trans[q].index(j)]
                    raw[2]-=self.v(q)*bp*A[ii,jj]
                    main=.5*self.v(q)*A0[ii,jj]
                    bare+=main
                    both+=main*(bp+bq)*(b[ii]+b[jj])
                    if norm2(q)<self.active2:
                        missing+=main*(b[ii]+b[jj])
        close(raw,self.words())
        close(raw[0]+raw[2],2*raw[0]-bare+both+missing)
        return raw,bare,missing,both
    def frequency_check(self):
        bare=self.sums()[1]
        raw=self.words()
        dyn=0.
        omitted=0.
        ring=0.
        for k,L in self.trans.items():
            D,A,N,b,A0=self.data[k]
            if norm2(k)<self.active2:continue
            v=self.v(k)
            eps=lambda w:1+4*v*(D/(w*w+D*D)).sum()
            W=lambda w:1-1/eps(w)
            L2=L+[neg(plus(i,k)) for i in L]
            D2=np.r_[D,-D]
            vv=np.array([[self.v(minus(i,j)) for j in L2] for i in L2])
            sig=np.sign(D2)
            for ii,i in enumerate(L):
                full=self.sigma[plus(i,k)]-self.sigma[i]
                kept=vv[ii]@sig
                omitted+=(full-kept)*N[ii,ii]
            def fixed(w):
                b=1/(1j*w-D2)
                return (v/(2*pi))*W(w)*np.sum((b[:,None]-b[None,:])**2*vv*np.outer(sig,sig)).real
            dyn+=quad(fixed,0,np.inf,epsabs=1e-13)[0]
            def ring_integrand(w):
                x=4*v*(D/(w*w+D*D)).sum()
                return (np.log1p(x)-x)/(2*pi)
            ring+=quad(ring_integrand,0,np.inf,epsabs=1e-13)[0]
            for i,j in {(0,0),(0,len(D)-1)}:
                x,y=D[i],D[j]
                aa=lambda w:(2*v/pi)*(w*w+x*y)/((w*w+x*x)*(w*w+y*y)*eps(w))
                nn=lambda w:(2*v/pi)*(x*y-w*w)*W(w)/((w*w+x*x)*(w*w+y*y))
                close(quad(aa,0,np.inf,epsabs=1e-13)[0],A[i,j])
                close(quad(nn,0,np.inf,epsabs=1e-13)[0],N[i,j])
        close(dyn+omitted,raw[1]+2*raw[0]-2*bare)
        close(ring,self.ring)
        return np.array([dyn,omitted,ring])
    def fock_test(self):
        # One-spin exterior powers. Two spins act on their tensor product.
        n,m=self.n,self.m
        I=np.eye(n)
        comb=np.array(list(combinations(range(n+m),n)))
        def wedge(X):
            return np.linalg.det(np.vstack([I,1j*X/sqrt(2)])[comb])
        def lift(U):
            ans=np.zeros((len(comb),len(comb)))
            idx={tuple(x):i for i,x in enumerate(comb)}
            for j,x in enumerate(comb):
                for b,u in enumerate(x):
                    for v in range(m+n):
                        y=list(x)
                        y.pop(b)
                        if v in y:continue
                        pos=np.searchsorted(y,v)
                        y.insert(pos,v)
                        ans[idx[tuple(y)],j]+=(-1)**(pos+b)*U[v,u]
            return ans
        pairs=[(k,U,lift(U),lift(U@U)) for k,U in self.modes]
        err=0.
        for _ in range(16):
            X=.16*rng.standard_normal((m,n))
            Y=.16*rng.standard_normal((m,n))
            f=wedge(X)
            h=wedge(Y).conj()
            den=h@f
            close(den,np.linalg.det(I+Y.T@X/2))
            for k,U,u,u2 in pairs:
                h2=np.trace(U[:n,:n]@U[:n,:n])
                a=2*(h@(u@u-u2)@f)/den+2*((h@u@f)/den)**2+2*h2
                err=max(err,close(a.real,sum(self.expansion(X,Y,k,U))))
        return err
    def boson_test(self):
        # Fixed bra. Exact integration of the ket polynomial with product
        # Gauss-Hermite. Four nodes per real coordinate cover this example.
        n,m=self.n,self.m
        vals,U=np.linalg.eigh(self.T)
        fit=vals>1.e-12
        rank=fit.sum()
        assert rank<=6
        p,w=hermegauss(4)
        ids=np.array(list(product(range(4),repeat=rank)))
        weights=np.prod(w[ids]/sqrt(2*pi),axis=1)
        X=((p[ids]*np.sqrt(vals[fit]))@U[:,fit].T).reshape(-1,m,n)
        err=0.
        for i in range(3):
            Y=.31*rng.standard_normal((m,n))
            det=np.linalg.det(np.eye(n)[None]+Y.T@X/2)
            K=np.linalg.inv(np.eye(n)[None]+Y.T@X/2)@Y.T
            ell=lambda F:np.sum(K.transpose(0,2,1)*F,axis=(1,2))
            poly=ell(self.D*X)
            for q,U0 in self.modes:
                if norm2(q)<self.active2:continue
                C=U0[n:,:n]
                x=np.sum(C*X,axis=(1,2))
                d0=-2*x*x+4*x*ell(C)-2*ell(C)**2+np.trace(K@C@K@C,axis1=1,axis2=2)
                poly+=.5*self.v(q)*d0
            err=max(err,close((det**2*weights)@poly, self.ring*((det**2*weights).sum())))
        return rank,len(X),err

def derivative_test():
    m,n=5,3
    X,Y,B=[.15*rng.standard_normal((m,n)) for _ in range(3)]
    def fun(X,Y):
        return X@np.linalg.solve(np.eye(n)+Y.T@X/2,Y.T)@X
    K=np.linalg.solve(np.eye(n)+Y.T@X/2,Y.T)
    U=np.linalg.inv(np.eye(n)+Y.T@X/2)
    W=np.linalg.inv(np.eye(m)+X@Y.T/2)
    d=B@K@X+X@K@B-X@U@B.T@W@X-X@K@B@K@X/2
    eps=1e-5
    diff=(fun(X+B*eps,Y-B*eps)-fun(X-B*eps,Y+B*eps))/(2*eps)
    print("directional derivative max discrepancy",close(diff,d))

if __name__=="__main__":
    np.set_printoptions(precision=13)
    derivative_test()
    for dim,HF,cut,active2 in [(1,1,4,1),(1,1,9,2),(3,1,2,1),(3,1,2,2)]:
        M=Model(dim=dim,HF=HF,cut=cut,active2=active2)
        print(f"d={dim}, #holes={M.n}, #particles modes={M.m}, minimum squared active radius={active2}")
        if dim==1:print("  exterior-algebra discrepancy",M.fock_test())
        if cut==4:print("  bosonic cancellation (rank,cubature size,error)",M.boson_test())
        raw,bare,missing,both=M.sums()
        print("  quadratic words",raw,"bare, omitted, product",bare,missing,both)
        print("  insertion, missing outer Fock contribution, direct ring",M.frequency_check())
    print("all finite graph-state identities passed")

