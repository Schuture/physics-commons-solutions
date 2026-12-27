"""Numerical checks for the velocity determinant and the pressure test."""
from math import sqrt,log2,pi
import numpy as np
from scipy import linalg as la
from numpy.polynomial.legendre import leggauss
from strip_assembly import stats,test,equal
rng=np.random.default_rng(1573196)
def norm(A):
    return la.norm(A,2) if A.size else 0.
def sq(A):
    return np.vdot(A,A).real
def v(n):
    M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (M+M.conj().T)/norm(M+M.conj().T)
def test_determinant(n):
    Z=rng.uniform(-.5,.5,n)
    vel=np.sort(rng.uniform(-.4,.4,n))[::-1]
    kappa=.0002
    B=np.array([kappa*v(n) for _ in range(3)])
    amps=np.sum(abs(B),axis=0)
    def A(x):
        return np.diag(Z+2*x*vel)+B[0]+x*B[1]+x*x*B[2]
    xx,ww=leggauss(101)
    for time in [.4,3.,30.]:
        U=np.array([la.expm(-1j*time*A(z/2)) for z in xx])
        w=ww/2
        left=np.einsum('i,ijk->jk',w,abs(U)**2)
        upper=0.
        for velp,velm in zip(vel,vel[1:]):
            mu=.5*(velp+velm)
            p=vel>mu
            q=~p
            k=sum(p)
            cross=left[:k,k:].sum()+left[k:,:k].sum()
            Om=(amps[p,:][:,q]**2/(vel[p,None]-vel[q])).sum()
            upper+=(velp-velm)*time*Om
            test('integrated cut',cross,40*time*Om)
            for z in [.5j,.2+.2j,-.4+.4j,.86+.48j]:
                H=A(z)
                E=(H-H.conj().T)/(2j)
                test('cut diagonal loss',-min(la.eigvalsh(E[:k,:k]-np.diag((vel[:k]+mu)*z.imag))),0.)
                test('cut diagonal loss',max(la.eigvalsh(E[k:,k:]-np.diag((vel[k:]+mu)*z.imag))),0.)
                test('cross derivative',np.max(abs(E[:k,k:])-3*z.imag*amps[:k,k:]),0.)
                F=la.expm(-1j*time*H)[:k,:k]
                l=np.linalg.slogdet(F)[1]-time*np.trace(E[:k,:k]).real
                test('volume bound',l,12*time*Om)
                if z==.5j:
                    test('interior minor',-l,12*time*Om)
                    X=la.expm(-1j*time*H)[k:,:k]@la.inv(F)
                    test('graph contraction',norm(X),1.)
        test('integrated cut sum',upper,time*sq(amps))
        D=vel[:,None]-vel
        test('weighted transport',(abs(D)*left).sum(),40*time*sq(amps))
        test('velocity commutator',(D**2*left).sum(),100*kappa**2*n*time)
        test('quadratic coefficient mass',sq(amps),9*n*kappa**2)
    # Keep a sparse subset of nearly tied velocities.
    sep=.025
    for _ in range(16):
        mu=rng.uniform(-.4,.4)
        near=abs(vel-mu)<sep
        Q=np.diag((~near).astype(float))
        for x in np.linspace(-.5,.5,4):
            a=A(x)
            b=Q@a@Q+np.diag((Z+2*x*vel)*near)
            S=40.
            U=la.expm(-1j*S*a)
            W=la.expm(-1j*S*b)
            test('trace deletion',sum(la.svdvals(U-W)),6*kappa*S*sum(near))
            cross=np.not_equal.outer(vel>mu,vel>mu)
            test('cut squared loss',abs(sq(U[cross])-sq(W[cross])),24*kappa*S*sum(near))
    print('Quadratic evolution, harmonic and cut summation checks passed, n',n)

def finite(n):
    # Physical positive masses with couplings to high momenta.
    for rep in range(45):
        eps=rng.uniform(.00015,.018)
        m=n//3
        H=v(n)
        rho=np.eye(n)+eps*H
        a,w=la.eigh(rho[:-m,:-m])
        Z=(w*a**-.5)@w.conj().T
        dirs=rng.uniform(0,2*pi,n)
        p=np.vstack([np.sin(dirs),np.cos(dirs)])*np.r_[rng.uniform(.1,3.99,n-m),rng.uniform(4.02,9,m)]
        def mat(x,te):
            D=p.copy()
            D[0]+=x
            sq=np.sum(D*D,axis=0)
            if te:
                M=la.inv(rho)*(D.T@D)
                return M,M[:-m,:-m],np.diag(sq)
            return np.diag(sq),Z@np.diag(sq[:-m])@Z,np.diag(sq)
        for te in [0,1]:
            A,A0,D=mat(0,te)
            q=1.4
            A1=mat(1,te)[1]
            Am=mat(-1,te)[1]
            d=p[0,:-m]
            B0=A0-D[:-m,:-m]
            B1=(A1-Am)/2-2*np.diag(d)
            B2=(A1+Am)/2-A0-np.eye(n-m)
            for B in [B0,B1,B2]:
                test('finite pencil coefficients',norm(B),100*eps)
            for x in (-.5,.333):
                A,Af,D=mat(x,te)
                free=D[:-m,:-m]
                test('pencil formula',norm(Af-free-B0-x*B1-x*x*B2),2.e-13)
                T=A-q*(np.eye(n) if te else rho)
                lhs=min(abs(la.eigvalsh(Af-q*np.eye(n-m))))
                rhs=min(abs(la.eigvalsh(A,np.eye(n) if te else rho)-q))
                test('full residual comparison',.7*rhs,lhs+200*eps**2)
                F=T[:n-m,-m:]@la.solve(T[-m:,-m:],T[-m:,:n-m])
                test('Schur feedback',norm(F),200*eps**2)
                P=la.eigh(Af)
                l,U=P
                gap=np.min(abs(l-q))
                ap=2*(np.diag(d)+x*np.eye(n-m))+B1+2*x*B2
                aa=2*np.eye(n-m)+2*B2
                p1=U[:,l<q]@U[:,l<q].conj().T
                diff=abs(np.diag(p1).real-(np.diag(free)<q))
                test('eigenspace replacement',max(diff*np.minimum(abs(np.diag(free)-q)**2,1e3)),norm(Af-free)**2)
                if gap<=.004:continue
                y=(l<q)
                f=lambda x:np.minimum(la.eigvalsh(mat(x,te)[1])-q,0).sum()
                z=1.e-4
                der=(f(x+z)-f(x-z))/(2*z)
                d2=(f(x+z)+f(x-z)-2*f(x))/z**2
                test('pressure derivative',abs(der-np.trace(ap@p1)),.0001)
                l0=l[:,None]-l[None,:]
                K=y[:,None]!=y[None,:]
                S=np.sum(abs((U.conj().T@ap@U)[K])**2/abs(l0[K]))
                test('second variation',abs(d2-np.trace(aa@p1)+S),.002)
                Q=U.conj().T@(d[:,None]*U)
                F=np.sum(abs(Q[K])**2/abs(l0[K]))
                test('velocity reduction',2*sum(y)-2*norm(B2)*len(l)-8*F-sq(ap-2*(np.diag(d)+x*np.eye(n-m)))/gap,d2,.002)
                t=min(gap,.01)
                K=abs(l0)>=2*t
                test('separated phases',1.,np.min(2*(1-np.sinc(l0[K]/(pi*t)))))
    print('Compression and both physical pressure tests passed, n',n)
def scales():
    for b in [2.e6,5.e6,1.e10]:
        ell=b+1
        for l in np.linspace(log2(ell),log2(ell)+3000,50):
            assert 2*l<.01*b
        # Code in log base 2, normalized to eps^2.
        m=log2(ell)
        j=int(np.ceil(2200+4*m))
        test('geometric tail',2**(2200+4*m-j),1.)
        test('dyadic levels',j,2240*m)
    for eps in [1.e-5,.001,.01]:
        p=np.linspace(-2.,22.,240001)
        w=np.minimum(1.,eps**2/np.maximum(p*p,1e-30))
        test('integral near boundary',w.sum()*(p[1]-p[0]),4*eps+.00011)
    print('Logarithmic ranges and radial integration passed.')
def main():
    for n in (7,12,20):
        test_determinant(n)
    for n in (9,21):
        finite(n)
    scales()
    for name,(n,v) in sorted(stats.items()):
        print('%-34s %5d tests, maximum ratio %.7g'%(name,n,v))
    print('PASS')
if __name__=='__main__':main()
