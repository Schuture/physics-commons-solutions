#!/usr/bin/env python3
"""Finite checks for spin-modulus comparisons and imaginary-field radial slopes."""
from verify_hierarchy import *
from scipy.linalg import expm, polar
from scipy.integrate import quad
from math import log,exp,pi
from numpy.linalg import norm
import numpy as np

seed=443937
rng=np.random.default_rng(seed)

def mean(U,A,N):
    z,V=eigen(U)
    b=V.conj().T@A@V
    r=z.conj()[:,None]*z[None,:]
    ix=~np.eye(len(z),dtype=bool)
    if N:
        b[ix]*=(1-r[ix]**N)/(N*(1-r[ix]))
    else:
        b[ix]=0
    return V@b@V.conj().T
def modulus(B):
    z,u=np.linalg.eigh(B)
    return (u*abs(z))@u.conj().T

def measure():
    maxima=np.zeros(6)
    for L in (1,2,3,4):
        j=L//2
        t=[Id]*L;t[j]=Z
        A=tensor(t)
        spins=configs(L)
        for tries in range(20):
            h=rng.uniform(-1.,1.,L)
            J=rng.uniform(.01,.91,L-1)
            g=rng.uniform(.002,.08)
            theta=h[j]+(spins[:,j-1]*J[j-1] if j>0 else np.zeros(len(spins)))+(spins[:,j+1]*J[j] if j<L-1 else 0)
            omega=np.arccos(np.cos(g)*np.cos(theta))
            w=(np.sin(g)/np.sin(omega))**2
            U=unitary(h,J,np.full(L,g))
            q=np.zeros(L);q[j]=g
            U0=unitary(h,J,q)
            for N in (1,2,11,500,None):
                m=mean(U,A,N); m0=mean(U0,A,N)
                s2=(np.sin(N*omega)/(N*np.sin(omega)))**2 if N else 0
                ideal=np.diag(np.sqrt(np.maximum(0,1-w*(1-s2))))
                typ=modulus(m)
                e=norm(ideal-modulus(m0),2)
                err=norm(typ-modulus(m0),'nuc')/len(U)
                rhs=norm(m-m0)/np.sqrt(len(U))
                rhs2=2-np.trace(m@m+m0@m0).real/len(U)
                assert e<1e-7 and err<rhs+1e-10 and err<rhs2+1e-10
                rel=err/(rhs+1.e-8)
                rel2=err/(rhs2+1.e-8)
                d=rng.uniform(-.1,.1)*g
                h[j]+=d
                m1=mean(unitary(h,J,q),A,N)
                h[j]-=d
                alpha=norm(m1-m0,2)*np.sin(g)/(abs(d)+1.e-10)
                assert alpha<20
                er2=0.
                if N and N<=11:
                    ls=[1-np.vdot(A,mean(U,A,k)).real/len(U) for k in range(1,N+1)]
                    er2=abs(1-tr2(m)-np.dot(np.arange(1,N+1),ls)*2/N**2)
                # Quadratic variation when using eigenvectors of a short box.
                V=eigen(U0)[1]; W=eigen(U)[1]
                z=np.abs(np.diag(V.conj().T@A@V))
                u=np.abs(np.diag(W.conj().T@A@W))
                sq=abs(np.sqrt(np.maximum(0,1-z))-np.sqrt(np.maximum(0,1-u)))
                rat=max(sq/(np.sqrt(2)*norm(V-W,axis=0)+1.e-7))
                assert rat<=1
                maxima=np.maximum(maxima,[e,rel,rel2,alpha,er2,rat])
    print("modulus identity, HS and loss ratios, angle Lipschitz ratio, triangular sum error, root ratio")
    print(*(f"{x:.5g}" for x in maxima))
    for g in (.003,.08,.19):
        c=np.cos(g);sg=np.sin(g)
        fun=lambda t:c*np.sin(t)/np.sqrt(sg**2+c**2*np.sin(t)**2)
        w=lambda t:1-fun(t)**2
        expect=quad(fun,0,pi/2,epsabs=1.e-12)[0]*2/pi
        error=abs(expect-1+2*g/pi)
        assert error<1.e-10
        q=g**.2
        cut=np.arcsin(sg/c*np.sqrt(1/q-1))
        res=2/pi*cut
        outer=quad(w,cut,pi/2,epsabs=1.e-12)[0]*2/pi
        assert res<4*g**.9 and outer<4*g**1.1
        print("g=%.4g outer / g^1.1 %.6f, resonant / g^.9 %.6f, integral error %.3g"%(g,outer/g**1.1,res/g**.9,error))
    assert min(.9+.498,.9+.496,1.1)>1.02

def slopes():
    maxima=np.zeros(6)
    for d in (4,6,8):
        for j in range(20):
            H=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
            A=H+H.conj().T
            A/=norm(A,2)
            T=np.diag(np.repeat(np.linspace(-.92,.92,d//2),2))
            zz=np.diag(np.array([-1.,1.]*(d//2)))
            U=expm(-.00002j*A)@np.diag(np.exp(1j*rng.uniform(-pi,pi,d)))
            U0=U.copy()
            mask=T.diagonal()[:,None]!=T.diagonal()
            U0[mask]=0
            d0=min(np.diff(T.diagonal()[::2]))
            beta=norm(U@T-T@U,2)
            cost=d*d*beta/d0
            V=polar(U0)[0]
            move=norm(U-V,2)
            assert move<=2*cost
            N=17
            avg=np.zeros_like(U); X=np.zeros_like(U)
            b=zz
            for n in range(N):
                avg+=b/N
                X+=(1-(n+1)/N)*b
                b=U.conj().T@b@U
            err=norm(zz+U.conj().T@X@U-X-avg)
            assert err<1.e-9
            s=0.0001
            det=U@expm(s*zz)
            via=expm(s*X)@det@expm(-s*X)
            dist=norm(via-U@expm(s*avg),2)
            cst=(s*(2*N+1))**2*np.exp(s*(2*N+1))
            assert dist<=cst
            near=norm(via-V@expm(s*T),2)
            assert near<=dist+np.exp(s)*(move+s*norm(avg-T,2))+1.e-10
            val=np.linalg.eigvals(det)
            dif=max(abs(np.sort(np.log(abs(val)))-s*np.sort(np.diag(T))))
            assert dif<=4*d*near
            # Normal matching with many more eigenvalues than radial levels, including very close radial levels.
            x=np.arange(d)%2
            y=np.diag((2*x-1)*rng.uniform(.000000001,.003))
            big=tensor([y,Id,Id])
            phases=np.diag(np.exp(2j*pi*rng.random(4*d)))
            reference=phases@expm(big)
            extra=5.e-6*np.kron(A,np.eye(4))
            rr=np.sort(np.log(abs(np.linalg.eigvals(reference+extra))))
            new=max(abs(rr-np.sort(big.diagonal())))/(2*norm(extra,2))
            assert new<=8
            maxima=np.maximum(maxima,[err,move/(2*cost),dist/cst,dif/(4*d*near),new,abs(log(abs(np.linalg.det(det))))])
    print("homological error, polar, second order and radial ratios, near levels, log determinant")
    print(*(f"{x:.6g}" for x in maxima))
    y=np.linspace(.05,10,1000)
    s=.1; s1=.7
    f=lambda r,v: np.maximum(1-r/v,0)
    assert np.all(f(y,s1)-f(y,s)>=((s<=y)&(y<=.37))*(1-.37/s1)-1.e-12)
    for x in (5000.,10000.,50000.):
        r=int(x/500)
        assert (2*r+1)*log(2)<x/200
        assert 20000*r>10*x and (20+8*20000)*r>20*x
        assert 2/200+2/24-1/6<-1/20
        assert 1/24-1/200>1/32
        assert 1/2-2/6>1/24
        assert 2/200+18-20<-1
        assert x/500>=r and r>=x/600
    print("two time scales, clustering cost, dimension and tent bounds ok")
if __name__=="__main__":
    print("seed",seed)
    measure()
    slopes()
