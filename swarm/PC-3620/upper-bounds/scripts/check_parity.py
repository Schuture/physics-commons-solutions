#!/usr/bin/env python3
"""Small algebraic and topological tests of the determinant in parity.md."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
r=np.random.default_rng(4298233)
stat={}
def check(k,x,y):
    value=np.atleast_1d(x)/y
    v=value.max()
    assert np.isfinite(v) and v<1+1.e-7,(k,v)
    n,m=stat.get(k,(0,0.))
    stat[k]=n+value.size,max(v,m)
def close(k,x,y):
    check(k,np.abs(x-y),1.e-8)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye(2)
J=np.array([[0,1],[-1,0]],dtype=complex)
def op(A): return la.norm(A,2)
def spin(p):
    s=p/la.norm(p,axis=1)[:,None]
    return la.block_diag(*np.einsum('nk,kij->nij',s,pauli))
def matrix(A,norm):
    X=r.normal(size=(A,A))+1j*r.normal(size=(A,A))
    return (X+X.conj().T)*norm/op(X+X.conj().T)
def unit_phase(t):
    return np.exp(1j*t)
def wind(z):
    return np.angle(np.roll(z,-1)/z).sum()/(2*np.pi)
def test_spin():
    for n in (5,6):
        for _ in range(50):
            p=r.normal(size=(n,3))
            s=p/la.norm(p,axis=1)[:,None]
            d=spin(p)
            close("spin involution",d@d,np.eye(2*n))
            j=np.kron(np.eye(n),J)
            close("spin reversal",j@d.conj()@j.T,spin(-p))
            close("spin determinant",np.linalg.det(d[:2,:2]),-1.)
            t=np.r_[-np.ones(3),np.ones(n-3)]
            H=np.diag(t)+matrix(n,.0001)
            e,F=la.eigh(H)
            X=F[:,e<0]
            P=X@X.conj().T
            P2=np.kron(P,I)
            A=d@P2@d
            Z=0*P
            for i in range(3):
                Z+=s[:,i,None]*P*s[None,:,i]
            close("partial trace",Z,.5*(A[::2,::2]+A[1::2,1::2]))
            err=max(op(P@np.diag(s[:,i]*s[:,k])-np.diag(s[:,i]*s[:,k])@P) for i in range(3) for k in range(3))
            check("spin decoupling",op(A-np.kron(Z,I)),12*err)
            u,V=la.eigh(Z)
            F=V[:,u>.5]; E=F@F.conj().T
            check("auxiliary projection",op(A-np.kron(E,I)),24*err)
            Y=np.kron(F,I).conj().T@d@np.kron(X,I)
            check("least singular value",np.sqrt(1-(24*err)**2),la.svdvals(Y)[-1])
            # Real triviality of the compressed determinant at fixed points
            J0=np.kron(np.eye(n),J)
            B=matrix(2*n,.8)
            B=.5*(B+J0@B.conj()@J0.T)
            B+=.7*np.eye(2*n)
            a=np.linalg.det(B)
            close("fixed point reality",a.imag,0)
            assert a.real>0
            # insert a complex determinant positive symplectic matrix
            A=r.normal(size=(2*n,2*n))+1j*r.normal(size=(2*n,2*n))
            A=(A+J0@A.conj()@J0.T)/2
            B=A/op(A)
            a=np.linalg.det(B)
            close("general fixed point reality",a.imag,0)
            assert a.real>0
def fixed_fiber():
    for count in range(1,6):
        p=r.normal(size=(count,3));p=p/la.norm(p,axis=1)[:,None]
        for puncture in [0,1]:
            n=2*count+puncture
            U=np.zeros((n,n),complex)
            if puncture:
                U[0,0]=1
            for j in range(count):
                a,b=j+puncture,count+j+puncture
                U[a,a]=U[b,a]=1/np.sqrt(2)
                U[a,b]=1j/np.sqrt(2)
                U[b,b]=-1j/np.sqrt(2)
            F0=np.eye(n)[:,:count+puncture]
            f=r.normal(size=(n,n))
            if puncture: f[0,:]=f[:,0]=0
            F=U@la.expm(.00001*(f-f.T))@F0
            P=F@F.conj().T
            for x in (p[0],r.normal(size=3)):
                Y=np.vstack((x,p,-p)) if puncture else np.vstack((p,-p))
                s=Y/la.norm(Y,axis=1)[:,None]
                Q=P*(s@s.T)
                vals,V=la.eigh((U.conj().T@Q@U).real)
                Z=V[:,vals>.5]
                G=U@Z
                A=np.kron(G,I).conj().T@spin(Y)@np.kron(F,I)
                b=np.linalg.det(A)
                close("fixed fiber determinant",b.imag,0)
                check("orientation sign",.95,(-1)**puncture*b.real)
            if puncture:
                P1=P[1:,1:]
                normal=spin(np.vstack((p,-p)))
                d=la.block_diag(spin(np.array([r.normal(size=3)])),normal)
                v=np.kron(G,I).conj().T@d@np.kron(F,I)
                close("puncture independence",b,np.linalg.det(v))
def circles():
    theta=np.arange(256)*2*np.pi/256
    for i in range(-5,6):
        for sign in [1,-1]:
            z=sign*unit_phase(i*theta+.03*np.sin(3*theta))
            close("real involution",np.conj(z),z[(-np.arange(256))%256])
            close("circle parity",(-1)**int(round(wind(z))),z[0]*z[len(z)//2])
            # Arbitrary changes of frame in each underlying scalar space.
            g=unit_phase((i+2)*theta+.7*np.cos(theta))
            f=unit_phase((3-i)*theta-.34*np.sin(theta))
            close("frame parity",wind(z*g**2/f**2)-wind(z),2*(wind(g)-wind(f)))
    # Only even numbers of negative signs for these maps of the full torus.
    for a in range(-6,7):
        for b in range(-6,7):
            close("four corner product",np.prod([unit_phase(np.pi*(a*x+b*y)) for x in (0,1) for y in (0,1)]),1.)
test_spin()
fixed_fiber()
circles()
for key,(n,v) in sorted(stat.items()):print(key,n,f"maximum ratio {v:.7g}")
