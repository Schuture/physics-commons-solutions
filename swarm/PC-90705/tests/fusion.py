"""Floating point checks of Appendix S. m = 2s, natural logs."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from math import pi, log
kron=np.kron
def spins(m):
    s=m/2
    a=np.arange(m+1)-s
    u=np.diag(np.sqrt((s-a[:-1])*(s+1+a[:-1])),-1)
    return ((u+u.T)/2,(u-u.T)/(2j),np.diag(a))
def harm(m):
    return sum(1/j for j in range(1,m+1))
def swap(d):
    return np.eye(d*d).reshape(d,d,d*d).transpose(1,0,2).reshape(d*d,d*d)
def err(a,b):
    return np.linalg.norm(a-b)/max(1,np.linalg.norm(b))
def mx(a):
    return np.max(np.abs(a))
def model(m):
    d=m+1
    S=spins(m)
    sig=[2*A for A in spins(1)]
    I=np.eye(d)
    X=sum(kron(A,A) for A in S).real
    t,U=eigh(X)
    q=[U[:,j*j:(j+1)**2] for j in range(d)]
    p=[V@V.T for V in q]
    F=kron(np.fliplr(I)@np.diag((-1)**np.arange(d)),I)
    P=swap(d)
    h=sum((2*harm(j)-2*harm(m))*p[j] for j in range(d))
    def b(z):
        return sum(np.prod([1+(-1 if k<=j else 1)*z/k
                           for k in range(1,d)])*p[j] for j in range(d))
    def R(z):
        return P@b(z)
    def tr1(A):
        return A.reshape(d,d,d,d).transpose(2,1,0,3).reshape(d*d,d*d)
    def phi(z):
        return np.prod([1-(z/j)**2 for j in range(1,d)])
    def L(a,j):
        return a*np.eye(2*d*d)+sum(kron(D,kron(A,I) if j==1 else kron(I,A))
                     for D,A in zip(sig,S))
    def M(z,w):
        P0=kron(P,I)
        return P0@kron(I,R(z))@P0@kron(I,R(w))
    es=[]
    for z in [.18+.24j,.52-1.14j,-.5+.7j]:
        a=.44-.9j
        g=kron(np.eye(2),b(z))
        g2=kron(b(z),I)
        Q=M(z,z+1)/phi(z)
        G=kron(b(-1),I)
        es.append([err(R(z)@R(-z),phi(z)*np.eye(d*d)),
                   err(F@tr1(R(z))@F.T,(-1)**m*R(1-z)),
                   err(g@L(a,1)@L(a+z,2),L(a+z,1)@L(a,2)@g),
                   err(g2@M(a+z,a),M(a,a+z)@g2),
                   err(Q@kron(q[0],I),(-1)**m*kron(q[0],I)),
                   err(Q.conj().T@G@Q,G) if z.real==-.5 else 0])
    W=np.diag((-1)**np.arange(d))
    off=kron(W,I)@h@kron(W,I)
    i=np.arange(d*d)
    t=i%d+i//d
    val=-np.max(off[(t[:,None]==t)&(i[:,None]!=i)])
    assert val>1.e-9
    assert mx((b(1j*1.e-7).imag/1.e-7)+h+harm(m)*np.eye(d*d))<2.e-10
    assert err(G@M(0,1),np.zeros_like(G))<1.e-9
    y=.35
    side=b(1+1j*y).reshape(d,d,d,d).transpose(1,3,0,2).reshape(d*d,d*d)
    assert err(side@side.conj().T,phi(1j*y)*np.eye(d*d))<1.e-9
    print('local',m/2,np.array2string(np.max(es,axis=0),precision=2),'min -offdiag',round(val,8))
    assert np.max(es)<1.e-9
    def mono(n,z):
        r=R(z).reshape(d,d,d,d).transpose(0,2,1,3)
        A=I.reshape(d,d,1,1)
        for j in range(n):
            A=np.einsum('abij,bckl->acikjl',A,r,optimize=True).reshape(d,d,d**(j+1),d**(j+1))
        return A
    def row(n,z):
        A=mono(n//2,z)
        return np.einsum('abij,bakl->ikjl',A,A,optimize=True).reshape(d**n,d**n)
    def pressure(y):
        def integrand(t):
            return sum(np.exp(-j*t) for j in range(1,d))/t*(
                    1-2*np.exp(-.5*t)*np.cos(y*t)/(1+np.exp(-t)))
        return quad(integrand,0,100,epsabs=1.e-12)[0]
    def einf():
        return -harm(m)-quad(lambda t:np.tanh(t/2)*sum(np.exp(-j*t)
                                  for j in range(1,d)),0,100)[0]
    def ring(n):
        label=np.arange(d**n)
        idx=(label%d)*d**(n-1)+label//d
        H=kron(h,np.eye(d**(n-2)))
        tmp=H
        for j in range(1,n):
            tmp=tmp[np.ix_(idx,idx)]
            H=H+tmp
        e,V=eigh(H)
        v=V[:,0]
        assert e[1]-e[0]>1.e-8
        k=n//2
        rev=sum(((label[:d**k]//d**j)%d)*d**(k-j-1) for j in range(k))
        sign=(-1)**sum((label[:d**k]//d**j)%d for j in range(k))
        def reflect(w):
            return w.reshape(d**k,d**k)[:,d**k-1-rev]*sign
        Y=reflect(v)
        assert err(Y,Y.T)<1.e-9
        Y*=np.sign(np.trace(Y))
        assert np.min(np.linalg.eigvalsh(Y))>0
        for y in [.7,2.3]:
            z=1j*y
            U=(R(z)/np.sqrt(phi(z))).reshape(d,d,d,d)
            channel=np.einsum('abcd,ebfd->aecf',U,U.conj()).reshape(d*d,d*d)/d
            ev=np.linalg.eigvals(channel)
            assert mx(ev.imag)<1.e-10
            average=np.sum(ev**n).real
            test=np.sum(abs(row(n,z))**2)/(phi(z).real*d)**n
            assert abs(average-test)<1.e-10 and average>1-1.e-10
            edge=np.log(abs(v@row(n,z)@v))-.5*n*np.log(phi(z).real)
            assert -.1e-9<=edge<=.5*np.log1p((d*d-1)*np.tanh(pi*y/2)**n)+1.e-10
        z=.28+.19j
        T=row(n,z)
        assert err(T.conj().T,row(n,1-z.conjugate()))<1.e-10
        assert abs(np.linalg.norm(T,ord=2)-abs(v@T@v))<1.e-9
        inv=np.linalg.norm(T@row(n,1+z)/phi(z)**n-np.eye(d**n),ord=2)
        ratio=inv/((d*d-1)*abs(np.tan(pi*z/2))**n)
        assert ratio<1+1.e-8
        w=1-z.conjugate()
        X=np.einsum('abij,cdjk->acbdik',mono(k,z),mono(k,w)).reshape(d*d,d*d,d**k,d**k)
        ew,ev=np.linalg.eigh(b(z-w))
        assert np.min(ew)>0
        Q=(ev*np.sqrt(ew))@ev.T.conj()
        ops=np.einsum('ab,bcij,ce->aeij',Q,X,np.linalg.inv(Q),optimize=True)
        r=np.random.default_rng(521+m).normal(size=d**n)
        val=sum(A@reflect(r)@A.conj().T for A in ops.reshape(-1,d**k,d**k))
        assert err(val,reflect(T@T.conj().T@r))<1.e-9
        for y in [0,.2]:
            z=.5+1j*y
            f=pressure(y)
            A=row(n,z)
            assert err(A,A.conj().T)<1.e-10
            rowval=np.linalg.eigvalsh(A)
            D=np.max(abs(rowval))
            assert abs(D-abs(v@A@v))<1.e-9
            delta=log(D)-n*f
            ker=lambda t:.5*np.log1p((d*d-1)*np.tanh(pi*t/2)**n)/np.cosh(pi*(t-y))
            bound=quad(ker,-30,30,epsabs=1.e-12)[0]
            assert -1.e-9<=delta<=bound+1.e-9
            if y==0:
                kd=lambda t:pi*np.log1p((d*d-1)*np.tanh(pi*t/2)**n)*np.cosh(pi*t)/np.sinh(pi*t)**2
                assert 0<=n*(einf()-e[0]/n)<=quad(kd,0,20)[0]+1.e-10
                evA,U0=eigh(A)
                # check operator energy-row inequality, including degeneracies
                RR=(U0*((1-abs(evA)/D)/(1+abs(evA)/D)))@U0.T.conj()
                assert np.min(np.linalg.eigvalsh(H-e[0]*np.eye(d**n)-pi*RR))>-1.e-8
                EE=[0.]
                for j in range(1,n):
                    p0=np.linalg.svd(v.reshape(d**j,-1),compute_uv=False)**2
                    EE.append(-p0@np.log(p0))
                EE.append(0.)
                curv=-np.diff(EE,2)
                assert np.min(curv)>=2*(einf()-e[0]/n)-1.e-9
                Z=np.sum((rowval/D)**n)
                print(f'ring {m/2:3.1f}  {n}  {ratio:.5f}  {n*delta:.6f}  {n*bound:.6f}  {Z:.6f}',
                      f' {2*(einf()-e[0]/n):.6f} <= {min(curv):.6f}')
        return row
    return ring
if __name__=='__main__':
    print('local s   unitarity  crossing  RLL  YB  singlet  metric')
    print('ring  s  N  inversion ratio  N*pressure correction  upper   diagonal Z/U  curvature')
    for m in range(1,6):
        ring=model(m)
        if m<=4: row=ring(4)
        if m<=2:
            row=ring(6)
            for y in [0,.2]:
                a=np.linalg.eigvalsh(row(4,.5+1j*y))
                b=np.linalg.eigvalsh(row(6,.5+1j*y))
                assert abs(np.sum(a**6)/np.sum(b**4)-1)<1.e-9
    print('PASS')
    
