"""Width response of a lattice block and an opposite pair of displaced columns, numerical."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh,expm
from math import pi
from spin import H,ground,reduce,ent,bits,opnorm,trnorm,marshall,randmat,V
from stress import currents
from auxiliary import loc
from entropy_gradient import gradient

def pair(n,i,y,u=.5,derivative=False):
    m=np.eye(2,dtype=complex).reshape(2,2,1,1)
    d=0*m
    for r in range(n):
        z=u+1j*y*(int(r==(i+1)%n)-int(r==i))
        def mul(m,l):
            l=l.reshape(2,2,2,2).transpose(0,2,1,3)
            return np.einsum("abij,bckl->acikjl",m,l).reshape(2,2,2**(r+1),2**(r+1))
        if derivative:d=mul(m,loc(1)-loc(0))+mul(d,loc(z))
        m=mul(m,loc(z))
    t=m[0,0]+m[1,1]
    if derivative:return (d[0,0]+d[1,1])@np.linalg.inv(t)
    return t

def difference(func,h=.002):
    u=func(0)
    return (16*(func(h/2)+func(-h/2)-2*u)-(func(h)+func(-h)-2*u))/(6*h*h)

def derivative(n):
    i=n-2
    g=marshall(n)
    b,h,j,t=currents(n)
    def corrected(y):
        B=b[i].toarray()
        U=np.cos(y)*np.eye(len(g))-1j*np.sin(y)*B
        D=pair(n,i,y,u=0.,derivative=True)
        return U@(D*g[:,None]*g)@U.conj().T
    err1=opnorm(difference(corrected)-8*t[i].toarray())
    assert err1<1.e-7
    k=n//2
    e,R=eigh(H(n).toarray())
    psi=R[:,0]
    v=R[:,1:]@(4*(R[:,1:].T@(t[i]@psi))/(e[1:]-e[0]))
    assert abs(psi@v)<1.e-11
    def state(y):
        u=pair(n,i,y)
        assert norm(u-u.conj().T)<1.e-12*norm(u)
        _,p=eigh(u*g[:,None]*g)
        return reduce(p[:,-1],n,range(k))
    f=difference(state)
    z=psi.reshape(1<<k,-1)@v.reshape(1<<k,-1).T
    err2=trnorm(f-z-z.T)
    def thermal(y,m):
        u=pair(n,i,y)
        r=np.linalg.matrix_power(u*g[:,None]*g,m)
        a=1<<k
        r=r.reshape(a,a,a,a).trace(axis1=1,axis2=3)
        return r/r.trace()
    errs=[trnorm(difference(lambda y:thermal(y,m))-z-z.T) for m in (n,2*n,6*n)]
    assert err2<1.e-7 and errs[-1]<errs[0]
    print(n," ".join(f"{x:.5g}" for x in [err1,err2]+errs))

def width(n):
    sel=np.flatnonzero(bits(n).sum(axis=1)==n//2)
    e,U=eigh(H(n)[sel][:,sel].toarray())
    psi=np.zeros(1<<n)
    psi[sel]=U[:,0]
    e-=e[0]
    _,h,j,t=currents(n)
    def Vectors(arr):
        return np.array([(A@psi)[sel] for A in arr])
    allv=Vectors(t)
    hv=Vectors(h)
    jv=Vectors(j)
    tangent=(4*(allv@U[:,1:])/e[1:])@U[:,1:].T
    assert norm(tangent-np.roll(tangent,1,axis=0)+4j*jv)<2.e-10
    assert norm(tangent.sum(axis=0)-4*(((allv-V**2*hv).sum(axis=0)@U[:,1:])/e[1:])@U[:,1:].T)<2.e-10
    for k in sorted(set([max(2,n//3),n//2,n//2+1])):
        if k>n-2:continue
        i=(n+k)//2-1
        z=gradient(psi,n,range(k))[sel]
        ds=2*tangent@z
        def response(vec):return 2*((1j*vec.conj())@z).real
        r=response(jv)
        assert norm(ds-np.roll(ds,1)-4*r)<1.e-9
        assert abs(np.sum(r))<1.e-10
        a=r[k-1]+r[k]
        b=(r[k]-r[k-1])/2
        assert abs(n*ds[i]-ds.sum()-4*(k*a+2*b))<1.e-9
        # For the integrated vector put a test multiplier on nonzero energies.
        phi=np.exp(-(.13*n*e[1:])**2)
        action=(allv-V**2*hv).sum(axis=0)@U[:,1:]
        y=1j*((phi-1)*action/e[1:])@U[:,1:].T
        lo=(phi*action/e[1:])@U[:,1:].T
        assert abs(ds.sum()+4*response(y)-8*lo@z)<1.e-9
        v=np.zeros_like(psi)
        v[sel]=tangent[i]
        v=v.reshape(1<<k,-1)
        p=psi.reshape(1<<k,-1)
        d=v@p.T+p@v.T
        state=reduce(ground(n+2)[1],n+2,range(k))
        r0=p@p.T
        jump=state-r0
        estimate=2*d/pi**2
        err=trnorm(jump-estimate)
        # Diagnostic comparison on these small sizes, with no fixed asymptotic constant.
        assert err<trnorm(estimate)
        exact=(ent(state)-ent(r0))*n/2
        pred=ds[i]*n/pi**2
        angle=pi*k/n
        law=(1-angle/np.tan(angle))/3
        print(n,k," ".join(f"{x:.7f}" for x in (err*n*n,exact,pred,law,ds.sum())))

def moments():
    print("entropy moment comparison  N, ground/random, long block, ends, excess bound")
    rng=np.random.default_rng(56961)
    for n in (6,8,10):
        for random in (0,1):
            v=randmat(rng,1<<n,1).ravel() if random else ground(n)[1]
            v/=norm(v)
            A=[0]; B=list(range(1,n//2-1));C=[len(B)+1];D=list(range(n//2,n))
            def surprise(E,m):
                a=np.linalg.eigvalsh(reduce(v,n,E))
                a=a[a>1.e-12]
                return (a@(-np.log(a))**m)**(1./m)
            def relative(E,F,m):
                p=reduce(v,n,E+F);q=np.kron(reduce(v,n,E),reduce(v,n,F))
                a,u=eigh(p);b,w=eigh(q)
                digit=np.log(np.maximum(a,1.e-100))[:,None]-np.log(np.maximum(b,1.e-100))
                digit[a<1.e-12,:]=0.
                digit[:,b<1.e-12]=0.
                return np.sum(a[:,None]*abs(u.conj().T@w)**2*digit**m)**(1./m)
            m=8
            l=surprise(A+B+C,m)
            ends=surprise(A,m)+surprise(C,m)
            extra=relative(B,D,m)+relative(A,C,m)
            print(n,random,"%.6f %.6f %.6f"%(l,ends,extra))
            assert l<=ends+extra+1.e-6
            # Entropy at a logarithm cutoff.
            p=reduce(v,n,A+B+C)
            q=reduce(v,n,D)
            for T in (1.,2.,8.,20.):
                def f(p):
                    a=np.maximum(np.linalg.eigvalsh(p),0)
                    return a@np.minimum(-np.log(np.maximum(a,1.e-100)),T)
                assert abs(ent(p)-f(p))<=l**m/T**(m-1)+1.e-9
                assert abs(f(p)-f(q))<=(1+T)*trnorm(p-q)+1.e-9
if __name__=="__main__":
    print("N   errors D second coeff, block tangent, thermal approximants at 1,2,6 periods")
    for n in (4,6,8):derivative(n)
    print("N, k, trace error * N^2, entropy step * N/2, derivative estimate, chord coefficient, total response")
    for n in (6,8,10,12):width(n)
    moments()
    print("PASS")

