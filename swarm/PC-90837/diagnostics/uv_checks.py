"""Small numerical checks on the proposed UV representation. No certificates.
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 uv_checks.py.
"""
import numpy as np
from numpy.linalg import norm,eigvalsh
from scipy.sparse import kron, eye, csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import comb
from itertools import product
from functools import reduce

np.set_printoptions(precision=11,linewidth=125)
rng = np.random.default_rng(82639)

def phase_checks():
    for W,H in [(4,4),(6,3),(8,5)]:
        err,plus,minus=0,0,0
        for _ in range(200):
            z=rng.normal(size=(W,H,2))+1j*rng.normal(size=(W,H,2))
            z=z/norm(z,axis=-1,keepdims=True)
            s=(-1)**np.arange(W)[:,None]
            def link(axis):
                a=(np.roll(z,-1,axis=axis).conj()*z).sum(axis=2)
                return a/np.abs(a)
            u,v=link(1),link(0)
            F=u*np.roll(v,-1,axis=1)/np.roll(u,-1,axis=0)/v
            for S in [1,2,3,9]:
                err=max(err,abs(np.prod(u**(s*2*S))-np.prod(F**(s*S))))
            # Principal branch test for S=1/2
            ratio=np.prod(u**s)/np.prod(np.exp(.5j*s*np.angle(F)))
            assert min(abs(1-ratio),abs(1+ratio))<2e-13
            if ratio.real>0: plus+=1
            else: minus+=1
        print(f"plaquettes {W}x{H} max integer error {err:.2e} half-spin branch +,- counts {plus},{minus}")
        assert err<1e-12 and plus*minus>0

def heisenberg(S,L):
    N=int(2*S)
    plus=np.diag(np.sqrt(np.arange(1,N+1)*np.arange(N,0,-1)),1)
    z=np.diag(S-np.arange(N+1))
    def at(x,a): return kron(kron(eye((N+1)**x),csr_matrix(a)),eye((N+1)**(L-1-x)),format="csr")
    p=[at(x,plus) for x in range(L)]
    d=[at(x,z) for x in range(L)]
    return sum(d[x]@d[x-1]+.5*(p[x].T@p[x-1]+p[x]@p[x-1].T) for x in range(L)).tocsr()

def uv(S,pts):
    """Unit spinors near north for transverse stereographic coordinates pts."""
    z=(pts[:,0]+1j*pts[:,1])/2
    v=np.stack([np.ones(z.size),z],axis=1)
    v[1::2]=np.stack([-z[1::2].conj(),np.ones(z[1::2].size)],axis=1)
    v/=norm(v,axis=1,keepdims=True)
    N=int(2*S)
    l=np.arange(N+1)
    a=np.sqrt(comb(N,l))*v[:,0,None]**(N-l)*v[:,1,None]**l
    return reduce(np.kron,a)

def exact_tests():
    for S,L in [(.5,4),(1,4),(1.5,4),(2,4),(.5,6),(1,6)]:
        H=heisenberg(S,L)
        e=eigvalsh(H.toarray())
        print(f"S {S} L {L} energies {e[:5]}; L*gap {L*(e[1]-e[0]):.10f}")
        if L==4: assert abs(e[1]-e[0]-1)<2e-12
        assert e[1]-e[0]>=2/L-2e-12

def ab(k,tau):
    c=2*np.cos(k)
    om=2*np.abs(np.sin(k))
    r=tau*np.sinc(1j*om*tau/np.pi).real
    # numpy uses a quotient of small terms at zero
    b=1/(np.cosh(om*tau)+2*r)
    return c*r*b,b

def symbols(k,t,tau):
    a,b=ab(k,tau)
    d=2*(1-a-b*np.cos(t))
    dp=2*(1+a-b*np.cos(t))
    m=2*b*np.sin(t)
    w=2/(d+dp+np.sqrt((d+dp)**2+4*m*m))
    # K_eff = D+2 W J^2 - W^2 J^2 D'
    out=d+m*m*w*(2-w*dp)
    return d,dp,m,w,out

def symbols_checks():
    k,t=np.meshgrid(np.linspace(-np.pi,np.pi,257),np.linspace(-np.pi,np.pi,261))
    for M in [1,2,4,16,64]:
        tau=1/(2*M)
        d,dp,m,w,y=symbols(k,t,tau)
        b0=d+dp
        num1=np.max(np.abs(1-b0*w-m*m*w*w))
        num2=np.max(np.abs(w*m))
        size=4*(np.sin(k/2)**2/M+M*np.sin(t/2)**2)
        mask=size>1e-15
        h=1e-5
        kx=symbols(np.array(h),np.array(0),tau)[-1]*M/h**2
        kt=symbols(np.array(0),np.array(h),tau)[-1]/(M*h**2)
        print(f"M {M} cancellation {num1:.2e} norm {num2:.9f} min,max K/D {np.min(y[mask]/size[mask]):.6g},{np.max(y[mask]/size[mask]):.6g} jets {float(kx):.8f},{float(kt):.8f}")
        assert num1<1e-12 and num2<1 and np.min(y[mask])>0
        assert abs(kx-1)<1e-3 and abs(kt-1)<1e-3
        assert (w*d).max()<=1+1e-12 and (w*dp).max()<=1+1e-12
    # Transpose, not the adjoint, in the change of contour.
    L=6;T=8
    n=2*L*T
    D,J,W=finite_operators(L,T,.125)
    I=np.eye(n)
    R=I-1j*W@J
    A=R.T@(D+1j*J)@R
    ev=eigvalsh(A.real)
    print("contour on 6x8, antisymmetry residual, max imaginary, first eigenvalues", norm(A-A.T),np.max(np.abs(A.imag)),ev[:5])
    assert ev[0]>-1e-12 and ev[2]>0 and norm(A.imag)<1e-12

def finite_operators(L,T,tau):
    k,t=np.meshgrid(np.fft.fftfreq(L)*2*np.pi,np.fft.fftfreq(T)*2*np.pi)
    d,dp,m,w,y=symbols(k,t,tau)
    def op(symbol):
        v=np.eye(2*L*T).reshape((T,L,2,-1))
        res=np.fft.ifft2(symbol[:,:,None,None]*np.fft.fft2(v,axes=(0,1)),axes=(0,1)).real
        return res
    D=op(d);W=op(w)
    J=op(-1j*m) * (-1)**np.arange(L)[None,:,None,None]
    J=J[:,:,[1,0],:]*np.array([-1,1])[None,None,:,None]
    return [a.reshape(2*L*T,-1) for a in [D,J,W]]

def spinwave_checks():
    L,T=4,5
    h=1.e-4
    u=rng.normal(size=(T,L,2))
    for tau in [.125,.03125]:
        D,J,W=finite_operators(L,T,tau)
        val=.25*u.ravel()@(D+1j*J)@u.ravel()
        print("spin-wave prediction -log trace density / (S h^2)",val)
        errs=[]
        for S in [.5,1.,1.5,2.,3.,4.,6.]:
            H=heisenberg(S,L)
            U=H+eye(H.shape[0])*(S*S*L)
            ket=np.array([uv(S,h*x) for x in u]+[uv(S,0*u[0])])
            out=expm_multiply(-tau/S*U,ket.T)
            F=ket.conj()@out
            exact=-sum(np.log(F[(i+1)%T,i]/F[T,T]) for i in range(T))/(S*h*h)
            err=abs(exact-val)
            errs.append(err)
            print(f"S {S:3.1f} measured {exact:.10f} abs error {err:.6g} S*error {S*err:.6g}")
        assert errs[-1] < .3*errs[0] and all(a>b for a,b in zip(errs,errs[1:]))

if __name__=='__main__':
    phase_checks()
    exact_tests()
    symbols_checks()
    spinwave_checks()
