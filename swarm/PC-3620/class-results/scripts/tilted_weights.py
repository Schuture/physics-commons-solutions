"""Test radial/angle intersections and the two-parameter Hilbert-Schmidt estimate."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh
from tilted_boxes import herm,unit,frame,rotation,block_diag
rng=np.random.default_rng(320122)
def near():
    for delta in [.0002,1.e-7,1.e-10]:
        r=10**rng.uniform(np.log10(delta),np.log10(.25),10000)
        r[:500]=delta
        a=.01*r**(2./3)
        x=unit(rng.normal(size=(len(r),3)))
        z=unit(rng.normal(size=x.shape))
        y=unit(-x+.25*a[:,None]*z)
        u=rng.uniform(-1,1,len(r))*r
        p=x*np.sqrt(1+u)[:,None]
        v=unit(y+.001*a[:,None]*z)
        # choose modulus so that the two momenta differ by q of length 2 plus r or minus r
        target=2+r*rng.choice([-1.,1.],len(r))
        proj=(p*v).sum(axis=1)
        c=proj+np.sqrt(target**2-1-u+proj**2)
        P=v*c[:,None]
        L=np.maximum.reduce([abs(c*c-1),abs(u),np.full_like(r,delta)])
        assert min(L/r)>.15
        assert max(norm(p+P,axis=1)/(2*a+4*L))<=1
        # Verify disk volume with a reversed sample: p' in shell near radius 1 in caps.
        pnorm=norm(p,axis=1)
        q=unit(p-P)
        cap=np.pi*norm(q-x,axis=1)**2
        assert max(cap/(a+L)**2)<500
        print('delta %.3g min L/r %.5g max cap fraction %.6g'%(delta,min(L/r),max(cap/(a+L)**2)))
def integral(delta,b,pol):
    w=max(delta,b*b)
    m=4
    p0=np.array([1.,0.,0.])
    q0=np.array([-np.sqrt(1-b*b),b,0.])
    P=p0[None,:]*(1+np.array([-.09*delta,0.,.12*delta,.016]))[:,None]
    Q=q0[None,:]*(1+np.array([.02*delta,-.04*delta,.08*delta,-.015]))[:,None]
    A,B=herm(m),herm(m)
    W=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
    W=W/norm(W)
    def emb(P,S):
        if pol==1:return np.broadcast_to(np.eye(m),(len(S),m,m))
        return np.stack([block_diag(*[rotation(x,s)@frame(x) for x in P]) for s in S])
    x,z=np.meshgrid(*[(np.arange(37)-18)/18*.08]*2,indexing='ij')
    S=np.stack([x.ravel()*w,z.ravel()*b,np.zeros(x.size)],axis=1)
    def projection(X,C):
        V=emb(X,S)
        H=V.swapaxes(-2,-1).conj()@np.kron(C,np.eye(1 if pol==1 else 3))@V
        D=(norm(X[None,:,:]+S[:,None,:],axis=2)**2-1)
        f=np.repeat(D,pol,axis=1)
        E,U=eigh(f[:,None,:]*np.eye(m*pol)-delta*H)
        h=.035*delta
        G=(abs(E)<=delta)/(abs(E)+h)
        R=V@U
        return (R*G[:,None,:])@R.swapaxes(-2,-1).conj()
    F=projection(P,A);G=projection(Q,B)
    sets=[np.array([0,1,2]),np.array([3])]
    energy=[w,.05]
    cost=0.
    N=np.eye(1 if pol==1 else 3)
    for i in range(2):
        for j in range(2):
            T=np.zeros_like(W)
            T[np.ix_(sets[i],sets[j])]=W[np.ix_(sets[i],sets[j])]
            M=np.kron(T,N)
            bound=norm(M)**2*(w/energy[i])**2*(w/energy[j])**2
            H=np.trace(F@M@G@M.conj().T,axis1=1,axis2=2).real
            assert min(H)>-1.e-8
            ratio=H.mean()*(w*b*b)/bound
            assert ratio<1.e5
            cost=max(cost,ratio)
    print('delta %.3g b %.3g pol %d weighted norm max ratio %.7g'%(delta,b,pol,cost))
def exponents():
    delta=10**rng.uniform(-56,-5,2000)
    beta=rng.uniform(14./17,1,len(delta))
    T=delta**(-(2./3)/beta)
    m=T*10**rng.uniform(-2,0,len(T))
    M=delta**(-1/beta)*rng.uniform(.7,1,len(T))
    x=(T/m)**(beta/4.)
    L=delta**(-1)/x
    mid=np.pi*L**3/(6*M*m)
    lhs=delta**(-.5)*T**(1-beta/2)/mid
    rhs=2*(m/T)**(1-.75*beta)*delta**(17./6-7./(3*beta))
    assert max(lhs/rhs)<1 and max(rhs)<2
    print('rough axes max ratio %.6g'%max(lhs/rhs))
if __name__=='__main__':
    near()
    for p in [1,2]:
        for b in [.09,.03,.009]:
            integral(.0009,b,p)
    exponents()
    print('PASS')
