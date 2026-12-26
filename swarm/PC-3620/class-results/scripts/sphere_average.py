"""Checks on directional smoothing, trace comparison, and translates on a subgroup."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import eigh as herm_eigh
rng=np.random.default_rng(5264631)
def unit(n):
    x=rng.normal(size=(n,3))
    return x/norm(x,axis=1)[:,None]
def gram(x):
    k=unit(100)*(1+.02*rng.normal(size=(100,1)))
    F=np.exp(1j*(x@k.T))/10
    T=np.diag(.2+rng.random(len(x)))@F
    return T@T.conj().T+.03*np.eye(len(x))
def total(K,x,q):
    W=np.exp(1j*(x@q.T))
    return np.einsum('ij,ji->i',W.T.conj(),K@W).real
def run():
    # A finite PSD kernel model. A discrete surface measure and an arbitrary envelope.
    n=44
    x=rng.normal(size=(n,3))*[2,3,4]
    G=gram(x)
    d,c=eigh(G)
    inv=(c/np.sqrt(d))@c.conj().T
    amp=rng.uniform(-1,1,size=n)*np.exp(1j*x[:,2])
    W=amp[:,None]*amp[None,:].conj()
    K=abs(G)**2*W
    dist=norm(x[:,None]-x,axis=-1)
    t=.22
    # exact sum of joint traces for a complex multiplier and positivity
    for q in 2*unit(10):
        D=np.diag(amp.conj()*np.exp(1j*(x@q)))
        value=np.trace(G@D.conj().T@G@D).real
        v=total(K,x,q[None])[0]
        assert abs(v-value)<2.e-10
        assert 0<=v<=norm(G,2)*np.trace(G).real+1.e-10
    for r in [1.1,2.,2.7]:
        a=unit(250)
        w=(1+.75*np.cos(5*a[:,1]))/len(a)
        w=w/w.sum()
        q=r*a
        # region-based smoothing using the finite comparison constant
        sigma=np.sinc(r*dist/np.pi)
        int_exact=(K*sigma).sum().real
        int_abs=(abs(G)**2*np.minimum(1.,1/np.maximum(r*dist,1.e-20))).sum()
        order=np.arange(35000)
        z=1-2*(order+.5)/len(order)
        theta=order*np.pi*(3.-np.sqrt(5))
        pts=np.stack([np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z],axis=1)*r
        numeric=total(K,x,pts)
        assert min(numeric)>0 and int_exact<=int_abs+1.e-8
        assert abs(int_exact-np.mean(numeric))<2.e-4
        caps=(pts@q.T>=r*r-.5*t*t)
        density=(caps@w)*4*r*r/(t*t)
        single=caps.sum(axis=0)/len(pts)*4*r*r/(t*t)
        capmax=max(density)
        marginal=(density@numeric)/len(pts)
        assert marginal<=capmax*np.mean(numeric)*(1+1.e-9)
        ref=total(K,x,q)@w
        # For every displacement a deterministic finite G <= c G^z bound
        # follows by writing G^(-1/2)(exp(i z x)-I)G^(1/2).
        sup=np.max(norm(x,axis=1))
        C=(1+np.sqrt(d[-1]/d[0])*min(t*sup,2))**2
        relative=[]
        for j in range(len(q)):
            mask=caps[:,j]
            assert min(numeric[mask])*C>=total(K,x,q[j:j+1])[0]
        assert min(single)>.8
        for z1 in unit(100)*t:
            e=np.exp(1j*(x@z1))
            dom=e[:,None]*G*e[None,:].conj()
            u=herm_eigh(G,dom,eigvals_only=True)[-1]
            assert u<=C
            shifted=total(K,x,q+z1)
            assert max(total(K,x,q)/shifted)<=u+1.e-9
            relative.append(max(total(K,x,q)/shifted))
        print('radius %.3f mean %.6f exact %.6f absolute %.6f'%(r,np.mean(numeric),int_exact,int_abs))
        print('     tilt %.5f compared to %.5f, density %.5f, mean after smearing %.5f'%(max(relative),C,capmax,marginal))
        assert ref*min(single)<=marginal*C
        # dyadic physical-space partition plus t^-1 cutoff
        L=1; v=np.sum(abs(G)**2*(dist<=1))
        while L<1/t:
            m=(dist>L)&(dist<=2*L)
            v+=np.sum(abs(G)**2*m)/(r*L)
            L*=2
        v+=t*norm(G,'fro')**2/r
        assert v>=int_abs
def orthogonal():
    # A cyclic cell with a background invariant by shifts through one shorter period.
    P=19; N=7*P
    x=np.arange(N)
    f=np.exp(2j*np.pi*np.outer(x,x)/N)/np.sqrt(N)
    a=.07+.3*rng.random(N)
    H=f@np.diag(a)@f.conj().T+np.diag(.3*np.cos(2*np.pi*x/7))
    d,c=eigh(H)
    G=(c/(abs(d)+.003))@c.conj().T
    S=abs(G)**2/N
    v=np.cos(4*np.pi*x/7)+.2*np.sin(6*np.pi*x/7)
    q=np.array([3,7,-4,6,11])
    assert len(q)==len(set(q%P))
    a=rng.normal(size=len(q))+1j*rng.normal(size=len(q))
    D=np.exp(2j*np.pi*np.outer(x,q)/N)*a*v[:,None]
    M=D.conj().T@S@D
    err=norm(M-np.diag(np.diag(M)))/norm(M)
    assert err<1.e-12
    print('cyclic cross-term ratio %.5g, diagonal trace %.6f'%(err,M.trace().real))
if __name__=='__main__':
    run();orthogonal();print('PASS')
