"""Fixed-seed, small-dimensional diagnostics for the finite reflection theorem."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from itertools import product
import numpy as np
from scipy.linalg import block_diag, eigh, norm, null_space
from scipy.special import betainc
from scipy.integrate import quad

# B3 root lines, primitive representatives and unit normals
V=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]])
d=V/np.linalg.norm(V,axis=1)[:,None]
def smooth(x):
    return betainc(13,13,np.clip(x,0,1))

def good(p):
    u=p@d.T
    v=np.linalg.norm(np.cross(d[None],p[:,None]),axis=-1)
    return np.minimum(np.min(abs(u),axis=1),np.min(v,axis=1))

def cutoff(p,h=.02):
    u2=(p@d.T)**2
    v2=(np.cross(d[None],p[:,None])**2).sum(axis=-1)
    r2=(p*p).sum(axis=1)
    return smooth((r2-.75**2)/(.9**2-.75**2))*smooth((1.25**2-r2)/(1.25**2-1.1**2))*np.prod(
        smooth((u2/h**2-16)/48)*smooth((v2/h**2-16)/48),axis=1)

def op(A):
    return norm(A,ord=2)

def test_cutoff(rng):
    n=rng.normal(size=(150000,3))
    n/=np.linalg.norm(n,axis=1)[:,None]
    h=1/(100*(len(d)+1))
    a=cutoff(n,h)
    c=cutoff(n[:1000])
    print('angular core fraction',np.mean(a==1),'demo core fraction with wider margins',np.mean(c==1))
    assert np.mean(a==1)>.8
    def reflect(p,v):return p-2*(p@v)[:,None]*v
    err=max(max(abs(c-cutoff(reflect(n[:1000],v)))) for v in d)
    print('reflection invariance max error',err)
    assert err<2.e-12
    # Commutator identity for both scalar and electric transverse matrices,
    # including exact degenerate shells on a cubic momentum mesh.
    ii=np.array(list(product(range(-3,4),repeat=3)))
    p=ii*.269
    chi=cutoff(p,.02)
    dif=ii[:,None]-ii[None,:]
    V0=np.zeros((len(ii),len(ii)),complex)
    for v in V:
        for j in (1,2,3,4,5):
            z=np.exp(1j*rng.uniform(0,2*np.pi))/(2*len(d)*5)
            V0+=z*np.all(dif==v*j,axis=2)+z.conjugate()*np.all(dif==-v*j,axis=2)
    a=np.sum(p*p,axis=1)-1
    gs=a[:,None]-a[None,:]
    gchi=chi[:,None]-chi[None,:]
    hit=(abs(gs)<1.e-12)&(abs(V0)>0)
    print('equal-energy entries',sum(hit.flat),'max chi variation',max(abs(gchi[hit])))
    assert max(abs(gchi[hit]))<1.e-12
    # The diagonal divided difference on an exact degeneracy can be set to
    # the derivative. Here use centered differences at that set.
    Hdd=np.divide(gchi,gs,out=np.zeros_like(gs),where=abs(gs)>1.e-12)
    for v in d:
        same_line=(np.linalg.norm(np.cross(dif,v),axis=-1)<1.e-7)
        ij=np.nonzero(hit&same_line)
        if not len(ij[0]):continue
        x=p[ij[0]]
        s=x@v
        xt=x-s[:,None]*v
        ep=1.e-7
        Hdd[ij]=(cutoff(xt+np.sqrt(s*s+ep)[:,None]*v)-cutoff(xt+np.sqrt(s*s-ep)[:,None]*v))/(2*ep)
    for m in (1,2):
        if m==1:
            U=V0; L=V0*Hdd
        else:
            R=block_diag(*[null_space(x[None,:])[:,:2] for x in p])
            U=R.T@np.kron(V0,np.eye(3))@R
            L=R.T@np.kron(V0*Hdd,np.eye(3))@R
        delta=.006
        H=np.diag(np.repeat(a,m))-delta*U
        X=np.diag(np.repeat(chi,m))-delta*L
        defect=H@X-X@H
        exact=delta**2*(U@L-L@U)
        print('    polarizations',m,'||L|| %.4g commutator/delta^2 %.4g identity err %.3g'%(op(L),op(defect)/delta**2,op(defect-exact)))
        assert op(defect-exact)<2.e-12
        assert op(defect)<=2*delta**2*op(U)*op(L)+1.e-13

def phases(points,p,b,c,delta):
    # points are dimensionless torus angles. Physical shifts are integer multiples of b.
    q=b*V
    e=np.exp(1j*points@V.T)
    dn=2*q@p.T
    q2=(q*q).sum(axis=1)[:,None]
    cp=delta*c[:,None]/(q2+dn)
    cm=delta*c.conjugate()[:,None]/(q2-dn)
    return e@cp+e.conjugate()@cm

def test_phase(rng):
    n=np.array([1.,2.,3.])/14**.5
    c=np.exp(1j*rng.uniform(0,6.28,len(V)))*.45/len(V)
    modes=np.array(list(product(range(-1,2),repeat=3)))
    for b,delta in [(.012,.004),(.001,.004),(.00033,.003),(.00012,.002)]:
        N=28 if b>=.001 else 44 if b>.0002 else 64
        nodes=np.arange(N)*2*np.pi/N
        points=np.array(list(product(nodes,repeat=3)))
        p=n+b*modes
        F=phases(points,p,b,c,delta)
        T=np.exp(1j*points@modes.T+F)/np.sqrt(len(points))
        G=T.conj().T@T
        assert op(G-np.eye(len(p)))<100*delta
        q=b*V
        e=np.exp(1j*points@V.T)
        dn=2*q@p.T
        q2=(q*q).sum(axis=1)[:,None]
        cp=delta*c[:,None]/(q2+dn)
        cm=delta*c.conjugate()[:,None]/(q2-dn)
        g=np.stack([e@(cp*q[:,[j]])-e.conjugate()@(cm*q[:,[j]]) for j in range(3)],axis=-1)
        analytic=T*np.sum(g*g,axis=-1)
        a=(p*p).sum(axis=1)-1.
        Qm=b*np.fft.fftfreq(N)*N
        P=n+np.stack(np.meshgrid(Qm,Qm,Qm,indexing='ij'),axis=-1)
        T0=T.reshape(N,N,N,-1)
        ft=lambda y:np.fft.fftn(y,axes=(0,1,2),norm='ortho')
        ift=lambda y:np.fft.ifftn(y,axes=(0,1,2),norm='ortho')
        Tf=ft(T0)
        err=ift(((P*P).sum(axis=-1)-1)[...,None]*Tf).reshape(T.shape)-T*a-(delta*2*(e@c).real[:,None])*T
        comm=[op((P[...,j,None]*Tf).reshape(T.shape)-Tf.reshape(T.shape)*p[:,j]) for j in range(3)]
        print('phase b=%.4g delta=%.4g max|Im F| %.4g ||G-I||/delta %.4g ||[D,T]||/delta %.4g residual/delta^2 %.4g FFT difference %.3g'%
              (b,delta,abs(F.imag).max(),op(G-np.eye(len(p)))/delta,max(comm)/delta,op(analytic)/delta**2,op(err-analytic)))
        assert op(err-analytic)<2.e-8
        assert max(comm)<50*delta
        assert op(analytic)<50*delta**2

def test_bessel(rng):
    N=24
    points=np.array(list(product(np.arange(N)*2*np.pi/N,repeat=3)))
    m=np.array(list(product(range(-1,2),repeat=3)))
    c=np.exp(1j*rng.uniform(0,6.28,len(V)))*.45/len(V)
    # Smooth chord coordinates near a non-tangent intersection.
    x=np.array([1.,2.,3.])/14**.5
    y=x-2*(x@d[3])*d[3]
    for b in (.002,.00035):
        delta=.002
        q0=(np.round((y-x)/b)).astype(int)
        q=b*(m+q0)
        length=np.linalg.norm(q,axis=1)
        v=q/length[:,None]
        ex=np.cross(v,np.cross(x,y))
        ex/=np.linalg.norm(ex,axis=1)[:,None]
        if ex[0]@x<0:ex*=-1
        A,B=.999,1.001
        cc=(B-A-length**2)/(2*length)
        p=cc[:,None]*v+np.sqrt(A-cc**2)[:,None]*ex
        pp=p+q
        assert min(good(p))>.1 and min(good(pp))>.1
        sig=phases(points,p,b,c,delta)+np.conj(phases(points,pp,b,c,delta))
        T=np.exp(1j*points@m.T+sig)/np.sqrt(len(points))
        f=np.exp(1j*points@np.array([1,1,0]))/np.sqrt(len(points))
        print('chord b=%.4g max|Im| %.5g Bessel norm %.7g applied norm %.7g'%(b,abs(sig.imag).max(),op(T),norm(T.conj().T@f)))
        assert op(T)<2 and norm(T.conj().T@f)<=op(T)+1.e-12
        # direct Jacobian check for the transverse chord variables
        e1=ex[0]
        e2=np.cross(v[0],e1)
        l=length[0]
        def param(A,B,th):
            z=(B-A-l*l)/(2*l)
            return v[0]*z+np.sqrt(A-z*z)*(np.cos(th)*e1+np.sin(th)*e2)
        h=1.e-6
        for th in [.25,1.,4.]:
            z=np.array([A,B,th])
            j=np.stack([(param(*(z+de))-param(*(z-de)))/(2*h) for de in np.eye(3)*h])
            assert abs(abs(np.linalg.det(j))*4*l-1)<1.e-8

def test_rank(rng):
    mx=np.zeros(4)
    for _ in range(250):
        n=45
        t=10.**rng.uniform(-7,-2)
        R=8
        a=10.**rng.uniform(np.log10(1.01*t),0,n)*rng.choice([-1,1],n)
        a[:R]=t*rng.uniform(-.99,.99,R)
        d=abs(a)+t
        X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        Y=X+X.conj().T
        Y*=.235/op(Y)
        Z=rng.normal(size=(n,R-2))+1j*rng.normal(size=(n,R-2))
        Z/=op(Z)
        L=Y+Z@Z.conj().T
        P=np.diag(a/d)+Y
        V0=-np.linalg.solve(P[R:,R:],Y[R:,:R])
        B=np.vstack([np.eye(R),V0])
        s=null_space(Z.conj().T@B)[:,0]
        U=B@s/np.sqrt(d)
        U/=norm(U[:R])
        K=np.diag(a)+L*np.sqrt(d[:,None]*d)
        mx=np.maximum(mx,[op(np.linalg.inv(P[R:,R:]))/4,norm(U[R:]),norm(K@U)/t/4,norm((K@U)[R:])/t])
    print('localized small-rank construction: inverse/4, tail norm, residual/(4t), far residual/t',mx)
    assert max(mx)<1

def main():
    rng=np.random.default_rng(1357)
    test_cutoff(rng)
    test_phase(rng)
    test_bessel(rng)
    test_rank(rng)
    print('PASS')
if __name__=='__main__':main()
