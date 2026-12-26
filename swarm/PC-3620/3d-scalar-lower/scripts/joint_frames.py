"""Small matrix tests of the two-parameter and one-parameter spectral averages.
See AVERAGING.md. No inference about the continuum follows from the samples.
"""
from math import pi, sqrt
import numpy as np
from scipy.linalg import eigh

rng=np.random.default_rng(801735)


def herm(m):
    X=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
    X=X+X.conj().T
    return X/np.linalg.norm(X,2)


def centers(uv,d):
    # The two energies are measured relative to 1.
    u,v=uv
    z=(v-u-d*d)/(2*d)
    rho=sqrt(u+1.-z*z)
    return z,rho


def example(d,r,n,m,delta,mode=0):
    # Momentum coordinates use the direction of b-a first, a perpendicular second.
    # p,q are offsets from a,b.
    p=r*rng.uniform(-1,1,(n,3))
    q=r*rng.uniform(-1,1,(m,3))
    M=delta*herm(n)
    N=delta*herm(m)
    if mode==1:
        p[:3]=p[0]
        q[:2]=q[1]
        M*=0
        N*=0
    if mode==2:
        p*=0.
        q*=0.
    I=np.eye(n)
    J=np.eye(m)
    M+=np.diag((p*p).sum(axis=1))
    N+=np.diag((q*q).sum(axis=1))
    ax=2*p[:,0]
    ay=2*p[:,1]
    bx=2*(q[:,0]+d)
    by=2*q[:,1]
    def solve(uv):
        z,rho=centers(uv,d)
        A=M+np.diag(ax*z+ay*rho)
        B=N+np.diag((bx-2*d)*(z+d)+by*rho)
        return eigh(A),eigh(B)
    def evals(uv):
        (a,v),(b,w)=solve(uv)
        return a+uv[0],b+uv[1]
    rmin=1000*r/d
    assert d>10000*r and rmin<.5
    z0,p0=centers([0.,0.],d)
    assert p0>2*rmin
    # Independent round trip and finite-difference Jacobian test.
    h=min(d,1.)*1.e-7
    D=np.column_stack([(np.array(centers(x*h,d))-np.array(centers(-x*h,d)))/(2*h)
                       for x in np.eye(2)])
    assert abs(4*d*p0*abs(np.linalg.det(D))-1)<1.e-6
    residual=frame=perturb=0.
    lo=1.e10
    for lm in [(0.,0.),(.2*delta,-.5*delta),(-.1*delta,.3*delta)]:
        z=[]
        rr=[]
        cols=[]
        for i in range(n):
            for j in range(m):
                uv=np.zeros(2)
                for it in range(30):
                    (u,U),(v,V)=solve(uv)
                    nuv=np.array([lm[0]-u[i],lm[1]-v[j]])
                    if max(abs(uv-nuv))<5.e-16:break
                    uv=nuv
                residual=max(residual,max(abs(uv-nuv)))
                x,y=centers(uv,d)
                assert y>rmin
                cols.append(np.kron(U[:,i],V[:,j].conj()))
                z.append(x)
                rr.append(y)
                step=1.e-8*d*rng.uniform(-1,1,2)
                s0,s1=evals(uv+step)
                tup=np.array([s0[i]-lm[0],s1[j]-lm[1]])
                perturb=max(perturb,max(abs(step-tup))/max(abs(step)))
        X=np.column_stack(cols)
        G=X.conj().T@X
        rr=np.array(rr)
        z=np.array(z)
        vals=np.linalg.eigvalsh(G)
        frame=max(frame,max(vals))
        lo=min(lo,min(vals))
        # Direct two-root identity.
        A=np.tile(bx,n)-np.repeat(ax,m)
        B=np.repeat(ay,m)-np.tile(by,n)
        C=np.kron(ay,bx)-np.kron(ax,by)
        def gram(f):return X.conj().T@(f[:,None]*X)
        Mall=gram(A)*(rr[:,None]+rr)+gram(B)*(z[:,None]+z)+gram(C)
        mask=(abs(rr[:,None]-rr)+abs(z[:,None]-z))>1.e-10
        assert np.max(abs(Mall[mask]),initial=0.)<1.e-6
        K=1./(rr[:,None]+rr)
        assert np.linalg.eigvalsh(K).min()>-1.e-10
        Btest=herm(len(rr))
        assert np.linalg.norm(K*Btest,2)<1/(2*min(rr))+1.e-10
        R=Mall*K/(2*d)-G
        assert np.linalg.norm(R,2)<.1*np.linalg.norm(G,2)
    assert perturb<.05 and residual<1.e-11 and frame<2.
    print(f'd={d:.6g} r={r:.2g} mode={mode} roots residual={residual:.3g} Lipschitz deviation={perturb:.3g} frame [{lo:.8g},{frame:.8g}]')
    # Quadrature of the operator density for two small windows over u,v.
    a=delta
    b=.78*delta
    R=np.zeros((n*m,n*m),dtype=complex)
    x=(np.arange(40)+.5-20.)/20
    A0,C0=10*(a+r),10*(a+r)
    for u in x*A0:
        for v in x*C0:
            (l,U),(t,V)=solve([u,v])
            U=U[:,abs(l+u)<=a]
            V=V[:,abs(t+v)<=b]
            R+=np.kron(U@U.conj().T,(V@V.conj().T).conj())
    val=np.linalg.eigvalsh(R).max()*A0*C0/(a*b*40**2)
    print('     grid estimate of joint spectral integral / (4uv)',val)
    assert val<20.


def averaging():
    # Numerical integration in a longitudinal parameter and a moving test matrix.
    n=21
    M=.003*herm(n)
    p=rng.uniform(.94,1.06,n)
    q=rng.uniform(-.14,.14,n)
    M+=np.diag(p**2+q**2-1.)
    K=herm(n)
    L=herm(n)
    for u,v in [(.003,.023),(.00075,.04),(.012,.05)]:
        proj=np.zeros_like(M)
        sq=nrm=0.
        for x in np.linspace(-.1,.1,5000,endpoint=False):
            l,X=eigh(M+np.diag(2*p*x+x*x))
            Y=X[:,abs(l)<=u]
            proj+=Y@Y.conj().T
            Z=K*np.sin(x/v)+L*np.cos(x/v)
            Z1=K*np.cos(x/v)-L*np.sin(x/v)
            nrm+=np.linalg.norm(Z)**2+np.linalg.norm(Z1)**2
            sq+=np.linalg.norm(Y.conj().T@Z)**2
        val=.2/5000*np.linalg.eigvalsh(proj).max()/u
        assert val<4 and sq*v<u*nrm*5
        print(f'longitudinal u={u:.4g}, v={v:.5g} measure/u={val:.6g}, moving norm ratio={sq*v/(u*nrm):.5g}')


def geometry():
    # Verify the small transverse-radius alternative by direct sampling.
    for delta in [1.e-20,1.e-24,1.e-32]:
        r=delta**(4/7)
        for d in [.001,.1,.7,.99,1.,1.4,1.93,2.]:
            if d<10000*r:continue
            rho=rng.uniform(0,1000*r/d,1000)
            z=-(d/2)+rng.uniform(-18,18,1000)*r/d
            ix=(np.abs(z*z+rho*rho-1.)<18*r)
            if ix.any():assert d>1 and min(abs(z[ix]))>.8
    print('small transverse-radius alternative passed')
    # Explicit constants for the one-parameter and joint estimates.
    assert 2*1.e5*(4+144)*(pi**3)/2<1.e9
    assert 10*(1/10000+6/2000)<.05
    assert (16*2+2*16*2+2*100)/(2*2*1000)<.1
    print('constants checks passed')


if __name__=='__main__':
    for d in (.032,.44,1.,1.6,1.989):
        for mode in [0,1,2]:
            example(d,1.e-6,5,4,3.e-7,mode)
    averaging()
    geometry()
