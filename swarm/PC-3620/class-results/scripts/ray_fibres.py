"""Tests of finite-time filters, Bloch trace estimates and the transverse lift."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import block_diag
rng=np.random.default_rng(2354)
def b(z):
    return 2*np.sinc(z/(16*np.pi))**64
def g(z):
    return (1-z*z)*np.sinc(2*z/np.pi)**64
def filt():
    z=np.linspace(-20,20,100001)
    assert np.min(b(z)[abs(z)<=1])>1
    assert np.max(g(z)-(abs(z)<1))<1.e-10
    assert np.trapezoid(g(z),z)>.05
    print('filters min b on core %.5g   integral g %.5g'%(np.min(b(z)[abs(z)<=1]),np.trapezoid(g(z),z)))
    for d in [.01,.08,.13]:
        t=d*d
        w=.22
        q=.6
        S=np.array([[.2,.1,.4j],[.1,.16,.4],[-.4j,.4,-.7]])
        A=np.diag([-w,.02,w])
        H=A-d*S
        E,V=eigh(H)
        epsilon=d**5
        M=epsilon*S
        # A trial kernel e^{-isH}+s*t M. Check a residual estimate by
        # integrating over the time cube for an even elementary filter.
        N=500
        u=np.linspace(-1,1,2*N+1)
        v=(1-u*u)**6
        v=v/np.trapezoid(v,u)
        vp=(-12*u*(1-u*u)**5)/np.trapezoid((1-u*u)**6,u)
        phase=np.exp(-1j*u*q)
        err=(np.trapezoid(v*u*phase,u))*M
        # Test (H err) via integration by parts with the defect.
        R=1j*t*M[None,:,:]-(u[:,None,None]*H@M)
        comp=(-1j*t*np.trapezoid(((vp-1j*q*v)*u*phase)[:,None,None]*M,u,axis=0)
              -np.trapezoid(R*(v*phase)[:,None,None],u,axis=0))
        assert norm(comp-H@err)<1.e-11
        assert norm(H@err)<epsilon
    print('integrated graph error identity PASS')
def potential(m,pairs):
    P=np.array(m)
    M=np.zeros((len(m),len(m)),complex)
    D={(a,b,c):i for i,(a,b,c) in enumerate(P)}
    for i,p in enumerate(P):
        for v,c in pairs:
            j=D.get(tuple(p+v))
            if j is not None: M[j,i]+=c; M[i,j]+=np.conj(c)
    return M
def case(step,d,N,m):
    p0=np.stack(np.meshgrid(*([np.arange(-m,m+1)]*3)),axis=-1).reshape(-1,3)
    p0=p0[norm(p0,axis=1)*step<=1.72]
    D=potential(p0,[((1,1,0),.10+.02j),((1,0,1),-.14j),((1,0,0),.19)])
    V=potential(p0,[((0,0,int(round(2./step))),.22j),
         ((int(round(1.85/step)),1,-1),-.20),((0,1,int(round(1./step))),.065j)])
    t=.035
    stats=[]
    for i in range(N):
        p=p0*step+rng.uniform(-step/2,step/2,size=(1,3))
        f=(p*p).sum(axis=1)-1
        msk=abs(f)<.73
        chi=np.maximum(0,np.minimum(1.,1.5-2.2*abs(f)))
        A=np.diag(f)-d*D
        E,Q=eigh(A)
        L=t; J=2*t
        B=b(E/L); C=b(E/J)
        z=abs(Q.conj().T@V@Q)**2
        val=np.sum(z*(abs(E[:,None])<L)*(abs(E[None,:])<J))
        val0=np.sum(z*(B[:,None]*C[None,:]))
        assert val<val0+1.e-8
        app=np.sum(g(E/L)*np.sum(abs(chi[:,None]*Q)**2,axis=0))
        free=np.sum(g(f/L)*chi**2)
        count=(abs(E)<L).sum()
        assert app<=count+1.e-9
        test=np.sum(z/(abs(E[:,None])+t)/(abs(E[None,:])+t))
        if i<6:
            # Electric projection and both directions of the intertwining
            p1=p[msk]/norm(p[msk],axis=1)[:,None]
            G=block_diag(*[np.linalg.svd(x[None,:])[2][1:].T for x in p1])
            C0=np.repeat(np.eye(len(p))[:,msk],3,axis=0).reshape(len(p),3,-1)
            # full set of three physical coordinates and two kept per site
            T=np.kron(np.diag(chi)[:,msk],np.eye(3))@G
            H=G.conj().T@np.kron(A[np.ix_(msk,msk)],np.eye(3))@G
            U=np.kron(A,np.eye(3))
            err=norm(T@H-U@T,2)
            assert err<6*d*step
            e,Q0=eigh(H)
            Q1=np.kron(Q,np.eye(3)); E1=np.repeat(E,3)
            mat=Q1.conj().T@T@Q0
            W=np.sqrt(abs(E1)+t)[:,None]*mat/np.sqrt(abs(e)+t)
            assert norm(W,2)<1+5*err/t
            tr0=np.sum(abs(mat[abs(E1)<t/4])**2)
            tr1=np.sum(np.sum(abs(Q[:,abs(E)<t/4]*chi[:,None])**2,axis=0))
            assert abs(tr0-2*tr1)<1.e-8
            high=norm(mat[abs(E1)<t/4][:,abs(e)>=t])**2
            assert high<=tr0/8+2*(abs(E1)<t/4).sum()*err**2/t**2+1.e-10
        stats.append([count,app,free,val/L/J,val0/L/J,test])
    avg=np.mean(stats,axis=0)*step**3
    print('step',step,'delta',d,'mean count/t, signed/t, signed free/t, projected interaction, majorant, weighted HS2')
    print(np.round(avg/np.array([t,t,t,1.,1.,1.]),6))
    assert avg[0]>t and avg[1]>.1*t and avg[4]<200
if __name__=='__main__':
    filt()
    for params in [(.57,.13,90,4),(.45,.075,42,4),(.38,.04,26,5)]:
        case(*params)
    print('PASS')
