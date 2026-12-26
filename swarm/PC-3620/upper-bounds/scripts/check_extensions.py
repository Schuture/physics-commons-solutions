#!/usr/bin/env python3
"""2D transverse extension, periodic traces, moving-centre estimates and Fourier products."""
import os
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from math import pi,sqrt
import scipy.linalg as la
rng=np.random.default_rng(363264)
stats={}
def check(k,a,b,tol=2e-11):
    assert a<=b+tol*max(1.,abs(b)),(k,a,b)
    n,m=stats.get(k,(0,0.))
    stats[k]=(n+1,max(m,a/b if b else 0.))
def eq(k,a,b,tol=2e-10):
    check(k,la.norm(a-b),tol*max(1.,la.norm(a),la.norm(b)),0)
def adj(A):
    return A.conj().T
def tr1(A):
    return la.svdvals(A).sum()
def unitary(n):
    return la.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
def d(p):
    return np.sqrt(1-(p*p).sum(axis=-1))
def grad(p):
    return -p/d(p)[...,None]
def chi(t):
    return np.prod(np.cos(.5*pi*np.clip(t,-1.,1.))*(abs(t)<=1.),axis=-1)
def clip(t):
    w=(t+4)%8-4
    y=np.clip(abs(w)-2,0,1.)
    return w*(1-y**3*(10-15*y+6*y**2))
def dclip(t):
    w=(t+4)%8-4
    y=np.clip(abs(w)-2,0,1.)
    return (1-y**3*(10-15*y+6*y**2))-abs(w)*30*y**2*(1-y)**2
def d2clip(t):
    w=(t+4)%8-4
    y=np.clip(abs(w)-2,0,1.)
    return -(2*np.sign(w)*30*y**2*(1-y)**2+w*60*y*(1-y)*(1-2*y))
def ext(p,A,H,h):
    return A+H+h*clip((p-A-H)/h)
def de(p,A,H,h):
    b=ext(p,A,H,h)
    return d(b)+np.sum(grad(A)*(p-b),axis=-1)
def me(p):
    dd=d(p)
    f=(np.eye(2)-p[...,None,:]*p[..., :,None]/(1+dd)[...,None,None])
    R=np.concatenate([f,-p[...,None,:]],axis=-2)
    return R/np.sqrt(2*dd)[...,None,None]
def points(n,R):
    t=rng.random(n)*2*pi
    v=(rng.random(n)**.1)*R
    return v[:,None]*np.stack((np.cos(t),np.sin(t)),axis=-1)
def gp(p,u):
    # second derivative along u
    return -(u+(p*(p*u).sum(axis=-1)[...,None])/(d(p)**2)[...,None])/d(p)[...,None]
def moving():
    n=16000
    t=rng.uniform(-20,20,(n,2))
    i=np.arange(-2,4)
    j=np.stack(np.meshgrid(i,i),axis=-1).reshape(-1,2)
    l=t-np.floor(t)
    C=chi(l[:,None]-j)
    eq('two-coordinate isometry',(C*C).sum(axis=1),np.ones(n))
    step=points(n,.8)*(10.**rng.uniform(-5,0,(n,1)))
    change=chi((l+step)[:,None]-j)-C
    check('window motion',np.max((change*change).sum(axis=1)/(step*step).sum(axis=1)),64)
    for k,x,c in [(0,clip(t),3),(1,dclip(t),7),(2,d2clip(t),22)]:
        check('clip derivative '+str(k),np.max(abs(x)),c)
    for h in [2**-24,2**-19,1e-4]:
        A=points(n,.78)
        H=h*rng.uniform(-.5,.5,(n,2))
        p=A+H+h*rng.uniform(-2.,2.,(n,2))
        eq('dispersion matches',d(p),de(p,A,H,h),1e-13)
        eq('frame matches',me(p),me(ext(p,A,H,h)),1e-13)
        u=points(n,2.)*(10.**rng.uniform(-7,2,(n,1)))
        # coordinates and transfers independent
        p=A+H+h*t
        q=ext(p+u,A,H,h)
        y=ext(p,A,H,h)
        nrm=la.norm(u,axis=-1)
        e=u/nrm[:,None]
        x=grad(q)-grad(y)+gp(A,u-q+y)
        check('alpha detuning lower slope',.5,np.min(-(x*e).sum(axis=-1)/nrm))
        check('alpha detuning error',np.max(la.norm(x-gp(A,u),axis=-1)/nrm),2**14*h)
        def gp1(w):
            return grad(A)+dclip((w-A-H)/h)*(grad(ext(w,A,H,h))-grad(A))
        check('phase derivative bound',np.max(la.norm(gp1(p+u)-gp1(p),axis=1)/nrm),2**14)
        check('frame transfer error',np.max(la.norm(me(q)-me(y),axis=(1,2))/nrm),2**12)
        v=rng.integers(-8,8,(n,2))*(8*h)
        eq('periodic momenta',q,ext(p+u+v,A,H,h),1e-13)
        eq('affine period',de(p+u+v,A,H,h),de(p+u,A,H,h)+(grad(A)*v).sum(axis=-1))
        # common second shift contours, kinetic part
        for sign in [1,-1]:
            for ph in [1.e-5,.001,.1,.8]:
                a=min(h,ph*2**-20)
                z=points(n,.25)
                w=sign*z+points(n,.5)*ph
                w+=(w-sign*z)/np.maximum(la.norm(w-sign*z,axis=1)[:,None],1e-15)*ph*.4
                pick=(la.norm(w,axis=1)<.78)
                W,Z=w[pick],z[pick]
                b=-grad(W)+sign*grad(Z)
                unit=b/la.norm(b,axis=1)[:,None]
                tr=a*(rng.uniform(-1,1,(len(W),1))*np.stack([unit[:,1],-unit[:,0]],axis=-1)+
                      2*np.exp(1j*rng.uniform(0,pi,(len(W),1)))*unit)
                # the clipped arguments can roam over a whole period
                W1=W+tr+a*clip(t[:len(W)])
                Z1=Z+tr+a*clip(t[-len(W):])
                pder=(-grad(W1)+sign*grad(Z1))
                check('second shift contour',.125,((pder.real*unit).sum(axis=-1)/ph).min())
                check('frame norm on contour',la.norm(me(W1),axis=(1,2)).max(),4.)
def fourier():
    n=128
    m=2*np.pi*np.fft.fftfreq(n)*n
    xy=np.stack(np.meshgrid(m,m,indexing='ij'),axis=-1)
    base=np.stack(np.meshgrid(np.arange(n),np.arange(n),indexing='ij'),axis=-1)/n
    for rep in range(70):
        h=10.**rng.uniform(-4,-2)
        R=h*10.**rng.uniform(-2,2)
        period=8 if R>=h else 4
        k=base*period-period*.5
        y=points(1,.4)
        dphi=2*pi/8
        fun=lambda p:np.exp(1j*dphi*(p[...,0]-2*p[...,1])/h)+.6*np.cos(3*dphi*p[...,0]/h)
        if R<h:
            t=np.clip(abs(k)-1,0,1.)
            cut=np.prod((1-t*t*(3-2*t)),axis=-1)
            rat=R
        else:
            cut=1.
            rat=h
        values=cut*(fun(y)-fun(y-rat*k))
        coeff=np.fft.fft2(values)/(n*n)
        check('2D Fourier coefficient sum',abs(coeff).sum(),200*min(1.,R/h))
        idx=rng.integers(n//4,3*n//4,2)
        x=idx/n
        val=np.sum(coeff*np.exp(1j*(xy*x).sum(axis=-1)))
        q=idx*(period/n)-period*.5
        eq('product exchange reconstruction',val,fun(y)-fun(y-rat*q))
        check('Fourier H2 to l1',np.sum(abs(coeff)),10*la.norm(coeff*(1+(xy**2).sum(axis=2)/(2*pi)**2)))
def repeated():
    # ring of N momentum periods with wraparound. Average trace over periods.
    # The physical strip may be wider than one period and successive images overlap.
    for rep in range(50):
        N=7
        L=8
        m=N*L
        n=11
        copies=n+1
        nt=copies*m
        X=np.arange(n)+.37
        windows=np.array([chi((X-j)[:,None]) for j in range(copies)])
        V=unitary(n)
        # unitaries on each extension are block circulant for period-shifts
        W=np.fft.fft(np.eye(N),axis=0)/np.sqrt(N)
        F=np.kron(W,np.eye(L))
        U=np.array([adj(F)@la.block_diag(*(unitary(L) for k in range(N)))@F for j in range(copies)])
        J=np.zeros((copies,m,N,n),dtype=complex)
        for i in range(N):
            for b in range(n):
                J[:,(b+i*L)%m,i,b]=windows[:,b]
        W_U=np.einsum('jxy,jyir->jxir',U,J)
        diff=W_U-J@V
        mat=J.reshape(nt,N*n)
        eq('repeated isometry',adj(mat)@mat,np.eye(N*n))
        A=diff.reshape(nt,N*n)
        eq('unfolded squared norm',la.norm(A)**2/N,la.norm(diff[:,:,0,:])**2)
        check('periodic two-norm to trace',la.norm(A)**2/N,2*tr1(A)/N)
        check('periodic trace CS',tr1(A)/N,sqrt(n)*la.norm(A)/sqrt(N))
        B=la.block_diag(*U)
        R=la.block_diag(*([V]*N))
        c=4
        check('telescoping in trace',tr1(np.linalg.matrix_power(B,c)@mat-mat@np.linalg.matrix_power(R,c))/N,c*tr1(A)/N)
        # split out the trace per period of U-I
        check('first trace comparison',tr1(A)/N,tr1(B-np.eye(nt))/N+tr1(V-np.eye(n)))
        # NOT an equality for trace norm on the restricted rectangular map
        check('trace can increase after restriction',tr1(A)/N,tr1(diff[:,:,0,:].reshape(nt,n)),5e-10)
def powers():
    # Randomized margins, using a range much larger than the precision for actual lattice tests.
    for rep in range(30000):
        S=2.**rng.uniform(-6,300)
        phi=2.**rng.uniform(-180,2)
        e=2.**rng.uniform(-310,-1)
        x=phi*sqrt(S)
        a=e*S**.75
        if x>1:
            k=np.ceil(sqrt(x))
            s=S/k
            trace=k*(e**2*s**1.5+e*sqrt(s/phi))
            check('short time trace gain',trace,2*(a+a*a)*x**(-.25))
            hs=min(sqrt(2*trace),e*sqrt(S**1.5+S/phi))
            check('time interpolation',hs,3*(a+a**(5/6))*x**(-1/24))
        else:
            check('short length HS',e*sqrt(S**1.5+S/phi),2*e*sqrt(S/phi))
if __name__=='__main__':
    moving()
    fourier()
    repeated()
    powers()
    print('Equality ratios are errors divided by tolerances.')
    for name,(n,m) in sorted(stats.items()):
        print(f'{name:42s} n={n:5d} max ratio {m:.8g}')
    print('PASS')
