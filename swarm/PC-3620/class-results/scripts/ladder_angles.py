"""Explore gradient, Hessian and frequency drift in the Abel angles.
Uses stable interpolation in the normalized gap basis.
"""
from ladder_calculus import np,grid,nodes,pairlog,roots
from scipy.linalg import norm
from scipy.integrate import solve_ivp
rng=np.random.default_rng(378250)
def mag(a,b,mu,z):
    d=mu[...,None]-z
    x=(mu[...,None]-a)*(mu[...,None]-b)
    j=np.arange(len(a))
    d[j,j]=x[j,j]=1.
    return np.exp(np.sum(np.log(abs(d))-.5*np.log(abs(x)),axis=-1))/np.sqrt(mu)
def angles(a,b):
    M=len(a)
    j=np.arange(M)
    z,C,_,_=roots(a,b,0.,28,extra=True)
    l,_=pairlog(nodes(a,b,28),a,b,z)
    p=2*np.pi*np.exp(l).mean(axis=1)
    F=(np.eye(M)-C.T)*p[None,:]
    nu=np.linalg.solve(F,np.full(M,2.))
    half=(b-a)*.5
    def state(phi):
        mu=(a+b)*.5+half*np.cos(phi)
        D=mu[:,None]-z
        num=mag(a,b,mu,z)
        speed=2/mag(a,b,mu,mu)
        D[j,j]=1.
        A=(num[:,None]*(mu-z)[:,None]/D)
        A[j,j]=num
        A=np.linalg.solve(A.T,F)
        dot=-half*np.sin(phi)
        rate=dot*speed
        grad=-2*dot@A
        B=2*A/speed[:,None]
        D=mu[:,None]-mu
        W=1/(D+np.eye(M))-np.eye(M)
        T=np.sum(W,axis=1)
        X=mu[:,None]-a
        Y=mu[:,None]-b
        X[j,j]=Y[j,j]=np.inf
        L=.5/mu+.5*np.sum(1/X+1/Y,axis=1)-T
        acc=-half*np.cos(phi)*speed**2+rate*(L*rate+W@rate)
        r=-acc+2*rate*(W@rate)
        Hess=.5*B.T@(r[:,None]*B)
        return -np.sum((b-a)*np.cos(phi)),A,grad,Hess,nu,speed
    return state
def test(a,b):
    M=len(a)
    eval0=angles(a,b)
    phi=rng.uniform(-np.pi,np.pi,M)
    f,A,grad,H,nu,speed=eval0(phi)
    step=rng.normal(size=M)
    def path(t,y):
        return eval0(y)[1]@step
    def end(dt):
        sol=solve_ivp(path,(0.,dt),phi,rtol=1.e-11,atol=1.e-12,method='DOP853')
        return eval0(sol.y[:,-1])
    h=1.e-5
    p,q=end(h),end(-h)
    ge=abs((p[0]-q[0])/(2*h)-grad@step)
    he=norm((p[2]-q[2])/(2*h)-H@step)/norm(H@step)
    le=norm(A@nu-speed)
    print('M',M,'gradient error %.4g Hessian rel error %.4g velocity error %.4g'%(ge,he,le))
    assert ge<1.e-6 and he<1.e-6 and le<1.e-10
def examine(M):
    g,a,b=grid(M,.162)
    eval0=angles(a,b)
    f=[]
    h=[]
    v=[]
    mat=[]
    for _ in range(64):
        val,A,G,H,nu,speed=eval0(rng.uniform(-np.pi,np.pi,M))
        h.append(-H/(4*np.pi**2*g))
        f.append(val/g)
        v.append(G/(2*np.pi*g))
        mat.append(norm(A,2)/(2*np.pi))
    f,h,v=map(np.array,(f,h,v))
    hdiag=np.trace(h,axis1=1,axis2=2)
    print('M %3d mean gradient RMS %.4f median ||dphi/dy||/(2pi) %.4g RMS(Q/g)/sqrtM %.4f relErr(trace approx) %.4f corr %.4f'%(
        M,norm(v)/np.sqrt(v.size),np.median(mat),np.std(f)/np.sqrt(M),np.std(f-hdiag)/np.std(f),np.corrcoef(f,hdiag)[0,1]))
    for length in [2,4,8,16]:
        if length>M:continue
        K=np.maximum(0,1.-abs(np.arange(M)[:,None]-np.arange(M))/length)
        est=np.einsum('jk,rjk->r',K,h)
        print('  covariance length %d rel error %.4f corr %.4f'%(length,np.std(f-est)/np.std(f),np.corrcoef(f,est)[0,1]))
    d=np.arange(M)[:,None]-np.arange(M)
    for k in (1,5,10,20,40):
        if 2*k>=M:continue
        B=h[:,(d>=k)&(d<2*k)]
        print('  distance %2d..%2d  k x rms H %.5g'%(k,2*k-1,k*norm(B)/np.sqrt(B.size)))
    # extreme states, where a random gradient assumption is least justified
    for phi in [np.zeros(M),np.r_[np.zeros(M//2),np.full(M-M//2,np.pi)],np.full(M,.5*np.pi)]:
        val,A,G,H,nu,speed=eval0(phi)
        print('  stress Q %.4g ||A||/(2pi) %.4g ||H||/(4pi^2 g) %.4g'%(val,norm(A,2)/(2*np.pi),norm(H,2)/(4*np.pi**2*g)))
if __name__=='__main__':
    for M in (4,12,50):
        g,a,b=grid(M,.162)
        test(a,b)
    for M in (8,32,100,256):examine(M)
    print('PASS finite-difference checks')
