"""Geometry, displacements and volume factors for radial Fourier sets."""
from cap_geometry import core,H,unit,np,norm
rng=np.random.default_rng(98604)
def rect():
    lo=1.e6
    for h in [.004,.002,.0002]:
        corners=np.array([[-.5,-.5],[.5,-.5],[.5,.5]])
        C=rng.uniform(-.99,.99,2)
        d,t,m=core(C+h*corners,unit(H(C)),h)
        X=C+rng.uniform(-h/2,h/2,(20000,2))
        X=X[(unit(H(X))@d.T>=t).all(axis=1)]
        W=X[:len(X)//2]
        Z=X[-len(W):]
        Y=.5*(W+Z)
        f=H(Y)@d.T-norm(H(Y),axis=1)[:,None]*t
        c=f.min(axis=1)/norm(W-Z,axis=1)**2
        lo=min(lo,min(c))
        assert len(c)>50
        assert min(c)>.01
        u=np.array([.205,.975])
        V=Y+.0005*(norm((W-Z)*u,axis=1)**2)[:,None]*unit(rng.normal(size=Y.shape))/u
        assert np.min(unit(H(V))@d.T-t)>-1.e-14
    print('planar core min scaled midpoint slack %.5g'%lo)
def jitter():
    # Integrate jointly, changing transverse coordinates by the narrowest box
    # centre and the differences of the others. The centre density is bounded
    # using the support, never the reciprocal of a tiny intersection length.
    n=140000
    l=.11
    for D in ([.03,.015],[.2,.1,.012,.006],[.45,.225,.03]):
        h=.07*np.array(D)
        s=rng.uniform(-l,l,(n,1,2))
        u=rng.uniform(-1,1,(n,len(h),2))*h[None,:,None]
        b=u-s
        bot=np.maximum(-l,np.max(-h[None,:,None]-b,axis=1))
        top=np.minimum(l,np.min(h[None,:,None]-b,axis=1))
        assert np.min(top-bot)>=0 and (top-bot).max()<2*min(h)+1.e-15
        assert np.max(abs(b[:,-1,:]))<l+h[-1]
        q=norm(b[:,:-1,:]-b[:,[-1],:],axis=-1)/(h[:-1]+h[-1])
        assert q.max()<1.415
        # test Fubini on a function of shift with fixed b
        p=.5*(bot+top)
        x=np.mean(np.sin(13*s[:,:,0])+np.cos(29*s[:,:,1]))
        y=np.mean(np.sin(13*p[:,0])*np.sinc(13*(top[:,0]-bot[:,0])/(2*np.pi))+
                  np.cos(29*p[:,1])*np.sinc(29*(top[:,1]-bot[:,1])/(2*np.pi)))
        assert abs(x-y)<.001
        print('overlap min/typical',np.min((top-bot)/(2*h[-1])),'joint avg diff %.5g'%abs(x-y))
def anti():
    for l in [.04,.006,.0001]:
        n=80000
        s0=rng.uniform(-.001,.001,(n,2))
        t=unit(rng.normal(size=(n,2)))
        x=(.49+1.1*rng.random((n,1)))*l*t
        p=x-s0
        q=p+.00001*l*rng.uniform(-1,1,(n,2))
        s1=s0+.0004*l*rng.uniform(-1,1,(n,2))
        p0=p+.004*l*rng.uniform(-1,1,(n,2))
        q0=q+.004*l*rng.uniform(-1,1,(n,2))
        v=np.sum((p0+s1)*t,axis=1)
        w=np.sum((q0+s1)*t,axis=1)
        d=4*(rng.uniform(.97,1.03,n)*w+rng.uniform(.97,1.03,n)*v)
        assert min(d)>2*l
        print('d %.4g min anti det/d %.6g'%(l,min(d)/l))
def arc():
    mx=0.
    for m in range(500):
        Q=10**rng.uniform(-7,-1)
        h=10**rng.uniform(-5,-.1)
        L=10**rng.uniform(-4,-1.7)*Q
        J=10**rng.uniform(-4,-1.7)*Q
        b=1+rng.uniform(-L,L)
        c=1+rng.uniform(-J,J)
        T=(b-c+Q*Q)/(2*Q)
        rad=np.sqrt(b-T*T)
        assert rad>.97
        Y=unit(rng.normal(size=3))
        r=unit(np.cross(Y,np.array([1.,0.,0.])))
        z=np.cross(Y,r)
        w=np.linspace(0.,2*np.pi,4001,endpoint=False)
        circ=T*Y+rad*(np.cos(w)[:,None]*r+np.sin(w)[:,None]*z)
        e=unit(circ[0]+h*rng.uniform(-1,1,3))
        good=(norm(np.cross(circ,e),axis=1)<=2*h)
        rat=(good.sum()-2)*2*np.pi/(len(w)*h)
        mx=max(mx,rat)
        assert rat<100
    print('largest measured azimuth length/d (minus mesh allowance) %.5g'%mx)
def area():
    # Bound of the facing-band intersection divided by normal separation.
    for d in [.1,.01,.001]:
        X=rng.uniform(-d,d,(500000,2))
        for Q in [d, .1*d,.01*d,.001*d]:
            a=unit(rng.normal(size=2))
            mass=np.mean((X@a>=0)&(X@a<Q))*(2*d)**2
            assert mass<4*d*Q
    # Integral of a small random transverse collar in a piece of size d
    for b in [1.e-3,.01,.1]:
        x=rng.uniform(0,1,(300000,2))
        q=rng.uniform(-b,b,2)
        rate=np.mean(np.any((x+q<0)|(x+q>1),axis=1))
        assert rate<4*b
    print('collar and normal-height tests PASS')
if __name__=='__main__':
    rect()
    jitter()
    anti()
    arc()
    area()
    print('PASS')
