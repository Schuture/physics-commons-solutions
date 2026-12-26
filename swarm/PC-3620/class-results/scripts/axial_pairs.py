"""Tangency in the axial spectral variables and its effect on phase kernels.
d rescales the axial coordinate in the WKB solve."""
from axial_phase import Axial,np,norm,op
from scipy.linalg import eigh
rng=np.random.default_rng(962301)
def psi(a,b,Q,d):
    x=a*a;y=b*b
    return Q**2*(1-Q**2/4)/d**2-Q**2*(x+y)/2-d*d*(x-y)**2/4
def pair():
    d=.075;Q=np.sqrt(4-d*d)
    A=Axial(size=256)
    def points(t,v,opposite=True):
        # t denotes Psi/d**2, v denotes a+b (opposite) or a-b (same)
        w2=(Q*Q*(1-v*v)-4*t)/(Q*Q+d*d*v*v)
        w=np.sqrt(np.maximum(w2,0))
        if opposite:return .5*(v+w),.5*(v-w)
        return .5*(w+v),.5*(w-v)
    def kernel(a,b,opp):
        # f_a times f_b or its conjugate
        def f(z):
            B,F,*_=A.build(z)
            return F*np.exp(1j*B[:,None]*A.x)
        return f(a)*(f(b) if opp else f(b).conjugate())
    for s in [0.,.015,-.013]:
        for opp in [True,False]:
            end=np.sqrt(1-4*s/Q**2)
            v=np.linspace(.89*end,end,211) if opp else np.linspace(-.49,.49,281)
            a,b=points(s,v,opp)
            if opp:a[-1]=b[-1]=.5*end
            assert np.max(abs(psi(a,b,Q,d)-s))<1.e-11
            k=A.riccati(a)[0].real+(1 if opp else -1)*A.riccati(b)[0].real
            dy=np.diff(k,axis=0)/np.diff(v)[:,None]
            M=kernel(a,b,opp)*np.sqrt(np.diff(v)[0]/(A.M*A.h))
            o=op(M)
            print('sigma',s,'opposite',opp,'slope %.4g..%.4g TT* norm %.5g'%(np.min(dy),np.max(dy),o*o))
            assert np.max(abs(dy-1))<.1 and o<2
    # All orientations tested, one axial packet with frequency very close to 1 in rescaled units.
    a=np.linspace(.165,.82,240)
    B,F,*_=A.build(a)
    m=np.exp(-1j*A.x)*( .8+.2*np.sin(3*A.t))
    F=F*np.exp(1j*B[:,None]*A.x)
    weight=psi(a[:,None],a,Q,d)
    for opp in (True,False):
        c=(F*m)@(F if opp else F.conjugate()).T
        sq=abs(c)**2*(np.diff(a)[0]/(A.M*A.h))**2
        mass=norm(m)**2*2*np.pi/(A.M*A.h)
        for s in (1.e-2,1.e-3,1.e-4,1.e-5):
            rate=sq[abs(weight)<s].sum()/(mass*np.sqrt(s))
            h=(sq/np.sqrt(abs(weight)+s)).sum()/mass
            print('opposite',opp,'s',s,'sublevel /sqrt(s) %.4g weighted %.4g'%(rate,h))
            assert h<10 and rate<10
    for d in (.01,.075):
        e=rng.uniform(-.0001,.6,50000)
        f=rng.uniform(-.0001,.6,50000)
        r=rng.uniform(1,1.01,len(e))
        w=(r*d)**2
        Q=np.sqrt((2+w*rng.uniform(-.0001,.0001,len(e)))**2-w)
        sig=Q**2*(1-Q**2/4)/d**2-Q**2*(e+f)/2-d*d*(e-f)**2/4
        mask=abs(sig)<.001
        assert np.all((e[mask]+f[mask]<.53)&(e[mask]+f[mask]>.48))
        mask&=np.minimum(e,f)<.03
        print('small sides',sum(mask),'max axial sum %.4f'%np.max(np.sqrt(np.maximum(e[mask],0))+np.sqrt(np.maximum(f[mask],0))))
        assert np.max(np.sqrt(np.maximum(e[mask],0))+np.sqrt(np.maximum(f[mask],0)))<.91
def spectral():
    # One Bragg transfer, nearly double axial root. Compare the
    # regularized discriminant with its free counterpart. Test a buffered spectral product.
    A=Axial(size=768,h=.006,eps=.003); d=.09
    Q=np.sqrt(4-d*d)
    z=A.h*(np.arange(-220,221)+.231)
    q=z[:,None]-z
    H=np.diag(z*z)-A.eps*A.fU[np.rint(q/A.h).astype(int)%A.M]
    M=(abs(q-167*A.h)<1.e-8).astype(float)
    x,Z=eigh(H)
    inp=np.abs(x-.25)<.04
    low=x<.03
    high=x<.53
    leak=op(Z[:,low].conjugate().T@M@Z[:,high])
    print('buffered walk leakage %.3g'%leak)
    assert leak<2.e-9
    for val,basis,name in [(x,Z,'layered'),(z*z,np.eye(len(z)),'free')]:
        c=abs(basis.conjugate().T@M@basis)**2
        w=Q**2*(1-Q**2/4)/d**2-Q**2*(val[:,None]+val)/2-d*d*(val[:,None]-val)**2/4
        for s in (.01,.0001,.000001):
            print(name,s,'sublevel/sqrt(s) %.4g weighted %.4g'%(c[abs(w)<s].sum()*A.h/np.sqrt(s),(c/np.sqrt(abs(w)+s)).sum()*A.h))
    beta=abs(z)
    take=(beta>.21)&(beta<.88)
    a=beta[take].copy()
    for _ in range(8):a+=beta[take]-A.build(a)[0]
    B,F,*_=A.build(a)
    F[z[take]<0]=F[z[take]<0].conjugate()
    ft=np.fft.fft(F,axis=1)/A.M
    T=ft[np.arange(sum(take)),np.rint((z[:,None]-z[take])/A.h).astype(int)%A.M]
    L=abs(a*a-.25)<.06
    ratio=norm(Z[:,inp].conjugate().T@M@Z[:,inp])/norm(T[:,L].conjugate().T@M@T[:,L])
    print('spectral HS ratio to enlarged free windows %.4g'%ratio)
    assert ratio<2
if __name__=='__main__':
    pair()
    spectral()
    print('PASS')
