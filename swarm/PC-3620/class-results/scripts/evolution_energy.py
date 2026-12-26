"""Endpoint stability and flux in the energy-averaged velocity argument."""
from evolution import np,norm,eigh,rng,herm
from scipy.integrate import quad
def endpoint(d,delta):
    w=[0,2,np.pi,4*np.pi/3][d]
    for E in (.25,.45,.75):
        den=lambda z:d*w*z**(d/2-1)/2
        a,b,c=E-delta,E,E+delta
        err=sum(quad(lambda z:min(1,(delta/(z-E))**2)*den(z),l,r,epsabs=1.e-12)[0] for l,r in [(0,a),(a,b),(b,c),(c,5.0625)])
        assert 4*err<300*delta and w*E**(d/2)-8*err>.4
        print('d',d,'E',E,'endpoint error/delta %.5g retained %.5g'%(4*err/delta,w*E**(d/2)-8*err))
def derivatives(n):
    p=rng.uniform(-.9,.9,n)
    V=np.diag(2*p)
    B=np.diag(p*p)-.036*herm(n)
    def data(x):
        e,U=eigh(B+x*V+x*x*np.eye(n))
        y=U.conj().T@V@U
        return e,y
    pos=[]
    t=.004
    for x in np.linspace(-.25,.25,24):
        e,C=data(x)
        gap=e[None,:]-e[:,None]
        hi=np.sum(abs(C)**2*(abs(gap)>=2*t))
        loss=0
        for m in range(1,n):
            if e[m]-e[m-1]<=2*t:continue
            rate=2*np.sum(abs(C[:m,m:])**2/gap[:m,m:])
            loss+=(e[m]-e[m-1]-2*t)*rate
            dx=1.e-7
            num=-(np.trace(data(x+dx)[1][:m,:m])-np.trace(data(x-dx)[1][:m,:m])).real/(2*dx)
            assert abs(num-rate)<2.e-5
        assert loss<=hi+1.e-12
        pos.append(loss/hi)
    print('n',n,'energy integral/jump mass range',min(pos),max(pos))
def scalar():
    # Check a 1D deep interval and decay of the velocity transition density
    # as the time cutoff is reduced. 2 shifted plane waves meet near k=0.
    t=.016
    b=1.4; delta=.08
    z=b*(np.arange(-1,1)+.5)
    a=np.diag(z*z)-.5*delta*np.array([[0.,1.],[1.,0.]])
    V=2*np.diag(z)
    s=np.linspace(-.25,.25,3001)
    e,U=eigh(a+s[:,None,None]*V+s[:,None,None]**2*np.eye(2))
    gap=e[:,1]-e[:,0]
    I=[e[:,0].max()+t,e[:,1].min()-t]
    assert I[0]<I[1]
    B=U.transpose(0,2,1)@V@U
    deriv=2*abs(B[:,0,1])**2/gap
    flux=np.trapezoid(deriv,s)
    assert abs(flux-(B[0,0,0]-B[-1,0,0]))<1.e-7
    ratio=(I[1]-I[0])*flux/np.trapezoid(deriv*gap,s)
    print('1D test deep window',float(I[0]),float(I[1]),'flux %.6g avg ratio %.6g'%(flux,ratio))
    assert ratio<1
if __name__=='__main__':
    for d in (1,2,3):endpoint(d,1.e-4)
    derivatives(9)
    derivatives(19)
    scalar()
    print('PASS')
