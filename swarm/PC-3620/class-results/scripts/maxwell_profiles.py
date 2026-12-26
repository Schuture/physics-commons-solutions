"""Tests on the real finite-gap torus, velocity products, analytic data, and constants."""
from ladder_calculus import np,nodes,grid
from scipy.special import logsumexp
from scipy.integrate import solve_ivp
from ladder_demo import rhs
rng=np.random.default_rng(297523)
def concentration():
    m=3
    g,a,b=grid(m,.162)
    U=nodes(a,b,42)
    V=np.meshgrid(*U,indexing='ij')
    S=np.stack([u.ravel() for u in V],axis=1)
    lw=np.zeros(len(S))
    for i in range(m):
        lw-=.5*np.log(S[:,i])
        for j in range(m):
            if j!=i:lw-=.5*np.log((S[:,i]-a[j])*(S[:,i]-b[j]))
            if j<i:lw+=np.log(S[:,i]-S[:,j])
    lw-=logsumexp(lw)
    w=np.exp(lw)
    ratios=[]
    for r in np.r_[np.arange(m)*g,4.,-1.]:
        Z=np.log(abs(r-S)/np.sqrt((r-a)*(r-b))).sum(axis=1)
        c=1/np.minimum(abs(r-a),abs(r-b))
        if r>=0:assert logsumexp(lw+Z)>-1.e-11
        Z-=w@Z
        for t in np.r_[-10.,-.5,.1,3.,17.]:
            ratios.append(logsumexp(lw+t*Z)/(g*g*t*t*(c@c)))
    assert max(ratios)<1.
    print('tilted log mgf maximum ratio %.6g'%max(ratios))
    def law(i,x):
        R=U[i]
        L=-.5*np.log(R)
        for j in range(m):
            if j==i:continue
            L+=np.log(abs(R-x[j])/np.sqrt((R-a[j])*(R-b[j])))
        return np.exp(L-logsumexp(L))
    for _ in range(60):
        x=a+rng.uniform(size=m)*(b-a)
        for i in range(m):
            p=law(i,x)
            for j in range(m):
                if j==i:continue
                y=x.copy()
                y[j]=b[j]
                q=law(i,y)
                k=abs(i-j)
                assert min(np.cumsum(q-p))>=-1.e-13
                assert (q-p)@U[i]<=.34**2/(k*(k-.68))*(y[j]-x[j])+1.e-12
    print('conditional stochastic order PASS')

def profile(m):
    g,a,b=grid(m,.162)
    R=np.arange(m)*g
    z=4*np.exp(2j*np.pi*np.arange(42)/42)
    phi=rng.uniform(-np.pi,np.pi,m)
    S=rhs(a,b)
    def state(phi):
        speed=S(0,phi)
        mu=(a+b)/2+.5*(b-a)*np.cos(phi)
        dmu=-.5*(b-a)*np.sin(phi)*speed
        Q=np.sum(a+b-2*mu)
        A=.5*(dmu/mu).sum()
        J=np.exp(.5*(np.log(1-mu/z[:,None])-.5*np.log(1-a/z[:,None])-.5*np.log(1-b/z[:,None])).sum(axis=1))
        Jd=-.5*J*np.sum(dmu/(z[:,None]-mu),axis=1)
        H=.5*(b-a)/(mu**.5)
        F=speed/(2*np.sqrt(mu))
        signs=dmu/(2*mu)
        assert np.all(abs(signs)<=H*F+1.e-10)
        L=np.log(abs(R[:,None]-mu)/np.sqrt((R[:,None]-a)*(R[:,None]-b))).sum(axis=1)
        assert max(F*np.exp(L))<40
        assert abs(4*np.mean(z*J)-Q)<1.e-10 and min(abs(J))>.5 and max(abs(J))<2
        return Q,-A,J,Jd,F,np.sum(signs**2)
    t=np.arange(-2,3)*1.e-4
    vals=[state(solve_ivp(lambda x,y:S(x,y),(0,u),phi,rtol=1.e-12,atol=1.e-13).y[:,-1]) for u in t]
    Q,w,J,Jd,F,v=vals[2]
    def diff(j):
        return (8*(vals[3][j]-vals[1][j])+vals[0][j]-vals[4][j])/(12.e-4)
    e1=abs(diff(1)-w*w+Q)
    e2=max(abs(diff(3)-(Q-z)*J-z/J**3))
    assert e1<1.e-7 and e2<1.e-7
    out=[]
    for k in range(140):
        if k==0:p=np.where(np.arange(m)<m//2,0.,np.pi)
        else:p=rng.uniform(0,2*np.pi,m)
        q,aa,j,jd,f,y=state(p)
        out.append((abs(q),abs(aa),max(f),y*m/max(1,np.log(m)),max(abs(jd))))
    T=np.array(out)
    print('M',m,'Riccati err %.4g J ODE err %.4g'%(e1,e2))
    print('   random max |Q|, |a|, speed factor, var.M/logM, |Jd|',np.max(T[1:],axis=0))
    print('   concentrator (all points facing middle)',T[0])
    L=np.log(m)+1.
    K=np.arange(1,m+1)
    assert np.sum(1/(K-.84)**2)*2<200
    for h in [1,2,3,10,100,1000]:
        k=np.arange(1,h+1)
        assert np.sum(2*.68/(k-.84))<20+2*np.log(h)
def constants():
    y=np.geomspace(np.log(4.),1.e9,10000)
    h=30000+4*(y-np.log(2))+12*np.log(y)
    b=620+3*np.log(h)-.5*h
    k=1600+6*np.log(h)
    beta=b+.5*(k+np.log(2))
    assert max((h+1)/y)<30000 and min(h)>30000
    assert max(2*b-k+h)<-350 and max(3*beta+h)<-350
    assert max(beta+2*(y-np.log(2)))<-1.e3
    print('log scales max 2logb-logK+logM %.6g 3logbeta+logM %.6g'%(max(2*b-k+h),max(3*beta+h)))
    from math import exp
    assert 16*2*.34**2/.08<50
    assert .34**2/(1-.92)/2<1
    assert .68*2<2
    assert max(3e13*np.exp(-np.arange(50,400)*.5))<500
if __name__=='__main__':
    concentration()
    for m in (4,16,64,192):
        profile(m)
    constants()
    print('PASS')
