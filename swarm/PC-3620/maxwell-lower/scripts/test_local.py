"""Local power and complex momentum tests for the phase argument.
The sizes in the proof are asymptotic. Here evaluate identities on small
families and separately check dimensions of the constants for large B.
"""
import numpy as np
from numpy.linalg import norm, solve
from numpy.polynomial import Polynomial as Poly
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from test_finite_grid import Family
from test_tilt import endpoints

def quadrature(G):
    # f=P(y+c)+sum d_i P/(y-c_i).  C=diag(D)(I-K).
    q=2/(G.N+1)
    var=G.L(G.x*G.P(G.x))/G.D
    d=-solve(G.den,G.D*var)
    c=G.c.sum()-G.m.sum()
    f=G.P*Poly([c,1])
    for i in range(G.N):f+=d[i]*Poly.fromroots(np.delete(G.c,i))
    print("N",G.N,"max var/q², |d|/q², |L(f)|",max(var)/q**2,
        max(abs(d))/q**2,norm(G.L(f(G.x))))
    assert max(var)<.351**2*q*q and min(var)>0
    assert max(abs(d))<2.5*q*q and norm(G.L(f(G.x)))<1e-9
    bounds=np.sum(abs(G.weights*f(G.x)),axis=1)
    assert max(bounds*np.sqrt(q*np.arange(1,G.N+1)))<=1e5*q
    t,w=leggauss(100)
    def primitive(phi):
        # odd periodic function, zero at each multiple of pi
        ang=(phi+np.pi)%(2*np.pi)-np.pi
        u=ang[:,None]*(1+t[None,:])/2
        y=G.m[:,None]+G.r[:,None]*np.cos(u)
        v=f(y)/np.sqrt(y)
        for i in range(G.N):
            v[i]*=(-1)**(G.N-1-i)
            for j in range(G.N):
                if j!=i:v[i]/=np.sqrt((y[i]-G.a[j])*(y[i]-G.b[j]))
        return ang/4*(v@w)
    phi=.67+np.arange(G.N)*.8
    assert norm(primitive(phi)+primitive(-phi))<1.e-10
    assert max(abs(primitive(phi))-bounds/2)<1.e-5
    # Coefficient expansion C(z) = z^N+c_1 z^(N-1)+c_2 z^(N-2)...
    c1=-G.m.sum()
    c2=.5*c1**2-.25*np.sum(G.a**2+G.b**2)
    const=c2-f.coef[-3] # [1/T]_-2 = primitive' + c2 - f_{N-1}
    sol=solve_ivp(lambda x,y:G.velocity(y),[0,10],phi,method="DOP853",
                  dense_output=True,rtol=1e-12,atol=1e-14,max_step=.035)
    def values(x):
        p=sol.sol(x)
        mu=G.mu(p)
        w1=2*np.sum(G.r*np.sin(p)*G.velocity(p))
        return primitive(p).sum(), w1, G.V(p)**2, mu
    errors=[]
    h=2.e-5
    for x in [.12,2.,5.3,7.4]:
        xm=values(x-h)
        xp=values(x+h)
        a,b,v,u=values(x)
        dprim=(xp[0]-xm[0])/(2*h)
        ident=(xp[1]-xm[1])/(2*h)-v-8*(dprim+const)
        errors.append(abs(ident))
        s=np.sum([f(y)/np.prod(y-np.delete(u,j)) for j,y in enumerate(u)])
        errors.append(abs(dprim-s))
    assert max(errors)<2.e-6
    integral=5*sum(wi*values(5*(ti+1))[2] for ti,wi in zip(t,w))
    a,b,_,_=values(0)
    c,d1,_,_=values(10)
    err=abs(integral-(d1-b-8*(c-a)-80*const))
    print("local power. derivative identities, integral error",max(errors),err)
    assert err<2e-5 and -8*const<1.e4*q and -8*const>=0
    return sol

def quantities(G,sol,k,h,x):
    phi=sol.sol(x)
    w=G.fw(phi,0)[1]
    s=h-1j*k
    z=-s*s
    F,b=G.fw(phi,z)
    den=np.prod(np.sqrt(z-G.a)*np.sqrt(z-G.b))
    T=F/den
    psi=np.sqrt(T)
    chi=psi*(b-w)
    m=b+s/T
    rho=(s-m+w)/(s+m-w)
    v=np.exp(-2j*k*x)*rho
    Z=np.exp(-2j*k*x)*w
    return np.array([psi,chi,m,rho,v,Z,w,T])

def local(G,sol):
    q=2/(G.N+1)
    for k,h in [(1.3,.16),(1.85,.19),(3.7,.42),(9,.71)]:
        r=q/(k+np.sqrt(q))
        s=h-1j*k
        z=-s*s
        l=1/abs(z-np.clip(z.real,G.a,G.b))
        tau2=q**2*np.dot(l,l)
        err=abs(G.P(z)/
               np.prod(np.sqrt(z-G.a)*np.sqrt(z-G.b))-1)
        assert tau2<100*q/(k*h) and err<1.e4*(q/(k*h)+q*np.log(G.N)/k**2)
        errors=[]
        dt=1.e-6
        for x in np.linspace(.01,9.99,12):
            P,Q,m,rho,v,Z,w,T=quantities(G,sol,k,h,x)
            d=(quantities(G,sol,k,h,x+dt)-quantities(G,sol,k,h,x-dt))/(2*dt)
            tests=[d[0]-Q-w*P, d[1]+w*Q-(-z+z/T**2)*P,
                   d[2]-G.V(sol.sol(x))-s*s+m*m,
                   d[3]+2*s*rho-w*(1-rho**2),
                   d[4]+2*h*v-Z+Z.conjugate()*v*v]
            errors+=list(abs(np.array(tests)))
        assert max(errors)<5.e-6
        vals=np.array([quantities(G,sol,k,h,x) for x in np.linspace(0,10,513)])
        V=max(abs(vals[:,4]))
        assert V<100*np.sqrt(r/h)
        assert max(abs(vals[:,7]-1))<100*np.sqrt(r/h)
        # Dyadic Riemann sum estimate, using trapezoidal primitive on the fine grid
        t=min(1/h,8.)
        X=np.linspace(.2,.2+t,1025)
        vals=np.array([quantities(G,sol,k,h,x) for x in X])
        v,Z=vals[:,4],vals[:,5]
        V=max(abs(v))
        Y=np.r_[0,np.cumsum((Z[:-1]+Z[1:])*t/2048)]
        A=D=0
        sums=[]
        for j in range(11):
            step=2**(10-j)
            A=max(A,max(abs(np.diff(Y[::step])))/np.sqrt(r*t/2**j))
            D=max(D,max(abs(np.diff(v[::step])))/np.sqrt(r*t/2**j))
            sums.append(np.vdot(np.diff(Y[::step]),v[:-1:step]**2))
        assert max(abs(np.diff(sums)))<=V*D*A*r*t
        assert abs(sums[0])<=V**2*A*np.sqrt(r*t)
        print("k,h",k,h,"tau2*kh/q,p' error, max Riccati error",
              tau2*k*h/q,err,max(errors),"V,A,D",V,A,D)

def haar(G):
    # All combinations of three small marginal quadratures
    N=G.N
    fz=(4+.5j)**2
    xy=np.array(np.meshgrid(*G.x,indexing="ij"))
    w=np.prod(np.abs(np.array(np.meshgrid(*G.weights,indexing="ij"))),axis=0)
    for i in range(N):
        for j in range(i):w*=xy[i]-xy[j]
    w/=w.sum()
    S=np.log(fz-xy).sum(axis=0)
    C=S-np.sum(w*S)
    q=2/(G.N+1)
    tau=q*norm(1/abs(fz-G.b))
    d=np.sum(w*np.exp(C))
    ff=np.prod(fz-xy,axis=0)/G.P(fz)
    print("Haar. exponential error / tau, variance / tau², second W moment / q",
          abs(d-1)/tau,np.sum(w*abs(C)**2)/tau**2,
          np.sum(w*(2*G.m.sum()-2*xy.sum(axis=0))**2)/q)
    assert abs(d-1)<10*tau and np.sum(w*abs(C)**2)<5*tau**2
    assert np.max(abs(ff-np.exp(C)/d))<1e-9

if __name__=='__main__':
    haar(Family(endpoints(3),n=25))
    for N in [2,4,6]:
        G=Family(endpoints(N))
        sol=quadrature(G)
        local(G,sol)
