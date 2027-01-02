"""Exact critical Taylor coefficients, then numerical high-precision comparisons."""
import sympy as s
import mpmath as mp

def algebra():
    a,r,t,z,x=s.symbols('a r t z x',positive=True)
    B=1+r
    p=r/B
    d=1/B
    beta=(1+(2-a)*r/a)*d**2
    critical={a:2/(3+r)}
    X=(1-z)*(r-t)/(1+t)
    eq=(1+a/X)*((1-z+X)/(1+X))**2-(1+a/r)
    P=B**2*((1-z)**2*(r-t)+a*(1+t)*(1-z))-(1+a/r)*(r-t)*(B-z*(r-t))**2
    def test(expr):
        result=s.factor(expr)
        assert result==0,str(result)
    at=lambda f:f.subs({t:0,z:0})
    test(eq*(B-z*(r-t))**2*(r-t)-P)
    Pt,Pz,Ptt,Pzt,Pzz=[at(s.diff(P,*inds)) for inds in [(t,),(z,),(t,t),(z,t),(z,z)]]
    for q in [Pt-a*B**3/r,Pz+a*B**3*beta,Ptt,
              Pzt-((2-a)*B**2-4*(r+a)*B),Pzz/2-(r*B**2-(r+a)*r**2)]:
        test(q)
    z1=-Pt/Pz
    z2=-(Ptt/2+Pzt*z1+Pzz*z1**2/2)/Pz
    l=s.symbols('l',integer=True,positive=True)
    J=t*d**l*(1+t)**l/(1+l*t)**2
    test(J.diff(t).subs(t,0)-d**l)
    test(J.diff(t,2).subs(t,0)/2+l*d**l)
    A=1/r**2+1/(2*r*B**2)
    test(z1-1/(r*beta))
    test(z2.subs(critical)+B/r**2-A)
    b=(a+x)*(p+x)**2/(x*(1+x)**2)
    D=b.diff(x)/b
    test(D-2*d/((p+x)*(1+x))+a/(x*(a+x)))
    test(D.subs(x,r)-(beta-1)*B*a/(r*(a+r)*(2+r)))
    print('Symbolic tests for F1 Taylor expansion and full-readout gap passed')
    print("Critical D'(rho) =",s.factor(D.diff(x).subs(x,r).subs(critical)))

def numerical(nu):
    # Evaluate K and binary relative entropy by the original maximization
    # coordinates and integration. Evaluate the edge using a stationary root.
    nu=mp.mpf(nu)
    ac=4/(3+mp.sqrt(9+8*nu))
    rc=ac*nu
    pc=rc/(1+rc)
    A=1/rc**2+1/(2*rc*(1+rc)**2)
    Itarget=1/(6*rc**3*A**2)
    Ttarget=1/(rc*A)
    b=lambda x,a,p:(a+x)*(p+x)**2/(x*(1+x)**2)
    Dcprime=mp.diff(lambda y:mp.log(b(y,ac,pc)),rc,2)
    Gtarget=b(rc,ac,pc)/(2*Dcprime)*((1+rc)/(nu*(ac+rc)*(2+rc)))**2
    print('nu',mp.nstr(nu,4),'coeffs of delta, delta^3, delta^2',
          *(mp.nstr(y,12) for y in (Ttarget,Itarget,Gtarget)))
    for k in (2,4,6,8):
        a=ac*(1-mp.mpf(10)**(-k))
        r=a*nu
        d=1/(1+r)
        p=1-d
        delta=(1+(2-a)*nu)*d**2-1
        lam=mp.sqrt(nu/(1+nu))
        def equations(z,t):
            X=(1-z)*(r-t)/(1+t)
            u=(1+a/X)*((1-z+X)/(1+X))**2-1-a/r
            # Evaluate the geometric series by Lerch's transcendent.
            v=mp.lerchphi((1+t)*d,2,1+1/t)*d*(1+t)/t
            return u/t,(v-z)/t
        z,t=mp.findroot(equations,(delta*Ttarget/rc,delta*Ttarget),tol=mp.mpf('1e-38'))
        assert 0<t<r and 0<z<1
        X=(1-z)*(r-t)/(1+t)
        def ent(h,x):return (h+x)*mp.log(h+x)-h*mp.log(h)-x*mp.log(x)
        K=z*mp.log(1+r)-a*mp.log(1+nu)/2+ent(a,X)/2+X*mp.log(lam)+ent(1-z,X)-ent(1,X)
        def func(v):
            R=d*(1+t)*mp.exp(-v*t)
            return mp.exp(-v)*(R*mp.log(R/d)+(1-R)*mp.log((1-R)/p))
        I=K-z*mp.log1p(t)+mp.quad(func,[0,1,4,16,mp.inf])
        edge=mp.findroot(lambda y:1/(a+y)+2/(p+y)-1/y-2/(1+y),r)
        assert edge<r
        gap=b(r,a,p)-b(edge,a,p)
        ratios=[t/(delta*Ttarget),I/(Itarget*delta**3),gap/(Gtarget*delta**2)]
        print(f'  -{k}',*(mp.nstr(y,14) for y in ratios),flush=True)
    assert max(abs(y-1) for y in ratios)<mp.mpf('1e-4')
if __name__=='__main__':
    algebra()
    mp.mp.dps=55
    print('Exponent of 1-alpha/alpha_c, then ratios observed/predicted')
    for v in ('0.05','0.32','1','4','100'):numerical(v)
