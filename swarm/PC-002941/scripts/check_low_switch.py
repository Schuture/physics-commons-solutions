"""Tests of the fifth-order normal form in Section 4R.  This does not try to
approximate its infinite-volume rate at lengths of order k^-10.
"""
import mpmath as mp
import numpy as np
mp.mp.dps=65
F=mp.mpf
I=mp.eye(2)
Z=mp.diag([1,-1])
N=mp.matrix([[1,1],[-1,-1]])
C=mp.matrix([[1,1],[1j,-1j]])
Ci=C**(-1)
X=lambda v:mp.matrix([[0,v],[v.conjugate(),0]])
def R(p):return mp.diag([mp.exp(1j*p),mp.exp(-1j*p)])
x=F(1)/20
y=F(1)/4
u=F(-3)/5
def A(t):return [-y-u*t,-x-t,x+t,y+u*t]
def invariant(b,t):
    l=A(t)
    def g1(z):return (z**2-z+F(1)/6)/2
    def g2(z):return -(z**4-2*z**3+z**2-F(1)/30)/24
    d=[sum(g1(abs(q-v)) for v in l) for q in l]
    e=[4*q+F(3)/2-i for i,q in enumerate(l)]
    # For independent flat s,s' on [-b/2,b/2] use
    # E(s-s')^2=b²/6, E|s-s'|^3=b³/10, E(s-s')^4=b⁴/15.
    D=sum(d)+16*b**2/12-4*b/6
    H=sum(g2(abs(q-v)) for q in l for v in l)-sum(d)*b**2/12-16*b**4/360+4*b**3/120
    # Integrate P^2 over each ramp by 3-point Gaussian rule.
    T=0
    for a,c in zip(d,e):
        for j,w in zip([-1,0,1],[5,8,5]):
            s=j*mp.sqrt(F(3)/5)/2
            pot=a+c*b*s+4*b**2/24-b/8+(4*b**2-b)*s**2/2
            T+=w*pot**2/18
    return D,H,T-4*H
def prop(z,l,p):
    k=mp.sqrt(z)
    return mp.matrix([[mp.cos(k*l),p*l*mp.sinc(k*l)],[-z*l*mp.sinc(k*l)/p,mp.cos(k*l)]])
def cell(b,p,w,points):
    z=p**2+4*w
    V=prop(z-w/b,b,p) if b else mp.matrix([[1,0],[w/p,1]])
    T=I.copy()
    d=-F('.5')
    for q in points:
        T=V*prop(z,q-b/2-d,p)*T
        d=q+b/2
    return prop(z,F('.5')-d,p)*T
def periodic_checks():
    for b in [F(0),F('.005'),F('.035')]:
        D,H,S=invariant(b,0)
        deriv=[mp.diff(lambda t:invariant(b,t)[j],0) for j in range(3)]
        print('b, D, R, S',mp.nstr([b,D,H,S],10))
        print('  tangent',mp.nstr(deriv,14))
        assert max(abs(deriv[0]),abs(deriv[1]-F(2)/125),abs(deriv[2]+F(24)/125))<F('1e-54')
        for g in [F('-.009'),F('.05'),F('.249')]:
            checks=[]
            target=2*deriv[1]+g*deriv[2]/2
            assert target>=F(1)/125
            for p in [F('.022'),F('.0022'),F('.00022')]:
                def ang(t):
                    T=cell(b,p,-g*p**2,A(t))
                    return mp.acos((T[0,0]+T[1,1])/2)
                slope=mp.diff(ang,0)/(p**5*g**2)
                fifth=(ang(0)-p-g**2*p**3*D/2)/(p**5*g**2)
                pred=2*H+g*S/2-g**2*D**2/8
                checks.append([float(abs(slope/target-1)),float(abs(fifth-pred))])
            print('  g, tangent relative and phase absolute errors',g,np.array(checks).T)
            assert max(checks[-1])<1.e-6
def moving_checks():
    # One open cell, arbitrary incoming first-order gauge, outgoing set by exact recurrence.
    U=X(F('.17'))
    b=F('.01')
    points=[F('-.21'),F('-.03'),F('.09'),F('.26')]
    for p in [F('.08'),F('.008'),F('.0008')]:
        def T(w):return R(-p)*Ci*cell(b,p,w,points)*C
        shift=X(mp.exp(2j*p)*(U[0,1]+mp.diff(lambda w:T(w)[0,1],0)))
        def O(w):return R(-p)*mp.expm(-w*shift)*R(p)*T(w)*mp.expm(w*U)
        def term(r):
            return mp.matrix([[p*mp.diff(lambda w: O(w)[i,j],0,r)/mp.factorial(r) for j in range(2)] for i in range(2)])
        l=term(2)
        h=-term(3)
        err=max(mp.norm(l-1j*l[0,0].imag*N),mp.norm(h-1j*h[0,0].imag*N))
        print('moving, p, first-order residual, nilpotent-shape error/p',p,mp.nstr(mp.norm(term(1)),4),mp.nstr(err/p,8))
        assert mp.norm(term(1))<F('1.e-50') and err<5*p
def log1(T):
    z=T-I
    a=z.copy()
    for i in range(2,25):a+=(-1)**(i-1)*z**i/i
    return a
def random_checks():
    rng=np.random.default_rng(2941)
    n=12
    z=[F(t)/30 for t in rng.standard_normal(n+1)]
    e=[F(t)/35 for t in rng.standard_normal(n)]
    t=[F(t)/40 for t in rng.standard_normal(n)]
    q=F('-.12')
    g0=F('.18')
    for g in [F('.07'),F('-.01'),F('.18')]:
        for p in [F('.07'),F('.007'),F('.0007')]:
            es=[]
            for j in range(n):
                d=-2*q+z[j+1]-z[j]
                Y=X(p**2*q+1j*p**3*z[j])
                YY=X(p**2*q+1j*p**3*z[j+1])
                f=lambda r:e[j]+r*t[j]+r**2*q*d
                M0=mp.expm(g0**2*YY)*R(p+g0**2*(p**3*d+p**5*f(g0)))*mp.expm(-g0**2*Y)
                L=log1(R(-p)*M0)/(g0**2*p**3)-g0*p**2*1j*t[j]*N
                M=R(p)*mp.expm(g**2*p**3*(L+g*p**2*1j*t[j]*N))
                H=mp.expm(g**2*Y)*R(g**2*p**3*z[j])
                HH=mp.expm(g**2*YY)*R(g**2*p**3*z[j+1])
                D=(R(-p+2*q*g**2*p**3)*HH**(-1)*M*H-I)/(g**2*p**5)
                first=1j*f(g)*Z+X(1j*(g-g0)*(t[j]+2*q*(g+g0)*d))
                es.append(float(mp.norm(first-D)))
            print('auxiliary, g,p, maximum error in normalized coefficient / p',g,p,'%.8g'%(max(es)/float(p)))
            assert max(es)/float(p)<.08
if __name__=='__main__':
    periodic_checks()
    moving_checks()
    random_checks()
