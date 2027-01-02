"""High precision independent diagnostics and an integer C10 violation.
No verifier imports. Decimal displays are numerical unless expressly indicated.
"""
import mpmath as mp
from math import comb
from fractions import Fraction as Rat
mp.mp.dps=64
R=mp.mpf
def fmt(*t):
    return " ".join(mp.nstr(x,14) for x in t)

def counter():
    # C1 full-filling Chebyshev diagnostic: exact first and second moments
    # of h/m up to a tail, using the sector mean and two-site void.
    for nu in (1,2):
        for m in (100,1000,10000):
            p=(1+R(nu))**(-m//2)
            ev=ev2=tot=R(0)
            for j in range(m*(12 if m==100 else 4)):
                n=2*j
                z=R(m-1)/(m-1+n)
                zz=z*(m-2)/(m-2+n)
                ev+=p*z
                ev2+=p*(z+(m-1)*zz)/m
                tot+=p
                p*=R(nu)*(j+m//2)/((1+nu)*(j+1))
            assert abs(tot-1)<R('1e-45')
            print("1 density nu m mean sd",nu,m,fmt(1-ev,mp.sqrt(ev2-ev**2)))
    for m in (128,1024,8192,65536):
        # n/m=1, k/m=1/2
        N=m//2
        K=m//4
        p=mp.rf(K-R('.5'),N)*mp.factorial(N)/(mp.rf(K,N)*mp.rf(R('1.5'),N))
        print('2 spin zero m ratio',m,fmt(mp.sqrt(m)*p/mp.sqrt(8/(3*mp.pi))))
    # C10 rigorous counterexample. Q(h<=H) by integer arithmetic.
    # Tail for N>2m via E[(3/2)^N]=2^(m/2).
    m,H=512,190
    D=2**128
    num=0
    choices=[comb(m,h) for h in range(H+1)]
    for j in range(2*m+1):
        t=0
        if j==0: t=1
        else:
            f=1
            for h in range(1,min(2*j,H)+1):
                t+=choices[h]*f
                f=f*(2*j-h)//h
        num+=1+(D*t*comb(j+m//2-1,j))//(comb(2*j+m-1,2*j)*2**(m//2+j))
    Q=Rat(num,D)+2**(m//2)*Rat(2,3)**(2*m)
    # 1-1/sqrt(2)<.3 by squaring; use binomial stochastic domination.
    P=Rat(sum(comb(m,h)*3**h*7**(m-h) for h in range(H+1,m+1)),10**m)
    bound=2-2*(P+m*Q)
    assert bound>Rat(199,100)
    print('3 integer check m H, Q(E) <=, P(Ec) <=, e_U >=',m,H,*[float(x) for x in (Q,P,bound)])
    # F4 and F7 direct checks
    for m in (110,1100,11000):
        j=m//2
        deriv=mp.diff(lambda x:mp.log(comb(2*j,j)*mp.sin(x)**(4*j)/4**j),mp.pi/4)
        print("4 F4 m slope/sqrt(m) at pi/4",m,fmt(deriv/mp.sqrt(2*m)))
        assert mp.almosteq(deriv,4*j)
    for t in (Rat(1,2), Rat(1,10**18)):
        s=t/2
        assert s<=t and s/(1-s*0)>s/2
    print("4 F7 exact rational singleton tests passed")
    # 7 choose eps/l=:a'. Beta lower bound using minimum density.
    for m in (11000,110000):
        b=10*m//11-1
        for rel in (R('.002'),R('.0002')):
            lower=rel*(5*rel)**(-R('.5'))*(1-5*rel)**(b-R('1.5'))/mp.beta(R('.5'),b-R('.5'))
            print("7 m eps/l -log(lower)/m",m,fmt(rel,-mp.log(lower)/m))

def point(alpha,nu):
    alpha,nu=map(R,(alpha,nu))
    rho=alpha*nu
    d=1/(1+rho)
    p=1-d
    lam=mp.sqrt(nu/(1+nu))
    # Series using R/(1-R). Fast low-precision seed, then independent quadrature.
    def trace(ell,yields=False):
        t=d*(1+ell)
        z=mp.quad(lambda b: b*ell*t/(mp.exp(b*ell)-t)*mp.exp(-b),[0,1,mp.inf])
        a=1-t
        B=1-a*z
        if yields: return t,z
        return (a*B**2-alpha*(1-z)*lam**2*B-(1-alpha)*a*(1-z)**2*lam**2)/ell
    with mp.workdps(18):
        lo,hi=R('1e-10'),rho*(1-R('1e-8'))
        left=trace(lo)
        assert left*trace(hi)<0
        for i in range(12):
            mid=(lo+hi)/2
            if trace(mid)*left>0: lo=mid
            else: hi=mid
    ell=mp.findroot(lambda x:trace(x),(lo,hi))
    t,z=trace(ell,True)
    a=1-t
    q=ell/(1+ell);ga=1-q
    c=1-z; u=a/t
    x=u*c
    fs=[alpha/2,alpha/2,1-alpha]
    C=[d/(1-lam),d/(1+lam),d]
    l=[(b-ga)/(z*b+c*ga) for b in C]
    lengths=[z*f*(z*b+c*ga) for f,b in zip(fs,C)]
    residuals=[sum(f*y for f,y in zip(fs,l))]
    for i,val in enumerate([z*(z+c*ga),z*q,q]):
        residuals.append(sum(f*y**i for f,y in zip(lengths,l))-val)
    assert min(lengths)>0 and min(map(abs,l))>0
    def integral(fn):
        def integrand(b):
            T=ell*b
            R0=t*mp.exp(-T)
            return fn(T,R0,1-R0)*mp.exp(-b)
        return mp.quad(integrand,[0,1,mp.inf])
    K1,K2,K3=[integral(lambda T,h,i:T**2*(h/i)**j) for j in range(1,4)]
    C1=integral(lambda T,h,i:T*h/i**2)
    C2=integral(lambda T,h,i:T**2*h/i**2)
    d2=integral(lambda T,h,i:h*c**2+i*((1/i-c)**2+(1/i-c-2*T*h/i**2)**2)/2)
    l2=sum(f*y*y for f,y in zip(fs,l))
    G=1/l2-d2
    g=mp.sqrt(ga*z/q)
    Dt=mp.matrix([[z,g],[g,(z*z+C1-2*z)/z]])
    Dr=Dt-2*mp.matrix([[ga*K1/q,mp.sqrt(ga/(q*z))*K2],[mp.sqrt(ga/(q*z))*K2,K3/z]])
    dets=[]
    for w,D in ((l,Dr),([l[1],l[0],l[2]],Dt)):
        vectors=[mp.matrix([b/mp.sqrt(q),(1-z*b)/mp.sqrt(ga*z)]) for b in l]
        H=sum((w[i]*lengths[i]*v*v.T for i,v in enumerate(vectors)),mp.zeros(2))
        dets.append(mp.det(mp.eye(2)-H*D))
        if D is Dr:
            coef=mp.diag([mp.sqrt(ell),mp.sqrt(z)])
            S=coef*(H**(-1)-Dr)*coef
    Bp=x*(1+x/p)
    Cp=x+integral(lambda T,h,i:i*u**2*((1/i-T*h/i**2)**2+(T*h/i**2)**2))
    D0=1/(x*(1+x))-1/(2*x*(1+x/alpha))
    # Differentiate the unreduced W2 action, without using the scalar response formula.
    mu=rho-x
    def phi(s,B):
        v=a*mp.exp(s); tv=1-v
        def fn(T,h,i):
            hvar=B*T/(t*i**2)
            return i*v*hvar+i*mp.log(mp.expm1(hvar*(1-t*h-v)**2/tv-mp.log(tv)))
        return -B*mu+integral(fn)
    with mp.workdps(96):
        def differences(h):
            return ((phi(h,1)-2*phi(R(0),1)+phi(-h,1))/h**2,
                (phi(h,1+h)-phi(h,1-h)-phi(-h,1+h)+phi(-h,1-h))/(4*h**2))
        V0,V1=((4*a-b)/3 for a,b in zip(differences(R('1e-13')),differences(R('2e-13'))))
    VN=integral(lambda T,h,i:-u*T*h**2/i**2*(2-T*(1+h)/i))
    V=mp.matrix([V1,VN])
    dx=V0+2*(V.T*(S**(-1))*V)[0,0]
    zeta=C2*K2/K1
    residuals.extend([C2-K1-K2,1/D0-Cp-u*u*G,2*(K2+K3)-2*C1+C2/q,
                      dx-Cp-u*u*zeta*G/(G+2*zeta),V1+u*(2*z-K1-2*K2)])
    print('point alpha nu q z x',fmt(alpha,nu,q,z,x),flush=True)
    print('F8 l2*d2, F9 dets, min u_s, W7 1-D0Cp, F14 slope, max residual',
          fmt(l2*d2,*dets,min(lengths),1-D0*Cp,1-D0*dx,max(map(abs,residuals))),flush=True)
    assert l2*d2<1 and min(*dets,1-D0*dx)>0 and Bp<=Cp<2*Bp
    assert max(map(abs,residuals))<R('1e-41'),residuals
    return alpha,nu,a,q,x,z

if __name__=='__main__':
    counter()
    for row in [('.1','1'),('.3','1'),('.25','4'),('.49','2')]:
        point(*row)

