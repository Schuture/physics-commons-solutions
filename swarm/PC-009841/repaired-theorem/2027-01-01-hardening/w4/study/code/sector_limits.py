"""All finite spins by integers, mask by integrating shifted monomials.
Final aggregate diagnostics use mpmath (not a proof of asymptotic orders).
"""
from math import comb, factorial as fac, prod, lcm, isqrt
from fractions import Fraction as F
import sys,time
import mpmath as mp
assert __debug__
mp.mp.dps=55
R=mp.mpf
def ratio(x): return R(x.numerator)/x.denominator

def mask(n,h):
    at=time.perf_counter()
    def progress(stage,j):
        nonlocal at
        now=time.perf_counter()
        if now-at>300:
            print(stage,j,"of",n,"at",time.asctime(),file=sys.stderr,flush=True)
            at=now
    # c_l is the raw transfer sum. For exactly q nonzero transfers
    # an ordered positive vector totaling l has C(l-1,q-1) possibilities
    # and each copy contributes C(n+q-1,h+l-1).
    den=comb(n-1,h-1)**2
    Y=[0]*(n+1)
    Y[0]=den
    for q in range(1,h+1):
        progress('transfers',q)
        term=comb(h,q)*comb(n+q-1,h+q-1)**2
        for l in range(q,n-h+q+1):
            Y[l]+=term
            term,r=divmod(term*l*(n-h+q-l)**2,(l+1-q)*(h+l)**2)
            assert r==0
    # f_M(-t)=sum_d (-t)^d a_d/den. Multiply by (1-t) factors.
    a=[0]*(n+1)
    for i,v in enumerate(Y):
        progress('coefficients',i)
        for d in range(i,n+1):
            a[d]+=v
            v,r=divmod(v*(n-d),d+1-i)
            assert r==0
    # Rodrigues integral times lcm(1,...,2n+1).
    # lcm clears (d+J+1) C(d+J,J) since each prime-power summand
    # in Legendre's valuation of (d+J+1)!/J!/d! is at most one.
    H=lcm(*range(1,2*n+2))
    weights=[0]*(n+1)
    for d,v in enumerate(a):
        progress('integrals',d)
        u=v*(H//(d+1))
        for J in range(d+1):
            weights[J]+=(-u if (d-J)%2 else u)
            u,r=divmod(u*(d-J),d+J+2)
            assert r==0
    weights=[(2*j+1)*v for j,v in enumerate(weights)]
    assert min(weights)>=0 and sum(weights)==den*H
    return weights,den*H

def flat(n,h):
    den=comb(n+h-1,n)**2
    D=den
    p=[]
    for j in range(n+1):
        E,r=divmod(D*(n-j)*(n+j+h),(n+j+1)*(n+h-j-1))
        assert r==0
        p.append(D-E)
        D=E
    assert min(p)>0 and sum(p)==den
    return p,den

def inputs(n,k):
    N=n//2
    assert n==2*N and k>=2
    v=F(fac(N)*2**N*prod(range(k-1,k-1+2*N,2)),
        prod(range(3,3+2*N,2))*prod(range(k,k+2*N,2)))
    p=[v]
    for l in range(N):
        v*=F((4*l+5)*(2*l+1)**2*(n-2*l)*(k+n+2*l),
             (4*l+1)*(2*l+2)**2*(n+2*l+3)*(k+n-2*l-3))
        p.append(v)
    assert sum(p)==1
    return p

def projections(h,n,pm,ph,denm,denh,top=4):
    # Work with raw integer moments and orthogonal elimination over Q
    def moms(p):
        a=[0]*(2*top+1)
        for j,y in enumerate(p):
            for d in range(len(a)):
                a[d]+=y
                y*=j*(j+1)
        return a
    mask_m=moms(pm)
    flat_m=moms(ph)
    assert mask_m[1]*h==denm*(h*n+n*n)
    assert mask_m[1]*denh==flat_m[1]*denm
    assert (mask_m[2]*denh-flat_m[2]*denm)*h*(h+1)==4*n*n*(h-1)*denh*denm
    proj=[F(0)]*(top+1)
    basis=[]
    out=[]
    def inner(c,b):
        return sum(ci*bj*flat_m[i+j] for i,ci in enumerate(c) for j,bj in enumerate(b))
    for j in range(top+1):
        v=[F(0)]*j+[F(1)]
        for b in basis:
            s=inner(b,v)/inner(b,b)
            for l,w in enumerate(b):
                v[l]-=s*w
        basis.append(v)
        coeff=denh*sum(x*y for x,y in zip(v,mask_m))/(inner(v,v)*denm)
        for l,w in enumerate(v):
            proj[l]+=coeff*w
        out.append(list(map(ratio,proj[:j+1])))
    return out

def saddle(m,n,h,j):
    # Independent parametrization. Local series uses c=cosh(z/2),
    # t=exp(d), H(t exp(u),t exp(-u),z) from the full two-radius trace.
    r=R(n)/h
    b=R(h)/m
    x=R(j)/m
    def logZ(d,z,u):
        L=mp.exp(d+u)
        T=mp.exp(d-u)
        c=mp.cosh(z/2)
        return mp.log(1/(1-c*(L+T)+L*T)-1/(1-c*L)-1/(1-c*T)+1)
    f=lambda d,z:b*logZ(d,z,0)-2*R(n)/m*d
    d0=mp.log(1-1/r)
    init=2*x/(R(n)/m*(1+r))
    d,z=mp.findroot((lambda d,z:mp.diff(lambda a:f(a,z),d),
                     lambda d,z:mp.diff(lambda a:f(d,a),z)-x),(d0-init*init/6,init))
    assert abs(mp.im(d))+abs(mp.im(z))<R('1e-32')
    d,z=map(mp.re,(d,z))
    rate=x*z-f(d,z)+f(d0,0)
    a=mp.diff(f,(d,z),(2,0))
    g2=mp.diff(f,(d,z),(0,2))-mp.diff(f,(d,z),(1,1))**2/a
    det=a/b*mp.diff(lambda u:logZ(d,z,u),0,2)/4
    pref=mp.sqrt((r*(r-1))**2/det*(1-mp.exp(-2*z))/(8*j*m*g2))
    return rate,pref

def check(n,h,m,klist):
    start=time.perf_counter()
    p,M=mask(n,h)
    a,A=flat(n,h)
    b,B=flat(n,m)
    d=projections(h,n,p,a,M,A)
    print("SECTOR",m,n,h,"integer_bits",M.bit_length(),flush=True)
    if n==m:
        for label,J in [("fixed",0),("bulk",isqrt(m)),("quartic",int(m**.75)),("moderate",int(m**.76)),("macro",m//3)]:
            if not J:
                rate,pref=0,0
            else:
                rate,pref=saddle(m,n,h,J)
            scale=R(p[J])/M*mp.exp(m*rate)/(2*J+1)
            print("SPIN",m,label,J,*show([scale*3*m,scale/pref if J else mp.nan,
                  R(p[J])*A/(M*a[J])]))
    for k,tag in klist:
        pi=inputs(n,k)
        v=[R(0)]*5
        second=R(0)
        for l,y in enumerate(pi):
            j=2*l
            s=ratio(y)*B/b[j]
            q=s*a[j]/A
            second+=s*p[j]/M
            for i in range(5):
                v[i]+=q
                q*=j*(j+1)
        variances=[second-mp.fdot(v[:len(f)],f) for f in d]
        assert min(variances)>=-R('1.e-44')
        assert all(x+R('1e-44')>=y for x,y in zip(variances,variances[1:]))
        r=R(n)/m
        alpha=R(k)/m
        C=r*(1+R(n)/h)
        T=r*(1+r/alpha)
        B0=r*(1+r)
        mm4=mp.root(m,4)
        ell=mp.sqrt(m)*(1/C+1/(2*T)-1/B0)
        zero=ratio(pi[0])*mp.sqrt(mp.pi*m*T/8)
        if tag=="interior":
            sigma2=1/(1/T+2/C-2/B0)
            La=B0/C*mp.sqrt(sigma2/T)
            kap=(1+r)/(r**3*(2+r)**4)
            val=La*kap*(3*sigma2**2-4*C*sigma2+2*C**2)
            print("INT",m,n,h,k,*show([second,La,variances[0]*m,val,variances[2]*m*m,
                                      variances[4]*m**3,zero]),flush=True)
        else:
            ac=2/(3+r)
            mu=(2*r**2+4*r+1)/(2*r**2*(1+r)**3*(2+r)**4)
            kap=(1+r)/(r**3*(2+r)**4)
            factor=B0/C*mp.sqrt(2/(mp.pi*r*(1+r/ac)))
            I=lambda j,delta:factor*mp.quad(lambda t:t**j*mp.exp(-ell*t*t-delta*t**4),[0,1,4,mp.inf])
            lc=I(0,mu)
            f0=I(0,mu+kap)
            f2=f0+kap*I(4,mu+kap)
            print("CRIT",m,n,h,k,*show([ell,second/mm4,lc,variances[0]/mm4,lc-f0,
                                        variances[2]/mm4,lc-f2,zero]),flush=True)
    print('seconds',m,round(time.perf_counter()-start,2),file=sys.stderr,flush=True)

def show(a): return [mp.nstr(x,12,min_fixed=-5,max_fixed=10) for x in a]
if __name__=="__main__":
    print("SECTOR m n h integer_bits")
    print("SPIN m type J pM/local pM/moderate pM/ph")
    print("INT m n h k E_L2 Lambda m*var0 target m^2*var2 m^3*var4 pi0_ratio")
    print("CRIT m n h k ell_m E_L2/m^.25 target(ell_m) var0/m^.25 target0 var2/m^.25 target2 pi0_ratio")
    for s in sys.argv[1:] or ['16','64','256','1024']:
        if s.startswith('two'):
            m=int(s[3:])
            check(2*m,2*m//3,m,[(m,'interior'),(2*m//5,'boundary')])
        elif s.startswith('half'):
            m=int(s[4:])
            check(m//2,m//3,m,[(3*m//4,'interior'),(4*m//7,'boundary')])
        else:
            m=int(s)
            step=isqrt(m)//2
            check(m,m//2,m,[(m,'interior')]+[(m//2+i*step,"boundary") for i in [0,-1,1]])
