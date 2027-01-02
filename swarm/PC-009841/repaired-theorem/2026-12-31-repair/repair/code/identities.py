"""Exact symbolic checks supplementing the W8 interval proof."""
import sympy as s
assert __debug__
def zero(e):
    assert s.cancel(e)==0,e

def rows():
    # Directly re-expand the signed atom calculation up to two formal remainders.
    a,t,v,e,D,E,T,h,l,fL,fK=s.symbols('a t v e D E T h l fL fK')
    gp=1-h
    gm=1-l
    g=gp/(a*v)
    R0=t*E
    I=1-R0
    n=a/I
    r=R0/I
    zeta=T/I
    j=2*h*l/(h+l)
    N=D*h*l
    J=(1-j)/(a*t*e*v**2)
    Ep=g/h
    b=R0*n*v*Ep
    S=2*T*r**2*gp/h
    L=T*(1-j*(1-r*gp/h)**2)
    K=2*T*(1-h*(1-r*gp/h)**2)
    Lb=T*e*v*J+j*zeta*E*Ep*(2-b)
    Kb=2*g*(T+zeta*R0*(2-b))
    zero(L-a*v*t*Lb)
    zero(K-a*v*Kb)
    Xj=D*(1+j)*t*e*v*J
    Zh=(N*h-D)/(a*v)
    tj=2*D*e*J
    t1=(2*((gp-gm)/2)**2/((h+l)/2)+gp*gm)*D/(a*v)**2
    A1=E*(t1+2*zeta*Ep*(2*Xj+(1+R0)*Zh+Ep*(R0*D-R0*n*v*(Xj+R0*Zh))))
    A=tj*(1-j*zeta)+n*A1
    f=(1-2*R0*j*(1+L)+R0**2*h*l*(1+K))/I**2
    zero(A-D*I/(a*t*t*E*v*v)*(f-1+S))
    zero(n*(-2*t*j*D*Lb**2*fL+E*N*Kb**2*fK)
       -D/(I*a*t*t*E*v*v)*(-2*R0*j*(a*v*t*Lb)**2*fL+R0**2*h*l*(a*v*Kb)**2*fK))
    zero(n*v*t*t*E*(v*A/D-2*zeta*E*Ep)-f+1)
    print("W8 atom decomposition and log remainder checked")
def thin():
    b,n,z=s.symbols("b n z")
    v=b*(b+2)
    y=1-z # z=sqrt(1-v)
    gt=b/v
    gm=y/v
    tj=-(2-b-1-z)/v**2
    t1=2*((gt+gm)/2)**2-gt*gm
    Lb=(1-n)*gt*(2-n*b)
    Kb=2*Lb
    Zh=-v*tj-gt
    Xj=tj*v
    A1=(t1+2*(1-n)*gt*(2*Xj+2*Zh+gt*(1-n*v*(Xj+Zh))))-Lb**2+Kb**2/2
    f=n**2+2*n*(1+b)*(1-n)*(1-b*n)**2+(1-n)**2*(1-b*n)**4
    zero(f-1+b*n*(1-n)*(2+2*b*n*(2*n-1)*(1-b*n)-b**3*n**3*(1-n)))
    res=s.fraction(s.cancel(1+n*n*v**2*(tj+A1)-2*b*n*(1-n)-f))[0]
    zero(s.rem(res,z**2+v-1,z))
    print("W8 end-polynomial substitution checked")
def critical():
    t=s.Symbol('t')
    a=1-t
    w=1-2*t*t/(1+t)
    U=t*(2*t-1)/(1+t)**2
    A=2*(t*t/(2*(1+t)**2)-a/(1+t)-U)+1/(1+t)**2
    zero(-a*U/t-1+2*t/(1+t)+w/(1+t)+A)
    # First two coefficients on approach to the boundary from below
    u,z=s.symbols('u z',positive=True)
    ell=s.Symbol('ell',positive=True)
    rho=u+(1+u)*ell
    x=u*(1-z)
    al=x*rho*((1+x)**2-(1-z+x)**2)/(rho*(1-z+x)**2-x*(1+x)**2)
    Z=ell/u-2*(1+u)*ell**2/u**2
    expected=2/(u+3)-(2*u**3+4*u**2+5*u+2)*ell/(u**2*(u+3)**2)
    num=s.fraction(s.cancel((al-expected).subs(z,Z)))[0]
    zero(s.expand(num).coeff(ell,0))
    zero(s.expand(num).coeff(ell,1))
    Cp=(x*(1+u)).subs(z,Z)+u**2*((1+ell)*Z.diff(ell)-(1+u)*Z.diff(u))
    for j in (0,1):
        zero(s.expand(Cp-u*(u+2)+(3*u+4)*ell).coeff(ell,j))
    Cp=u*(u+2)-(3*u+4)*ell
    xx=u-ell
    D=1/(xx*(1+xx))-expected/(2*xx*(expected+xx))
    zero((1-D*Cp).subs(ell,0))
    zero((1-D*Cp).diff(ell).subs(ell,0)-(2*u+1)/(2*u*(1+u)**2))
    print("W8 critical face and W8a approach coefficients checked")
def divergence():
    # Limiting Gram of the columns A,M,Z,V_d in T7. The scaled inner
    # products are real here and tr_+ factors have already been taken.
    g,z,b,t=s.symbols('g z b t')
    ga=1/(1+t*g)
    d=t*ga
    c=1-z
    Z0=b*z
    u=(1-t)/t
    x=d*ga*g
    r=-d*ga*Z0*(u+g/z)
    H=s.Matrix([[g,g,-u*Z0,x],[g,g+z/t,Z0,0],[-u*Z0,Z0,Z0,r],[x,0,r,x]])
    A,M,Z,V=s.eye(4).columnspace()
    Y=(1-t)*M+t*A
    Lambda=s.Matrix.hstack(A,c*A,Z-b*(M-c*A),d*A)
    eta=H*Lambda-Lambda.T*H
    ans=(H*M)*(H*Y).T
    for i,j in [(2,j) for j in range(4)]+[(i,3) for i in range(3)]:
        zero(eta[i,j]-ans[i,j])
    zero(eta[2,3]-t*Z0*x)
    zero((Y.T*H*M)[0]-g-u*z)
    print("T7 seven divergence entries and pivot checked")


if __name__=='__main__':
    rows()
    thin()
    critical()
    divergence()

