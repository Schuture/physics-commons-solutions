"""Optional exact algebra cross-checks for the analytic proof. Requires sympy."""
from sympy import Matrix, together, S, cancel, diff, eye, factor, symbols

checks = 0


def same(name, x, y):
    global checks
    residual = cancel(together(x-y))
    if residual != 0:
        raise ArithmeticError(f"{name} failed with difference {factor(residual)}")
    checks += 1


def weighted():
    x, a, chi, r, f = symbols("x a chi rho f")
    F2 = -a/(2*x*(a+x)) + 1/(x*(1+x)) - 1/(x*(1+x*chi))
    n, d = 2*x**2+3*a*x+a, (2-a)*x*x+a*x
    same("fraction §3 sign", 2*x*(a+x)*(1+x)*(1+x*chi)*F2, d*chi-n)
    same("fraction §3 derivative", diff(n/d, x)*d**2,
         a*(3*a-4)*x**2-2*a*(2-a)*x-a*a)
    beta = (1+(2-a)*r/a)/(1+r)**2
    same("critical sign factor", F2.subs({x:r, chi:1+f/r}),
         a*(1+r)*(f*beta-1)/(2*r*(a+r)*(1+r+f)))


def scalar_slopes():
    X, Y = symbols("X Y")
    q = X/(1+X)
    x = q+Y
    W = ((1-2*q-x)/(1+x)**3+q**2/(1+x)
         +(1-q)*(x+q)/2*(2/((1+x)*(2+x-q)**2)+8/(2+x-q)**4))
    table = [[16,48,72,112,112,32], [24,84,188,336,320,112],
             [16,74,210,400,408,160], [9,38,113,260,296,120],
             [3,6,31,105,127,50], [0,-1,6,26,30,11], [0,0,1,3,3,1]]
    same("optimal §1 table", W*(1+X)**5*(1+x)**3*(2+x-q)**4,
         sum(k*Y**i*X**j for i,row in enumerate(table) for j,k in enumerate(row)))
    q, h, w = symbols("q h w")
    c, z = h+q, w/(1+w)
    D = h*(1+h)*w*w + 2*h*c*w + 2*c*c
    eq = c*(c-w)*(h*w+c)/(q*w*(1+h)*(h*w+2*c))
    same("optimal (6) derivative", diff(eq, w),
         -c*c*D/(q*w*w*(1+h)*(h*w+2*c)**2))
    wp = -(diff(eq,h)*h*(1+h)+diff(eq,q)*q*(1-q))/diff(eq,w)
    slope = (1-q+h-(1+h)*z+z/D*(h*(1+h)*(h-w)
             +q*(h*h*(w*w+2*w+3)+h*(w*w+1))+2*q*q*h*(w+2)+2*q**3))
    same("optimal (7)", wp/(w*(1+w)), slope)
    numerator = cancel(together(diff(w*slope, w)*((1+w)*D)**2))
    coeff = [4*(h+1-q),4*(3*h**2+(7-2*q)*h+4*(1-q)),
             2*(3*h+4)*(2*h**2+(5-q)*h+3*(1-q)),
             4*(h+1)*(h+2)**2*(h+1-q),2*(h+1)**3*(h+2)*(1-q)]
    same("optimal monotonicity", numerator.subs(w,c*Y/(1+Y))*(1+Y)**4,
         c**4*sum(k*Y**i for i,k in enumerate(coeff)))


def field():
    z,g,v,ls,as_ = symbols("z g v l a")
    u, b = Matrix([1,0]), Matrix([g,-z])
    H = as_/z*(u*u.T)-ls/z*(b*b.T)
    Dt = Matrix([[z,g],[g,v]])
    a0 = g*g-z*v
    same("field (8) phase", (eye(2)-H*Dt).det(), (1-as_)*(1-ls*a0))
    K1, K2, K3, C1, U = symbols("K1 K2 K3 C1 u")
    R = 2/z*Matrix([[g**2*K1,g*K2],[g*K2,K3]])
    Hr = H.subs(as_,1)
    Dr = Dt-R
    same("field (8) radial", (eye(2)-Hr*Dr).det(),
         R[0,0]/z*(1-ls*(a0+2*(K3-K2**2/K1))))
    # Integrating the exponential density by parts eliminates z and C1.
    l = symbols("ell")
    q, C2 = l/(1+l), K1+K2
    z = (K1/l+C2)/2
    C1 = K2+K3+C2/(2*q)
    d2 = z*(1-z)+(z+q*C1-C2)/q
    a0 = z/l-(z*z+C1-2*z)
    same("field (9) first", d2-a0, 2*(K2+K3))
    same("field (9) second", d2-(K2+K3), z*(1-z)+K1/(2*l*q))
    x = U*(1-z)
    Cp = x+U**2*(d2+(1-z)**2)
    r0 = C2*K2/K1
    V0 = x+U**2*(1+5*C1-4*z-z/l-K1-4*K2-4*K3)
    V1 = -U*(2*z-K1-2*K2)
    VD = -U*(2*(C1-z)-K2-2*K3)
    same("curvature forced term", VD-V1*K2/K1,-U*r0)
    same("curvature count variance", V0+V1**2/K1,Cp+U**2*r0)
    G0 = 1/ls-d2
    M = Matrix([[2*K1,2*K2],[2*K2,2*K3+a0-1/ls]])
    same("curvature Schur complement", M.det()/(2*K1),-G0-2*r0)
    same("curvature stationary derivative",
         V0+V1**2/K1-2*(VD-V1*K2/K1)**2/(G0+2*r0),
         Cp+U**2*r0*G0/(G0+2*r0))


def divergence():
    a,z,q,alpha = symbols("a z q alpha")
    t,c,gamma = 1-a,1-z,1-q
    u,d = a/t,t*gamma
    b = (1-alpha)*t/(t+a*c)
    g,Z0 = q/d,b*z
    G = Matrix([[g,g,-u*Z0,d*gamma*g],
                [g,g+z/t,Z0,0],
                [-u*Z0,Z0,Z0,-d*gamma*Z0*(u+g/z)],
                [d*gamma*g,0,-d*gamma*Z0*(u+g/z),d*gamma*g]])
    A,M,Z,V0 = [eye(4)[:,i] for i in range(4)]
    C = t*A+a*M
    L = Matrix.hstack(A,c*A,Z-b*(M-c*A),d*A)
    # Row u, column v for [v,Lambda_u]-[Lambda_v,u]+[M,u][v,C].
    E = L.T*G-G*L+G*M*C.T*G
    for i,j in [(2,j) for j in range(4)]+[(0,3),(1,3)]:
        same("null (6) "+str((i,j)), E[i,j], S.Zero)



def parameter_chart():
    H,K,chi,M,v = symbols("H K chi M v")
    a,q = H*chi,K*chi
    t,e = 1-a,1-q
    p = a+t*q
    z = t*e*K*M
    X,B,F = 1-z,1-a*z,1-(1+a)*z/2
    H0 = M*(H+t*K)/(1+H*t*e**2*M)
    H1 = (H0-1)/t
    same("scalar (4) H1", H1,
         ((M-chi)/t-(e+a*e**2)*M)/(chi*(1+H*t*e**2*M)))
    W = 2*H0*F/B**2
    same("scalar (4) photon ratio", (1-(X/B)**2)/(1-a*e*X/p), t**2*e*W)
    B0 = H*X+t*(H+t*K)
    k,P = H*X/B0,a*X/B
    La = H*X/(B*B0)
    same("scalar (12) Lambda", k-P,t**2*e*La)
    same("scalar (12) Cc",(W/2-La)/t,(1-z/2+F*H1-H*X*t*e/B0)/B**2)
    same("scalar (10) factor",a*X-F,t*(-1+z/2))
    pi = (H+t*K)/B0
    same("scalar (12) 1-k",1-k,t*pi)
    # Independently expand the two denominator products.
    B,W,pi,k,P,w,t,e,v = symbols("B W pi k P w t e v")
    w,P,k = 1-t**2*e*W,1-t/B,1-t*pi
    c1,c2 = 1/B+pi-t*e*W,k/B+pi-t*e*W
    same("scalar (12) denominators",(1+v)*(1+w*v)-(1+P*v)*(1+k*v),
         t*v*(c1+c2*v))


def measurement():
    h,l,P,a,v,t,e,E,T = symbols("h l P a v t e E T")
    D = 1-P**2*v**2
    U = (h+l)/2
    j,N = h*l/U,D*h*l
    R = t*E
    I = 1-R
    r,zeta,m = R/I,T/I,a/I
    g = (1-h)/(a*v)
    Ep = g/h
    b = r*(1-h)/h
    J = (1-j)/(a*t*e*v**2)
    tJ = 2*D*e*J
    L = T*(1-j*(1-b)**2)
    K = 2*T*(1-h*(1-b)**2)
    S0 = 2*T*r**2*(1-h)/h
    Lb = T*e*v*J+j*zeta*E*Ep*(2-b)
    Kb = 2*g*(T+zeta*R*(2-b))
    same("scalar (6) single exponent",L,a*v*t*Lb)
    same("scalar (6) double exponent",K,a*v*Kb)
    gt,gm = g*(1+P*v),(l-1)*(1-P*v)/(a*v)
    Ld = (gt*(1-P*v)+gm*(1+P*v))/2
    tj1 = 2*Ld**2/(D*U)-gt*gm
    Zh = (N*h-D)/(a*v)
    Xj = D*(1-j*j)/(a*v)
    RL,RK = symbols("RL RK")
    # Exact exponential remainders are free symbols.
    f0 = (1-2*R*j*(1+L+L**2*RL)+R**2*h*l*(1+K+K**2*RK))/I**2
    A1 = (E*(tj1+2*zeta*Ep*(2*Xj+(1+R)*Zh+Ep*(R*D-R*m*v*(Xj+R*Zh))))
          -2*t*j*D*Lb**2*RL+E*N*Kb**2*RK)
    A = tJ*(1-j*zeta)+m*A1
    C = v*A/D-2*zeta*E*Ep
    same("scalar (8) A",D*I*(f0-1+S0)/(a*t*t*E*v*v),A)
    same("scalar (8) b0",f0-1,m*v*t*t*E*C)
    same("scalar (8) log cost",D*I/(a*t*t*E*v*v)*(m*v*t*t*E*C)**2,m*D*t*t*E*C**2)


def thin():
    b,m = symbols("b m")
    f = m*m+2*m*(1+b)*(1-m)*(1-b*m)**2+(1-m)**2*(1-b*m)**4
    A = 2+2*b*m*(2*m-1)*(1-b*m)-b**3*m**3*(1-m)
    same("thin (4) one-site polynomial", f-1,-b*m*(1-m)*A)
    same("thin (4) bound",2-A-2*b*m*(1-m)*(1-b*m)**2,
         -b*m**2*(2*(1-b*m)*(1-b*(1-m))-b*b*m*(1-m)))


if __name__ == "__main__":
    weighted()
    scalar_slopes()
    field()
    divergence()
    parameter_chart()
    measurement()
    thin()
    print("Exact rational identities", checks)

