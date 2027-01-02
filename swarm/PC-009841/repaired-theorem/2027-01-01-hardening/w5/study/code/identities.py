"""Exact rational checks. Independent of the paper code. Python -O is immaterial."""
import sympy as s
def check(name,diff):
    if s.cancel(diff)!=0:
        raise ArithmeticError((name,s.factor(diff)))
    print(name,'OK')

x,q,X,Y,h,w,rho,z,al,t,a=s.symbols('x q X Y h w rho z alpha t a')
c=h+q
# Take ratios z/(1-z)=w. Derive the alpha relation from the x equation.
xd=q/(h*(1+w))
rhoh=q/(1-q)*(1+1/h)
factor=(1/(1+w)+xd)**2/(1+xd)**2
alinv=(factor/xd-1/rhoh)/(1-factor)
B=c*(c-w)*(h*w+c)/(q*w*(1+h)*(h*w+2*c))
check('F1 input substitution',alinv-1-B)
D=h*(1+h)*w*w+2*h*c*w+2*c*c
check('F1 w derivative',s.diff(B,w)+c*c*D/(q*w*w*(1+h)*(h*w+2*c)**2))
wdot=-(h*(1+h)*s.diff(B,h)+q*(1-q)*s.diff(B,q))/s.diff(B,w)
Z=w/(1+w)
rem=h*(1+h)*(h-w)+q*(h*h*(w*w+2*w+3)+h*(w*w+1))+2*q*q*h*(w+2)+2*q**3
R=1-q+h-(1+h)*Z+Z*rem/D
check('F1 implicit derivative',wdot/(w*(1+w))-R)
row2=[4*(h+1-q),4*(3*h*h+(7-2*q)*h+4*(1-q)),
      2*(3*h+4)*(2*h*h+(5-q)*h+3*(1-q)),4*(h+1)*(h+2)**2*(h+1-q),
      2*(h+1)**3*(h+2)*(1-q)]
L=s.cancel(s.diff(w*R,w)*((1+w)*D)**2)
check('F1 second sign polynomial',L.subs(w,c*Y/(1+Y))*(1+Y)**4/c**4-sum(v*Y**i for i,v in enumerate(row2)))
# Lower bounding the coefficient of a^n in the logarithmic derivative.
y=s.symbols('y')
A=1/(1+y)**2
check('F1 rectangle bound',1-(1-q)*(A+y/(1+y)+q*(1-A))-q*q-(1-q)*(q+y)*A)
P=((1-2*q-x)*(2+x-q)**4+q**2*(1+x)**2*(2+x-q)**4+
   (1-q)*(x+q)*((1+x)**2*(2+x-q)**2+4*(1+x)**3))
T=s.Poly(s.cancel(P.subs(x,q+Y).subs(q,X/(1+X))*(1+X)**5),Y,X)
table=[[16,48,72,112,112,32],[24,84,188,336,320,112],
       [16,74,210,400,408,160],[9,38,113,260,296,120],
       [3,6,31,105,127,50],[0,-1,6,26,30,11],[0,0,1,3,3,1]]
check('F1 first sign polynomial',T.as_expr()-sum(v*Y**j*X**i for j,row in enumerate(table) for i,v in enumerate(row)))
print('F1 sign coefficients',table)
j=q/(rho+q)
check('F1 linear variant',1-q+h-(1+h)*j-q*(1-q)*s.diff(j,q)/j-(h*rho-q*q)/(rho+q))
# W6 center, slope and edge.
chi,f=s.symbols('chi f')
r=(2*x*x+3*al*x+al)/((2-al)*x*x+al*x)
check('H decreasing comparison',s.diff(r,x)*((2-al)*x*x+al*x)**2-
      (al*(3*al-4)*x*x-2*al*(2-al)*x-al*al))
delta=1/(1+x)-al/(2*(al+x))-1/(1+x*chi)
prod=(x+(2/al-1)*x*x)*(chi-1)/(1+x)**2
check('W6 second moment',delta-(prod-1)*al*(1+x)/(2*(al+x)*(1+x*chi)))
bet=(1+(2-al)*x/al)/(1+x)**2
check('W6 sign at rho',prod.subs(chi,1+f/x)-f*bet)
H,W=s.symbols('H W',commutative=False)
# (1-y H)L_0=(1+x)y H-x etc in the exact written order.
check('W6 exact factorization',s.expand((1+x)*(1-y*H)*(1-z*W)
     -((1+x)*y*H-x)*((1+x)*z*W-x)/x-1+(1+x)*y*z*H*W/x))
# F8: equation in a and zero trace.
lam=s.symbols('lam')
b=1-z*a
l=lambda k:(k-a)/(b-(1-z)*k)
trace=al/2*(l(lam)+l(-lam))+(1-al)*l(0)
check('F8 centering',trace*b*(b*b-(1-z)**2*lam**2)-
      (al*(1-z)*lam**2*b-a*b*b+(1-al)*a*(1-z)**2*lam**2))
x0=(1-z)*a/(1-a)
check('F8 xz',trace*b*(b*b-(1-z)**2*lam**2)-
      ((1+al/x0)*((1-z+x0)/(1+x0))**2*lam**2-1)*a*b*b)
g,l2,v,at,lt,r11,r12,r22=s.symbols('g l2 v at lt r11 r12 r22')
S=s.Matrix([[1,g],[0,-z]])
Dt=s.Matrix([[z,g],[g,v]])
a0=g*g-z*v
R0=s.Matrix([[r11,r12],[r12,r22]])
def det(A,L,E):
    return (s.eye(2)-S*s.diag(A,-L)*S.T*E/z).det()
check('F9 phase determinant',det(at,lt,Dt)-(1-at)*(1-lt*a0))
check('F9 radial determinant',det(1,l2,Dt-R0)-r11/z*(1-l2*(a0+z*(r22-r12**2/r11))))
# Reduce all output integrals to three free K's, ell, u.
k1,k2,k3,ell,u=s.symbols('K1 K2 K3 ell u')
Q=ell/(1+ell)
C2=k1+k2
C1=k2+k3+C2/(2*Q)
z=(k1/ell+C2)/2
a0=z/ell-z*z-C1+2*z
d2=a0+2*(k2+k3)
G=1/l2-d2
cc=1-z
r0=C2*k2/k1
check('F8 slope',d2-z*cc-(1+ell)/ell*(z+Q*C1-C2))
check('F9 strict margin',d2-(k2+k3)-z*cc-k1/(2*ell*Q))
cp=cc*u+u*u*(cc*cc+d2)
check('W7 input identity',cc*u*(1+u)+u*u*(1/l2-z*cc)-cp-u*u*G)
# Differentiation of the mean count (F14). T changes by -u T
# when A is held fixed, R changes by u(T-1) R.
T,R=s.symbols('T R')
den=1/(1-R)
n=u*(den-T*R*den**2)
B=-u*R*den**2*(2-T*(1+R)*den)
check('F14 gradient',s.diff(n,T)-R*s.diff(n,R)-B)
check('F14 source',u*(T-1)*R*den**2-u*(den-2*T*R*den**2)*R*den-B)
r=s.symbols('r')
E={(0,0):1,(1,0):ell,(0,1):C1+z/ell,(1,1):z,(1,2):C1-z,
   (2,1):k1,(2,2):k2,(2,3):k3}
def avg(p): return sum(E[i]*v for i,v in s.Poly(s.cancel(p),T,r).terms())
# Direct count derivative along -u N and independent Hessian calculation.
dv=u*(1+u)*s.diff(n,u)-u*T*s.diff(n,T)+u*(T-1)*R*s.diff(n,R)-2*u*T*R*den*B
V0=avg(dv.subs(R,r/(1+r))/(1+r))
L1=-u*T*(1+2*r)
L2=L1+2*u*u*T*r*r
V1=-u*(2*z-k1-2*k2)
VN=-u*(2*(C1-z)-k2-2*k3)
check('F14 stationary bb',-avg(r*T**2)+k1)
check('F14 stationary sb',u*(ell+z)+avg(L1-r*T*(L1+u))-V1)
check('F14 stationary ss',u*(ell+z)+avg(L2+u+u*u-r*(L1+u)**2)-V0)
check('F14 count Hessian formula',V0-cc*u-u**2*(1+5*C1-4*z-z/ell-k1-4*k2-4*k3))
check('F14 Schur curvature',2*k3+a0-1/l2-2*k2**2/k1+G+2*r0)
check('F14 Schur forcing',VN-V1*k2/k1+u*r0)
check('F14 reduced response',V0+V1**2/k1-2*(VN-V1*k2/k1)**2/(G+2*r0)-cp-u**2*r0*G/(G+2*r0))
