"""Algebra audit of the sheared nonvacuity example in the supplied notes.
Cylindrical orthonormal components (R,phi,z), independent of phi.
Domain R>0, s<1/8. This file does not provide a Lean theorem.
"""
import sympy as sp
print('SymPy',sp.__version__)
R,m,mu=sp.symbols('R m mu', positive=True)
e=sp.Symbol('e', nonzero=True)
z,v,t=sp.symbols('z v t',real=True)
diff=sp.diff
vec=sp.Matrix
def grad(h):return vec([diff(h,R),0,diff(h,z)])
def curl(h):return vec([-diff(h[1],z), diff(h[0],z)-diff(h[2],R),diff(R*h[1],R)/R])
def divergence(h):return diff(R*h[0],R)/R+diff(h[2],z)
def check(name,vals):
    for value in vals:
        residual=sp.factor(sp.together(value))
        assert residual==0,(name,residual)
    print(name,'zero residuals',len(vals),flush=True)
x=R**2-1
s=x**2+z**2
p=2-8*s
I=sp.sqrt(1-4*s)
B=vec([-diff(s,z),I,diff(s,R)])/R
check('Maxwell and tangency',[divergence(B),grad(s).dot(B)])
check('force balance',curl(B).cross(B)-grad(p))
check('poloidal equations',[grad(x).dot(B)+4*z,grad(z).dot(B)-4*x])
rot=sp.sqrt(1-4*t)/(4*sp.sqrt(1-t))
check('strict shear',[diff(rot,t)+3/(8*(1-t)**sp.Rational(3,2)*sp.sqrt(1-4*t))])
f2=sp.factor(B.dot(B))
check('strength and generator',[f2-(1+(16*R**2-4)*x**2)/R**2])
check('frame coordinates',I*B-grad(s).cross(B)-f2*vec([0,R,0]))
f=sp.sqrt(f2)
b=B/f
# Along a complete zeroth-order solution.
acc=-(mu/m)*b.dot(grad(f))
def D(h):return v*b.dot(grad(h))+acc*diff(h,v)
check('energy conservation',[D(m*v**2/2+mu*f)])
# In the radial pairing, c_perp agrees with curl b because b dot grad s=0.
drift=(m*v**2/(e*f)*curl(b)+mu/(e*f)*b.cross(grad(f))).dot(grad(s))
check('BMN Eq. (9) radial rate is the derivative of -m I v/(e f)',
      [drift-D(-m*I*v/(e*f))])
print('all algebraic identities checked')
