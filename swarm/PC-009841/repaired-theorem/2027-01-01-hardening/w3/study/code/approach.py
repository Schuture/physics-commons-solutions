#!/usr/bin/env python3
"""Exact symbolic coefficients at approach to a finite critical point.

These checks concern the optional W8a note. The comparison at nonzero
critical spin is an input from C5. No formula for its quartic coefficient is
needed here apart from as an independent check against the note.
"""
import sympy as s

n = 0
def prove(what, lhs, rhs):
    global n
    error = s.factor(lhs - rhs)
    if error != 0:
        raise ArithmeticError((what, error))
    print('OK', what, '=', s.factor(rhs))
    n += 1

u, ell, T = s.symbols('u ell T', positive=True)
t = 1/(1+u)
R0 = t*s.exp(-T)
I = 1-R0
# Integration against mean ell exponential multiplies coefficient j by j!.
def moment_derivatives(f, order):
    return sum(f.diff(T, j).subs(T, 0) * ell**j for j in range(order+1))
z = moment_derivatives(T*R0/I, 2)
prove('z to O(ell^3)', z, ell/u-2*(1+u)*ell**2/u**2)
X = 1-z
x = u*X
rho = u+(1+u)*ell
num = u*rho*((1+x)**2-(X+x)**2)
denom = rho*(1+u)**2*X-u*(1+x)**2
def coeff(f,j):
    return s.factor(s.expand(f).coeff(ell,j))
prove('denominator constant', coeff(denom,0), 0)
prove('numerator constant', coeff(num,0), 0)
prove('denominator linear', coeff(denom,1), u*(1+u)*(u+3))
alpha0 = s.factor(coeff(num,1)/coeff(denom,1))
alpha1 = s.factor((coeff(num,2)-alpha0*coeff(denom,2))/coeff(denom,1))
prove('alpha constant', alpha0, 2/(u+3))
prove('alpha linear', alpha1, -(2*u**3+4*u**2+5*u+2)/(u**2*(u+3)**2))
alpha = alpha0+alpha1*ell
ni = u*(1/I-T*R0/I**2)
si = -u*T*R0/I**2
C = x + moment_derivatives(I*(ni**2+si**2), 1)
prove('C+ constant', coeff(C,0), u*(u+2))
prove('C+ linear', coeff(C,1), -3*u-4)
D0 = 1/(x*(1+x))-alpha/(2*x*(alpha+x))
slack = 1-D0*C
prove('1-D0 C+ constant', slack.subs(ell,0), 0)
prove('1-D0 C+ linear', slack.diff(ell).subs(ell,0), (2*u+1)/(2*u*(1+u)**2))

# Now set rho=u on the boundary. k is cosh(sigma/2).
tau,k = s.symbols('tau k', positive=True)
p = u/(1+u)
H = 1/(1-2*tau*k+tau**2)-2/(1-tau*k)+1
def at_boundary(f):
    return s.factor(f.subs(k,1).subs(tau,p))
def delta(f):
    return tau*f.diff(tau)
L = p*s.log(H)
prove('H_M at zero tilt',at_boundary(H),u**2)
prove('mean number',at_boundary(delta(L)),2*u)
V = at_boundary(delta(delta(L)))
prove('number variance',V,2*p*u*(1+u))
S2 = at_boundary(L.diff(k))/8
C0 = coeff(C,0)
prove('hopping variance', 2*S2,C0/2)
S4 = at_boundary(L.diff(k))/384+at_boundary(L.diff(k,2))/128
mixed = at_boundary(delta(L.diff(k)))/8
sigma1 = 2/C0
delta2 = s.factor(-mixed*sigma1**2/V)
prove('delta stationarity',V*delta2+mixed*sigma1**2,0)
def I4(b):
    return (u**(-3)-(u+b)**(-3))/6
res2 = D0.subs(ell,0)+S2*sigma1**2-sigma1
prove('critical cost quadratic',res2,0)
res4 = I4(1)-I4(alpha0)/2+V*delta2**2/2+mixed*delta2*sigma1**2+S4*sigma1**4
mu = (2*u**2+4*u+1)/(2*u**2*(1+u)**3*(2+u)**4)
prove('critical cost quartic',res4,-mu)
print('PASS',n,'approach and critical coefficients')
