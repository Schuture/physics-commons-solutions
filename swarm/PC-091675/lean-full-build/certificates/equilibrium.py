"""Exact Cartesian identities for the axisymmetric example and the all-orbit drift primitive (Section 6.2 of the paper).
Python 3.10, SymPy 1.12. No numerical sampling, quadrature or tolerances.
"""

from sympy import Matrix, Symbol, cancel, diff, factor, sqrt, symbols

x, y, z = xyz = symbols("x y z", real=True)
r2 = x*x+y*y
s = (r2-1)**2+z*z
I = sqrt(1-4*s)
P = 2-8*s


def grad(h):
    return Matrix([diff(h, u) for u in xyz])


def div(b):
    return sum(diff(v, u) for v, u in zip(b, xyz))


def curl(b):
    return Matrix([diff(b[j], xyz[i])-diff(b[i], xyz[j])
                   for i, j in [(1, 2), (2, 0), (0, 1)]])


def check(label, expression):
    parts = list(expression) if isinstance(expression, Matrix) else [expression]
    for f in parts:
        rem = factor(cancel(f))
        if rem != 0:
            raise ArithmeticError(f"{label} failed with remainder {rem}")
    print("PASS", label)


K = Matrix([-y, x, 0])
B = (grad(s).cross(K)+I*K)/r2
check("divergence", div(B))
check("tangency", B.dot(grad(s)))
check("toroidal coefficient", B.dot(K)-I)
check("poloidal coefficient", B.cross(K)+grad(s))
check("force balance", curl(B).cross(B)-grad(P))
check("rotation equivariance", B.jacobian(xyz)*K-K.jacobian(xyz)*B)
check("magnetic derivative of R^2-1", B.dot(grad(r2))+4*z)
check("magnetic derivative of Z", B[2]-4*(r2-1))
check("azimuthal velocity", B.dot(K/r2)-I/r2)
t = Symbol("t", positive=True)
turns2 = (1-4*t)/(16*(1-t))
check("derivative of squared turns ratio", diff(turns2, t)+3/(16*(1-t)**2))

m, e, a, A, f, v, mu, Xf = symbols("m e a A f v mu Xf", nonzero=True)
# The following rational identity extends to A = v = mu = Xf = 0 as well.
Yf = -A*Xf/a
ds = (m*v*v/(e*f)+mu/e)*Yf
df = v*f*Xf
dv = -mu*f*Xf/m
check("all-orbit drift primitive", ds-(m*A/(e*a))*(dv/f-v*df/f**2))
