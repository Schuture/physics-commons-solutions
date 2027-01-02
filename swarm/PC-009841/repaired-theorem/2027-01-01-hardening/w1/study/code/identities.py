"""Exact symbolic cross-checks for K1, K4 and the K12 alignment input.

The write-up proves these equalities directly. The script does not check
any probability, limit, assertion of positivity or asymptotic rate.
"""
from time import monotonic
from sympy import symbols, I, Matrix, diff, sqrt, cancel, expand, factor


def zero(x):
    r = factor(cancel(expand(x)))
    assert r == 0, r


def volume():
    h, u, v = symbols("h u v", positive=True)
    p, n, z, a = symbols("lp ln lz a", real=True)
    # h is the squared radius. Take the complete third coordinate
    # including the parallel subtraction before differentiating.
    r = sqrt(h)*(p*u+n*v+z*(1-u-v))
    s = sqrt(h)*(n-p)*sqrt(u*v)*a
    t = h*(p*p*u+n*n*v+z*z*(1-u-v))-r*r-s*s
    mat = Matrix((r, s, t)).jacobian((u, v, a))
    det = factor(mat.det())
    check = h**2*sqrt(u*v)*(n-p)*(n-p)*(n-z)*(p-z)
    zero(det**2-check**2)
    print("K1 squared scalar Jacobian verified. Signed Jacobian =", det)


def divergence():
    t, gamma, z, alpha = symbols("t gamma z alpha", positive=True)
    q, d, a, c = 1-gamma, t*gamma, 1-t, 1-z
    u, g = a/t, q/(gamma*t)
    b = (1-alpha)*t/(t+a*c)
    Z0 = b*z
    D = d*gamma*g
    # Basis A, M, Z, V. All leading entries real.
    A, M, Z, V = range(4)
    Gram = Matrix([[g,g,-u*Z0,D],
                   [g,g+z/t,Z0,0],
                   [-u*Z0,Z0,Z0,-d*gamma*Z0*(u+g/z)],
                   [D,0,-d*gamma*Z0*(u+g/z),D]])
    # Columns are variations after taking normalized leading traces.
    L = Matrix([[1,c,b*c,d],[0,0,-b,0],[0,0,1,0],[0,0,0,0]])
    # Compare eta(uv^dagger) = <Lambda_v,u> - <v,Lambda_u>.
    eta = Gram*L - L.T*Gram
    y = Matrix([t,a,0,0])
    target = Gram[:,M]*(Gram*y).T
    checks = [(Z,j) for j in range(4)] + [(i,V) for i in range(3)]
    for i,j in checks:
        zero(eta[i,j]-target[i,j])
    zero(eta[Z,V]-d*q*Z0)
    zero((Gram*y)[Z])
    zero((Gram*y)[M]-g-u*z)
    print("K4 all seven listed contractions, the pivot and Y pairings verified.")


def alignment():
    v, A, R = symbols("v A R", positive=True)
    t, u = 1-v, v/(1-v)
    T = t*A**2
    # radial variation on a click. R=(1-v) exp(-(1-v)A^2)
    def dot(f):
        return v*(diff(f,v) + R*(A**2-1/t)*diff(f,R))
    def dA(f):
        return diff(f,A) - 2*t*A*R*diff(f,R)
    M = A/(1-R)
    x = u*(1/(1-R)-T*R/(1-R)**2)
    B = dot(M)-u*dA(M)*(M-A)
    shown = -u*R/(1-R)**2*(2-T*(1+R)/(1-R))*A
    zero(B-shown)
    zero(dA(x)-2*t*B)
    print("K12 click formula for B_* and radial x-gradient verified.")


def correction():
    # A single matrix-unit basis computation in the complexification.
    # Columns flattened by output then input. The bilinear covariance
    # of skew directions must be minus the swap in those two slots.
    from sympy import eye, zeros
    for m in range(1,6):
        vec=[]
        for i in range(m):
            def e(i,j):
                return eye(m*m)[:,m*i+j]
            vec.append(I*e(i,i))
            for j in range(i):
                vec.append((e(i,j)-e(j,i))/sqrt(2))
                vec.append(I*(e(i,j)+e(j,i))/sqrt(2))
        B = Matrix.hstack(*vec)
        swap = zeros(m*m)
        for i in range(m):
            for j in range(m):
                swap[i*m+j,j*m+i] = 1
        assert B*B.H == eye(m*m)
        assert B*B.T == -swap
    print("Complex skew-basis covariances verified exactly in dimensions 1 through 5.")


if __name__ == '__main__':
    start=monotonic()
    volume()
    divergence()
    alignment()
    correction()
    print("elapsed %.2fs"%(monotonic()-start))
