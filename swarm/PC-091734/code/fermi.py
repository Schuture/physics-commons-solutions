"""Small exterior-algebra test of Appendix I. Diagnostic, not a proof."""
from itertools import product
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from scipy.integrate import solve_ivp

n = 2                           # four auxiliary modes and two retained modes
m = 3*n
dim = 1 << m
eye = np.eye(dim, dtype=complex)
low = np.array([b.bit_count() <= 4 for b in range(dim)])
cut = np.diag(low.astype(float))

# Auxiliary modes first, occupied subsets encoded in the low-order bits.
def creator(i):
    E = np.zeros((dim, dim), complex)
    for b in range(dim):
        if not b & (1 << i):
            E[b | (1 << i), b] = (-1)**((b & ((1 << i)-1)).bit_count())
    return E

ops = np.array([creator(i) for i in range(m)])
bilin = np.array([[b@c.T for c in ops] for b in ops])
def field(v):
    t = np.tensordot(v, ops, axes=1)
    return t+t.conj().T

def additive(g):
    return np.tensordot(g, bilin, axes=2)

def modes(z):
    p = np.zeros(m, complex)
    y = np.zeros((m, m), complex)
    for j in range(n):
        c = np.exp(1j*([1.27, 2.38][j]*z+0.39))
        p[2*j:2*j+2] = [c, c.conjugate()]
        y[2*j:2*j+2, 2*n+j] = [c, -c.conjugate()]
    return p/np.sqrt(2), (y+y.conj().T)/np.sqrt(2)

generators = []
for time in (.1, 1.76):
    p, g = modes(time)
    P = field(p)
    Y = additive(g)
    assert norm(P@P - n*eye) < 1e-12
    res = max(norm(P@Y-Y@P), norm(cut@(P@cut@Y-Y@cut@P)@cut))
    print('commutator', res)
    assert res < 1e-12
    # Allow the second generator to mix all modes, as in the rotated picture.
    generators.append((P*.23, Y + .2*additive(np.diag(np.arange(m)))))

initial = (eye[:, 0]+.3*eye[:, 1 << 4]-.45j*eye[:, 1 << 5])
initial /= norm(initial)
def trace(v):
    v = v.reshape(1 << n, 1 << (2*n))
    return v@v.conj().T

def out(s):
    err = 0.
    avg = np.zeros((4, 4), dtype=complex)
    for signs in product((1., -1.), repeat=2):
        v = initial
        w = initial
        for sign, (P, Y) in zip(signs, generators):
            v = expm(1j*sign*P)@(expm(1j*sign*s*Y)@v)
            w = expm(1j*sign*cut@P@cut)@(expm(1j*sign*s*cut@Y@cut)@w)
        err = max(norm(w-v), err)
        avg += trace(v)/4
    assert err < 1e-12
    return avg

assert norm(out(0.)-trace(initial)) < 1e-12
print('linear coefficient', norm(out(1e-5)-out(-1e-5))/2e-5)
errors = [norm(out(s)-trace(initial)) for s in [.04, .02, .01, .005]]
print('errors', errors, 'ratios', np.array(errors[:-1])/errors[1:])
assert 3.99 < errors[-2]/errors[-1] < 4.01

# Verify the vacuum-to-t differential by integrating the number-preserving
# three-dimensional dynamics and the first insertion in its interaction frame.
def pulse(delta, phi):
    g = .42
    target = 1j*g*g*np.sqrt(np.pi)/delta
    def rhs(z,u):
        U = u[:9].reshape(3, 3)
        v = np.exp(1j*(delta*z-phi))
        p = np.array([v, v.conjugate(), 0])/np.sqrt(2)
        q = np.multiply([1., -1., 1.], p)
        H = np.outer(q, [0., 0., 1.])
        H += H.T.conj().copy()
        f = g*np.exp(-z*z/2)
        return -1j*f*np.concatenate(((H@U).ravel(), U.conj().T@p))
    y = np.r_[np.eye(3).ravel(), np.zeros(3)].astype(complex)
    sol = solve_ivp(rhs, (-9, 9), y, method='DOP853', rtol=2e-12, atol=1e-14)
    assert sol.success
    val = sol.y[-1, -1]/target
    print(f'delta {delta:g} phase {phi:g} scaled transfer {val.real:.8f} imaginary {val.imag:.3g}')
    assert abs(val-1) < 0.025
for delta, phi in [(-9., .4), (9., 1.2), (19., -1.7)]:
    pulse(delta, phi)
