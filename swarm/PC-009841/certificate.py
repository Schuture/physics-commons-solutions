"""Exact polynomial certificate for the spin rate comparison in twocopy.md.
Run with Python 3. No packages are needed. Exponents are ordered as b, y.
The formulas for the numerator of the two derivatives are also checked
against formal differentiation of the original rational generating function.
"""
from collections import defaultdict


class P(dict):
    def __init__(self, x=0):
        if isinstance(x, int):
            x = {(0, 0): x}
        super().__init__({k: v for k, v in x.items() if v})

    def __add__(self, other):
        z = defaultdict(int, self)
        for k, v in P(other).items():
            z[k] += v
        return P(z)

    __radd__ = __add__

    def __mul__(self, other):
        z = defaultdict(int)
        other = P(other)
        for (i, j), v in self.items():
            for (k, l), w in other.items():
                z[i+k, j+l] += v*w
        return P(z)

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __pow__(self, n):
        z = P(1)
        for _ in range(n):
            z *= self
        return z

    def deriv(self, i):
        return P({(j-(i == 0), k-(i == 1)): v*(j, k)[i]
                  for (j, k), v in self.items() if (j, k)[i]})

    def homogenize(self, x, y, a, degree):
        t = P()
        for (i, j), v in self.items():
            assert degree >= i+j
            t += v*x**i*y**j*a**(degree-i-j)
        return t


def proof():
    b, y = P({(1, 0): 1}), P({(0, 1): 1})
    a, h, e = 1+b, b+y, b
    c = a*h**2+(a+2*h)*e**2
    d = a*c*(a**2-e**2)
    t = (a+h)*((a*h**2+(a+3*h)*e**2)*(a**2-e**2) + e**2*c)
    v = e*(a*h+e**2)*((2*a+3*h)*(a**2-e**2)+c)

    # Independent differentiation with variables H,E before substitution.
    H, E = b, y
    p = H**2+(1+2*H)*E**2
    q = 1-E**2
    ph = p.deriv(0)*q - p*q.deriv(0)
    pe = p.deriv(1)*q - p*q.deriv(1)
    n_num = (1+H)*(H*ph+E*pe)
    x_num = E*(1+H)*ph+(H+E**2)*pe
    assert n_num.homogenize(h, e, a, 6) == 2*t
    assert x_num.homogenize(h, e, a, 6) == 2*v
    assert (p*q).homogenize(h, e, a, 6) == d
    print("Derivative identities OK")

    def term(sign):
        return ((h+sign*e)**2*(t**2+sign*(t-d)*v)**2 *
                (t-sign*v)*(t**2*(t+d)-sign*(t-d)*(t+2*d)*v))

    diff = term(1)-term(-1)
    if not diff or min(diff.values()) <= 0:
        raise ArithmeticError("Coefficient certificate failed")
    print("Strict rate inequality OK")
    print("Monomials", len(diff))
    print("Total degree", max(i+j for i, j in diff))
    print("Smallest nonzero coefficient", min(diff.values()))
    print("Value at (1,1)", sum(diff.values()))
    leading = P({(i,j): v for (i,j),v in diff.items() if i <= 3})
    assert leading == 4*b**3*y**16*(1+y)**4*(2*y**2+4*y+1)
    print("Cubic term at zero verified")


if __name__ == "__main__":
    proof()
