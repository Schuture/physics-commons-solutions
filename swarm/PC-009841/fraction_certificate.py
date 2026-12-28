"""Exact sign certificate for inverse curvature in fraction.md. Python 3."""
from collections import defaultdict
from math import comb


class P(dict):
    def __init__(self, arg=0):
        if isinstance(arg, int):
            arg = {(0, 0, 0): arg}
        super().__init__({k: v for k, v in arg.items() if v})

    def __add__(self, other):
        z = defaultdict(int, self)
        for k, v in P(other).items():
            z[k] += v
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        z = defaultdict(int)
        other = P(other)
        for (i,j,k), v in self.items():
            for (a,b,c), w in other.items():
                z[i+a,j+b,k+c] += v*w
        return P(z)

    __rmul__ = __mul__

    def deriv(self, t):
        z = {}
        for key,v in self.items():
            if key[t]:
                k = list(key)
                k[t] -= 1
                z[tuple(k)] = key[t]*v
        return P(z)

    def change(self):
        # Substitute u = v/(1+v), f = h/(1+h) and clear denominators.
        a = max(k[0] for k in self)
        b = max(k[1] for k in self)
        z = defaultdict(int)
        for (i,j,k), t in self.items():
            for v in range(a-i+1):
                for h in range(b-j+1):
                    z[i+v,j+h,k] += t*comb(a-i,v)*comb(b-j,h)
        print("Cleared powers", a,b)
        return P(z)


def main():
    u,f,r = (P({(1,0,0):1}),P({(0,1,0):1}),P({(0,0,1):1}))
    A = 1+r
    D = A*(A+f)
    N = D-2*f
    Q0 = 1-u*u
    Qp = A*A-r*r*u*u
    Qw = D*D-N*N*u*u
    U = Qp*Qw-2*r*A*Q0*Qw+N*D*Q0*Qp
    V = 2*u*A*A*Q0*Qp
    # u'(f)=V/U. Compute -U^3 u''(f).
    H = (V*U.deriv(1)-U*V.deriv(1))*U+(V*U.deriv(0)-U*V.deriv(0))*V
    T = H.change()
    if not T or min(T.values()) <= 0:
        raise ArithmeticError("Sign certificate failed")
    print("Inverse concavity certified")
    print("Monomials",len(T))
    print("Minimum coefficient",min(T.values()))
    print("Sum of coefficients",sum(T.values()))


if __name__ == "__main__":
    main()

