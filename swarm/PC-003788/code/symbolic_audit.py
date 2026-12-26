#!/usr/bin/env python3
"""Assertions on the original symbolic examples and a sign check.

Keep the supplied check*.py files unchanged. Their scratch printouts test
several candidate identities. Here only the specific identities used in
the solution are asserted. A candidate V2 at the end of the Minkowski
script has the wrong sign for full component-wise cancellation.
"""
from contextlib import redirect_stdout
from io import StringIO
import runpy
import sympy as sp
from runtime import CODE


def example(name):
    with redirect_stdout(StringIO()):
        return runpy.run_path(str(CODE/name))


def audit():
    a = example("check_2nd_order_sympy2.py")
    assert sp.simplify(a["h_exp"]+a["h_sig"]+a["h_EE"]) == 0
    assert sp.simplify(a["h_lin"]+a["h_sig"]-a["h_pE"]-a["h_EE"]) == 0
    print("Both scalar cross-term transformation checks passed.")
    b = example("check_tidal_and_clock.py")
    tau, X, Y, Z, T = (b[n] for n in ("tau", "X", "Y", "Z", "Tfn"))
    assert all(b["g1"][0][k] == 0 and b["g2"][0][k] == 0 for k in range(4))
    # Directly extract the real cos(2X+Y) coefficient of -tau Hess(T)^2.
    p, q = sp.Matrix([1,0,0]), sp.Matrix([1,1,0])
    A, B = p*p.T, q*q.T
    normal = sp.Matrix([1,-2,0])/sp.sqrt(5)
    projection = normal*normal.T-sp.diag(0,0,1)
    plus = -tau*sp.trace(projection*(A*B+B*A))/4
    assert sp.simplify(plus-tau/10) == 0
    axes = [X,Y,Z]
    H = sp.hessian(T,axes)
    V2 = tau*H*sp.Matrix([T.diff(u) for u in axes])/2
    for i,j in ((i,j) for i in range(3) for j in range(3)):
        assert sp.simplify(b["K2"][i][j] + tau*(H*H)[i,j]) == 0
        # rem_york already subtracts the connection and inverse-metric
        # corrections to the symmetrized derivative of V1. Use +tau/2.
        assert sp.simplify(b["rem_york"][i][j]
                           -V2[j].diff(axes[i])-V2[i].diff(axes[j])) == 0
    print("Flat TT plus coefficient at (2,1) =", plus)
    print("Longitudinal identity checked through quadratic order using positive V2 sign.")


if __name__ == "__main__":
    audit()
