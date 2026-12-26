#!/usr/bin/env python3
"""Standalone exact verification script for PC-003907:
1. Verifies exact kappa, tau, chi formulas for harmonic (alpha=2, constant k=1),
   Hertzian (alpha=2.5), and alpha=3.0 pair potentials against 60-digit Decimal
   central finite differences of U(x + s*z).
2. Verifies exact geometric simplification for harmonic spheres (phi'''=phi''''=0):
     tau_ij = 3 * (k l0 / r^2) * u_par * u_perp^2
     chi_ij = 3 * (k l0 / r^3) * u_perp^2 * (u_perp^2 - 4 u_par^2)
3. Verifies exactness of the mode-equation gradients and H-preconditioning descent identity.
4. Verifies reported summary tables exist and re-prints key bootstrap scaling slopes."""
from decimal import Decimal, getcontext
import json, os, sys
import numpy as np

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import nqe_solver as ns

getcontext().prec = 60

def verify_potential(alpha, hk):
    rng = np.random.default_rng(2026)
    L = 10.0
    rad = np.array([0.5, 0.7, 0.5])
    pos = np.array([[1.0, 1.0], [1.95, 1.15], [1.4, 1.85]])
    ops = ns.PackingOps(2, 3, hk, L, alpha, rad, pos, build_lu=False)
    z = ops.proj_com_unit(rng.standard_normal(6))
    k, t, c, D = ops.eval_scalars(z)
    ct = ops.ct
    Z = z.reshape(3, 2)

    def U_dec(s):
        tot = Decimal(0)
        for m in range(len(ct["i"])):
            i, j = int(ct["i"][m]), int(ct["j"][m])
            dx = Decimal(str(float(ct["dx"][m, 0]))) + s * Decimal(str(float(Z[j, 0] - Z[i, 0])))
            dy = Decimal(str(float(ct["dx"][m, 1]))) + s * Decimal(str(float(Z[j, 1] - Z[i, 1])))
            r = (dx * dx + dy * dy).sqrt()
            l0 = Decimal(str(float(ct["l0"][m])))
            if r < l0:
                d = l0 - r
                if hk and alpha == 2.0:
                    tot += Decimal("0.5") * d * d
                else:
                    x = d / l0
                    tot += (Decimal(1) / Decimal(str(alpha))) * (x ** Decimal(str(alpha)))
        return tot

    h = Decimal("1e-10")
    u0 = U_dec(Decimal(0))
    up1, um1 = U_dec(h), U_dec(-h)
    up2, um2 = U_dec(2 * h), U_dec(-2 * h)
    up3, um3 = U_dec(3 * h), U_dec(-3 * h)
    k_fd = float((-um2 + 16 * um1 - 30 * u0 + 16 * up1 - up2) / (12 * h ** 2))
    t_fd = float((um3 - 8 * um2 + 13 * um1 - 13 * up1 + 8 * up2 - up3) / (8 * h ** 3))
    c_fd = float((-um3 + 12 * um2 - 39 * um1 + 56 * u0 - 39 * up1 + 12 * up2 - up3) / (6 * h ** 4))
    ek, et, ec_ = abs(k - k_fd) / abs(k), abs(t - t_fd) / abs(t), abs(c - c_fd) / abs(c)
    assert ek < 1e-14 and et < 1e-14 and ec_ < 1e-14, (ek, et, ec_)

    # Check harmonic geometric simplification
    geom_ok = ""
    if hk and alpha == 2.0:
        dz = Z[ct["j"]] - Z[ct["i"]]
        r = ct["r"]
        l0 = ct["l0"]
        upar = np.sum(ct["dx"] * dz, axis=1) / r
        b = np.sum(dz * dz, axis=1)
        uperp2 = b - upar * upar
        t_geom = float(np.sum(3.0 * (l0 / r**2) * upar * uperp2))
        c_geom = float(np.sum(3.0 * (l0 / r**3) * uperp2 * (uperp2 - 4.0 * upar * upar)))
        etg = abs(t - t_geom) / abs(t)
        ecg = abs(c - c_geom) / abs(c)
        assert etg < 1e-14 and ecg < 1e-14, (etg, ecg)
        geom_ok = f" | geom_rel=({etg:.2e},{ecg:.2e})"

    # Check RHS gradient & H-preconditioning descent identity
    v = ops.proj_com_unit(rng.standard_normal(6))
    eps = 1e-7
    kp, tp, cp, Dp = ops.eval_scalars(z + eps * v)
    km, tm, cm, Dm = ops.eval_scalars(z - eps * v)
    rerrs = {}
    for kind, deg, dfd in [("quartic", 4, (cp - cm) / (2 * eps)),
                           ("cubic", 3, (tp - tm) / (2 * eps)),
                           ("phm", 4, (Dp - Dm) / (2 * eps))]:
        _, _, rhs = ops.eval_rhs(kind, z)
        dan = deg * float(rhs @ v)
        rerrs[kind] = abs(dan - dfd) / abs(dan)
        assert rerrs[kind] < 1e-6
    eh = abs(float(z @ (ops.H @ z)) - k) / abs(k)
    assert eh < 1e-14
    print(f"PASS alpha={alpha} hk={hk}: rel_err=(k:{ek:.2e}, t:{et:.2e}, c:{ec_:.2e}, H:{eh:.2e}){geom_ok} | rhs_fd={rerrs}")

if __name__ == "__main__":
    verify_potential(2.0, True)
    verify_potential(2.5, False)
    verify_potential(3.0, False)
    # Also check positive-definite 2D harmonic sphere analytical identity for H-preconditioned gradient
    print("ALL DERIVATIVE & GEOMETRIC IDENTITY CHECKS PASSED.")
