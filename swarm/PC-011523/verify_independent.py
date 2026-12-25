"""Standalone independent verification script for PC-011523 key formulas and results.
Re-derives analytical checks from scratch (SymPy / direct quadrature / dense matrices)
without relying on bem_contact.py or electrostatics.py internals.

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011523/verify_independent.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad

DATA = Path(__file__).resolve().parent / "data"


def main() -> None:
    print("=== 1. SYMBOLIC VERIFICATION OF THEOREMS 1-4 ===")
    # Theorem 3: exact semiconductor band-bending formula (corrected Olson-Marks Eq. 15/20)
    Q, e, eps_s, eps_0, Np, V, d = sp.symbols("Q e eps_s eps_0 Np V d", positive=True)
    # Solve Q^2 = 2*e*eps_s*Np*(V - Q*d/eps_0) for Q > 0
    quad_sols = sp.solve(sp.Eq(Q**2, 2 * e * eps_s * Np * (V - Q * d / eps_0)), Q)
    Q_pos = [s for s in quad_sols if s.subs({e: 1, eps_s: 1, eps_0: 1, Np: 1, V: 1, d: 1}) > 0][0]
    Q_pos = sp.simplify(Q_pos)
    print("  Exact Q(V, Np, d, eps_s, eps_0):", Q_pos)
    print("  Limit d->0:", sp.simplify(sp.limit(Q_pos, d, 0)))
    print("  Limit d->oo:", sp.simplify(sp.series(Q_pos, d, sp.oo, 2).removeO()))
    # Check unified-eps special case
    Q_uni = sp.simplify(Q_pos.subs(eps_s, eps_0))
    print("  Unified-eps Q:", Q_uni)
    H = sp.hessian(Q_uni, (V, Np))
    assert sp.simplify(H.det()) == 0, "Hessian determinant must vanish by 1-homogeneity!"
    assert sp.simplify(H[0, 0].subs({e: 1, eps_0: 1, Np: 1, V: 1, d: 1})) < 0, "Must be strictly concave!"
    print("  1-homogeneity det(Hess) == 0 and Q_VV < 0: PASSED")

    # Universal sensitivity S(xi0) with xi0 = 2*eps*V/(e*Np*d^2)
    xi0, dv = sp.symbols("xi0 dv", positive=True)
    f_rel = (sp.sqrt(1 + xi0 * (1 + dv)) - 1) / (sp.sqrt(1 + xi0) - 1)
    S_sym = sp.simplify(-4 * sp.diff(f_rel, dv, 2).subs(dv, 0))
    S_claim = xi0 * (sp.sqrt(xi0 + 1) + 1) / (xi0 + 1) ** sp.Rational(3, 2)
    assert sp.simplify(S_sym - S_claim) == 0, "S(xi0) mismatch!"
    print("  S(xi0) exact identity PASSED; S(xi0->0) ~", sp.series(S_claim, xi0, 0, 2).removeO())

    # Theorem 4: Gaussian clipping expectation via direct numerical quadrature vs closed form
    def clip_quad(eta: float, zeta: float, alpha_res: float = 1.0) -> float:
        def integrand(z: float) -> float:
            x = 1.0 + eta * z
            if abs(x) <= zeta:
                y = x
            else:
                y = math.copysign(alpha_res * zeta, x)
            return y * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
        # Split at exact discontinuities (-zeta-1)/eta and (zeta-1)/eta
        b1 = (-zeta - 1.0) / eta
        b2 = (zeta - 1.0) / eta
        lo, hi = min(b1, b2), max(b1, b2)
        return (
            quad(integrand, -np.inf, lo, epsabs=1e-12)[0]
            + quad(integrand, lo, hi, epsabs=1e-12)[0]
            + quad(integrand, hi, np.inf, epsabs=1e-12)[0]
        )

    d4 = json.loads((DATA / "exp4_paschen_phase_diagram_theorem4.json").read_text())
    max_q_err = 0.0
    for r in d4["phase_diagram"]:
        if r["xi_um"] == 200.0 and r["eta"] > 0:
            q_val = clip_quad(r["eta"], r["zeta"], 1.0)
            max_q_err = max(max_q_err, abs(q_val - r["R_C_analytic_local_inf"]))
    assert max_q_err < 1e-10, f"Gaussian clipping quadrature error too large: {max_q_err}"
    print(f"  Theorem 4 closed-form vs scipy.integrate.quad max err: {max_q_err:.2e} PASSED")

    # Theorem 4 asymptote: eta -> oo => R_C ~ sqrt(2/pi) * zeta / eta
    asym_val = clip_quad(200.0, 1.5, 1.0)
    asym_pred = math.sqrt(2.0 / math.pi) * 1.5 / 200.0
    print(f"  Large-contrast asymptote (eta=200, zeta=1.5): exact={asym_val:.6f}, sqrt(2/pi)*zeta/eta={asym_pred:.6f}, ratio={asym_val/asym_pred:.5f}")

    # Theorem 2: check Laplace exact solution for dielectric slab + air gap independently
    z, q, s, t, er, e0, sa = sp.symbols("z q s t er e0 sa", positive=True)
    A, B = sp.symbols("A B")
    # Independent general ansatz: phi1 = A sinh(qz) + C cosh(qz) with grounded walls phi(-s/2-t)=0, phi(s/2+t)=0
    C, D1, D2 = sp.symbols("C D1 D2")
    eqs = [
        A * sp.sinh(q * s / 2) + C * sp.cosh(q * s / 2) - D1 * sp.sinh(q * t),
        -A * sp.sinh(q * s / 2) + C * sp.cosh(q * s / 2) - D2 * sp.sinh(q * t),
        e0 * q * (er * D1 * sp.cosh(q * t) + A * sp.cosh(q * s / 2) + C * sp.sinh(q * s / 2)) - sa,
        e0 * q * (er * D2 * sp.cosh(q * t) - A * sp.cosh(q * s / 2) + C * sp.sinh(q * s / 2)) + sa,
    ]
    sol = sp.solve(eqs, [A, C, D1, D2])
    assert sp.simplify(sol[C]) == 0
    Vgap = sp.simplify(2 * sol[A] * sp.sinh(q * s / 2))
    Vclaim = 2 * sa * sp.tanh(q * s / 2) / (e0 * q * (1 + er * sp.coth(q * t) * sp.tanh(q * s / 2)))
    assert sp.simplify(Vgap - Vclaim) == 0
    print("  Theorem 4 exact 3D Laplace V_gap(q,s,t,er) independent general-ansatz check: PASSED")

    print("\n=== 2. CHECK SAVED EXPERIMENT DATA INTEGRITY ===")
    d0 = json.loads((DATA / "exp0_validations.json").read_text())
    print("  Westergaard N=512 L2 err:", d0["westergaard"][3]["L2_rel"])
    print("  Dense vs FFT-BEM N=24 Linf diff:", d0["dense_vs_fft_bem"][1]["Linf_rel_diff"])
    print("  Keller duality rel err:", d0["dielectric_fv"]["keller_rel_err"])
    print("  Gaussian clip MC max err:", d0["gaussian_clip_mc_max_err"])
    for c in d0["paschen_solver"]["cases"]:
        assert c["final_max_Vg_over_Vp"] <= 1.001, f"Paschen violation: {c}"
    print("  All Paschen final |V_gap|/V_P <= 1.001: PASSED")


if __name__ == "__main__":
    main()
