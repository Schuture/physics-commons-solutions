"""Compare the differentiated column with the cofactor form of Ekstedt (D.9).

Use the free-normalized basis in solution.md. Both methods use the same
bounce and homogeneous GY solutions. The cofactor calculation has no z_1.
Also remove the isolated low eigenvalue of a finite-difference matrix, a
check of both models that shares only the background with the GY methods.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import json
from pathlib import Path
import numpy as np
from scipy.special import spherical_in
from coupled_det import (matrix_gy_l, matrix_gy_l1_zeromode_exact,
                         solve_bounce_bvp, gl_panel_nodes)
from potentials import get_primary_models
from run_all import fd_comparison, init_guess


def compare(b, pot, radius):
    # For a diagonal minor, row and column rescalings cancel: A_ii and
    # T_ii have the same principal minors, since A = F^-1 T F.
    tol = {"rtol": 1e-11, "atol": 1e-13}
    _, T, _ = matrix_gy_l(1, b, pot, rmax=radius, **tol)
    z = matrix_gy_l1_zeromode_exact(b, pot, rmax=radius, **tol)
    m = b["m_f"]
    c = (b["U_f"].T @ b["grad_phi0"]) / m**2
    # Use the lightest component, nonzero in these solutions. Compute only
    # w_1 by quadrature so that cancellation in the heavier tails is avoided.
    r, weights = gl_panel_nodes(0, radius, n_panels=36, order=24)
    val = b["sol"].sol(r)
    u = r[:, None] * val[pot.nf:].T
    dW = pot.hess(val[:pot.nf].T) - b["W_f"]
    dWu1 = np.einsum("i,nij,nj->n", b["U_f"][:, 0], dW, u)
    f1 = (m[0] * r) * spherical_in(1, m[0] * r)
    w1 = -np.dot(weights, f1 * dWu1)
    norm2 = np.dot(weights, np.sum(u*u, axis=1))
    minor = np.linalg.det(T[1:, 1:])
    if abs(c[0] * w1) < 1e-10:
        raise ValueError("Choose a nonzero pivot for the cofactor comparison")
    ratio = norm2 * minor / (c[0] * w1)
    return {
        "radius": radius, "c1": float(c[0]), "w1_integral": float(w1),
        "u0_norm2": float(norm2), "minor11": float(minor),
        "R1_prime_cofactor": float(ratio), "R1_prime_z1": z["R1_prime"],
        "R1_prime_wint": z["R1_prime_wint"],
        "rel_diff_cofactor_z1": float(abs(ratio/z["R1_prime"] - 1)),
    }


def main():
    models = get_primary_models()
    outputs, fd = {}, {}
    for model, amp in [("M1_curved", [1.7, 0.75]), ("M4_three_field", [1.7, 0.7, 0.3])]:
        pot = models[model]
        b = solve_bounce_bvp(pot, lambda r: init_guess(r, amp), rmax=22.0, tol=1e-11)
        outputs[model] = [compare(b, pot, radius) for radius in (14., 18., 22.)]
        for row in outputs[model]:
            print(model, row, flush=True)
        fd[model] = fd_comparison(1, b, pot, outputs[model][-1]["R1_prime_z1"])
        print(f"{model} FD primed l=1 extrapolation {fd[model]['richardson']:.10f}", flush=True)
    outputs["fd_checks"] = fd
    path = Path(__file__).with_name("results_zero_mode.json")
    path.write_text(json.dumps(outputs, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
