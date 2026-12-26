"""Fast targeted extra checks for PC-003818:
  1. mpmath dps=50 check at l=5 with n_steps=1000 (resolving RK4 step stability for large l/r).
  2. lmax=120, 140 continuation on M1_curved + O(l^-4) tail estimate.
  3. Z2ThreeFieldTrap unstable-eigenvector-seeded growth rate.
  4. Compare grouped GY integration with individual partial waves.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json, pathlib
import numpy as np
from scipy.linalg import eigh, solve
from scipy.special import zeta

from potentials import get_primary_models, Z2ThreeFieldTrap
from coupled_det import (
    solve_bounce_bvp, matrix_gy_l, matrix_gy_l_mpmath, gy_partial_waves,
)
from path_deform_analysis import make_fvm_radial, build_hessian_and_blocks, spectral_summary

out_dir = pathlib.Path(__file__).resolve().parent
models = get_primary_models()
init_g = lambda r, amp: (0.5 * (1.0 - np.tanh((r - 2.0) / 0.9)))[:, None] * np.asarray(amp)[None, :]

# 1. mpmath l=0, 2, 5 with sufficiently fine RK4 step
pot1 = models["M1_curved"]
b1 = solve_bounce_bvp(pot1, lambda r: init_g(r, [1.7, 0.75]), rmax=22.0, tol=1e-11)
mp_fine = []
for l, ns in [(0, 400), (2, 600), (5, 1000)]:
    r_gy, _, _ = matrix_gy_l(l, b1, pot1, rmax=20.0, rtol=1e-12, atol=1e-14)
    r_mp = matrix_gy_l_mpmath(l, b1, pot1, rmax=20.0, dps=50, n_steps=ns)
    mp_fine.append({"l": l, "n_steps": ns, "GY_float64": r_gy, "GY_mpmath_dps50": r_mp, "rel_diff": abs(r_gy - r_mp) / abs(r_mp)})
    print(f"MP fine l={l} (n={ns}): GY={r_gy:.12f}, MP={r_mp:.12f}, rel={abs(r_gy-r_mp)/abs(r_mp):.3e}", flush=True)

# 2. lmax = 100, 120, 140 continuation on M1_curved (from stored partial sum or quick loop l=101..140!)
res_b = json.loads((out_dir / "results_partB.json").read_text())
I1 = res_b["M1_curved"]["I1"]
I2 = res_b["M1_curved"]["I2"]
ln_100 = res_b["M1_curved"]["ln_det_abs"]
s_ext = ln_100
lmax_ext = [{"lmax": 100, "ln_det_WKB2": ln_100, "D_factor": float(np.exp(-0.5 * ln_100)), "rem_l": res_b["M1_curved"]["tail_last"]}]
more_waves = gy_partial_waves(b1, pot1, 101, 140, 22.0, 1e-11, 1e-13)
more_terms = []
for l in range(101, 141):
    Rl = more_waves[l]
    nu = l + 0.5
    rem = (2 * l + 1) * (np.log(Rl) - I1 / (2.0 * nu) + I2 / (8.0 * nu**3))
    more_terms.append({"l": l, "Rl": Rl, "rem": float(rem)})
    s_ext += rem
    if l in (120, 140):
        lmax_ext.append({"lmax": l, "ln_det_WKB2": float(s_ext), "D_factor": float(np.exp(-0.5 * s_ext)), "rem_l": float(rem)})
        print(f"M1 lmax={l}: ln_det={s_ext:.10f}, D={np.exp(-0.5*s_ext):.10f}, rem_l={rem:.3e}", flush=True)
# Separate two approximations. Assume b_l = C/(l+1/2)^4 with C fitted at K.
# Sum this *model* with a Hurwitz zeta, and compare to the integral estimate.
for row in lmax_ext:
    nu = row["lmax"] + 0.5
    # Undo the analytic sum of the second subtraction beyond this cutoff.
    # The verifier recomputes the same WKB1 value from individual ratios.
    row["ln_det_WKB1"] = float(row["ln_det_WKB2"] + 0.25 * I2 * zeta(2.0, nu + 1))
    tail_zeta = float(row["rem_l"] * nu**4 * zeta(4.0, nu + 1))
    row["tail_integral"] = nu * row["rem_l"] / 3
    row["tail_zeta_model"] = tail_zeta
    row["ln_det_zeta_model"] = row["ln_det_WKB2"] + tail_zeta
tail_est_140 = (140.5 / 3.0) * lmax_ext[-1]["rem_l"]
tail_est_100 = (100.5 / 3.0) * lmax_ext[0]["rem_l"]
print(f"Tail est beyond l=100: {tail_est_100:.3e}; beyond l=140: {tail_est_140:.3e}; ln_det_inf_est={s_ext + tail_est_140:.10f}")

# 3. Z2 unstable-eig seeded check
pot_z2 = Z2ThreeFieldTrap(g_z=2.0)
b_trap = solve_bounce_bvp(pot_z2, lambda r: np.stack([
    1.88 * 0.5 * (1.0 - np.tanh((r - 2.0) / 0.9)),
    0.56 * 0.5 * (1.0 - np.tanh((r - 2.0) / 0.9)),
    np.zeros_like(r)
], axis=1), rmax=20.0, tol=1e-11)
rz, hz, wz, Lz = make_fvm_radial(100, 14.0)
swz = np.sqrt(wz)
blk = build_hessian_and_blocks(pot_z2, b_trap["sol"], rz, wz, Lz)
sp = spectral_summary(blk, Lz, 3)
evS, vecS = eigh(blk["S_perp"])
alpha = 0.25 * sp["alpha_crit"]
pred_rate = 1.0 - alpha * evS[0]
u_p = 1e-4 * vecS[:, 0]
dx = np.zeros(len(rz))
phi_b, Qt, Qp = blk["phi_b"], blk["Q_t"], blk["Q_perp"]
def full_res(dxc, upc):
    phi = phi_b + (Qt @ dxc + Qp @ upc).reshape(len(rz), 3) / swz[:, None]
    return (Lz @ (phi * swz[:, None]) + pot_z2.grad(phi) * swz[:, None]).ravel(), phi
errs = [float(np.linalg.norm(u_p))]
for _ in range(25):
    for _ in range(10):
        res, phi = full_res(dx, u_p)
        rt = Qt.T @ res
        if np.linalg.norm(rt) < 1e-14:
            break
        H = np.kron(Lz, np.eye(3))
        Hs = pot_z2.hess(phi)
        for j in range(len(rz)):
            H[3*j:3*j+3, 3*j:3*j+3] += Hs[j]
        dx += solve(Qt.T @ H @ Qt, -rt, assume_a="sym")
    res, _ = full_res(dx, u_p)
    u_p = u_p - alpha * (Qp.T @ res)
    errs.append(float(np.linalg.norm(u_p)))
emp_rate = float(np.median([errs[k] / errs[k - 1] for k in range(1, len(errs))]))
v_cart = (Qp @ vecS[:, 0]).reshape(len(rz), 3)
z_frac = float(np.sum(v_cart[:, 2]**2) / np.sum(v_cart**2))

# 4. Compare the grouped ODEs with direct, individually integrated waves.
by_l = {t["l"]: t["Rl"] for t in res_b["M1_terms"] + more_terms}
group_check = []
for l in [2, 5, 40, 100, 140]:
    single = matrix_gy_l(l, b1, pot1, rmax=22.0, rtol=1e-11, atol=1e-13)[0]
    group_check.append({"l": l, "grouped": by_l[l], "single": single,
                        "relative_difference": abs(by_l[l] / single - 1)})
extra = {
    "M1_group_check": group_check,
    "M1_terms_ext": more_terms,
    "M1_mpmath_fine": mp_fine,
    "M1_lmax_ext": lmax_ext,
    "M1_tail_est_beyond_100": float(tail_est_100),
    "M1_tail_est_beyond_140": float(tail_est_140),
    "M1_ln_det_extrapolated_100": float(ln_100 + tail_est_100),
    "M1_ln_det_extrapolated": float(s_ext + tail_est_140),
    "M1_D_extrapolated": float(np.exp(-0.5 * (s_ext + tail_est_140))),
    "Z2_eig_seeded": {
        "lam1_S": float(evS[0]), "alpha": float(alpha),
        "pred_rate": float(pred_rate), "emp_rate": emp_rate,
        "z_direction_fraction": z_frac,
    },
    "turning_point_note": "An interior zero of |phi_b'| can make delta e_t = P_perp u_perp' / |phi_b'| singular.",
}
(out_dir / "results_extra.json").write_text(json.dumps(extra, indent=2, allow_nan=False) + "\n")
print("Saved results_extra.json")
