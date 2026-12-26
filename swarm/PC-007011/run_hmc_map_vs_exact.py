#!/usr/bin/env python3
"""
Save exact 3D Yoshida IR-preconditioned HMC vs MAP vs MAP+linear-Wiener-logdet
validation on N_g = 32^3 (local & equilateral, kF = 0.095, L = 1000, z = 0.5)
plus HMC vs linear exact check on 10 local boxes (wait: 10*4s=40s? Use 4 boxes!).
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT, DELTA_C, P_UNIVERSAL, K_NL_EQ


def run_shape(shape, n_boxes=2, n_burn=45, n_prod=65, eps=0.20, n_leap=3):
    cosmo = Cosmology()
    N = 32; L = 1000.0; z = 0.5; kF = 0.095; P_eps = 1.0 / 3e-4; dV = (L / N)**3
    b1L, b2L, bK2L, b_nab = 1.0, 0.5, -0.3, 0.0
    b1E0 = 1.0 + b1L
    fm = ForwardModel2LPT(N, L, cosmo, z=z, shape=shape, k_ic=kF)
    mask_F = (fm.kmag > 0) & (fm.kmag <= kF)
    P_L = fm.M_z**2 * fm.Pphi
    var_k = fm.pk_scale * P_eps
    h = 2.0 if shape == "local" else 20.0

    # Analytic linear Wiener log-det derivative w.r.t. f_NL at f_NL = 0
    if shape == "local":
        b_phi = 2.0 * DELTA_C * (b1E0 - P_UNIVERSAL)
        inv_M = np.where(fm.ic_mask, 1.0 / np.where(fm.ic_mask, fm.M_z, 1.0), 0.0)
        db1E_df = b_phi * inv_M
    else:
        db1E_df = np.zeros_like(P_L)
    d_wiener_logdet = -0.5 * float(np.sum(np.where(
        mask_F, fm.mult * (2.0 * b1E0 * db1E_df * P_L / (P_eps + b1E0**2 * P_L)), 0.0
    )))

    # 4th-order symmetric Yoshida coefficients
    c1 = 1.0 / (2.0 * (2.0 - 2.0**(1.0 / 3.0)))
    c2 = (1.0 - 2.0**(1.0 / 3.0)) * c1
    d1 = 2.0 * c1
    d2 = -(2.0**(1.0 / 3.0)) * d1

    def score_fnl(xc, dd):
        rp = np.where(mask_F, fm.combine_delta_and_coeffs(fm.forward_operators(xc, +h, False), +h, b1L, b2L, bK2L, b_nab) - dd, 0.0)
        rm = np.where(mask_F, fm.combine_delta_and_coeffs(fm.forward_operators(xc, -h, False), -h, b1L, b2L, bK2L, b_nab) - dd, 0.0)
        return -0.5 * float(np.sum(fm.mult * (rp.real**2 + rp.imag**2 - rm.real**2 - rm.imag**2))) / (2.0 * h * var_k)

    rows = []
    t0 = time.time()
    for s in range(n_boxes):
        rng = np.random.default_rng(777 + s)
        xt = rng.standard_normal((N, N, N))
        dd = fm.combine_delta_and_coeffs(fm.forward_operators(xt, 0.0), 0.0, b1L, b2L, bK2L, b_nab)
        dd += np.fft.rfftn(rng.normal(0.0, math.sqrt(P_eps / dV), (N, N, N)))

        gd2 = float(np.sum(np.where(mask_F, fm.mult * fm.k2 * (dd.real**2 + dd.imag**2), 0.0)) / (fm.pk_scale * fm.V))
        bulk = np.where(mask_F, (1.0 / 3.0) * fm.inv_k2 * P_L * gd2 / P_eps, 0.0)
        inv_m_k = np.where(mask_F, 1.0 / (1.0 + b1E0**2 * P_L / P_eps + bulk), 1.0)
        Minv = lambda p: np.fft.irfftn(np.fft.rfftn(p) * inv_m_k, s=(N, N, N), axes=(0, 1, 2))

        wf = np.sqrt(np.where(mask_F, P_L, 0.0) * (L**3 / N**3)) * b1E0 / (b1E0**2 * P_L + P_eps)
        xi = np.fft.irfftn(np.where(mask_F, wf * dd, 0.0), s=(N, N, N), axes=(0, 1, 2))
        xm = minimize(
            lambda v: fm.loss_and_grad_x(v.reshape(N, N, N), dd, mask_F, 0.0, b1L, b2L, bK2L, b_nab, P_eps),
            xi.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 25},
        ).x.reshape(N, N, N)

        s_map = score_fnl(xm, dd)
        s_map_w = s_map + d_wiener_logdet

        x = xm.copy()
        U, g = fm.loss_and_grad_x(x, dd, mask_F, 0.0, b1L, b2L, bK2L, b_nab, P_eps)
        acc = 0; vals = []; burn_vals = []
        rh = np.random.default_rng(10000 + s)
        for it in range(n_burn + n_prod):
            p = np.fft.irfftn(np.fft.rfftn(rh.standard_normal((N, N, N))) / np.sqrt(inv_m_k), s=(N, N, N), axes=(0, 1, 2))
            H0 = U + 0.5 * float(np.sum(p * Minv(p)))
            xn, gn, pn, Un = x.copy(), g.copy(), p.copy(), U
            for _ in range(n_leap):
                pn = pn - (c1 * eps) * gn
                xn = xn + (d1 * eps) * Minv(pn)
                _, gn = fm.loss_and_grad_x(xn, dd, mask_F, 0.0, b1L, b2L, bK2L, b_nab, P_eps)
                pn = pn - (c2 * eps) * gn
                xn = xn + (d2 * eps) * Minv(pn)
                _, gn = fm.loss_and_grad_x(xn, dd, mask_F, 0.0, b1L, b2L, bK2L, b_nab, P_eps)
                pn = pn - (c2 * eps) * gn
                xn = xn + (d1 * eps) * Minv(pn)
                Un, gn = fm.loss_and_grad_x(xn, dd, mask_F, 0.0, b1L, b2L, bK2L, b_nab, P_eps)
                pn = pn - (c1 * eps) * gn
            H1 = Un + 0.5 * float(np.sum(pn * Minv(pn)))
            if math.log(rh.random()) < (H0 - H1):
                x, U, g = xn, Un, gn; acc += 1
            sc = score_fnl(x, dd)
            if it < n_burn:
                burn_vals.append(sc)
            else:
                vals.append(sc)
        vals = np.array(vals)
        v0 = vals - np.mean(vals)
        vv = float(np.dot(v0, v0))
        rho1 = float(np.dot(v0[:-1], v0[1:]) / vv) if vv > 1e-30 else 0.0
        ess = float(len(vals) * max(1.0 - rho1, 0.02) / (1.0 + max(rho1, 0.0)))
        se_ess = float(np.std(vals, ddof=1) / math.sqrt(max(ess, 1.0)))
        rows.append({
            "seed": 777 + s, "acc": acc / (n_burn + n_prod),
            "s_map": s_map, "s_map_wiener": s_map_w,
            "burn_end": float(burn_vals[-1]) if burn_vals else s_map,
            "s_hmc_mean": float(np.mean(vals)),
            "s_hmc_se_naive": float(np.std(vals, ddof=1) / math.sqrt(len(vals))),
            "s_hmc_se_ess": se_ess,
            "s_hmc_std": float(np.std(vals, ddof=1)),
            "rho1": rho1, "ess": ess,
        })
    res = {
        "shape": shape, "N": N, "L": L, "z": z, "kF": kF, "P_eps": P_eps,
        "n_boxes": n_boxes, "n_burn": n_burn, "n_prod": n_prod, "eps": eps, "n_leap": n_leap,
        "d_wiener_logdet": d_wiener_logdet, "dt_s": time.time() - t0,
        "mean_acc": float(np.mean([r["acc"] for r in rows])),
        "mean_rho1": float(np.mean([r["rho1"] for r in rows])),
        "mean_ess": float(np.mean([r["ess"] for r in rows])),
        "mean_burn_end": float(np.mean([r["burn_end"] for r in rows])),
        "mean_s_map": float(np.mean([r["s_map"] for r in rows])),
        "mean_s_map_wiener": float(np.mean([r["s_map_wiener"] for r in rows])),
        "mean_s_hmc": float(np.mean([r["s_hmc_mean"] for r in rows])),
        "se_s_hmc_across_boxes": float(np.std([r["s_hmc_mean"] for r in rows], ddof=1) / math.sqrt(n_boxes)),
        "boxes": rows,
    }
    print(f"[{shape} Yoshida IR-HMC N=32 kF=0.095 ({res['dt_s']:.1f}s, acc={res['mean_acc']:.2f}, rho1={res['mean_rho1']:.2f}, ess={res['mean_ess']:.1f})]: "
          f"MAP={res['mean_s_map']:+.4f}, MAP+Wiener={res['mean_s_map_wiener']:+.4f} (dW={d_wiener_logdet:+.4f}), "
          f"burn_end={res['mean_burn_end']:+.4f}, HMC={res['mean_s_hmc']:+.4f}+/-{res['se_s_hmc_across_boxes']:.4f}")
    return res


if __name__ == "__main__":
    out = [run_shape("local"), run_shape("equilateral")]
    with open("hmc_map_vs_exact_n32.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved hmc_map_vs_exact_n32.json")
