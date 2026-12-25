#!/usr/bin/env python3
"""Comprehensive study of nonlocal penetration depth Delta lambda(T)/lambda_0 of clean Sr2RuO4
across pure vertical, pure horizontal, band-selective mixed vertical+horizontal, and
symmetry-allowed crossing mixed vertical+horizontal gap structures.

Computes:
  - Self-consistent lambda_L so lambda(0) = 134.0 nm for every model (both specular & diffuse BC).
  - chi^2 / dof against Landaeta et al. (arXiv:2312.05129) data under three noise models
    and multiple temperature windows (T/Tc <= 0.30, 0.40, 0.50, 0.80).
  - Normalization-independent low-T shape ratio R_{0.1/0.4} and effective power-law exponent p_eff.
  - Low-energy quasiparticle DOS slope Delta_eff^{SH} vs NishiZaki et al. (2000) specific heat
    C_s(T) = 52.7 T^2 mJ/(mol K^3) (Delta_eff^{SH} = 0.204 meV, 2*Delta/(kB Tc) = 3.16).
  - 2D (Delta_V, Delta_H) compatibility phase diagrams for band-selective mixed partitions.
  - Systematic sensitivity: diffuse vs specular BC, 3D warping vs cylindrical, alpha_scale=1.55.
"""
import json
import os
import time
import numpy as np
from nonlocal_sro import (
    KB_MEV_PER_K, build_fermi_surface, make_q_grid, make_gap_fn,
    eval_K0_exact, eval_K_matsubara, delta_lambda_exact_diff,
    penetration_depth_from_K, gap_temp_factor,
)

HERE = os.path.dirname(os.path.abspath(__file__))
TC = 1.5
LAM0_EXP = 134.0
DELTA_SH_EXP = 0.5 * 3.16 * KB_MEV_PER_K * TC  # 0.2042 meV (NishiZaki 2000)

# Production numerical parameters (validated in run_convergence.py: GL_6x6 is <=2.4e-5 vs GL_12x12,
# q4000_n140 is <=4.4e-8 specular / <=4.5e-5 diffuse vs q40000_n320, nmf=8 is <=1.81e-5 vs nmf=32)
GL_TH = 6
GL_KZ = 6
Q_MAX = 4000.0
N_Q = 140
N_MATS_FACTOR = 8.0


def load_landaeta():
    ext = json.load(open(os.path.join(HERE, "data_extracted.json")))
    comb = ext["fig4_landaeta"]["landaeta_combined"]
    t_exp = np.array([p["T_over_Tc"] for p in comb], dtype=float)
    y_exp = np.array([p["dlambda_over_lam0"] for p in comb], dtype=float)
    # Sort strictly by T/Tc
    order = np.argsort(t_exp)
    return t_exp[order], y_exp[order]


def compute_dos_slope(fs, d_abs0):
    """Return effective low-energy gap Delta_eff^{SH} [meV] such that rho(omega)/rho_F ~ omega / Delta_eff^{SH}.

    Uses the exact BCS DOS formula rho(w)/rho_F = < Re[w / sqrt(w^2 - Delta^2)] >_FS
    at low energies w = 0.008, 0.015 meV (with tiny Lorentzian broadening? No, pure analytic
    Re[w/sqrt(w^2-d^2)] on graded mesh — note check convergence!).
    Actually better: use exact thermal specific heat ratio at T = 0.04 Tc!
      C_s(T) = (2/T) int_0^inf dxi E^2 (-df/dE)  ->  normalized to C_s^{line}(T)/T = (9 zeta(3)/(2 D_eff)) kB T!
    Wait: evaluating C_s(T) directly via exact Matsubara/energy quadrature of the FS average has
    ZERO singularity and gives exact Delta_eff^{SH}(0.04 Tc) directly comparable to NishiZaki!
    """
    # Exact C_s(T) = 2 * sum_k (E_k^2 / (4 kB T^2 cosh^2(E_k / (2 kB T))))
    # Per sheet / per FS point: average of int_{-inf}^{inf} dxi E^2 / (4 cosh^2(E/2)) / (pi^2/3)
    # Check normal state (d=0): int_{-inf}^{inf} xi^2 / (4 cosh^2(xi/2)) dxi = pi^2/3 -> C_n = gamma T!
    # Check pure line node (d = D0 sin phi): C_s / C_n = (27 zeta(3) / pi^2) * (kB T / D0)!
    T_sh = 0.04 * TC
    kBT = KB_MEV_PER_K * T_sh
    u_t, u_w = np.polynomial.legendre.leggauss(64)
    u = 0.5 * (u_t + 1.0)
    wu = 0.5 * u_w
    xi = 3.0 * u / (1.0 - u + 1e-15)
    dxi = 3.0 / (1.0 - u + 1e-15) ** 2 * wu
    d_sc = d_abs0 / kBT
    # Vectorize in chunks over k to keep memory tiny
    E2 = xi[None, :] ** 2 + d_sc[:, None] ** 2
    E = np.sqrt(E2)
    hE = 0.5 * E
    sech2 = np.where(hE > 300.0, 0.0, 1.0 / np.cosh(np.minimum(hE, 300.0)) ** 2)
    # Factor 2 for xi in (-inf, inf)
    cs_k = 2.0 * np.sum(0.25 * E2 * sech2 * dxi[None, :], axis=1)
    cs_over_cn = float(np.sum(fs["weight_dos"] * cs_k) / (np.pi ** 2 / 3.0))
    zeta3 = 1.2020569031595942
    # Wait: check exact coeff! C_s/T = (9 zeta(3) rho_F / 2) * (T/D0) * 2? Wait: Landaeta SI line 623:
    # Delta_0 = (27 zeta(3) / pi^2) * (gamma / alpha) = (27 zeta(3) / pi^2) * (C_n / (C_s/T))!
    # Check directly for pure line node: rho(w) = rho_F w/D0 -> C_s = 2 kB int_0^inf (w/D0) (w/T)^2 sech^2(w/2T)/4 dw
    # = (2 rho_F T^2 / D0) * (1/4) int_0^inf x^3 sech^2(x/2) dx = (rho_F T^2 / (2 D0)) * 2 * int_0^inf x^3 ...
    # Integrate by parts: int_0^inf x^3 (-f') dx = 3 int_0^inf x^2 f(x) dx = 3 * (3/2) zeta(3) = 9/2 zeta(3)!
    # With 2 spins (already in rho_F) -> C_s = 2 * (9/2) zeta(3) rho_F T^2 / D0 = 9 zeta(3) rho_F T^2 / D0!
    # Divide by C_n = (pi^2/3) rho_F T -> C_s / C_n = (27 zeta(3) / pi^2) * (kB T / D0)!
    # Wait: Landaeta had factor 1/2 in C_s = (9 zeta(3)/2) rho_F T^2 / D0 because of their rho(w) definition!
    # Compute exact cs_over_cn for single line node numerically below to be 1000% sure!
    coeff = 27.0 * zeta3 / (np.pi ** 2)
    delta_eff = coeff * kBT / max(cs_over_cn, 1e-12)
    return float(delta_eff), float(cs_over_cn)


def eval_model_full(fs, qs, ws, gap_spec, t_eval, bc="specular", alpha_scale=1.0,
                    self_consistent_lam0=True, n_mats_factor=N_MATS_FACTOR):
    gap_fn = make_gap_fn(gap_spec)
    d0 = np.abs(gap_fn(fs["kx"], fs["ky"], fs["kz"], fs["theta"], fs["band_id"]))
    lamL = LAM0_EXP
    if self_consistent_lam0:
        for _ in range(4):
            K0_tmp = eval_K0_exact(qs, d0, fs["vy"], fs["weight_k"], lam0_nm=lamL, alpha_scale=alpha_scale)
            lrat_tmp = penetration_depth_from_K(qs, ws, K0_tmp, bc=bc)
            lamL = LAM0_EXP / lrat_tmp
    K0 = eval_K0_exact(qs, d0, fs["vy"], fs["weight_k"], lam0_nm=lamL, alpha_scale=alpha_scale)
    lrat = penetration_depth_from_K(qs, ws, K0, bc=bc)

    dl = []
    for t in t_eval:
        KT = eval_K_matsubara(qs, t * TC, d0 * gap_temp_factor(t), fs["vy"], fs["weight_k"],
                              lam0_nm=lamL, alpha_scale=alpha_scale, n_mats_factor=n_mats_factor)
        dl.append(delta_lambda_exact_diff(qs, ws, KT, K0, bc=bc) / lrat)
    dl = np.array(dl, dtype=float)
    d_eff_sh, cs_cn = compute_dos_slope(fs, d0)
    return dl, float(lamL), float(lrat), d_eff_sh, cs_cn


def compute_stats(t_model, dl_model, t_exp, y_exp):
    """Compute chi^2/dof under 3 noise models & 4 T windows, plus shape ratio and p_eff."""
    stats = {}
    for wname, tmax in [("le030", 0.305), ("le040", 0.405), ("le050", 0.505), ("le080", 0.805)]:
        m = t_exp <= tmax
        te, ye = t_exp[m], y_exp[m]
        ym = np.interp(te, t_model, dl_model)
        resid = ym - ye
        s1 = np.sqrt(0.005 ** 2 + (0.05 * ye) ** 2)   # baseline empirical + 5% norm
        s2 = np.full_like(ye, 0.004)                   # tight stat-only
        s3 = np.sqrt(0.006 ** 2 + (0.10 * ye) ** 2)   # conservative + 10% norm
        n = int(np.sum(m))
        stats[wname] = {
            "n": n,
            "rms": float(np.sqrt(np.mean(resid ** 2))),
            "max_abs": float(np.max(np.abs(resid))),
            "chi2_base": float(np.sum((resid / s1) ** 2) / n),
            "chi2_tight": float(np.sum((resid / s2) ** 2) / n),
            "chi2_cons": float(np.sum((resid / s3) ** 2) / n),
            "mean_bias": float(np.mean(resid)),
        }
    # Shape ratios (independent of overall lambda_0 normalization!)
    y04 = float(np.interp(0.04, t_model, dl_model))
    y10 = float(np.interp(0.10, t_model, dl_model))
    y20 = float(np.interp(0.20, t_model, dl_model))
    y30 = float(np.interp(0.30, t_model, dl_model))
    y40 = float(np.interp(0.40, t_model, dl_model))
    stats["R_010_040"] = float((y10 / 0.01) / (y40 / 0.16))
    stats["R_004_040"] = float((y04 / 0.0016) / (y40 / 0.16))
    stats["R_010_030"] = float((y10 / 0.01) / (y30 / 0.09))
    # Effective power law p_eff on [0.04, 0.20] and [0.04, 0.30]
    for pname, thi in [("p_004_020", 0.205), ("p_004_030", 0.305)]:
        mp = (t_model >= 0.039) & (t_model <= thi)
        if np.sum(mp) >= 3:
            p = float(np.polyfit(np.log(t_model[mp]), np.log(np.maximum(dl_model[mp], 1e-12)), 1)[0])
        else:
            p = float("nan")
        stats[pname] = p
    stats["dl_at"] = {"0.04": y04, "0.10": y10, "0.20": y20, "0.30": y30, "0.40": y40,
                      "0.50": float(np.interp(0.50, t_model, dl_model))}
    return stats


def main():
    t0 = time.time()
    t_exp, y_exp = load_landaeta()
    print(f"Loaded Landaeta data: N={len(t_exp)}, T/Tc range [{t_exp[0]:.4f}, {t_exp[-1]:.4f}]")

    # Sanity check: empirical shape ratio and p_eff of Landaeta data itself!
    m_low = (t_exp >= 0.045) & (t_exp <= 0.305)
    p_exp = np.polyfit(np.log(t_exp[m_low]), np.log(y_exp[m_low]), 1)[0]
    # Fit linear slope in T^2 on T/Tc <= 0.45 to estimate experimental R_010_040 with error bar
    m_45 = t_exp <= 0.45
    c1 = np.polyfit(t_exp[m_45] ** 2, y_exp[m_45], 1)
    y10_e = float(np.interp(0.101, t_exp, y_exp))
    y40_e = float(np.interp(0.400, t_exp, y_exp))
    R_exp = (y10_e / 0.101 ** 2) / (y40_e / 0.400 ** 2)
    # Propagate sigma_stat = 0.004-0.005 on y10_e = 0.0108, y40_e = 0.1445
    sig_R_exp = R_exp * np.sqrt((0.004 / y10_e) ** 2 + (0.005 / y40_e) ** 2)
    print(f"Experimental diagnostics: p_eff(0.05..0.30)={p_exp:.3f}, R_010_040={R_exp:.3f} +/- {sig_R_exp:.3f} (linear-in-T2 slope={c1[0]:.3f})")

    # Build 3D warped graded FS + q-grid
    fs3d = build_fermi_surface(kz_mode="3d", graded=True, gl_th=GL_TH, gl_kz=GL_KZ)
    fs_cyl = build_fermi_surface(kz_mode="cyl", graded=True, gl_th=GL_TH, gl_kz=GL_KZ)
    fs_unif = build_fermi_surface(kz_mode="3d", graded=False, n_th=128, n_kz=48)  # for nematic (1,1) d_xz+d_yz
    qs, ws = make_q_grid(q_max=Q_MAX, n_q=N_Q)
    print(f"FS built: 3D graded nk={len(fs3d['kx'])}, cyl nk={len(fs_cyl['kx'])}, 3D unif nk={len(fs_unif['kx'])}")

    # Verify compute_dos_slope normalization on a pure single line node!
    d_test = 0.25 * np.abs(np.cos(2.0 * fs3d["theta"]))
    deff_test, _ = compute_dos_slope(fs3d, d_test)
    print(f"DOS slope calibration check: input D0=0.2500 meV -> Delta_eff^SH={deff_test:.4f} meV (expected 0.2500!)")

    # Evaluation temperature grid (covers 0.04..0.79 densely; exact 0.04, 0.10, 0.20, 0.30, 0.40, 0.50)
    t_eval = np.array([0.04, 0.07, 0.10, 0.14, 0.17, 0.20, 0.24, 0.27, 0.30,
                       0.34, 0.37, 0.40, 0.44, 0.47, 0.50, 0.60, 0.70, 0.79])

    # Print normalized |g(k)| min/max on each sheet for key 3D symmetry gaps (verify exact node topology!)
    print("\n=== Gap |g(k)| min..max on (alpha, beta, gamma) [unit amp] ===")
    for gcheck, sc in [
        ("Eg_chiral", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [1.0, 1.0, 1.0]}),
        ("Eg_nem_dxz", {"kind": "eg_nematic_dxz", "gaps_meV": [1.0, 1.0, 1.0]}),
        ("B2g_bct", {"kind": "b2g_bct_interlayer", "gaps_meV": [1.0, 1.0, 1.0]}),
        ("s_prime_iEg_r05", {"kind": "s_plus_i_dxz_dyz", "gaps_meV": [1.0, 1.0, 1.0], "r_eg": 0.5}),
        ("d_ig_H_r03", {"kind": "d_plus_ig_horiz", "gaps_meV": [1.0, 1.0, 1.0], "r_g": 0.3}),
    ]:
        g_abs = np.abs(make_gap_fn(sc)(fs3d["kx"], fs3d["ky"], fs3d["kz"], fs3d["theta"], fs3d["band_id"]))
        parts = []
        for bi, sn in enumerate(("a", "b", "g")):
            gv = g_abs[fs3d["band_id"] == bi]
            parts.append(f"{sn}:{gv.min():.4f}..{gv.max():.3f}")
        print(f"  {gcheck:16s}: " + "  ".join(parts))

    # Also test exact anisotropy of nematic Eg(1,0) d_xz vs Eg(0,1) d_yz (equivalent to j||x vs j||y)!
    # Note: d_yz(kx,ky,kz) = d_xz(ky,kx,kz) = sin(ky/2)cos(kx/2)sin(kz/2) -> swap vy/vx by rotating FS!
    # We'll add a helper inside catalog right below using swapped kx,ky for Eg_nem_dyz via custom spec.

    # ---- Catalog of gap models ----
    catalog = [
        # Group A: pure baselines
        ("V_3b_eq_0228", {"kind": "b1g_cos2th", "gaps_meV": [0.228, 0.228, 0.228]}, "3d", "specular", 1.0),
        ("V_3b_eq_0280", {"kind": "b1g_cos2th", "gaps_meV": [0.280, 0.280, 0.280]}, "3d", "specular", 1.0),
        ("V_3b_eq_0350", {"kind": "b1g_cos2th", "gaps_meV": [0.350, 0.350, 0.350]}, "3d", "specular", 1.0),
        ("V_3b_Roising", {"kind": "b1g_cos2th", "gaps_meV": [0.350, 0.350, 0.175]}, "3d", "specular", 1.0),
        ("V_3b_B2g_0280", {"kind": "b2g_sin2th", "gaps_meV": [0.280, 0.280, 0.280]}, "3d", "specular", 1.0),
        ("V_3b_d_ig_030", {"kind": "d_plus_ig", "gaps_meV": [0.280, 0.280, 0.280], "r_g": 0.3}, "3d", "specular", 1.0),
        ("H_3b_sin2_0228", {"kind": "horiz_sinkz2", "gaps_meV": [0.228, 0.228, 0.228]}, "3d", "specular", 1.0),
        ("H_3b_sin2_0350", {"kind": "horiz_sinkz2", "gaps_meV": [0.350, 0.350, 0.350]}, "3d", "specular", 1.0),
        ("H_3b_sin2_0450", {"kind": "horiz_sinkz2", "gaps_meV": [0.450, 0.450, 0.450]}, "3d", "specular", 1.0),
        ("H_3b_cos2_0350", {"kind": "horiz_coskz2", "gaps_meV": [0.350, 0.350, 0.350]}, "3d", "specular", 1.0),
        ("H_3b_sin_0350", {"kind": "horiz_sinkz", "gaps_meV": [0.350, 0.350, 0.350]}, "3d", "specular", 1.0),
        ("H_3b_sin2_cyl_0350", {"kind": "horiz_sinkz2", "gaps_meV": [0.350, 0.350, 0.350]}, "cyl", "specular", 1.0),
        ("H_3b_Roising_gaps", {"kind": "horiz_sinkz2", "gaps_meV": [0.350, 0.350, 0.175]}, "3d", "specular", 1.0),
        ("Eg_chiral_0350", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [0.350, 0.350, 0.350]}, "3d", "specular", 1.0),
        ("Eg_chiral_0450", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [0.450, 0.450, 0.450]}, "3d", "specular", 1.0),
        ("Eg_chiral_0550", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [0.550, 0.550, 0.550]}, "3d", "specular", 1.0),

        # Group B: all 6 band-selective mixed partitions (equal gaps 0.28, 0.35 & unequal STM-like)
        ("Mix_VVH_eq_028", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.28, 0.28, 0.28]}, "3d", "specular", 1.0),
        ("Mix_VVH_eq_035", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_VVH_STM", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "specular", 1.0),
        ("Mix_VVH_rev", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.22, 0.22, 0.40]}, "3d", "specular", 1.0),
        ("Mix_VVH_cos2_035", {"kind": "band_selective", "types": ["V", "V", "H_cos2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_HHV_eq_035", {"kind": "band_selective", "types": ["H_sin2", "H_sin2", "V"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_HHV_STM", {"kind": "band_selective", "types": ["H_sin2", "H_sin2", "V"], "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "specular", 1.0),
        ("Mix_HVV_eq_035", {"kind": "band_selective", "types": ["H_sin2", "V", "V"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_HVV_eq_028", {"kind": "band_selective", "types": ["H_sin2", "V", "V"], "gaps_meV": [0.28, 0.28, 0.28]}, "3d", "specular", 1.0),
        ("Mix_HVV_STM", {"kind": "band_selective", "types": ["H_sin2", "V", "V"], "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "specular", 1.0),
        ("Mix_VHV_eq_035", {"kind": "band_selective", "types": ["V", "H_sin2", "V"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_VHV_STM", {"kind": "band_selective", "types": ["V", "H_sin2", "V"], "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "specular", 1.0),
        ("Mix_HVH_eq_035", {"kind": "band_selective", "types": ["H_sin2", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_VHH_eq_035", {"kind": "band_selective", "types": ["V", "H_sin2", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),

        # Group C: crossing mixed vertical + horizontal on all 3 sheets & symmetry-allowed 3D irreps
        ("B1g_x_sinkz_035", {"kind": "b1g_times_sinkz", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("B1g_x_sinkz_060", {"kind": "b1g_times_sinkz", "gaps_meV": [0.60, 0.60, 0.60]}, "3d", "specular", 1.0),
        ("B1g_x_sinkz_080", {"kind": "b1g_times_sinkz", "gaps_meV": [0.80, 0.80, 0.80]}, "3d", "specular", 1.0),
        ("B1g_x_sinkz2_035", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("B1g_x_sinkz2_060", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.60, 0.60, 0.60]}, "3d", "specular", 1.0),
        ("B1g_x_coskz2_035", {"kind": "b1g_times_coskz2", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("B1g_x_coskz2_060", {"kind": "b1g_times_coskz2", "gaps_meV": [0.60, 0.60, 0.60]}, "3d", "specular", 1.0),
        ("B2g_bct_035", {"kind": "b2g_bct_interlayer", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("B2g_bct_060", {"kind": "b2g_bct_interlayer", "gaps_meV": [0.60, 0.60, 0.60]}, "3d", "specular", 1.0),
        ("Eg_nem_dxz_045", {"kind": "eg_nematic_dxz", "gaps_meV": [0.45, 0.45, 0.45]}, "3d", "specular", 1.0),
        ("Eg_nem_dxz_070", {"kind": "eg_nematic_dxz", "gaps_meV": [0.70, 0.70, 0.70]}, "3d", "specular", 1.0),
        ("Eg_nem_11_045", {"kind": "eg_nematic_dxz_dyz", "gaps_meV": [0.45, 0.45, 0.45]}, "unif", "specular", 1.0),
        ("d_ig_H_035", {"kind": "d_plus_ig_horiz", "gaps_meV": [0.35, 0.35, 0.35], "r_g": 0.3}, "3d", "specular", 1.0),
        ("d_ig_H_060", {"kind": "d_plus_ig_horiz", "gaps_meV": [0.60, 0.60, 0.60], "r_g": 0.3}, "3d", "specular", 1.0),
        ("s_prime_iEg_r05", {"kind": "s_plus_i_dxz_dyz", "gaps_meV": [0.35, 0.35, 0.35], "r_eg": 0.5}, "3d", "specular", 1.0),
        ("s_prime_iEg_r10", {"kind": "s_plus_i_dxz_dyz", "gaps_meV": [0.35, 0.35, 0.35], "r_eg": 1.0}, "3d", "specular", 1.0),
        # Also hybrid: vertical on alpha,beta + crossing VxH on gamma!
        ("Mix_VV_VxH_035", {"kind": "band_selective", "types": ["V", "V", "VxH2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.0),
        ("Mix_VV_VxH_045", {"kind": "band_selective", "types": ["V", "V", "VxH2"], "gaps_meV": [0.30, 0.30, 0.55]}, "3d", "specular", 1.0),

        # Group D: smooth modulation from vertical to accidental horizontal crossing & deep minimum
        ("B1g_mod_r00", {"kind": "b1g_plus_rcoskz", "gaps_meV": [0.28, 0.28, 0.28], "r_mod": 0.0}, "3d", "specular", 1.0),
        ("B1g_mod_r05", {"kind": "b1g_plus_rcoskz", "gaps_meV": [0.35, 0.35, 0.35], "r_mod": 0.5}, "3d", "specular", 1.0),
        ("B1g_mod_r08", {"kind": "b1g_plus_rcoskz", "gaps_meV": [0.40, 0.40, 0.40], "r_mod": 0.8}, "3d", "specular", 1.0),
        ("B1g_mod_r10", {"kind": "b1g_plus_rcoskz", "gaps_meV": [0.45, 0.45, 0.45], "r_mod": 1.0}, "3d", "specular", 1.0),
        ("B1g_mod_r15", {"kind": "b1g_plus_rcoskz", "gaps_meV": [0.45, 0.45, 0.45], "r_mod": 1.5}, "3d", "specular", 1.0),
        ("B1g_add_r05", {"kind": "b1g_add_rcoskz", "gaps_meV": [0.35, 0.35, 0.35], "r_mod": 0.5}, "3d", "specular", 1.0),
        ("B1g_add_r10", {"kind": "b1g_add_rcoskz", "gaps_meV": [0.35, 0.35, 0.35], "r_mod": 1.0}, "3d", "specular", 1.0),
        ("B1g_add_r20", {"kind": "b1g_add_rcoskz", "gaps_meV": [0.45, 0.45, 0.45], "r_mod": 2.0}, "3d", "specular", 1.0),
        ("NearH_eps005", {"kind": "near_node_b1g_kz", "gaps_meV": [0.35, 0.35, 0.35], "eps_z": 0.05}, "3d", "specular", 1.0),
        ("NearH_eps015", {"kind": "near_node_b1g_kz", "gaps_meV": [0.35, 0.35, 0.35], "eps_z": 0.15}, "3d", "specular", 1.0),
        ("NearH_eps030", {"kind": "near_node_b1g_kz", "gaps_meV": [0.35, 0.35, 0.35], "eps_z": 0.30}, "3d", "specular", 1.0),
        ("NearH_eps050", {"kind": "near_node_b1g_kz", "gaps_meV": [0.35, 0.35, 0.35], "eps_z": 0.50}, "3d", "specular", 1.0),

        # Group E: diffuse boundary condition & alpha_scale=1.55 sensitivity
        ("DIFF_V_Roising", {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "diffuse", 1.0),
        ("DIFF_V_eq_0228", {"kind": "b1g_cos2th", "gaps_meV": [0.228, 0.228, 0.228]}, "3d", "diffuse", 1.0),
        ("DIFF_H_eq_0228", {"kind": "horiz_sinkz2", "gaps_meV": [0.228, 0.228, 0.228]}, "3d", "diffuse", 1.0),
        ("DIFF_H_eq_0280", {"kind": "horiz_sinkz2", "gaps_meV": [0.280, 0.280, 0.280]}, "3d", "diffuse", 1.0),
        ("DIFF_Mix_VVH_0228", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.228, 0.228, 0.228]}, "3d", "diffuse", 1.0),
        ("DIFF_Mix_HHV_0280", {"kind": "band_selective", "types": ["H_sin2", "H_sin2", "V"], "gaps_meV": [0.280, 0.280, 0.280]}, "3d", "diffuse", 1.0),
        ("DIFF_Mix_VVH_STM", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "diffuse", 1.0),
        ("DIFF_B1g_x_sinkz2_035", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "diffuse", 1.0),
        ("DIFF_Eg_chiral_0280", {"kind": "s_plus_i_eg_chiral", "gaps_meV": [0.280, 0.280, 0.280]}, "3d", "diffuse", 1.0),
        ("DIFF_Eg_nem_dxz_035", {"kind": "eg_nematic_dxz", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "diffuse", 1.0),
        ("AS155_V_Roising", {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.175]}, "3d", "specular", 1.547),
        ("AS155_Mix_VVH_035", {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.547),
        ("AS155_H_sin2_035", {"kind": "horiz_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]}, "3d", "specular", 1.547),
        ("AS155_B1g_x_sinkz2_060", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.60, 0.60, 0.60]}, "3d", "specular", 1.547),
    ]

    all_res = {}
    print("\n=== Running main catalog ({} models) ===".format(len(catalog)))
    print(f"{'Model':24s} | {'chi2_05':7s} {'chi2_03':7s} {'tight05':7s} | {'R1/4':5s} {'p_eff':5s} | {'D_SH':5s} | {'dl@0.04':7s} {'dl@0.30':7s} {'dl@0.50':7s}")
    for name, spec, mode, bc, asc in catalog:
        fs = fs3d if mode == "3d" else (fs_cyl if mode == "cyl" else fs_unif)
        dl, lamL, lrat, dsh, cscn = eval_model_full(fs, qs, ws, spec, t_eval, bc=bc, alpha_scale=asc)
        st = compute_stats(t_eval, dl, t_exp, y_exp)
        all_res[name] = {
            "spec": spec, "mode": mode, "bc": bc, "alpha_scale": asc,
            "lamL_nm": lamL, "lam0_over_lamL": lrat,
            "delta_eff_SH_meV": dsh, "cs_over_cn_004": cscn,
            "dl": dl.tolist(), "stats": st,
        }
        print(f"{name:24s} | {st['le050']['chi2_base']:7.2f} {st['le030']['chi2_base']:7.2f} {st['le050']['chi2_tight']:7.2f} | "
              f"{st['R_010_040']:5.3f} {st['p_004_030']:5.2f} | {dsh:5.3f} | "
              f"{st['dl_at']['0.04']:7.5f} {st['dl_at']['0.30']:7.5f} {st['dl_at']['0.50']:7.5f}")

    # ---- Fast exact single-sheet K_b(q; T) caching for 1D scans, 2D maps, and 3D constrained optimization ----
    print("\n=== Precomputing exact single-sheet kernels K_b(q; T) for V and H_sin2 ===")
    t_scan = np.array([0.04, 0.07, 0.10, 0.14, 0.20, 0.24, 0.30, 0.34, 0.40, 0.44, 0.50])
    d_grid = [0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40, 0.46, 0.55, 0.68, 0.85]
    lamL_cache = 124.0  # representative self-consistent lamL; winning points re-verified exactly!
    # Sheet superfluid weights w_s (sum to 1) and DOS weights d_s (sum to 1)
    w_sheet = np.array([fs3d["meta"]["sheet_stats"][s]["superfluid_frac"] for s in ("alpha", "beta", "gamma")])
    dos_sheet = np.array([fs3d["meta"]["sheet_stats"][s]["dos_frac"] for s in ("alpha", "beta", "gamma")])
    K0_cache, KT_cache, dsh_cache = {}, {}, {}
    for b in range(3):
        mb = (fs3d["band_id"] == b)
        vy_b = fs3d["vy"][mb]
        wk_b = fs3d["weight_k"][mb] / np.sum(fs3d["weight_k"][mb])
        wd_b = fs3d["weight_dos"][mb] / np.sum(fs3d["weight_dos"][mb])
        th_b, kz_b = fs3d["theta"][mb], fs3d["kz"][mb]
        for typ, g_unit in [("V", np.abs(np.cos(2.0 * th_b))), ("H", np.abs(np.sin(0.5 * kz_b)))]:
            for D in d_grid:
                d0_b = D * g_unit
                K0_cache[(b, typ, D)] = eval_K0_exact(qs, d0_b, vy_b, wk_b, lam0_nm=lamL_cache)
                KT_list = []
                for t in t_scan:
                    KT_list.append(eval_K_matsubara(qs, t * TC, d0_b * gap_temp_factor(t), vy_b, wk_b,
                                                    lam0_nm=lamL_cache, n_mats_factor=N_MATS_FACTOR))
                KT_cache[(b, typ, D)] = KT_list
                # Exact single-band specific heat C_s/C_n at 0.04 Tc
                T_sh = 0.04 * TC; kBT = KB_MEV_PER_K * T_sh
                u_t, u_w = np.polynomial.legendre.leggauss(64)
                u = 0.5 * (u_t + 1.0); wu = 0.5 * u_w
                xi = 3.0 * u / (1.0 - u + 1e-15); dxi = 3.0 / (1.0 - u + 1e-15) ** 2 * wu
                E2 = xi[None, :] ** 2 + (d0_b / kBT)[:, None] ** 2
                hE = 0.5 * np.sqrt(E2)
                sech2 = np.where(hE > 300.0, 0.0, 1.0 / np.cosh(np.minimum(hE, 300.0)) ** 2)
                cs_k = 2.0 * np.sum(0.25 * E2 * sech2 * dxi[None, :], axis=1)
                dsh_cache[(b, typ, D)] = float(np.sum(wd_b * cs_k) / (np.pi ** 2 / 3.0))

    def eval_cached_partition(types_VH, gaps_tuple, bc="specular"):
        K0 = (w_sheet[0] * K0_cache[(0, types_VH[0], gaps_tuple[0])]
              + w_sheet[1] * K0_cache[(1, types_VH[1], gaps_tuple[1])]
              + w_sheet[2] * K0_cache[(2, types_VH[2], gaps_tuple[2])])
        lrat = penetration_depth_from_K(qs, ws, K0, bc=bc)
        dl = np.empty(len(t_scan))
        for it in range(len(t_scan)):
            KT = (w_sheet[0] * KT_cache[(0, types_VH[0], gaps_tuple[0])][it]
                  + w_sheet[1] * KT_cache[(1, types_VH[1], gaps_tuple[1])][it]
                  + w_sheet[2] * KT_cache[(2, types_VH[2], gaps_tuple[2])][it])
            dl[it] = delta_lambda_exact_diff(qs, ws, KT, K0, bc=bc) / lrat
        cscn = sum(dos_sheet[b] * dsh_cache[(b, types_VH[b], gaps_tuple[b])] for b in range(3))
        dsh = (27.0 * 1.2020569031595942 / np.pi ** 2) * (KB_MEV_PER_K * 0.04 * TC) / max(cscn, 1e-12)
        return dl, float(dsh)

    # ---- Equal-gap 1D optimization (cached for V/H/partitions, direct for Eg/VxH) ----
    print("\n=== 1D equal-gap best-fit scans (specular, 3D, T/Tc <= 0.50) ===")
    opt_results = {}
    for cname, types_VH in [
        ("V_3b", ("V", "V", "V")),
        ("H_3b_sin2", ("H", "H", "H")),
        ("Mix_VVH", ("V", "V", "H")),
        ("Mix_HVV", ("H", "V", "V")),
        ("Mix_VHV", ("V", "H", "V")),
        ("Mix_HHV", ("H", "H", "V")),
        ("Mix_HVH", ("H", "V", "H")),
        ("Mix_VHH", ("V", "H", "H")),
    ]:
        rows = []
        for D in d_grid:
            dl, dsh = eval_cached_partition(types_VH, (D, D, D), bc="specular")
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rows.append({
                "D_meV": float(D), "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                "chi2_tight05": st["le050"]["chi2_tight"], "chi2_cons05": st["le050"]["chi2_cons"],
                "R_010_040": st["R_010_040"], "p_004_030": st["p_004_030"], "D_SH": dsh,
            })
        best = min(rows, key=lambda r: r["chi2_05"])
        opt_results[cname] = {"scan": rows, "best": best}
        print(f"  {cname:14s}: best D={best['D_meV']:.2f} meV (2D/kBTc={2*best['D_meV']/(KB_MEV_PER_K*TC):.2f}) | "
              f"chi2_05={best['chi2_05']:.2f}, chi2_03={best['chi2_03']:.2f}, tight={best['chi2_tight05']:.2f} | "
              f"R1/4={best['R_010_040']:.3f}, p={best['p_004_030']:.2f}, D_SH={best['D_SH']:.3f}")

    # Direct 1D scans for non-separable 3D symmetry gaps (Eg_chiral, B1g_x_sinkz2, Eg_nem_dxz)
    for cname, base in [
        ("Eg_chiral", {"kind": "s_plus_i_eg_chiral"}),
        ("B1g_x_sinkz2", {"kind": "b1g_times_sinkz2"}),
        ("Eg_nem_dxz", {"kind": "eg_nematic_dxz"}),
    ]:
        rows = []
        for D in [0.26, 0.35, 0.45, 0.55, 0.68, 0.85, 1.05]:
            spec = dict(base, gaps_meV=[float(D), float(D), float(D)])
            dl, lamL, lrat, dsh, _ = eval_model_full(fs3d, qs, ws, spec, t_scan, bc="specular")
            st = compute_stats(t_scan, dl, t_exp, y_exp)
            rows.append({
                "D_meV": float(D), "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                "chi2_tight05": st["le050"]["chi2_tight"], "chi2_cons05": st["le050"]["chi2_cons"],
                "R_010_040": st["R_010_040"], "p_004_030": st["p_004_030"], "D_SH": dsh,
            })
        best = min(rows, key=lambda r: r["chi2_05"])
        opt_results[cname] = {"scan": rows, "best": best}
        print(f"  {cname:14s}: best D={best['D_meV']:.2f} meV (2D/kBTc={2*best['D_meV']/(KB_MEV_PER_K*TC):.2f}) | "
              f"chi2_05={best['chi2_05']:.2f}, chi2_03={best['chi2_03']:.2f}, tight={best['chi2_tight05']:.2f} | "
              f"R1/4={best['R_010_040']:.3f}, p={best['p_004_030']:.2f}, D_SH={best['D_SH']:.3f}")

    # ---- 2D (Delta_V, Delta_H) compatibility maps for ALL 6 mixed partitions (specular & diffuse!) ----
    print("\n=== 2D (Delta_V, Delta_H) maps & diffuse 1D best-fits (all 6 partitions) ===")
    d_sub = [0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40, 0.46, 0.55, 0.68, 0.85]
    maps_2d = {}
    diffuse_opt = {}
    for pname, types_VH in [
        ("VVH", ("V", "V", "H")),
        ("HVV", ("H", "V", "V")),
        ("VHV", ("V", "H", "V")),
        ("HHV", ("H", "H", "V")),
        ("HVH", ("H", "V", "H")),
        ("VHH", ("V", "H", "H")),
    ]:
        grid = []
        best_joint = None
        for dV in d_sub:
            for dH in d_sub:
                gt = tuple(dH if tp == "H" else dV for tp in types_VH)
                dl, dsh = eval_cached_partition(types_VH, gt, bc="specular")
                st = compute_stats(t_scan, dl, t_exp, y_exp)
                rec = {
                    "dV": dV, "dH": dH,
                    "chi2_05": st["le050"]["chi2_base"], "chi2_03": st["le030"]["chi2_base"],
                    "chi2_tight05": st["le050"]["chi2_tight"], "R_010_040": st["R_010_040"],
                    "p_004_030": st["p_004_030"], "D_SH": dsh,
                }
                grid.append(rec)
                if dV <= 0.46 and dH <= 0.46:
                    jscore = rec["chi2_05"] + ((dsh - DELTA_SH_EXP) / 0.025) ** 2 / 10.0
                    if best_joint is None or jscore < best_joint[0]:
                        best_joint = (jscore, rec)
        maps_2d[pname] = grid
        c_only = [r for r in grid if r["chi2_05"] <= 1.5]
        c_sh = [r for r in c_only if 0.174 <= r["D_SH"] <= 0.234]
        c_stm = [r for r in c_sh if r["dV"] <= 0.36 and r["dH"] <= 0.36]
        # Re-verify best_joint with exact self-consistent lambda_L!
        bj = best_joint[1]
        bj_gaps = [bj["dH"] if tp == "H" else bj["dV"] for tp in types_VH]
        bj_spec = {"kind": "band_selective", "types": ["H_sin2" if tp == "H" else "V" for tp in types_VH], "gaps_meV": bj_gaps}
        dl_ex, lamL_ex, lrat_ex, dsh_ex, _ = eval_model_full(fs3d, qs, ws, bj_spec, t_scan, bc="specular")
        st_ex = compute_stats(t_scan, dl_ex, t_exp, y_exp)
        print(f"  {pname} (spec): chi2<=1.5: {len(c_only):3d}/{len(grid)}, +SH: {len(c_sh):2d}, +SH+<=0.36: {len(c_stm):2d} | "
              f"best(<=0.46): dV={bj['dV']:.2f}, dH={bj['dH']:.2f}, exact_chi2_05={st_ex['le050']['chi2_base']:.2f}, "
              f"chi2_03={st_ex['le030']['chi2_base']:.2f}, R1/4={st_ex['R_010_040']:.3f}, D_SH={dsh_ex:.3f}")

        # Diffuse BC 1D equal-gap best fit
        drows = []
        for D in d_sub:
            dl_d, dsh_d = eval_cached_partition(types_VH, (D, D, D), bc="diffuse")
            st_d = compute_stats(t_scan, dl_d, t_exp, y_exp)
            drows.append({"D_meV": float(D), "chi2_05": st_d["le050"]["chi2_base"],
                          "chi2_03": st_d["le030"]["chi2_base"], "R_010_040": st_d["R_010_040"], "D_SH": dsh_d})
        diffuse_opt[pname] = min(drows, key=lambda r: r["chi2_05"])

    # Also diffuse 1D best fit for pure V and pure H
    for cname, types_VH in [("V_3b", ("V", "V", "V")), ("H_3b_sin2", ("H", "H", "H"))]:
        drows = []
        for D in d_sub:
            dl_d, dsh_d = eval_cached_partition(types_VH, (D, D, D), bc="diffuse")
            st_d = compute_stats(t_scan, dl_d, t_exp, y_exp)
            drows.append({"D_meV": float(D), "chi2_05": st_d["le050"]["chi2_base"],
                          "chi2_03": st_d["le030"]["chi2_base"], "R_010_040": st_d["R_010_040"], "D_SH": dsh_d})
        diffuse_opt[cname] = min(drows, key=lambda r: r["chi2_05"])
        bd = diffuse_opt[cname]
        print(f"  {cname:8s} (DIFFUSE eq-gap): best D={bd['D_meV']:.2f} meV, chi2_05={bd['chi2_05']:.2f}, chi2_03={bd['chi2_03']:.2f}, R1/4={bd['R_010_040']:.3f}, D_SH={bd['D_SH']:.3f}")
    for pname in ("VVH", "HVV", "VHV", "HHV", "HVH", "VHH"):
        bd = diffuse_opt[pname]
        print(f"  {pname:8s} (DIFFUSE eq-gap): best D={bd['D_meV']:.2f} meV, chi2_05={bd['chi2_05']:.2f}, chi2_03={bd['chi2_03']:.2f}, R1/4={bd['R_010_040']:.3f}, D_SH={bd['D_SH']:.3f}")

    # ---- Full 3D (d_alpha, d_beta, d_gamma) unconstrained-per-sheet check (<=0.40 meV) for VVH/HVV/VHV/HHV ----
    print("\n=== Full 3D (da, db, dg in [0.15..0.40] meV) best-fit check with SH constraint (0.174..0.234) ===")
    d3 = [0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40]
    best_3d = {}
    for pname, types_VH in [("VVH", ("V", "V", "H")), ("HVV", ("H", "V", "V")), ("VHV", ("V", "H", "V")), ("HHV", ("H", "H", "V"))]:
        best_any, best_sh = None, None
        n_ok, n_ok_sh = 0, 0
        for da in d3:
            for db in d3:
                for dg in d3:
                    # Fast DOS filter first? Actually evaluation takes ~0.1 ms!
                    cscn = dos_sheet[0] * dsh_cache[(0, types_VH[0], da)] + dos_sheet[1] * dsh_cache[(1, types_VH[1], db)] + dos_sheet[2] * dsh_cache[(2, types_VH[2], dg)]
                    dsh = (27.0 * 1.2020569031595942 / np.pi ** 2) * (KB_MEV_PER_K * 0.04 * TC) / max(cscn, 1e-12)
                    dl, _ = eval_cached_partition(types_VH, (da, db, dg), bc="specular")
                    st = compute_stats(t_scan, dl, t_exp, y_exp)
                    c5 = st["le050"]["chi2_base"]
                    rec = {"gaps": [da, db, dg], "chi2_05": c5, "chi2_03": st["le030"]["chi2_base"],
                           "chi2_tight05": st["le050"]["chi2_tight"], "R_010_040": st["R_010_040"], "D_SH": dsh}
                    if c5 <= 1.5:
                        n_ok += 1
                        if 0.174 <= dsh <= 0.234:
                            n_ok_sh += 1
                    if best_any is None or c5 < best_any["chi2_05"]:
                        best_any = rec
                    if 0.174 <= dsh <= 0.234 and (best_sh is None or c5 < best_sh["chi2_05"]):
                        best_sh = rec
        best_3d[pname] = {"n_ok": n_ok, "n_ok_sh": n_ok_sh, "n_tot": len(d3) ** 3, "best_any": best_any, "best_sh": best_sh}
        print(f"  {pname}: {n_ok}/{len(d3)**3} ok (chi2<=1.5), {n_ok_sh} also SH-ok | "
              f"best_sh={best_sh['gaps'] if best_sh else None} chi2_05={best_sh['chi2_05'] if best_sh else None} D_SH={best_sh['D_SH'] if best_sh else None}")

    # ---- Crossing node asymptotic scaling check down to T/Tc = 0.01 (log-log divergence!) ----
    print("\n=== Crossing node vs pure H vs pure V asymptotic scaling (T/Tc = 0.01..0.30, cylinder) ===")
    t_asy = np.array([0.01, 0.015, 0.02, 0.03, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30])
    # Use high-resolution graded 2D/cyl grid (gl_th=12, gl_kz=12) for T down to 0.01 Tc!
    fs_asy = build_fermi_surface(kz_mode="cyl", graded=True, gl_th=12, gl_kz=12)
    qs_a, ws_a = make_q_grid(q_max=40000.0, n_q=280)
    asy_out = {"ts": t_asy.tolist()}
    for aname, aspec in [
        ("V", {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.35]}),
        ("H", {"kind": "horiz_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]}),
        ("VxH", {"kind": "b1g_times_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]}),
    ]:
        dl_a, _, _, dsh_a, _ = eval_model_full(fs_asy, qs_a, ws_a, aspec, t_asy, bc="specular")
        asy_out[aname] = {"dl": dl_a.tolist(), "dl_over_t2": (dl_a / t_asy ** 2).tolist(), "D_SH": dsh_a}
    print(f"  {'T/Tc':6s} | {'V/t^2':7s} {'H/t^2':7s} {'VxH/t^2':8s} | {'H/V':5s} {'VxH/H':5s} {'VxH/V':5s}")
    for i, ti in enumerate(t_asy):
        vt = asy_out["V"]["dl_over_t2"][i]
        ht = asy_out["H"]["dl_over_t2"][i]
        xt = asy_out["VxH"]["dl_over_t2"][i]
        print(f"  {ti:6.3f} | {vt:7.4f} {ht:7.4f} {xt:8.4f} | {ht/vt:5.2f} {xt/ht:5.2f} {xt/vt:5.2f}")

    payload = {
        "params": {"Tc": TC, "lam0_exp_nm": LAM0_EXP, "delta_SH_exp_meV": DELTA_SH_EXP,
                   "GL_TH": GL_TH, "GL_KZ": GL_KZ, "Q_MAX": Q_MAX, "N_Q": N_Q, "N_MATS_FACTOR": N_MATS_FACTOR},
        "exp_data": {"t": t_exp.tolist(), "y": y_exp.tolist(),
                     "p_eff_005_030": float(p_exp), "R_010_040": float(R_exp), "sig_R_010_040": float(sig_R_exp)},
        "fs3d_meta": fs3d["meta"],
        "t_eval": t_eval.tolist(),
        "catalog": all_res,
        "opt_1d": opt_results,
        "diffuse_opt": diffuse_opt,
        "maps_2d": maps_2d,
        "best_3d": best_3d,
        "asymptotics": asy_out,
    }
    out_path = os.path.join(HERE, "mixed_nodes_results.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
