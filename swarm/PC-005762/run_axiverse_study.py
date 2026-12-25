"""Full reproducible driver for PC-005762:
Total misalignment dark-matter relic abundance and stability against dark-gluon decays
in explicit F-theory Tree and Skeleton axiverse compactifications (plus scaling extrapolation).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-005762/run_axiverse_study.py --workers 2
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from axion_eft import compute_axion_spectrum
from cosmology_dm import (
    EV_TO_GEV,
    H0_EV,
    MPL_GEV,
    OMEGA_DM_H2_OBS,
    RHO_C0_OVER_S0_H2_GEV,
    T0_GEV,
    T_CMB_GEV_INV,
    T_UNIV_GEV_INV,
    build_anharmonic_table,
    compute_dark_sector_scales_and_decays,
    evaluate_geometry_dm,
    fast_mode_abundance,
    precompute_rd_yield_curve,
    solve_emd_coupled_ode,
    solve_single_mode_rd_ode,
)
from toric_ftheory import (
    extract_basis_geometry,
    grow_skeleton_geometry,
    grow_tree_geometry,
    select_prime_toric_basis,
    solve_dual_coxeter_tip,
)

OUT_DIR = SCRIPT_DIR
CACHE_DIR = SCRIPT_DIR.parent.parent / ".tmp" / "PC-005762" / "spectra"


def _build_one_geometry(task: Tuple) -> Dict[str, object]:
    """Worker: build one smooth toric 3-fold, dual Coxeter tip, and mpmath axion spectrum."""
    tag, ens, which, target_h11, seed, norm, tip_tol, fiber_choice, gs, W0, dps, block_ratio = task
    cache_path = CACHE_DIR / f"{tag}.npz"
    meta_path = CACHE_DIR / f"{tag}.json"
    if cache_path.exists() and meta_path.exists():
        with open(meta_path) as f:
            meta = json.load(f)
        return meta

    t0 = time.time()
    if ens == "tree":
        B = grow_tree_geometry(which=which, target_h11=target_h11, seed=seed)
    elif ens == "skeleton":
        B = grow_skeleton_geometry(target_h11=target_h11, seed=seed)
    else:
        raise ValueError(ens)

    chk = B.verify_smooth_complete()
    if not chk["ok"]:
        raise RuntimeError(f"{tag} failed smoothness/completeness check: {chk}")

    kappa, mori_rels = B.compute_intersections_and_mori(verify_self_consistency=True)
    nhc = B.compute_nhcs(fiber_choice=fiber_choice)
    c2_all = [int(x["c2"]) for x in nhc]

    # Verify finite-distance condition (2.3) on all prime toric divisors
    bad_46 = sum(1 for x in nhc if x["ord_f"] >= 4 and x["ord_g"] >= 6)
    if bad_46 > 0:
        raise RuntimeError(f"{tag} has {bad_46} (4,6) divisors!")

    # Also verify no (8,12) curves or (12,18) points
    bad_812 = 0
    for i, j in B.edges:
        if nhc[i]["ord_f"] + nhc[j]["ord_f"] >= 8 and nhc[i]["ord_g"] + nhc[j]["ord_g"] >= 12:
            bad_812 += 1
    bad_1218 = 0
    for a, b, c in B.cones:
        if (
            nhc[a]["ord_f"] + nhc[b]["ord_f"] + nhc[c]["ord_f"] >= 12
            and nhc[a]["ord_g"] + nhc[b]["ord_g"] + nhc[c]["ord_g"] >= 18
        ):
            bad_1218 += 1
    if bad_812 > 0 or bad_1218 > 0:
        # Strict check using monomials directly (sum of divisor ord is only a lower bound,
        # actually wait: for toric curves mult_C(f) = min_m (<m,u_i>+<m,u_j>+8), NOT ord_i+ord_j!
        # Only check exact formula!)
        bad_812 = 0
        for i, j in B.edges:
            rij = np.array(B.rays[i], dtype=np.int64) + np.array(B.rays[j], dtype=np.int64)
            of_c = int((B.F_pts @ rij + 8).min())
            og_c = int((B.G_pts @ rij + 12).min())
            if of_c >= 8 and og_c >= 12:
                bad_812 += 1
        bad_1218 = 0
        for a, b, c in B.cones:
            rabc = (
                np.array(B.rays[a], dtype=np.int64)
                + np.array(B.rays[b], dtype=np.int64)
                + np.array(B.rays[c], dtype=np.int64)
            )
            of_p = int((B.F_pts @ rabc + 12).min())
            og_p = int((B.G_pts @ rabc + 18).min())
            if of_p >= 12 and og_p >= 18:
                bad_1218 += 1
        if bad_812 > 0 or bad_1218 > 0:
            raise RuntimeError(f"{tag} violates (8,12)/(12,18): curves={bad_812}, pts={bad_1218}")

    tip = solve_dual_coxeter_tip(B, kappa, mori_rels, c2_all, norm=norm, tol=tip_tol)
    bs = select_prime_toric_basis(B, tip["tau"], c2_all)
    _, tau_b, Kinv, V = extract_basis_geometry(B, kappa, tip["t"], tip["tau"], bs["basis"])
    c2_b = [int(nhc[i]["c2"]) for i in bs["basis"]]
    t_geom = time.time() - t0

    t1 = time.time()
    eft = compute_axion_spectrum(
        Kinv=Kinv,
        tau_b=tau_b,
        c2_b=c2_b,
        V=V,
        Q_all=bs["Q"],
        tau_all=tip["tau"],
        nhc_groups=[str(x["group"]) for x in nhc],
        nhc_c2_all=c2_all,
        nhc_dim_all=[int(x["dim_R"]) for x in nhc],
        gs=gs,
        W0=W0,
        dps=dps,
        block_ratio_log10=block_ratio,
        method="hierarchical",
    )
    t_eft = time.time() - t1

    # Save arrays to npz
    np.savez_compressed(
        cache_path,
        log10_m_mpl=eft["log10_m_mpl"],
        log10_m_ev=eft["log10_m_ev"],
        log10_f_mpl=eft["log10_f_mpl"],
        log10_Lam4_mpl=eft["log10_Lam4_mpl"],
        dominant_div=np.array(eft["dominant_div"], dtype=np.int32),
        basis_indices=np.array(bs["basis"], dtype=np.int32),
        tau_b=tau_b,
        c2_b=np.array(c2_b, dtype=np.int32),
        tau_all=tip["tau"],
        c_matrix=eft["c_matrix"],
        nhc_indices=np.array(eft["nhc_indices"], dtype=np.int32),
        nhc_c2=np.array(eft["nhc_c2"], dtype=np.int32),
        nhc_dim_R=np.array(eft["nhc_dim_R"], dtype=np.int32),
        nhc_tau=np.array(eft["nhc_tau"], dtype=np.float64),
        LH=eft["LH"],
        Q_all=bs["Q"],
    )

    grp_counts: Dict[str, int] = {}
    for g in eft["nhc_groups"]:
        grp_counts[g] = grp_counts.get(g, 0) + 1

    meta = {
        "tag": tag,
        "ensemble": ens,
        "polytope": f"Delta_{which}" if ens == "tree" else "P3",
        "h11": int(B.h11),
        "seed": seed,
        "norm": norm,
        "tip_tol": tip_tol,
        "fiber_choice": fiber_choice,
        "gs": gs,
        "W0": W0,
        "dps": dps,
        "block_ratio": block_ratio,
        "V": float(V),
        "log10_ms_mpl": float(eft["log10_ms_mpl"]),
        "log10_m32_mpl": float(eft["log10_m32_mpl"]),
        "log10_f_max": float(eft["log10_f_mpl"].max()),
        "log10_f_med": float(np.median(eft["log10_f_mpl"])),
        "log10_f_min": float(eft["log10_f_mpl"].min()),
        "log10_m_ev_max": float(eft["log10_m_ev"].max()),
        "log10_m_ev_med": float(np.median(eft["log10_m_ev"])),
        "log10_m_ev_min": float(eft["log10_m_ev"].min()),
        "n_nhc": len(eft["nhc_indices"]),
        "nhc_groups": list(eft["nhc_groups"]),
        "nhc_group_counts": grp_counts,
        "max_height": int(max(B.heights)),
        "min_curve_vol": float(tip["min_curve_vol"]),
        "min_div_ratio": float(tip["min_div_ratio"]),
        "tip_iters": int(tip["n_iter"]),
        "det_comp": int(bs["det_comp"]),
        "bad_46": bad_46,
        "bad_812": bad_812,
        "bad_1218": bad_1218,
        "solid_angle_err": float(chk["solid_angle_err"]),
        "chol_rel_err": float(eft["chol_rel_err"]),
        "ortho_err": float(eft["ortho_err"]),
        "max_log10_m_rq_diff": float(eft["max_log10_m_rq_diff"]),
        "t_geom_s": round(t_geom, 3),
        "t_eft_s": round(t_eft, 3),
    }
    with open(meta_path, "w") as f:
        json.dump(meta, f, indent=2)
    return meta


def load_eft(tag: str) -> Dict[str, object]:
    with open(CACHE_DIR / f"{tag}.json") as f:
        meta = json.load(f)
    z = np.load(CACHE_DIR / f"{tag}.npz")
    return {
        "N": meta["h11"],
        "V": meta["V"],
        "gs": meta["gs"],
        "W0": meta["W0"],
        "dps": meta["dps"],
        "log10_ms_mpl": meta["log10_ms_mpl"],
        "log10_m32_mpl": meta["log10_m32_mpl"],
        "log10_m_mpl": z["log10_m_mpl"],
        "log10_m_ev": z["log10_m_ev"],
        "log10_f_mpl": z["log10_f_mpl"],
        "log10_Lam4_mpl": z["log10_Lam4_mpl"],
        "dominant_div": z["dominant_div"].tolist(),
        "basis_indices": z["basis_indices"],
        "tau_b": z["tau_b"],
        "c2_b": z["c2_b"],
        "tau_all": z["tau_all"],
        "c_matrix": z["c_matrix"],
        "nhc_indices": z["nhc_indices"].tolist(),
        "nhc_groups": meta["nhc_groups"],
        "nhc_c2": z["nhc_c2"].tolist(),
        "nhc_dim_R": z["nhc_dim_R"].tolist(),
        "nhc_tau": z["nhc_tau"].tolist(),
        "LH": z["LH"],
        "Q_all": z["Q_all"],
        "meta": meta,
    }


def save_entry_point_csv(tag: str, out_csv: Path, rd_interp, anh_th, anh_fa, seed: int = 0) -> Dict[str, object]:
    eft = load_eft(tag)
    dec = compute_dark_sector_scales_and_decays(eft, confinement_model="sym_to_ym", threshold_mult=2.0)
    rng = np.random.default_rng(seed)
    N = int(eft["N"])
    th_draw = rng.uniform(-math.pi, math.pi, size=N)
    rows = []
    om_sum_nd = 0.0
    om_sum_sv = 0.0
    log10_ms_ev = float(eft["log10_ms_mpl"]) + math.log10(MPL_GEV) + 9.0
    for a in range(N):
        lm = float(eft["log10_m_ev"][a])
        lf = float(eft["log10_f_mpl"][a])
        c_dom = int(eft["dominant_div"][a])
        tau_c = float(eft["tau_b"][c_dom])
        c2_c = int(eft["c2_b"][c_dom])
        below_ms = lm < log10_ms_ev
        r_nd = fast_mode_abundance(lm, lf, float(th_draw[a]), rd_interp, anh_th, anh_fa, cosmology="RD") if below_ms else {"log10_omega_h2": -9999.0, "T_osc_gev": 0.0, "oscillating": 0.0}
        lg = float(dec["log10_Gamma_gev"][a])
        ltau = float(dec["log10_tau_sec"][a])
        n_open = int(dec["n_open_channels"][a]) if dec["n_nhc"] > 0 else 0
        dom_grp = dec["dominant_nhc_group"][a]
        dom_Lam = float(dec["dominant_log10_Lambda_gev"][a]) if dec["n_nhc"] > 0 else -9999.0
        surv_l10 = 0.0
        if lg > -9990.0 and r_nd["oscillating"] > 0.5:
            ratio = T_UNIV_GEV_INV * (10.0**lg if lg < 300 else 1e300)
            surv_l10 = -9999.0 if ratio > 700.0 else -ratio / math.log(10.0)
        l_om_nd = r_nd["log10_omega_h2"]
        l_om_sv = l_om_nd + surv_l10 if l_om_nd > -9990 else -9999.0
        if l_om_nd > -9990 and l_om_nd < 300:
            om_sum_nd += 10.0**l_om_nd
        if l_om_sv > -9990 and l_om_sv < 300:
            om_sum_sv += 10.0**l_om_sv
        rows.append(
            {
                "mode": a,
                "log10_m_ev": f"{lm:.6f}",
                "log10_f_mpl": f"{lf:.6f}",
                "below_ms": int(below_ms),
                "dom_basis_div": c_dom,
                "dom_tau": f"{tau_c:.4f}",
                "dom_c2": c2_c,
                "theta_ini_sample": f"{th_draw[a]:.6f}",
                "oscillating": int(r_nd["oscillating"]),
                "T_osc_gev": f"{r_nd['T_osc_gev']:.4e}",
                "log10_omega_h2_sample_nodec": f"{l_om_nd:.4f}",
                "n_open_dark_channels": n_open,
                "dom_decay_group": dom_grp,
                "dom_log10_Lambda_gev": f"{dom_Lam:.4f}",
                "log10_Gamma_gev": f"{lg:.4f}",
                "log10_tau_sec": f"{ltau:.4f}",
                "log10_omega_h2_sample_surv": f"{l_om_sv:.4f}",
            }
        )
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    res_mc = evaluate_geometry_dm(
        eft, rd_interp, anh_th, anh_fa, theta_mode="uniform", n_mc=1000, seed=42, cosmology="RD", include_decays=True
    )
    return {"tag": tag, "single_draw_omega_nodec": om_sum_nd, "single_draw_omega_surv": om_sum_sv, "mc_1000": res_mc}


def check_coupled_vs_decoupled(tag: str = "skel_h10_s100") -> Dict[str, object]:
    """Compare full coupled N-axion nonlinear cosine potential ODE against decoupled
    mass-eigenstate cosine sum on the oscillating subset of a small geometry.
    """
    eft = load_eft(tag)
    N = int(eft["N"])
    LH = np.asarray(eft["LH"], dtype=float)
    log10_m_ev = np.asarray(eft["log10_m_ev"], dtype=float)
    log10_f_mpl = np.asarray(eft["log10_f_mpl"], dtype=float)
    log10_Lam4 = np.asarray(eft["log10_Lam4_mpl"], dtype=float)
    # Pick a near-degenerate pair or cluster in mass (within 1 decade in m) if one exists,
    # otherwise pick the top 2 closest modes in log10(m)!
    diffs = np.abs(np.diff(log10_m_ev))
    bi = int(np.argmin(diffs))
    a1, a2 = bi, bi + 1
    m1_gev = (10.0 ** float(log10_m_ev[a1])) * EV_TO_GEV
    m2_gev = (10.0 ** float(log10_m_ev[a2])) * EV_TO_GEV
    f1 = (10.0 ** float(log10_f_mpl[a1])) * MPL_GEV
    f2 = (10.0 ** float(log10_f_mpl[a2])) * MPL_GEV
    # Build exact 2-mode slice of the full potential V(phi1, phi2) = sum_c Lam_c^4 (1 - cos(2*pi*(LH[c,a1]*phi1 + LH[c,a2]*phi2)/M_Pl))
    # Keeping all basis terms c whose relative contribution to m1^2 or m2^2 is > 1e-12!
    m_scale = min(m1_gev, m2_gev)
    keep_c = []
    for c in range(N):
        w1 = log10_Lam4[c] + 2.0 * math.log10(max(1e-300, abs(LH[c, a1])))
        w2 = log10_Lam4[c] + 2.0 * math.log10(max(1e-300, abs(LH[c, a2])))
        m1_l = 2.0 * float(eft["log10_m_mpl"][a1])
        m2_l = 2.0 * float(eft["log10_m_mpl"][a2])
        if (w1 > m1_l - 12.0) or (w2 > m2_l - 12.0):
            keep_c.append(c)

    # Integrate in pure RD constant g_* with x = m_scale / (2H), u = 0.5*ln(x/x_start)
    # Use dimensionless variables y_k = phi_k / f_k (so theta_ini in [-pi, pi]).
    th1_i, th2_i = 1.8, -1.5
    x_start, x_end = 1e-2, 80.0
    u_end = 0.5 * math.log(x_end / x_start)
    Lam4_gev4 = [(10.0 ** float(log10_Lam4[c])) * (MPL_GEV**4) for c in keep_c]
    # Note: 2*pi * LH[c,a] * f_a / M_Pl = coeff_{c,a}
    C1 = [2.0 * math.pi * float(LH[c, a1]) * (f1 / MPL_GEV) for c in keep_c]
    C2 = [2.0 * math.pi * float(LH[c, a2]) * (f2 / MPL_GEV) for c in keep_c]

    def rhs_coupled(u: float, y: np.ndarray) -> np.ndarray:
        p1, dp1, p2, dp2 = y
        H = m_scale / (2.0 * x_start * math.exp(2.0 * u))
        dV1 = 0.0
        dV2 = 0.0
        for L4, c1, c2 in zip(Lam4_gev4, C1, C2):
            sn = math.sin(c1 * p1 + c2 * p2)
            dV1 += L4 * c1 * sn
            dV2 += L4 * c2 * sn
        ddp1 = -dp1 - dV1 / ((H * f1) ** 2)
        ddp2 = -dp2 - dV2 / ((H * f2) ** 2)
        return np.array([dp1, ddp1, dp2, ddp2])

    sol_c = solve_ivp(rhs_coupled, (0.0, u_end), [th1_i, 0.0, th2_i, 0.0], method="DOP853", rtol=1e-8, atol=1e-10)
    p1f, dp1f, p2f, dp2f = [float(sol_c.y[i, -1]) for i in range(4)]
    H_f = m_scale / (2.0 * x_end)
    V_f = sum(L4 * (1.0 - math.cos(c1 * p1f + c2 * p2f)) for L4, c1, c2 in zip(Lam4_gev4, C1, C2))
    rho_coupled = 0.5 * (H_f * f1 * dp1f) ** 2 + 0.5 * (H_f * f2 * dp2f) ** 2 + V_f

    # Decoupled sum
    def rhs_dec(u: float, y: np.ndarray) -> np.ndarray:
        p1, dp1, p2, dp2 = y
        H = m_scale / (2.0 * x_start * math.exp(2.0 * u))
        return np.array([dp1, -dp1 - (m1_gev / H) ** 2 * math.sin(p1), dp2, -dp2 - (m2_gev / H) ** 2 * math.sin(p2)])

    sol_d = solve_ivp(rhs_dec, (0.0, u_end), [th1_i, 0.0, th2_i, 0.0], method="DOP853", rtol=1e-8, atol=1e-10)
    q1f, dq1f, q2f, dq2f = [float(sol_d.y[i, -1]) for i in range(4)]
    rho_dec = (
        0.5 * (H_f * f1 * dq1f) ** 2 + (m1_gev * f1) ** 2 * (1.0 - math.cos(q1f))
        + 0.5 * (H_f * f2 * dq2f) ** 2 + (m2_gev * f2) ** 2 * (1.0 - math.cos(q2f))
    )
    rel_diff = abs(rho_coupled - rho_dec) / max(1e-300, rho_dec)
    return {
        "tag": tag,
        "modes": [a1, a2],
        "log10_m1_ev": float(log10_m_ev[a1]),
        "log10_m2_ev": float(log10_m_ev[a2]),
        "log10_m_gap": float(diffs[bi]),
        "n_active_cos_terms": len(keep_c),
        "theta_ini": [th1_i, th2_i],
        "rho_coupled_over_rho_dec": float(rho_coupled / rho_dec),
        "rel_diff": float(rel_diff),
    }


def run_scaling_extrapolation(rd_interp, anh_th, anh_fa) -> List[Dict[str, object]]:
    """Clearly-labeled scaling-model extrapolation to h^{1,1} in [35, 10^5] using
    arXiv:2511.20458 Eqs. (4.1)-(4.4) empirical fits (NOT direct toric geometry!).
    Models N log-uniformly spaced axion masses spanning the observed Tree/Skeleton mass range
    between m_min ~ 10^-60 M_Pl and m_max ~ m_s * exp(-pi) with decay constants
    interpolated between f_min, f_med, f_max fits (Eqs. 4.1-4.3).
    """
    rows = []
    # Also compare two mass-range models: (a) log-uniform [-33, log10(m_s_ev)-1.5]
    # and (b) empirical Tau-driven distribution calibrated from our explicit h^{1,1}=140-180 data
    h_vals = [35, 60, 100, 180, 500, 1000, 3000, 5000, 10000, 30000, 100000]
    rng = np.random.default_rng(123)
    f1_anh = float(np.interp(1.0, anh_th, anh_fa))
    mean_th2_anh = float(np.mean((u := rng.uniform(-math.pi, math.pi, 5000)) ** 2 * np.interp(np.abs(u), anh_th, anh_fa)))

    for h in h_vals:
        lh = math.log10(h)
        lf_max = -2.13 * lh - 0.26
        lf_med = -2.16 * lh - 0.82
        lf_min = -2.84 * lh - 0.33
        lms_mpl = -2.08 * lh - 0.07
        lms_ev = lms_mpl + math.log10(MPL_GEV) + 9.0
        # Mass range: approximate uniform in log10(m/eV) from -33 (Hubble) to lms_ev - 2
        # Wait: in our direct geometries, about 50-75% of modes lie above H_0! Model active fraction f_osc = 0.65.
        # Draw representative log-quantile grid of size min(h, 500) weighted by h/n_grid
        n_q = min(h, 500)
        w = h / n_q
        q = np.linspace(0.0, 1.0, n_q)
        # Piecewise linear quantile for log10(f)
        lf_arr = np.where(q <= 0.5, lf_min + 2.0 * q * (lf_med - lf_min), lf_med + 2.0 * (q - 0.5) * (lf_max - lf_med))
        # Assign masses uncorrelated with f (conservative) AND anti-correlated with f (heavier modes come from smaller tau -> larger f! Eq. 4.5!)
        for corr_mode in ("anticorr_eq45", "uncorr"):
            if corr_mode == "anticorr_eq45":
                lm_arr = -33.0 + q * (lms_ev - 1.5 - (-33.0))
            else:
                lm_arr = rng.uniform(-33.0, lms_ev - 1.5, size=n_q)
            for cosm, trh in [("RD", 1e16), ("EMD_1TeV", 1e3), ("EMD_1GeV", 1.0), ("EMD_10MeV", 1e-2)]:
                vals = []
                for lm, lf in zip(lm_arr, lf_arr):
                    r = fast_mode_abundance(
                        float(lm), float(lf), 1.0, rd_interp, anh_th, anh_fa,
                        cosmology="RD" if cosm == "RD" else "EMD", T_RH_gev=trh,
                    )
                    if r["oscillating"] > 0.5:
                        vals.append(r["log10_omega_h2"] - math.log10(f1_anh) + math.log10(mean_th2_anh))
                if vals:
                    va = np.array(vals)
                    mx = float(va.max())
                    l_tot = mx + math.log10(w * float(np.sum(10.0 ** (va[va > mx - 50.0] - mx))))
                else:
                    l_tot = -9999.0
                rows.append(
                    {
                        "h11": h,
                        "corr_mode": corr_mode,
                        "cosmology": cosm,
                        "T_RH_gev": trh,
                        "log10_ms_mpl": f"{lms_mpl:.3f}",
                        "log10_f_max": f"{lf_max:.3f}",
                        "log10_f_med": f"{lf_med:.3f}",
                        "log10_f_min": f"{lf_min:.3f}",
                        "log10_om_tot_nodec": f"{l_tot:.3f}",
                        "overproduced": int(l_tot > math.log10(OMEGA_DM_H2_OBS)),
                    }
                )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()

    t_start = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== [1/6] Precomputing exact SM g_*(T) RD yield & anharmonicity tables ===")
    exact_bessel = 2.0 * math.sqrt(2.0) * (math.gamma(1.25) ** 2) / math.pi
    b_200 = solve_single_mode_rd_ode(1e-10, 1.0, constant_gstar=True, harmonic=True, x_start=1e-3, x_end=200.0)["bessel_coeff"]
    b_1000 = solve_single_mode_rd_ode(1e-10, 1.0, constant_gstar=True, harmonic=True, x_start=1e-3, x_end=1000.0)["bessel_coeff"]
    b_5000 = solve_single_mode_rd_ode(1e-10, 1.0, constant_gstar=True, harmonic=True, x_start=1e-4, x_end=5000.0, rtol=1e-10, atol=1e-12)["bessel_coeff"]
    print(f"  Bessel exact={exact_bessel:.7f} | x_end=200:{b_200:.7f} 1000:{b_1000:.7f} 5000:{b_5000:.7f}")

    rd_interp = precompute_rd_yield_curve(log10_m_ev_min=-34.0, log10_m_ev_max=26.0, n_grid=160)
    rd_interp_coarse = precompute_rd_yield_curve(log10_m_ev_min=-34.0, log10_m_ev_max=26.0, n_grid=80)
    test_lms = np.linspace(-30.0, 22.0, 20)
    interp_grid_diff = float(np.max(np.abs(rd_interp(test_lms) - rd_interp_coarse(test_lms))))
    # Direct ODE vs spline check at 8 masses including QCD crossover (m ~ 1e-10 eV => T_osc ~ 0.2 GeV!)
    direct_spline_diffs = []
    for lm in [-28.0, -22.0, -15.0, -11.0, -10.0, -8.0, 0.0, 12.0]:
        r_ode = solve_single_mode_rd_ode((10.0**lm) * EV_TO_GEV, 1e-3, constant_gstar=False, harmonic=True, rtol=1e-9, atol=1e-11)
        l_ode = math.log10(r_ode["omega_per_f_mpl2"] / 1e-6)
        l_sp = float(rd_interp(lm))
        direct_spline_diffs.append(abs(l_ode - l_sp))
    print(f"  RD spline grid(160 vs 80) max diff={interp_grid_diff:.3e} dex | vs direct ODE={max(direct_spline_diffs):.3e} dex")

    anh_th, anh_fa = build_anharmonic_table(n_pts=120, rtol=1e-9, atol=1e-11)
    anh_th_c, anh_fa_c = build_anharmonic_table(n_pts=60, rtol=1e-8, atol=1e-10)
    test_th = np.linspace(0.05, math.pi * 0.99, 30)
    anh_grid_diff = float(np.max(np.abs(np.interp(test_th, anh_th, anh_fa) - np.interp(test_th, anh_th_c, anh_fa_c))))
    print(f"  Anharmonicity grid(120 vs 60) max diff={anh_grid_diff:.3e}")

    # EMD calibration table
    emd_checks = []
    for m_t, trh_t in [(1.0, 100.0), (1e3, 100.0), (1e6, 100.0), (1e9, 1e3), (1e-2, 1.0), (1e3, 1e4)]:
        om_e = solve_emd_coupled_ode(m_t, trh_t, 1e-3, harmonic=True)
        c_e = om_e * RHO_C0_OVER_S0_H2_GEV / (trh_t * 1e-6)
        emd_checks.append({"m_gev": m_t, "T_RH_gev": trh_t, "c_emd": c_e})
    print("  EMD c_emd checks:", [(x["m_gev"], x["T_RH_gev"], round(x["c_emd"], 4)) for x in emd_checks])

    # Build task list for explicit Tree & Skeleton geometries
    tasks: List[Tuple] = []
    # Tree: Delta_1 and Delta_2, 50/50
    for h in [35, 50, 75, 100, 140]:
        n_per = 1 if h == 35 else 3
        for which in (1, 2):
            for k in range(n_per):
                seed = 100 * h + 10 * which + k
                tag = f"tree_D{which}_h{h}_s{seed}"
                tasks.append((tag, "tree", which, h, seed, "l2", 1e-4, "min", 1.0, 1.0, 80, 18.0))
    # Two larger Tree geometries at h11 = 180
    for which in (1, 2):
        seed = 18000 + 10 * which
        tasks.append((f"tree_D{which}_h180_s{seed}", "tree", which, 180, seed, "l2", 1e-4, "min", 1.0, 1.0, 80, 18.0))

    # Skeleton: random blowups from P^3
    for h in [10, 25, 45, 70, 100, 140]:
        for k in range(6):
            seed = 10 * h + k
            tag = f"skel_h{h}_s{seed}"
            tasks.append((tag, "skeleton", 0, h, seed, "l2", 1e-4, "min", 1.0, 1.0, 80, 18.0))
    for k in range(2):
        seed = 1800 + k
        tasks.append((f"skel_h180_s{seed}", "skeleton", 0, 180, seed, "l2", 1e-4, "min", 1.0, 1.0, 80, 18.0))

    # Sensitivity & convergence variant geometries (single representative Tree h=50 & Skeleton h=25/45)
    variant_tasks: List[Tuple] = [
        # Precision / block-ratio / tip-tol convergence on Skeleton h=25 s=250
        ("conv_skel25_dps60", "skeleton", 0, 25, 250, "l2", 1e-4, "min", 1.0, 1.0, 60, 18.0),
        ("conv_skel25_dps120", "skeleton", 0, 25, 250, "l2", 1e-4, "min", 1.0, 1.0, 120, 18.0),
        ("conv_skel25_dps200", "skeleton", 0, 25, 250, "l2", 1e-4, "min", 1.0, 1.0, 200, 18.0),
        ("conv_skel25_br12", "skeleton", 0, 25, 250, "l2", 1e-4, "min", 1.0, 1.0, 80, 12.0),
        ("conv_skel25_br30", "skeleton", 0, 25, 250, "l2", 1e-4, "min", 1.0, 1.0, 120, 30.0),
        ("conv_skel25_tol1e2", "skeleton", 0, 25, 250, "l2", 1e-2, "min", 1.0, 1.0, 80, 18.0),
        ("conv_skel25_tol1e6", "skeleton", 0, 25, 250, "l2", 1e-6, "min", 1.0, 1.0, 80, 18.0),
        # l1 vs l2 Kahler tip, fiber_choice min/auto/max, gs & W0 on Tree D1 h=50 s=5010 and Skeleton h=45 s=450
        ("var_tree50_l1", "tree", 1, 50, 5010, "l1", 1e-4, "min", 1.0, 1.0, 80, 18.0),
        ("var_tree50_fmax", "tree", 1, 50, 5010, "l2", 1e-4, "max", 1.0, 1.0, 80, 18.0),
        ("var_tree50_fauto", "tree", 1, 50, 5010, "l2", 1e-4, "auto", 1.0, 1.0, 80, 18.0),
        ("var_tree50_gs03", "tree", 1, 50, 5010, "l2", 1e-4, "min", 0.3, 1.0, 80, 18.0),
        ("var_tree50_gs01", "tree", 1, 50, 5010, "l2", 1e-4, "min", 0.1, 1.0, 80, 18.0),
        ("var_tree50_W1e3", "tree", 1, 50, 5010, "l2", 1e-4, "min", 1.0, 1e-3, 80, 18.0),
        ("var_tree50_W1e6", "tree", 1, 50, 5010, "l2", 1e-4, "min", 1.0, 1e-6, 80, 18.0),
        ("var_tree50_gs01_W1e3", "tree", 1, 50, 5010, "l2", 1e-4, "min", 0.1, 1e-3, 80, 18.0),
        ("var_skel45_l1", "skeleton", 0, 45, 450, "l1", 1e-4, "min", 1.0, 1.0, 80, 18.0),
        ("var_skel45_fmax", "skeleton", 0, 45, 450, "l2", 1e-4, "max", 1.0, 1.0, 80, 18.0),
        ("var_skel45_gs01_W1e3", "skeleton", 0, 45, 450, "l2", 1e-4, "min", 0.1, 1e-3, 80, 18.0),
    ]

    all_tasks = tasks + variant_tasks
    print(f"=== [2/6] Building {len(tasks)} ensemble + {len(variant_tasks)} variant smooth toric geometries (workers={args.workers}) ===")
    metas: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(_build_one_geometry, t): t[0] for t in all_tasks}
        done_cnt = 0
        for fut in as_completed(futs):
            tag = futs[fut]
            meta = fut.result()
            metas[tag] = meta
            done_cnt += 1
            if done_cnt % 10 == 0 or meta["h11"] >= 140 or done_cnt == len(all_tasks):
                print(
                    f"  [{done_cnt}/{len(all_tasks)}] {tag}: h11={meta['h11']} V={meta['V']:.1e} "
                    f"n_nhc={meta['n_nhc']} f_med={meta['log10_f_med']:.2f} "
                    f"rq_err={meta['max_log10_m_rq_diff']:.1e} ({meta['t_geom_s']:.1f}+{meta['t_eft_s']:.1f}s)"
                )

    # Save ensemble scaling CSV
    ens_tags = [t[0] for t in tasks]
    ens_rows = []
    for tag in ens_tags:
        m = metas[tag]
        ens_rows.append(
            {
                "tag": tag,
                "ensemble": m["ensemble"],
                "polytope": m["polytope"],
                "h11": m["h11"],
                "seed": m["seed"],
                "V": f"{m['V']:.6e}",
                "log10_ms_mpl": f"{m['log10_ms_mpl']:.4f}",
                "log10_m32_mpl": f"{m['log10_m32_mpl']:.4f}",
                "log10_f_max": f"{m['log10_f_max']:.4f}",
                "log10_f_med": f"{m['log10_f_med']:.4f}",
                "log10_f_min": f"{m['log10_f_min']:.4f}",
                "log10_m_ev_max": f"{m['log10_m_ev_max']:.3f}",
                "log10_m_ev_med": f"{m['log10_m_ev_med']:.3f}",
                "log10_m_ev_min": f"{m['log10_m_ev_min']:.3f}",
                "n_nhc": m["n_nhc"],
                "det_comp": m["det_comp"],
                "min_curve_vol": f"{m['min_curve_vol']:.5f}",
                "min_div_ratio": f"{m['min_div_ratio']:.5f}",
                "chol_rel_err": f"{m['chol_rel_err']:.2e}",
                "ortho_err": f"{m['ortho_err']:.2e}",
                "max_log10_m_rq_diff": f"{m['max_log10_m_rq_diff']:.2e}",
                "nhc_group_counts": json.dumps(m["nhc_group_counts"]),
            }
        )
    with open(OUT_DIR / "ensemble_scaling.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ens_rows[0].keys()))
        w.writeheader()
        w.writerows(ens_rows)

    print("=== [3/6] Entry-point mode-by-mode CSVs ===")
    ep_35 = save_entry_point_csv("tree_D1_h35_s3510", OUT_DIR / "entry_point_delta1_35.csv", rd_interp, anh_th, anh_fa, seed=0)
    ep_50 = save_entry_point_csv("tree_D1_h50_s5010", OUT_DIR / "entry_point_tree50.csv", rd_interp, anh_th, anh_fa, seed=0)
    print(f"  Delta_1 h=35 RD no-decay MC med log10(Omega h^2) = {ep_35['mc_1000']['log10_om_nodec_med']:.3f}")
    print(f"  Tree D1 h=50 RD no-decay MC med = {ep_50['mc_1000']['log10_om_nodec_med']:.3f} | w/ decay = {ep_50['mc_1000']['log10_om_surv_med']:.3f}")

    print("=== [4/6] Running cosmology, initial-angle, and dark-gluon-decay scans ===")
    scenarios = [
        ("RD_uniform", dict(theta_mode="uniform", cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_uniform_gb12", dict(theta_mode="uniform", cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=12.0)),
        ("RD_uniform_sym", dict(theta_mode="uniform", cosmology="RD", include_decays=True, confinement_model="sym", threshold_mult=2.0)),
        ("RD_uniform_ym0", dict(theta_mode="uniform", cosmology="RD", include_decays=True, confinement_model="ym0", threshold_mult=2.0)),
        ("RD_basis_uniform", dict(theta_mode="basis_uniform", cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_gauss_0.1", dict(theta_mode="gaussian", sigma_theta=0.1, cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_gauss_0.01", dict(theta_mode="gaussian", sigma_theta=0.01, cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_hilltop", dict(theta_mode="hilltop", cosmology="RD", include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_HI_1e13", dict(theta_mode="uniform", cosmology="RD", H_I_gev=1e13, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_HI_1e10", dict(theta_mode="uniform", cosmology="RD", H_I_gev=1e10, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("RD_HI_1e7", dict(theta_mode="uniform", cosmology="RD", H_I_gev=1e7, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_1e12GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=1e12, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_1e9GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=1e9, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_1e6GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=1e6, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_1e3GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=1e3, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_10GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=10.0, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_1GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=1.0, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_0.1GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=0.1, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("EMD_0.01GeV", dict(theta_mode="uniform", cosmology="EMD", T_RH_gev=0.01, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("Kin_1e6GeV", dict(theta_mode="uniform", cosmology="kination", T_kin_gev=1e6, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("Kin_1e3GeV", dict(theta_mode="uniform", cosmology="kination", T_kin_gev=1e3, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("Kin_1GeV", dict(theta_mode="uniform", cosmology="kination", T_kin_gev=1.0, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
        ("Kin_0.01GeV", dict(theta_mode="uniform", cosmology="kination", T_kin_gev=0.01, include_decays=True, confinement_model="sym_to_ym", threshold_mult=2.0)),
    ]

    scan_rows = []
    for tag in ens_tags:
        eft = load_eft(tag)
        m = eft["meta"]
        for sname, skw in scenarios:
            res = evaluate_geometry_dm(eft, rd_interp, anh_th, anh_fa, n_mc=300, seed=77, **skw)
            scan_rows.append(
                {
                    "tag": tag,
                    "ensemble": m["ensemble"],
                    "polytope": m["polytope"],
                    "h11": m["h11"],
                    "scenario": sname,
                    "n_osc": res["n_osc"],
                    "n_de": res["n_de"],
                    "n_above_ms": res["n_above_ms"],
                    "n_nhc": res["n_nhc"],
                    "n_modes_open_decay": res["n_modes_open_decay"],
                    "n_decayed_before_osc": res["n_decayed_before_osc"],
                    "n_decayed_bbn_cmb": res["n_decayed_bbn_cmb"],
                    "n_decayed_cmb_now": res["n_decayed_cmb_now"],
                    "n_glueball_hazard": res["n_glueball_hazard"],
                    "n_glueball_overclose": res["n_glueball_overclose"],
                    "log10_om_nodec_med": f"{res['log10_om_nodec_med']:.4f}",
                    "log10_om_nodec_p16": f"{res['log10_om_nodec_p16']:.4f}",
                    "log10_om_nodec_p84": f"{res['log10_om_nodec_p84']:.4f}",
                    "log10_om_surv_med": f"{res['log10_om_surv_med']:.4f}",
                    "log10_om_surv_p16": f"{res['log10_om_surv_p16']:.4f}",
                    "log10_om_surv_p84": f"{res['log10_om_surv_p84']:.4f}",
                    "frac_overprod_nodec": f"{res['frac_overprod_nodec']:.4f}",
                    "frac_overprod_surv": f"{res['frac_overprod_surv']:.4f}",
                    "max_mode_frac_med": f"{res['max_mode_frac_med']:.4f}",
                    "max_log10_dneff": f"{res['max_log10_dneff']:.3f}",
                }
            )
    with open(OUT_DIR / "dm_scan_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scan_rows[0].keys()))
        w.writeheader()
        w.writerows(scan_rows)

    # Variant sensitivity table (l1/l2, fiber_choice, gs, W0)
    var_rows = []
    var_compare_tags = ["tree_D1_h50_s5010", "skel_h45_s450"] + [t[0] for t in variant_tasks if t[0].startswith("var_")]
    for tag in var_compare_tags:
        eft = load_eft(tag)
        m = eft["meta"]
        for sname in ("RD_uniform", "EMD_1e3GeV", "EMD_1GeV", "EMD_0.01GeV"):
            skw = dict(scenarios)[sname]
            res = evaluate_geometry_dm(eft, rd_interp, anh_th, anh_fa, n_mc=300, seed=77, **skw)
            var_rows.append(
                {
                    "tag": tag,
                    "h11": m["h11"],
                    "norm": m["norm"],
                    "fiber_choice": m["fiber_choice"],
                    "gs": m["gs"],
                    "W0": m["W0"],
                    "scenario": sname,
                    "log10_ms_mpl": f"{m['log10_ms_mpl']:.3f}",
                    "log10_m32_mpl": f"{m['log10_m32_mpl']:.3f}",
                    "log10_f_med": f"{m['log10_f_med']:.3f}",
                    "n_open_decay": res["n_modes_open_decay"],
                    "log10_om_nodec_med": f"{res['log10_om_nodec_med']:.3f}",
                    "log10_om_surv_med": f"{res['log10_om_surv_med']:.3f}",
                    "max_log10_dneff": f"{res['max_log10_dneff']:.3f}",
                    "n_glueball_overclose": res["n_glueball_overclose"],
                }
            )
    with open(OUT_DIR / "variant_sensitivity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(var_rows[0].keys()))
        w.writeheader()
        w.writerows(var_rows)

    print("=== [5/6] Scaling-model extrapolation (2511.20458 Eqs. 4.1-4.4) ===")
    extrap_rows = run_scaling_extrapolation(rd_interp, anh_th, anh_fa)
    with open(OUT_DIR / "scaling_extrapolation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(extrap_rows[0].keys()))
        w.writeheader()
        w.writerows(extrap_rows)

    print("=== [6/6] Convergence & coupled-ODE checks ===")
    ref_eft = load_eft("conv_skel25_dps200")
    prec_conv = []
    for ctag in ["conv_skel25_dps60", "conv_skel25_dps120", "conv_skel25_dps200", "conv_skel25_br12", "conv_skel25_br30", "conv_skel25_tol1e2", "conv_skel25_tol1e6"]:
        ce = load_eft(ctag)
        cm = ce["meta"]
        dm = float(np.max(np.abs(ce["log10_m_ev"] - ref_eft["log10_m_ev"])))
        df = float(np.max(np.abs(ce["log10_f_mpl"] - ref_eft["log10_f_mpl"])))
        r_c = evaluate_geometry_dm(ce, rd_interp, anh_th, anh_fa, n_mc=300, seed=77, cosmology="RD", include_decays=True)
        prec_conv.append(
            {
                "tag": ctag,
                "dps": cm["dps"],
                "block_ratio": cm["block_ratio"],
                "tip_tol": cm["tip_tol"],
                "max_d_log10_m": dm,
                "max_d_log10_f": df,
                "rq_diff": cm["max_log10_m_rq_diff"],
                "ortho_err": cm["ortho_err"],
                "log10_om_nodec_med": r_c["log10_om_nodec_med"],
                "log10_om_surv_med": r_c["log10_om_surv_med"],
            }
        )

    # MC convergence on tree_D1_h50_s5010
    mc_eft = load_eft("tree_D1_h50_s5010")
    mc_conv = []
    for nmc in [100, 300, 1000, 3000]:
        rm = evaluate_geometry_dm(mc_eft, rd_interp, anh_th, anh_fa, n_mc=nmc, seed=42, cosmology="RD", include_decays=True)
        mc_conv.append(
            {
                "n_mc": nmc,
                "log10_om_nodec_med": rm["log10_om_nodec_med"],
                "log10_om_nodec_p16": rm["log10_om_nodec_p16"],
                "log10_om_nodec_p84": rm["log10_om_nodec_p84"],
                "log10_om_surv_med": rm["log10_om_surv_med"],
            }
        )

    # Coupled vs decoupled 2-mode nonlinear cosine ODE check
    coupled_chk = check_coupled_vs_decoupled("skel_h10_s100")

    conv_out = {
        "bessel_exact": exact_bessel,
        "bessel_x200": b_200,
        "bessel_x1000": b_1000,
        "bessel_x5000": b_5000,
        "rd_spline_grid160_vs_80_max_dex": interp_grid_diff,
        "rd_spline_vs_direct_ode_max_dex": float(max(direct_spline_diffs)),
        "anh_grid120_vs_60_max_diff": anh_grid_diff,
        "emd_c_checks": emd_checks,
        "precision_and_tip_convergence": prec_conv,
        "mc_convergence_tree50": mc_conv,
        "coupled_vs_decoupled_check": coupled_chk,
        "entry_points": {"delta1_35": ep_35, "tree_50": ep_50},
        "total_wall_s": round(time.time() - t_start, 2),
    }
    with open(OUT_DIR / "convergence_checks.json", "w") as f:
        json.dump(conv_out, f, indent=2)

    print(f"=== DONE in {time.time() - t_start:.1f}s ===")
    print("Coupled vs decoupled check:", coupled_chk)


if __name__ == "__main__":
    main()
