#!/usr/bin/env python3
"""
Master analysis & plotting script for PC-015783.

Reads:
  - submission/PC-015783/results/gtf_suite.json
  - submission/PC-015783/results/gtf_drakos200_matched.json
  - submission/PC-015783/results/dsmc/*_summary.txt, *_prof_*.txt, *_history.txt
  - optional .tmp/PC-015783/BaryonicPSIDM/example/controlled_simulation_profiles/BM10_c/

Writes compact tables to submission/PC-015783/results/ and publication figures
to submission/PC-015783/figures/.
"""

from __future__ import annotations

import csv
import glob
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
RES = ROOT / "results"
DSMC_DIR = RES / "dsmc"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT))
import gtf_solver as gtf
import lensing_utils as lu


def load_dsmc_summaries() -> dict:
    out = {}
    for p in sorted(DSMC_DIR.glob("*_summary.txt")):
        info = {}
        with open(p) as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) == 2:
                    k, v = parts
                    try:
                        info[k] = float(v)
                    except ValueError:
                        info[k] = v
        tag = info.get("tag", p.name.replace("_summary.txt", ""))
        out[tag] = info
    return out


def load_dsmc_prof(path: Path) -> tuple[dict, dict]:
    meta = {}
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("# t_code="):
                for tok in line[2:].strip().split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
            elif line.startswith("#") or not line.strip():
                continue
            else:
                rows.append([float(x) for x in line.split()])
    arr = np.array(rows)
    cols = ["r_lo", "r_hi", "r_med", "M_enc_mid", "rho", "sig_r", "sig_t", "sig_1d", "beta_vel", "aniso_stress", "n_part"]
    return meta, {c: arr[:, i] for i, c in enumerate(cols)}


def project_snap(snap: dict, R_eval: np.ndarray, rt: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r_c = np.asarray(snap["r_c"], dtype=float)
    rho = np.asarray(snap["rho"], dtype=float)
    outer_slope = 3.0 if (rt is None) else 8.0
    return lu.project_M2D_Sigma_Gamma(r_c, rho, R_eval, r_max_extrap=max(r_c[-1] * 2.0, 200.0), outer_slope=outer_slope)


def slone_steep_rho(r: np.ndarray, c_vir: float = 30.0, rc_frac: float = 0.01, gamma_3d: float = 2.2) -> np.ndarray:
    shape = lambda rr: (1.0 + (rr / rc_frac) ** 4) ** (-gamma_3d / 4.0) * (1.0 + rr * rr) ** (-(3.0 - gamma_3d) / 2.0)
    nfw = lambda rr: 1.0 / (rr * (1.0 + rr) ** 2)
    ms, _ = quad(lambda rr: 4.0 * math.pi * rr * rr * shape(rr), 0.0, c_vir, epsrel=1e-7, limit=200)
    mn, _ = quad(lambda rr: 4.0 * math.pi * rr * rr * nfw(rr), 0.0, c_vir, epsrel=1e-7, limit=200)
    return (mn / ms) * shape(r)


def main():
    gtf_data = json.load(open(RES / "gtf_suite.json"))
    dr_path = RES / "gtf_drakos200_matched.json"
    dr_data = json.load(open(dr_path)) if dr_path.exists() else {}
    dsmc_sum = load_dsmc_summaries()
    if dsmc_sum:
        with open(DSMC_DIR / "dsmc_summary.json", "w") as f:
            json.dump(dsmc_sum, f, indent=2)

    R_dimless = np.array([1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0])
    R_dimless_fine = np.geomspace(1e-3, 1.0, 40)
    R_piv_kpc = np.array([0.05, 0.1, 0.5, 1.0])

    # ---------- 1. Conductivity calibration comparison ----------
    cond_rows = []
    for st in [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]:
        fit3 = gtf.vdbt26_tn_t0(st, 3.0)
        fit4 = gtf.vdbt26_tn_t0(st, 4.0)
        row = {"sigma_tilde": st, "vdbt26_fit_t3": fit3, "vdbt26_fit_t4": fit4}
        for m in ["harm075", "harm090", "vdbt26"]:
            d = gtf_data.get(f"{m}_s{st}")
            if d:
                row[f"{m}_t3"] = d["tn_t0"].get("3", float("nan"))
                row[f"{m}_t4"] = d["tn_t0"].get("4", float("nan"))
                row[f"{m}_tmc"] = d["t_max_core_t0"]
                row[f"{m}_rho_min"] = d["rho0_min"]
                row[f"{m}_dE"] = d["max_abs_dE_E0"]
        if f"vdbt26_s{st}" in dr_data:
            row["vdbt26_drakos200_t3"] = dr_data[f"vdbt26_s{st}"]["t3_t0"]
            row["harm075_drakos200_t3"] = dr_data[f"harm075_s{st}"]["t3_t0"]
        if "vdbt26_t3" in row and "harm075_t3" in row:
            row["pct_diff_harm075_vs_vdbt26"] = 100.0 * (row["harm075_t3"] / row["vdbt26_t3"] - 1.0)
            row["pct_diff_vdbt26_vs_fit"] = 100.0 * (row["vdbt26_t3"] / fit3 - 1.0)
        cond_rows.append(row)
    all_ck = list(dict.fromkeys(k for r in cond_rows for k in r.keys()))
    with open(RES / "conductivity_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_ck)
        w.writeheader()
        w.writerows(cond_rows)

    # ---------- 2. GTF convergence table ----------
    conv_rows = []
    for st in [0.2, 1.0]:
        ref = gtf_data.get(f"conv_n600_s{st}")
        ref_t3 = ref["tn_t0"].get("3", float("nan"))
        ref_m, _, ref_g = project_snap(ref["saved_rhoc"]["1000.0"], np.array([0.05, 0.1, 0.5]))
        for cname in ["n150", "n300", "n600", "rmin2e3", "rmin2e4", "rmax400", "eps2e3", "eps5e4", "eps25e5"]:
            d = gtf_data.get(f"conv_{cname}_s{st}")
            if not d:
                continue
            mm, _, gg = project_snap(d["saved_rhoc"]["1000.0"], np.array([0.05, 0.1, 0.5]))
            conv_rows.append({
                "sigma_tilde": st,
                "config": cname,
                "n_shells": d["n_shells"],
                "r_min": d["r_min"],
                "r_max": d["r_max"],
                "eps_u": d["eps_u"],
                "t3_t0": d["tn_t0"].get("3", float("nan")),
                "t3_diff_vs_n600_pct": 100.0 * (d["tn_t0"]["3"] / ref_t3 - 1.0),
                "t4_t0": d["tn_t0"].get("4", float("nan")),
                "M2D_01rs_at_rho1e3": float(mm[1]),
                "M2D_01rs_diff_pct": 100.0 * (mm[1] / ref_m[1] - 1.0),
                "Gamma2D_01rs_at_rho1e3": float(gg[1]),
                "Gamma2D_01rs_diff": float(gg[1] - ref_g[1]),
                "max_abs_dE_E0": d["max_abs_dE_E0"],
                "steps": d["steps"],
                "elapsed_s": d["elapsed_s"],
            })
    with open(RES / "gtf_convergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader()
        w.writerows(conv_rows)

    # ---------- 3. Tidal truncation table ----------
    tidal_rows = []
    for st in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
        for rt in [1.0, 2.0, 5.0, None]:
            rlabel = "inf" if rt is None else str(rt)
            for m in ["harm075", "vdbt26"]:
                key = f"{m}_s{st}" if rt is None else f"{m}_rt{rt}_s{st}"
                d = gtf_data.get(key)
                if not d:
                    continue
                if "1000.0" not in d["saved_rhoc"]:
                    raise KeyError(f"Missing saved_rhoc['1000.0'] for tidal key {key}")
                sn = d["saved_rhoc"]["1000.0"]
                mm, _, gg = project_snap(sn, np.array([0.05, 0.1, 0.5]), rt=rt)
                tidal_rows.append({
                    "sigma_tilde": st,
                    "rt_rs": rlabel,
                    "model": m,
                    "t3_t0": d["tn_t0"].get("3", float("nan")),
                    "t_max_core_t0": d["t_max_core_t0"],
                    "rho0_min": d["rho0_min"],
                    "M2D_01rs_rho1e3": float(mm[1]),
                    "Gamma2D_01rs_rho1e3": float(gg[1]),
                    "max_abs_dE_E0": d["max_abs_dE_E0"],
                })
    with open(RES / "tidal_truncation_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tidal_rows[0].keys()))
        w.writeheader()
        w.writerows(tidal_rows)

    # ---------- 4. DSMC convergence & matched GTF comparison ----------
    dsmc_rows = []
    dsmc_prof_compare = {}
    for tag, info in dsmc_sum.items():
        st = info.get("sigma_tilde", 0.0)
        t3 = info.get("t3_t0", -1.0)
        # Matched GTF baseline (Drakos200 for isolated, rt=2 for tidal, BM10_c for baryon)
        gtf_v_t3 = float("nan")
        gtf_h_t3 = float("nan")
        gtf_sn = None
        if "rt2" in tag:
            gtf_v_t3 = gtf_data["vdbt26_rt2.0_s0.5"]["tn_t0"]["3"]
            gtf_h_t3 = gtf_data["harm075_rt2.0_s0.5"]["tn_t0"]["3"]
            gtf_sn = gtf_data["vdbt26_rt2.0_s0.5"]["saved_rhoc"]["1000.0"]
        elif "BM10c" in tag:
            gtf_v_t3 = gtf_data["BM10_c_s05"]["tn_t0"]["3"]
            gtf_sn = gtf_data["BM10_c_s05"]["saved_rhoc"]["1000.0"]
        elif f"vdbt26_s{float(st)}" in dr_data:
            gtf_v_t3 = dr_data[f"vdbt26_s{float(st)}"]["t3_t0"]
            gtf_h_t3 = dr_data[f"harm075_s{float(st)}"]["t3_t0"]
            gtf_sn = dr_data[f"vdbt26_s{float(st)}"]["saved_rhoc"]["1000.0"]

        row = {
            "tag": tag,
            "N_p": int(info.get("N_p_init", 0)),
            "sigma_tilde": st,
            "t3_t0": t3,
            "gtf_vdbt26_t3": gtf_v_t3,
            "gtf_harm075_t3": gtf_h_t3,
            "dsmc_vs_vdbt26_pct": 100.0 * (t3 / gtf_v_t3 - 1.0) if (t3 > 0 and np.isfinite(gtf_v_t3)) else float("nan"),
            "dsmc_vs_harm075_pct": 100.0 * (t3 / gtf_h_t3 - 1.0) if (t3 > 0 and np.isfinite(gtf_h_t3)) else float("nan"),
            "rho0_min": info.get("rho0_min", -1.0),
            "rho0_final": info.get("rho0_final", -1.0),
            "r_core_final": info.get("r_core_final", -1.0),
            "r_fail_final": info.get("r_fail_final", -1.0),
            "max_abs_dE_E0": info.get("max_abs_dE_E0", -1.0),
            "scatter_ratio": info.get("scatter_ratio", 0.0),
            "n_lc_cum": int(info.get("n_lc_cum", 0)),
            "steps": int(info.get("steps", 0)),
        }
        p1000 = DSMC_DIR / f"{tag}_prof_rho1000.txt"
        p3000 = DSMC_DIR / f"{tag}_prof_rho3000.txt"
        p300 = DSMC_DIR / f"{tag}_prof_rho300.txt"
        use_p = p1000 if p1000.exists() else (p300 if p300.exists() else None)
        if use_p is not None:
            meta, pr = load_dsmc_prof(use_p)
            rt_v = 2.0 if "rt2" in tag else None
            outer_s = 8.0 if rt_v is not None else 4.0
            mm, _, gg = lu.project_M2D_Sigma_Gamma(pr["r_med"], pr["rho"], np.array([0.05, 0.1, 0.3, 1.0]), r_max_extrap=max(pr["r_hi"][-1], 100.0), outer_slope=outer_s)
            row["snap_rho0"] = meta["rho0"]
            row["snap_r_core"] = meta["r_core"]
            row["snap_r_fail_over_rc"] = meta["r_fail"] / max(meta["r_core"], 1e-12)
            row["M2D_01rs"] = float(mm[1])
            row["Gamma2D_01rs"] = float(gg[1])
            mask_mid = (pr["r_med"] >= 0.05) & (pr["r_med"] <= 2.0)
            row["mean_beta_005_2"] = float(np.mean(pr["beta_vel"][mask_mid])) if np.any(mask_mid) else float("nan")
            row["max_beta_005_2"] = float(np.max(pr["beta_vel"][mask_mid])) if np.any(mask_mid) else float("nan")
            mask_out = (pr["r_med"] >= 0.2) & (pr["r_med"] <= 1.0)
            row["mean_beta_02_1"] = float(np.mean(pr["beta_vel"][mask_out])) if np.any(mask_out) else float("nan")
            if gtf_sn is not None:
                mg, _, gg_gtf = project_snap(gtf_sn, np.array([0.05, 0.1, 0.3, 1.0]), rt=rt_v)
                row["dlogM_01rs_dsmc_vs_gtf"] = float(math.log10(mm[1] / mg[1]))
                row["dGamma_01rs_dsmc_vs_gtf"] = float(gg[1] - gg_gtf[1])
                row["dlogM_005rs_dsmc_vs_gtf"] = float(math.log10(mm[0] / mg[0]))
                row["dGamma_005rs_dsmc_vs_gtf"] = float(gg[0] - gg_gtf[0])
            dsmc_prof_compare[tag] = (meta, pr)
        if p3000.exists():
            meta3, pr3 = load_dsmc_prof(p3000)
            dsmc_prof_compare[f"{tag}__3000"] = (meta3, pr3)
        dsmc_rows.append(row)

    all_dk = list(dict.fromkeys(k for r in dsmc_rows for k in r.keys()))
    with open(RES / "dsmc_convergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_dk)
        w.writeheader()
        w.writerows(dsmc_rows)

    # ---------- 5. Physical lensing observables & bias audit ----------
    t_age = lu.cosmic_time_gyr(0.5)
    sig_avail = np.array([0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0])
    phys_rows = []
    for M_sub in [1e5, 1e6, 1e8, 1e9]:
        for n_sig_c in [0.0, 2.0]:
            sub = lu.subhalo_nfw_params(M_sub, z=0.5, n_sigma_c=n_sig_c)
            for sidm_name, sig0, w_kms in [("GroupSIDM147", 147.1, 120.0), ("GroupSIDM70", 70.0, 120.0)]:
                sig_eff = lu.sigma_eff_cm2g(sub["v_eff"], sig0, w_kms)
                st = sig_eff / sub["sigma_s_cm2g"]
                t0_gyr = sub["t_core_gyr"] / (lu.A_COEFF * st)
                tau_lens = t_age / (451.3517 * t0_gyr)
                st_near = float(sig_avail[np.argmin(np.abs(np.log(sig_avail / st)))])
                d_vd = gtf_data[f"vdbt26_s{st_near}"]
                d_h = gtf_data[f"harm075_s{st_near}"]
                t3_vd_gyr = gtf.vdbt26_tn_t0(st, 3.0) * t0_gyr
                t3_h_gyr = d_h["tn_t0"]["3"] * t0_gyr
                rs, rhos = sub["r_s"], sub["rho_s"]
                mass_unit = rhos * (rs**3)
                R_dim = R_piv_kpc / rs
                m_nfw, _, g_nfw = lu.analytic_nfw_M2D_Sigma_Gamma(R_dim)
                m_nfw_phys = m_nfw * 4.0 * math.pi * mass_unit
                r_g = np.geomspace(1e-5, max(sub["c_vir"] * 2.0, 200.0), 3000)
                rho_sl_p = lu.slone2026_approx_rho(r_g, c_vir=sub["c_vir"], rc_frac=0.01, gamma_3d=2.2)
                m_sl_p, _, g_sl_p = lu.project_M2D_Sigma_Gamma(r_g, rho_sl_p, R_dim, r_max_extrap=r_g[-1] * 2.0, outer_slope=2.2)
                rho_sl_s = slone_steep_rho(r_g, c_vir=sub["c_vir"], rc_frac=0.01, gamma_3d=2.2)
                m_sl_s, _, g_sl_s = lu.project_M2D_Sigma_Gamma(r_g, rho_sl_s, R_dim, r_max_extrap=r_g[-1] * 2.0, outer_slope=3.0)
                rho_y11 = lu.yang2024_rho(r_g, 1.1)
                m_y11, _, g_y11 = lu.project_M2D_Sigma_Gamma(r_g, rho_y11, R_dim, r_max_extrap=r_g[-1] * 2.0, outer_slope=3.0)
                sn_vd = d_vd["saved_rhoc"]["1000.0"]
                sn_h = d_h["saved_rhoc"]["1000.0"]
                m_vd, _, g_vd = project_snap(sn_vd, R_dim)
                m_h, _, g_h = project_snap(sn_h, R_dim)
                # If run reached target_rhoc=1e5 before tau=1.1 (t_end_t0 < 496.49), fall back explicitly to rho_c=1e3.
                if "1.1" in d_vd["saved_tau"]:
                    sn_vd11 = d_vd["saved_tau"]["1.1"]
                elif d_vd["reached_collapse"] and d_vd["t_end_t0"] < 1.1 * 451.3517:
                    sn_vd11 = sn_vd
                else:
                    raise KeyError(f"Missing tau=1.1 for vdbt26_s{st_near}")
                if "1.1" in d_h["saved_tau"]:
                    sn_h11 = d_h["saved_tau"]["1.1"]
                elif d_h["reached_collapse"] and d_h["t_end_t0"] < 1.1 * 451.3517:
                    sn_h11 = sn_h
                else:
                    raise KeyError(f"Missing tau=1.1 for harm075_s{st_near}")
                m_vd11, _, g_vd11 = project_snap(sn_vd11, R_dim)
                m_h11, _, g_h11 = project_snap(sn_h11, R_dim)
                for j, Rp in enumerate(R_piv_kpc):
                    phys_rows.append({
                        "M_sub_Msun": M_sub,
                        "M_sub_over_M_host": M_sub / 1e13,
                        "n_sigma_c": n_sig_c,
                        "c_vir": sub["c_vir"],
                        "r_s_kpc": rs,
                        "sidm_model": sidm_name,
                        "sigma_tilde": st,
                        "sigma_tilde_gtf": st_near,
                        "t3_vdbt26_Gyr": t3_vd_gyr,
                        "t3_harm075_Gyr": t3_h_gyr,
                        "tau_at_z05": tau_lens,
                        "R_piv_kpc": Rp,
                        "R_over_rs": R_dim[j],
                        "M2D_NFW": float(m_nfw_phys[j]),
                        "Gamma2D_NFW": float(g_nfw[j]),
                        "M2D_vdbT26_rho1e3": float(m_vd[j] * mass_unit),
                        "Gamma2D_vdbT26_rho1e3": float(g_vd[j]),
                        "M2D_harm075_rho1e3": float(m_h[j] * mass_unit),
                        "Gamma2D_harm075_rho1e3": float(g_h[j]),
                        "M2D_Slone26_pure": float(m_sl_p[j] * mass_unit),
                        "Gamma2D_Slone26_pure": float(g_sl_p[j]),
                        "M2D_Slone26_steep": float(m_sl_s[j] * mass_unit),
                        "Gamma2D_Slone26_steep": float(g_sl_s[j]),
                        "M2D_Yang24_tau11": float(m_y11[j] * mass_unit),
                        "Gamma2D_Yang24_tau11": float(g_y11[j]),
                        "M2D_vdbT26_tau11": float(m_vd11[j] * mass_unit),
                        "Gamma2D_vdbT26_tau11": float(g_vd11[j]),
                        "M2D_harm075_tau11": float(m_h11[j] * mass_unit),
                        "Gamma2D_harm075_tau11": float(g_h11[j]),
                        "bias_dlogM_SlPure_vs_vdbT3": float(math.log10(m_sl_p[j] / m_vd[j])),
                        "bias_dGamma_SlPure_vs_vdbT3": float(g_sl_p[j] - g_vd[j]),
                        "bias_dlogM_SlSteep_vs_vdbT3": float(math.log10(m_sl_s[j] / m_vd[j])),
                        "bias_dGamma_SlSteep_vs_vdbT3": float(g_sl_s[j] - g_vd[j]),
                        "bias_dlogM_Yang11_vs_vdbT11": float(math.log10(m_y11[j] / m_vd11[j])),
                        "bias_dGamma_Yang11_vs_vdbT11": float(g_y11[j] - g_vd11[j]),
                        "bias_dlogM_harm_vs_vdbT11": float(math.log10(m_h11[j] / m_vd11[j])),
                        "bias_dGamma_harm_vs_vdbT11": float(g_h11[j] - g_vd11[j]),
                    })
    with open(RES / "lensing_observables_audit.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(phys_rows[0].keys()))
        w.writeheader()
        w.writerows(phys_rows)

    # ---------- 6. Dimensionless audit & baryon table ----------
    dim_audit = {"R_over_rs": R_dimless.tolist()}
    r_g = np.geomspace(1e-5, 400.0, 3000)
    m_n, _, g_n = lu.analytic_nfw_M2D_Sigma_Gamma(R_dimless)
    dim_audit["NFW"] = {"M2D": (m_n * 4.0 * math.pi).tolist(), "Gamma2D": g_n.tolist()}
    for nm, rarr, oexp in [
        ("Slone26_pure_c30", lu.slone2026_approx_rho(r_g, 30.0, 0.01, 2.2), 2.2),
        ("Slone26_steep_c30", slone_steep_rho(r_g, 30.0, 0.01, 2.2), 3.0),
        ("Yang24_tau018", lu.yang2024_rho(r_g, 0.18), 3.0),
        ("Yang24_tau11", lu.yang2024_rho(r_g, 1.1), 3.0),
    ]:
        mm, _, gg = lu.project_M2D_Sigma_Gamma(r_g, rarr, R_dimless, r_max_extrap=800.0, outer_slope=oexp)
        dim_audit[nm] = {"M2D": mm.tolist(), "Gamma2D": gg.tolist()}
    for st in [0.2, 0.5, 1.0, 2.0]:
        for m in ["vdbt26", "harm075"]:
            d = gtf_data[f"{m}_s{st}"]
            for sname, sn in [("maxcore", d["snap_min_core"]), ("rho1e3", d["saved_rhoc"]["1000.0"]), ("tau11", d["saved_tau"].get("1.1"))]:
                if sn is not None:
                    mm, _, gg = project_snap(sn, R_dimless)
                    dim_audit[f"{m}_s{st}_{sname}"] = {"t_t0": sn["t_t0"], "rho0": sn["rho0"], "M2D": mm.tolist(), "Gamma2D": gg.tolist()}
    with open(RES / "dimensionless_lensing_audit.json", "w") as f:
        json.dump(dim_audit, f, indent=2)

    bary_rows = []
    for k, d in gtf_data.items():
        if d["kind"] not in ("baryon", "baryon_extra"):
            continue
        sn_mc = d["snap_min_core"]
        mm_mc, _, gg_mc = project_snap(sn_mc, np.array([0.05, 0.1, 0.5]))
        if "0.8" in d["saved_tau"]:
            sn_08 = d["saved_tau"]["0.8"]
            mm_08, _, gg_08 = project_snap(sn_08, np.array([0.05, 0.1, 0.5]))
            m2d_08, g2d_08 = float(mm_08[1]), float(gg_08[1])
        else:
            m2d_08, g2d_08 = float("nan"), float("nan")
        sn_r3 = d["saved_rhoc"]["1000.0"]
        mm_r3, _, gg_r3 = project_snap(sn_r3, np.array([0.05, 0.1, 0.5]))
        bary_rows.append({
            "case": k,
            "sigma_tilde": d["sigma_tilde"],
            "Mb_over_Ms": d["Mb"] / (4.0 * math.pi),
            "rH_over_rs": d["rH"],
            "rho0_min": d["rho0_min"],
            "t_max_core_t0": d["t_max_core_t0"],
            "t3_t0": d["tn_t0"].get("3", float("nan")),
            "M2D_01rs_maxcore": float(mm_mc[1]),
            "Gamma2D_01rs_maxcore": float(gg_mc[1]),
            "M2D_01rs_rho1e3": float(mm_r3[1]),
            "Gamma2D_01rs_rho1e3": float(gg_r3[1]),
            "M2D_01rs_tau08": m2d_08,
            "Gamma2D_01rs_tau08": g2d_08,
            "max_abs_dE_E0": d["max_abs_dE_E0"],
        })
    with open(RES / "baryon_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bary_rows[0].keys()))
        w.writeheader()
        w.writerows(bary_rows)

    # ---------- 7. Publication Figures ----------
    # Fig 1: Core-collapse time calibration + Tidal truncation
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))
    ax = axes[0]
    sts = np.array([r["sigma_tilde"] for r in cond_rows])
    ax.plot(sts, [r["vdbt26_fit_t3"] for r in cond_rows], "k--", lw=1.8, label="vdbT26 Eq. (28)-(29) fit")
    ax.plot(sts, [r["vdbt26_t3"] for r in cond_rows], "o-", color="#1f77b4", lw=1.8, label=r"GTF $(\alpha,\beta)=(0.5,0.90)$")
    ax.plot(sts, [r["harm090_t3"] for r in cond_rows], "^:", color="#2ca02c", lw=1.4, label=r"GTF $(1.0,0.90)$")
    ax.plot(sts, [r["harm075_t3"] for r in cond_rows], "s--", color="#d62728", lw=1.8, label=r"Harmonic GTF $(1.0,0.75)$")
    ds_100 = [r for r in dsmc_rows if r["N_p"] == 100000 and r["t3_t0"] > 0 and ("sweep_n100k" in r["tag"] or "seed1" in r["tag"] or "seed2" in r["tag"])]
    if ds_100:
        ax.scatter([r["sigma_tilde"] for r in ds_100], [r["t3_t0"] for r in ds_100], s=85, marker="*", zorder=6, color="#9467bd", label=r"SphDSMC ($N_p=10^5$)")
    ds_300 = [r for r in dsmc_rows if r["N_p"] >= 300000 and r["t3_t0"] > 0]
    if ds_300:
        ax.scatter([r["sigma_tilde"] for r in ds_300], [r["t3_t0"] for r in ds_300], s=80, marker="D", zorder=7, edgecolor="k", facecolor="#ff7f0e", label=r"SphDSMC ($N_p=3\times10^5$)")
    ax.axvspan(0.14, 0.55, color="gold", alpha=0.14, label=r"$10^5$–$10^6\,M_\odot$ (SIDM-147)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$\tilde{\sigma}_m = \sigma_m / \sigma_s$"); ax.set_ylabel(r"$t_3 / t_0$")
    ax.set_title("Core-Collapse Time Calibration (NFW & Drakos+17)")
    ax.legend(fontsize=7.3, loc="upper left"); ax.grid(True, alpha=0.25)

    ax = axes[1]
    for rt, col in [(1.0, "#d62728"), (2.0, "#ff7f0e"), (5.0, "#2ca02c"), (None, "#1f77b4")]:
        rlab = r"$r_t/r_s = \infty$" if rt is None else f"$r_t/r_s = {rt:.0f}$"
        sub = [r for r in tidal_rows if r["model"] == "vdbt26" and r["rt_rs"] == ("inf" if rt is None else str(rt))]
        ax.plot([r["sigma_tilde"] for r in sub], [r["t3_t0"] for r in sub], "o-", color=col, lw=1.8, label=f"vdbT26, {rlab}")
        sub_h = [r for r in tidal_rows if r["model"] == "harm075" and r["rt_rs"] == ("inf" if rt is None else str(rt))]
        ax.plot([r["sigma_tilde"] for r in sub_h], [r["t3_t0"] for r in sub_h], "--", color=col, alpha=0.5, lw=1.2)
    rt2_ds = [r for r in dsmc_rows if "rt2" in r["tag"] and r["t3_t0"] > 0]
    if rt2_ds:
        ax.scatter([r["sigma_tilde"] for r in rt2_ds], [r["t3_t0"] for r in rt2_ds], s=95, marker="*", zorder=7, color="k", label=r"SphDSMC ($r_t/r_s=2, N=10^5$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$\tilde{\sigma}_m$"); ax.set_ylabel(r"$t_3 / t_0$")
    ax.set_title("Tidal Truncation Acceleration (dashed: harm075)")
    ax.legend(fontsize=7.3); ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_collapse_time_calibration_and_tides.png", dpi=180)
    plt.close(fig)

    # Fig 2: Lensing profiles (M_2D and Gamma_2D) vs R/r_s including Slone pure & steep brackets + SphDSMC
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))
    m_nf, _, g_nf = lu.analytic_nfw_M2D_Sigma_Gamma(R_dimless_fine); m_nf *= 4.0 * math.pi
    m_sp, _, g_sp = lu.project_M2D_Sigma_Gamma(r_g, lu.slone2026_approx_rho(r_g, 30.0, 0.01, 2.2), R_dimless_fine, r_max_extrap=800.0, outer_slope=2.2)
    m_ss, _, g_ss = lu.project_M2D_Sigma_Gamma(r_g, slone_steep_rho(r_g, 30.0, 0.01, 2.2), R_dimless_fine, r_max_extrap=800.0, outer_slope=3.0)
    m_y1, _, g_y1 = lu.project_M2D_Sigma_Gamma(r_g, lu.yang2024_rho(r_g, 1.1), R_dimless_fine, r_max_extrap=800.0, outer_slope=3.0)
    m_vd1, _, g_vd1 = project_snap(gtf_data["vdbt26_s1.0"]["saved_rhoc"]["1000.0"], R_dimless_fine)
    m_h1, _, g_h1 = project_snap(gtf_data["harm075_s1.0"]["saved_rhoc"]["1000.0"], R_dimless_fine)
    m_mc, _, g_mc = project_snap(gtf_data["vdbt26_s1.0"]["snap_min_core"], R_dimless_fine)

    for ax, is_m in [(axes[0], True), (axes[1], False)]:
        if is_m:
            ax.plot(R_dimless_fine, m_nf, "k:", lw=1.6, label="NFW")
            ax.plot(R_dimless_fine, m_mc, color="#17becf", lw=1.4, ls="--", label="vdbT26 max-core")
            ax.plot(R_dimless_fine, m_y1, color="#2ca02c", lw=1.7, label=r"Yang+24 ($\tau=1.1$)")
            ax.fill_between(R_dimless_fine, m_sp, m_ss, color="#ff7f0e", alpha=0.22, label=r"Slone+26 env. bracket")
            ax.plot(R_dimless_fine, m_sp, color="#ff7f0e", lw=1.5, ls="--")
            ax.plot(R_dimless_fine, m_vd1, color="#1f77b4", lw=2.0, label=r"vdbT26 ($\tilde\sigma=1, \rho_c=10^3$)")
            ax.plot(R_dimless_fine, m_h1, color="#d62728", lw=1.3, ls="-.", label=r"Harm075 ($\tilde\sigma=1, \rho_c=10^3$)")
            k_ds = "conv_n300k_s1" if "conv_n300k_s1" in dsmc_prof_compare else "conv_n100k_s1_seed1"
            if k_ds in dsmc_prof_compare:
                meta, pr = dsmc_prof_compare[k_ds]
                mm, _, _ = lu.project_M2D_Sigma_Gamma(pr["r_med"], pr["rho"], R_dimless_fine, r_max_extrap=max(pr["r_hi"][-1], 100.0), outer_slope=4.0)
                ax.plot(R_dimless_fine, mm, color="#9467bd", lw=1.8, ls="--", label=f"SphDSMC ({k_ds.split('_')[1]}, {meta['rho0']:.0f})")
            ax.set_yscale("log"); ax.set_ylabel(r"$M_{\rm 2D}(<R) / (\rho_s r_s^3)$"); ax.set_title("Projected Enclosed Mass")
        else:
            ax.plot(R_dimless_fine, g_nf, "k:", lw=1.6)
            ax.plot(R_dimless_fine, g_mc, color="#17becf", lw=1.4, ls="--")
            ax.plot(R_dimless_fine, g_y1, color="#2ca02c", lw=1.7)
            ax.fill_between(R_dimless_fine, np.minimum(g_sp, g_ss), np.maximum(g_sp, g_ss), color="#ff7f0e", alpha=0.22)
            ax.plot(R_dimless_fine, g_sp, color="#ff7f0e", lw=1.5, ls="--")
            ax.plot(R_dimless_fine, g_vd1, color="#1f77b4", lw=2.0)
            ax.plot(R_dimless_fine, g_h1, color="#d62728", lw=1.3, ls="-.")
            k_ds = "conv_n300k_s1" if "conv_n300k_s1" in dsmc_prof_compare else "conv_n100k_s1_seed1"
            if k_ds in dsmc_prof_compare:
                meta, pr = dsmc_prof_compare[k_ds]
                _, _, gg = lu.project_M2D_Sigma_Gamma(pr["r_med"], pr["rho"], R_dimless_fine, r_max_extrap=max(pr["r_hi"][-1], 100.0), outer_slope=4.0)
                ax.plot(R_dimless_fine, gg, color="#9467bd", lw=1.8, ls="--")
            ax.set_ylabel(r"$\Gamma_{\rm 2D}(R) = d\ln M_{\rm 2D}/d\ln R - 2$")
            ax.set_title("Deflection-Based Projected Slope"); ax.set_ylim(-1.6, 0.05)
        ax.set_xscale("log"); ax.set_xlabel(r"$R / r_s$"); ax.grid(True, alpha=0.25)
    axes[0].legend(fontsize=7.2, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig2_lensing_profiles_comparison.png", dpi=180)
    plt.close(fig)

    # Fig 3: Kinetic SphDSMC vs GTF density + velocity anisotropy beta(r) + r_fail (Sec. 3.5!)
    if dsmc_prof_compare:
        fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
        for tag, col, lab in [
            ("sweep_n100k_s02", "#2ca02c", r"$\tilde\sigma=0.2$ ($N=10^5$)"),
            ("conv_n100k_s1_seed1", "#1f77b4", r"$\tilde\sigma=1.0$ ($N=10^5$)"),
            ("conv_n300k_s1", "#ff7f0e", r"$\tilde\sigma=1.0$ ($N=3\times10^5$)"),
            ("sweep_n100k_s5", "#d62728", r"$\tilde\sigma=5.0$ ($N=10^5$)"),
        ]:
            if tag not in dsmc_prof_compare:
                continue
            meta, pr = dsmc_prof_compare[tag]
            axes[0].plot(pr["r_med"], pr["rho"], "o-", ms=2.3, lw=1.3, color=col, label=lab)
            axes[1].plot(pr["r_med"], pr["beta_vel"], "o-", ms=2.3, lw=1.3, color=col, label=f"{lab} ($r_{{\\rm fail}}/r_c={meta['r_fail']/max(meta['r_core'],1e-9):.2f}$)")
            if meta["r_fail"] > 0:
                axes[1].axvline(meta["r_fail"], color=col, ls=":", alpha=0.65)
        if "vdbt26_s1.0" in dr_data and "1000.0" in dr_data["vdbt26_s1.0"]["saved_rhoc"]:
            sn = dr_data["vdbt26_s1.0"]["saved_rhoc"]["1000.0"]
            axes[0].plot(sn["r_c"], sn["rho"], "k--", lw=1.8, label=r"GTF vdbT26 ($\tilde\sigma=1.0, \rho_c=10^3$)")
        axes[0].set_xscale("log"); axes[0].set_yscale("log"); axes[0].set_xlim(1e-3, 10); axes[0].set_ylim(1e-2, 5e3)
        axes[0].set_xlabel(r"$r / r_s$"); axes[0].set_ylabel(r"$\rho / \rho_s$")
        axes[0].set_title(r"SphDSMC vs Matched GTF at $\rho_c \simeq 10^3 \rho_s$")
        axes[0].legend(fontsize=7.3); axes[0].grid(True, alpha=0.25)
        axes[1].set_xscale("log"); axes[1].set_xlim(5e-3, 10); axes[1].set_ylim(-0.35, 0.65)
        axes[1].axhline(0.0, color="k", lw=0.8, ls="--")
        axes[1].set_xlabel(r"$r / r_s$"); axes[1].set_ylabel(r"$\beta_{\rm vel}(r) = 1 - \sigma_t^2 / (2\sigma_r^2)$")
        axes[1].set_title(r"Kinetic Velocity Anisotropy & $r_{\rm fail}$ (dotted)")
        axes[1].legend(fontsize=7.1); axes[1].grid(True, alpha=0.25)
        fig.tight_layout()
        fig.savefig(FIG / "fig3_dsmc_anisotropy_and_rfail.png", dpi=180)
        plt.close(fig)

    # Fig 4: Baryonic Hernquist check vs BaryonicPSIDM BM10_c live-star controlled simulation!
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    ax = axes[0]
    plot_specs = [
        ("dmo_ref", "k", "-", "0.18", r"DMO ($\tilde\sigma=0.2, \tau=0.18$)"),
        ("BM10_c_s02348_nfw", "#1f77b4", "-", "0.1073", r"BM10_c NFW IC ($\tilde\sigma=0.235, \tau=0.107$)"),
        ("BM10_c_s02348_snap000", "#2ca02c", "-", "0.1073", r"BM10_c snap000 IC ($\tilde\sigma=0.235, \tau=0.107$)"),
        ("BM10_c_s05", "#ff7f0e", "--", "0.18", r"BM10_c ref ($\tilde\sigma=0.5, \tau=0.18$)"),
    ]
    for k, col, ls, tkey, lab in plot_specs:
        if k not in gtf_data:
            continue
        d = gtf_data[k]
        sn = d["saved_tau"][tkey]
        ax.plot(sn["r_c"], sn["rho"], color=col, ls=ls, lw=1.7, label=f"{lab} ($t_3={d['tn_t0']['3']:.1f}\\,t_0$)")
    bm_snaps = sorted(glob.glob(str(REPO / ".tmp/PC-015783/BaryonicPSIDM/example/controlled_simulation_profiles/BM10_c/prof_bound_halo_snapshot_snap*.txt")))
    if bm_snaps:
        d_s0 = np.loadtxt(bm_snaps[0], comments="#", usecols=(0, 1))
        d_sim = np.loadtxt(bm_snaps[-1], comments="#", usecols=(0, 1))
        ax.plot(d_s0[:, 0] / 3.8, d_s0[:, 1] / 36977584.43603558, color="#7f7f7f", ls=":", lw=1.3, label="BM10_c snap000 (t=0)")
        ax.scatter(d_sim[:, 0] / 3.8, d_sim[:, 1] / 36977584.43603558, s=16, color="#9467bd", zorder=5, label="BM10_c snap011 (t=2.0 Gyr)")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-2, 5); ax.set_ylim(1e-1, 1e3)
    ax.set_xlabel(r"$r / r_s$"); ax.set_ylabel(r"$\rho / \rho_s$")
    ax.set_title(r"Baryonic Core Evolution (GTF vs Live-Star BM10_c)")
    ax.legend(fontsize=6.6); ax.grid(True, alpha=0.25)

    ax = axes[1]
    # Lensing bias dlog10(M2D) at R_piv=0.05, 0.1 kpc across M_sub=1e5..1e9 (GroupSIDM-147)
    for Rp, mk in [(0.05, "o"), (0.1, "s")]:
        sub = [r for r in phys_rows if r["sidm_model"] == "GroupSIDM147" and r["n_sigma_c"] == 2.0 and r["R_piv_kpc"] == Rp]
        ms = [r["M_sub_Msun"] for r in sub]
        ax.plot(ms, [r["bias_dlogM_SlPure_vs_vdbT3"] for r in sub], f"{mk}-", color="#ff7f0e", lw=1.6, label=f"Slone(pure)/vdbT26, {Rp} kpc")
        ax.plot(ms, [r["bias_dlogM_SlSteep_vs_vdbT3"] for r in sub], f"{mk}--", color="#ff7f0e", alpha=0.65, lw=1.3, label=f"Slone(steep)/vdbT26, {Rp} kpc")
        ax.plot(ms, [r["bias_dlogM_harm_vs_vdbT11"] for r in sub], f"{mk}-", color="#d62728", lw=1.6, label=f"Harm075/vdbT26 ($\\tau=1.1$), {Rp} kpc")
    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    ax.set_xscale("log"); ax.set_xlabel(r"$M_{\rm sub}\,[M_\odot]$ (in $10^{13}\,M_\odot$ host, $+2\sigma$ $c$)")
    ax.set_ylabel(r"$\Delta \log_{10} M_{\rm 2D}(<R_{\rm piv})$ [dex]")
    ax.set_title("Lensing Mass Systematic Biases (GroupSIDM-147)")
    ax.legend(fontsize=6.8, loc="best"); ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig4_baryons_and_lensing_bias.png", dpi=180)
    plt.close(fig)

    print(f"Analysis complete: {len(dsmc_sum)} DSMC runs, {len(cond_rows)} cond pts, {len(conv_rows)} GTF conv pts, {len(phys_rows)} lensing rows.")


if __name__ == "__main__":
    main()
