#!/usr/bin/env python3
"""
Reproducible inner-bin, outer-bin, peak-normalized, lattice-binning, and
pure-linear-Gaussian null-test audit for the N=256^3 multi-geometry 2D
projected-slab validation (PC-007003).

Reads results/extended_n256_validation.json (plus theory_vs_pm.json and
supplement_selection_and_bias.json for cross-checks), quantifies why
unweighted fractional errors blow up in the low-signal inner core
R < 0.65 R_{v,2D} (R = 2, 4, 6 h^-1 Mpc for R_{v,2D}=12; R = 3, 6, 9 for
R_{v,2D}=18), compares area-weighted vs N=256^3 lattice-binned theory and
binned vs continuous DeltaSigma(R) projection, runs a 2-box N=256^3 pure
linear Gaussian 2D-slab null test across all three geometries, and reports
peak-normalized full-range RMS alongside the evaluation-band (R = 8-30 or
12-45 h^-1 Mpc) fractional RMS for both unconstrained and greedy catalogues.

Saves results/slab_inner_bin_audit.json (~2 min on 1 core).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import cumulative_trapezoid

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT))

import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm


def _rms(arr: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.asarray(arr, dtype=float) ** 2)))


def main():
    t0 = time.time()
    ext = json.load(open(RES / "extended_n256_validation.json"))
    tvp = json.load(open(RES / "theory_vs_pm.json"))
    supp = json.load(open(RES / "supplement_selection_and_bias.json"))

    c_fid = cpk.Cosmology(Om=0.3153, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.8111, M_nu=0.0)
    c_alt = cpk.Cosmology(Om=0.25, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.90, M_nu=0.0)
    dx = 500.0 / 256.0

    audit = {
        "slabs_n256": {},
        "lattice_geometry_dx195": [],
        "discrete_vs_continuous_projection": {},
        "linear_gaussian_2d_null_test_n256": {},
        "summary_ranges": {},
    }

    # 1. Exact 2D N=256^3 lattice cell-radius shifts for 2 h^-1 Mpc inner bins
    pts_r = []
    for di in range(-12, 13):
        for dj in range(-12, 13):
            r = math.hypot(di, dj) * dx
            if r < 12.0:
                pts_r.append(r)
    pts_r = np.array(pts_r, dtype=float)
    for b0, b1 in [(0.0, 2.0), (2.0, 4.0), (4.0, 6.0), (6.0, 8.0), (8.0, 10.0), (10.0, 12.0)]:
        m = (pts_r >= b0) & (pts_r < b1)
        r_lat = float(np.mean(pts_r[m]))
        r_cont = float((2.0 / 3.0) * (b1**3 - b0**3) / (b1**2 - b0**2))
        audit["lattice_geometry_dx195"].append({
            "bin": [b0, b1],
            "n_cells": int(np.sum(m)),
            "mean_r_lattice": r_lat,
            "mean_r_continuous": r_cont,
            "shift_r": r_lat - r_cont,
        })

    # 2. Inner-bin, outer-bin, peak-normalized, and lattice-vs-area audit on saved N=256^3 PM stacks
    fid_u_eval_rms, alt_u_eval_rms = [], []
    fid_u_pk_all, alt_u_pk_all = [], []
    g_lin_all, g_1lpt_all = [], []
    inner_max_pk_all = []

    for cos_lbl, cos in [("fid", c_fid), ("alt", c_alt)]:
        rho = cos.rho_m0_msun_h()
        audit["slabs_n256"][cos_lbl] = {}
        for name, sv in ext["cosmo_runs"][cos_lbl]["slabs"].items():
            Rv2 = float(sv["Rv2"])
            dchi = float(sv["dchi_eff"])
            dmu = float(sv["u_dm"])
            R = np.array(sv["R_edges_slab"], dtype=float)
            dR = float(R[1] - R[0])
            rpe = np.concatenate([[0.0], R, [R[-1] + dR]])
            rle = np.linspace(0.0, 126.0, 22) if name == "R12_D100" else np.linspace(0.0, 72.0, 19)
            n_sl = int(round(float(sv["dchi_nom"]) / dx))

            pm_u = np.array(sv["DS_pm_u"], dtype=float)
            se = np.array(sv["DS_pm_u_se"], dtype=float)
            th = np.array(sv["DS_1lpt_u"], dtype=float)
            lin = np.array(sv["DS_lin_u"], dtype=float)

            _, _, ev = vt.projected_slab_2d_1lpt_profile_3d(
                np.array([0.0]), np.array([0.0]), cos, Rv2, dmu, dchi,
                z=0.0, add_curvature=False, nk=200, nq=241,
            )
            g_lat = vt.bin_slab_profile_lattice(ev, rpe, rle, dx=dx, n_sl=n_sl)
            _, _, _, th_lat = vt.slab_grid_to_deltasigma(g_lat, rpe, rle, rho)

            # Compare binned slab_grid_to_deltasigma vs continuous exact DeltaSigma(R) on fiducial geometries
            if cos_lbl == "fid":
                rp_f = np.linspace(0.0, float(rpe[-1]), 400)
                rl_f = np.linspace(0.0, float(rle[-1]), 200)
                d_f = ev(rp_f, rl_f)
                sig_f = 2.0 * rho * np.trapezoid(d_f, rl_f, axis=1)
                cum_f = np.concatenate([[0.0], cumulative_trapezoid(rp_f * sig_f, rp_f)])
                sbar_f = np.where(rp_f > 0, 2.0 * cum_f / np.maximum(rp_f**2, 1e-30), sig_f)
                ds_cont = np.interp(R, rp_f, sbar_f - sig_f)
                rel_dc = (th / ds_cont - 1.0) * 100.0
                lo_c, hi_c = [float(x) for x in sv["eval_mask_R_range"]]
                m_ec = (R >= lo_c) & (R <= hi_c)
                audit["discrete_vs_continuous_projection"][name] = {
                    "R_edges": R.tolist(),
                    "rel_disc_vs_cont_pct": rel_dc.tolist(),
                    "rel_at_first_edge_pct": float(rel_dc[0]),
                    "rel_at_Rv2d_pct": float(rel_dc[np.argmin(np.abs(R - Rv2))]),
                    "eval_rms_pct": _rms(rel_dc[m_ec]),
                }

            lo, hi = [float(x) for x in sv["eval_mask_R_range"]]
            m_inner = R < lo
            m_eval = (R >= lo) & (R <= hi)
            m_outer = R > hi
            m_ge_lo = R >= lo

            peak = float(np.max(np.abs(pm_u)))
            rel_1lpt = (th / pm_u - 1.0) * 100.0
            rel_lat = (th_lat / pm_u - 1.0) * 100.0
            rel_lin = (lin / pm_u - 1.0) * 100.0
            diff_pk = np.abs(th - pm_u) / peak * 100.0
            diff_pk_lin = np.abs(lin - pm_u) / peak * 100.0
            z_se = np.abs(th - pm_u) / np.maximum(se, 1e-30)

            inner_bins = []
            for idx in np.where(m_inner)[0]:
                inner_bins.append({
                    "R": float(R[idx]),
                    "R_over_Rv2d": float(R[idx] / Rv2),
                    "DS_pm_u": float(pm_u[idx]),
                    "DS_pm_u_se": float(se[idx]),
                    "DS_1lpt_u": float(th[idx]),
                    "DS_1lpt_u_lattice": float(th_lat[idx]),
                    "signal_frac_of_peak_pct": float(abs(pm_u[idx]) / peak * 100.0),
                    "se_frac_pct": float(se[idx] / max(abs(pm_u[idx]), 1e-30) * 100.0),
                    "rel_pct_1lpt": float(rel_1lpt[idx]),
                    "rel_pct_1lpt_lattice": float(rel_lat[idx]),
                    "rel_pct_lin": float(rel_lin[idx]),
                    "diff_over_se": float(z_se[idx]),
                    "diff_over_peak_pct": float(diff_pk[idx]),
                })

            outer_bins = []
            for idx in np.where(m_outer)[0]:
                outer_bins.append({
                    "R": float(R[idx]),
                    "rel_pct_1lpt": float(rel_1lpt[idx]),
                    "diff_over_peak_pct": float(diff_pk[idx]),
                })

            entry = {
                "Rv2": Rv2,
                "dchi_eff": dchi,
                "eval_R_range": [lo, hi],
                "full_R_range": [float(R[0]), float(R[-1])],
                "peak_abs_DS_pm_u": peak,
                "eval_frac_rms_1lpt_pct": _rms(rel_1lpt[m_eval]),
                "eval_frac_rms_1lpt_lattice_pct": _rms(rel_lat[m_eval]),
                "eval_frac_rms_lin_pct": _rms(rel_lin[m_eval]),
                "eval_and_outer_frac_rms_1lpt_pct": _rms(rel_1lpt[m_ge_lo]),
                "all_bins_frac_rms_1lpt_pct": _rms(rel_1lpt),
                "eval_peak_norm_rms_1lpt_pct": _rms(diff_pk[m_eval]),
                "all_bins_peak_norm_rms_1lpt_pct": _rms(diff_pk),
                "all_bins_peak_norm_rms_lin_pct": _rms(diff_pk_lin),
                "inner_max_abs_diff_over_peak_pct": float(np.max(diff_pk[m_inner])),
                "eval_box_se_mean_pct": float(sv["unconstr_box_se_mean_pct"]),
                "greedy_lin_rms_pct": float(sv["greedy_lin_rms_pct"]),
                "greedy_1lpt_rms_pct": float(sv["greedy_1lpt_rms_pct"]),
                "inner_bins": inner_bins,
                "outer_bins": outer_bins,
            }
            audit["slabs_n256"][cos_lbl][name] = entry

            if cos_lbl == "fid":
                fid_u_eval_rms.append(entry["eval_frac_rms_1lpt_pct"])
                fid_u_pk_all.append(entry["all_bins_peak_norm_rms_1lpt_pct"])
            else:
                alt_u_eval_rms.append(entry["eval_frac_rms_1lpt_pct"])
                alt_u_pk_all.append(entry["all_bins_peak_norm_rms_1lpt_pct"])
            g_lin_all.append(entry["greedy_lin_rms_pct"])
            g_1lpt_all.append(entry["greedy_1lpt_rms_pct"])
            inner_max_pk_all.append(entry["inner_max_abs_diff_over_peak_pct"])

            print(
                f"{cos_lbl} {name:8s} [{lo:.0f}-{hi:.0f}]: eval_frac={entry['eval_frac_rms_1lpt_pct']:.2f}% "
                f"(lat={entry['eval_frac_rms_1lpt_lattice_pct']:.2f}%, ge_lo={entry['eval_and_outer_frac_rms_1lpt_pct']:.2f}%) | "
                f"pk_all={entry['all_bins_peak_norm_rms_1lpt_pct']:.2f}% (lin={entry['all_bins_peak_norm_rms_lin_pct']:.2f}%) | "
                f"inner_max_pk={entry['inner_max_abs_diff_over_peak_pct']:.2f}% | "
                f"greedy Lin={entry['greedy_lin_rms_pct']:.2f}%, 1LPT={entry['greedy_1lpt_rms_pct']:.2f}%",
                flush=True,
            )

    # 3. Pure linear Gaussian N=256^3 2D slab null test (2 boxes, seeds 100 & 101)
    print("Running 2x N=256^3 pure linear Gaussian 2D slab null test...", flush=True)
    N, L = 256, 500.0
    rho_f = c_fid.rho_m0_msun_h()
    kx, ky, kz = pm.k_grid(N, L)
    kmag = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2)
    pk0 = np.zeros_like(kmag, dtype=np.float64)
    pos_k = kmag > 0
    pk0[pos_k] = c_fid.pk_lin(kmag[pos_k].astype(np.float64), z=0.0)
    amp = np.sqrt(pk0 * (N**3) / (L**3)).astype(np.float32)

    gauss_cfgs = [
        ("R12_D50", 12.0, 50.0, -0.35, np.linspace(0.0, 36.0, 19), np.linspace(0.0, 72.0, 19), 8.0, 30.0),
        ("R18_D50", 18.0, 50.0, -0.30, np.linspace(0.0, 54.0, 19), np.linspace(0.0, 72.0, 19), 12.0, 45.0),
        ("R12_D100", 12.0, 100.0, -0.25, np.linspace(0.0, 36.0, 19), np.linspace(0.0, 126.0, 22), 8.0, 30.0),
    ]
    g_acc = {c[0]: {"ds": [], "dm": [], "dchi": 0.0, "n_sl": 0} for c in gauss_cfgs}
    for sd in [100, 101]:
        rng = np.random.default_rng(sd)
        wn = rng.standard_normal((N, N, N)).astype(np.float32)
        dk = np.fft.rfftn(wn, axes=(0, 1, 2)) * amp
        dk[0, 0, 0] = 0.0
        d_lin = np.fft.irfftn(dk, s=(N, N, N), axes=(0, 1, 2)).astype(np.float32)
        for name, Rv2, dchi, dth, rpe, rle, lo, hi in gauss_cfgs:
            pu, _, dmu, dchi_eff, n_sl = pm.find_and_stack_slab_unconstrained_2d(
                d_lin, L, Rv2, dchi, dth, rpe, rle, max_per_slice=1000, seed=77 + sd
            )
            _, _, _, ds_u = vt.slab_grid_to_deltasigma(pu, rpe, rle, rho_f)
            g_acc[name]["ds"].append(ds_u)
            g_acc[name]["dm"].append(dmu)
            g_acc[name]["dchi"] = float(dchi_eff)
            g_acc[name]["n_sl"] = int(n_sl)

    for name, Rv2, dchi, dth, rpe, rle, lo, hi in gauss_cfgs:
        ds_m = 0.5 * (g_acc[name]["ds"][0] + g_acc[name]["ds"][1])
        ds_se = 0.5 * np.abs(g_acc[name]["ds"][0] - g_acc[name]["ds"][1])
        dmu = float(np.mean(g_acc[name]["dm"]))
        dchi_eff = g_acc[name]["dchi"]
        n_sl = g_acc[name]["n_sl"]
        ev_lin = lambda rpa, rla, _Rv=Rv2, _dm=dmu, _dc=dchi_eff: vt.projected_slab_2d_profile_3d(
            rpa[:, None], rla[None, :], c_fid, _Rv, _dm, _dc, z=0.0, nk_perp=240, nk_par=240, add_curvature=False
        )[0]
        g_area = vt.bin_slab_profile_area(ev_lin, rpe, rle)
        g_lat = vt.bin_slab_profile_lattice(ev_lin, rpe, rle, dx=dx, n_sl=n_sl)
        R_sl, _, _, ds_a = vt.slab_grid_to_deltasigma(g_area, rpe, rle, rho_f)
        _, _, _, ds_l = vt.slab_grid_to_deltasigma(g_lat, rpe, rle, rho_f)
        m_ev = (R_sl >= lo) & (R_sl <= hi)
        m_in = R_sl < lo
        rel_a = (ds_a / ds_m - 1.0) * 100.0
        rel_l = (ds_l / ds_m - 1.0) * 100.0
        audit["linear_gaussian_2d_null_test_n256"][name] = {
            "mean_d2d": dmu,
            "eval_R_range": [lo, hi],
            "R_edges_slab": R_sl.tolist(),
            "DS_gauss": ds_m.tolist(),
            "DS_gauss_se": ds_se.tolist(),
            "DS_lin_area": ds_a.tolist(),
            "DS_lin_lattice": ds_l.tolist(),
            "eval_area_rms_pct": _rms(rel_a[m_ev]),
            "eval_lattice_rms_pct": _rms(rel_l[m_ev]),
            "inner_R": R_sl[m_in].tolist(),
            "inner_se_frac_pct": (ds_se[m_in] / np.abs(ds_m[m_in]) * 100.0).tolist(),
            "inner_rel_area_pct": rel_a[m_in].tolist(),
            "inner_rel_lattice_pct": rel_l[m_in].tolist(),
        }
        print(
            f"  Gauss null {name:8s}: eval area={_rms(rel_a[m_ev]):.2f}%, lat={_rms(rel_l[m_ev]):.2f}% | "
            f"inner lat rel={[round(float(x),1) for x in rel_l[m_in]]}% (SE={[round(float(x),1) for x in (ds_se[m_in]/np.abs(ds_m[m_in])*100)]}%)",
            flush=True,
        )

    # 4. Cross-check 3D greedy ranges (N=128 and N=256)
    g3_128_sph2v = [float(v["rms_pct_ep_sph_2v"]) for v in tvp.values()]
    g3_128_sph1v = [float(v["rms_pct_ep_sph_1v"]) for v in tvp.values()]
    g3_128_zel2v = [float(v["rms_pct_ep_zel_2v"]) for v in tvp.values()]
    g3_256_sph2v = [float(v["rms_ep_sph_2v_pct"]) for v in ext["cosmo_runs"]["fid"]["greedy_3d"].values()]
    g3_256_zel2v = [float(v["rms_ep_zel_2v_pct"]) for v in ext["cosmo_runs"]["fid"]["greedy_3d"].values()]

    audit["summary_ranges"] = {
        "unconstr_2d_n256_eval_fid_pct": [min(fid_u_eval_rms), max(fid_u_eval_rms)],
        "unconstr_2d_n256_eval_alt_pct": [min(alt_u_eval_rms), max(alt_u_eval_rms)],
        "unconstr_2d_n256_peak_norm_all_fid_pct": [min(fid_u_pk_all), max(fid_u_pk_all)],
        "unconstr_2d_n256_peak_norm_all_alt_pct": [min(alt_u_pk_all), max(alt_u_pk_all)],
        "unconstr_2d_n256_inner_max_diff_over_peak_pct": [min(inner_max_pk_all), max(inner_max_pk_all)],
        "greedy_2d_n256_lin_pct": [min(g_lin_all), max(g_lin_all)],
        "greedy_2d_n256_1lpt_pct": [min(g_1lpt_all), max(g_1lpt_all)],
        "greedy_2d_n256_overall_pct": [min(g_lin_all + g_1lpt_all), max(g_lin_all + g_1lpt_all)],
        "greedy_2d_n256_alt_1box_supp_pct": [
            float(supp["slab_n256_alt"]["err_g_lin"]["rms_8_30_pct"]),
            float(supp["slab_n256_alt"]["err_g_1lpt"]["rms_8_30_pct"]),
        ],
        "greedy_3d_n128_ep_sph_2v_pct": [min(g3_128_sph2v), max(g3_128_sph2v)],
        "greedy_3d_n128_ep_sph_1v_pct": [min(g3_128_sph1v), max(g3_128_sph1v)],
        "greedy_3d_n128_ep_zel_2v_pct": [min(g3_128_zel2v), max(g3_128_zel2v)],
        "greedy_3d_n256_ep_sph_2v_pct": [min(g3_256_sph2v), max(g3_256_sph2v)],
        "greedy_3d_n256_ep_zel_2v_pct": [min(g3_256_zel2v), max(g3_256_zel2v)],
    }

    with open(RES / "slab_inner_bin_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(f"Saved results/slab_inner_bin_audit.json in {time.time() - t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
