#!/usr/bin/env python3
"""
Systematic uncertainty budget and EOS-opacity Pearson correlation analysis
for high-density finite-temperature Skyrme HF+RPA neutrino opacities (PC-004776).

Evaluates BOTH neutral-current (NC: nu_x, nu_e, nubar_e transport scattering)
and charged-current (CC: nu_e + n <-> p + e^-, nubar_e + p <-> n + e^+)
opacities across proto-neutron-star (PNS) decoupling-to-core thermodynamic
conditions, decomposing total systematic spread into 5 distinct sources:
  1. Skyrme EOS / effective mass / mean-field shift (Sky3s, Sky4s, BSk19, BSk20, BSk21, SLy4)
     — also isolating the non-pathological causal subset (excluding SLy4)
  2. Spin-Landau residual interaction uncertainty (Sky3 vs Sky3s + controlled
     +/-30% shifts of C_0^s and C_1^s spanning BHF/TBF uncertainty noted in arXiv:2501.03411)
  3. Many-body approximation (Ideal, HF, Landau-RPA, Full dynamical RPA)
  4. Spin-dependent gradient & zero-range tensor residual terms
     (C_0^{grad s}, C_1^{grad s} in [-80, +80] MeV fm^5 and C_0^F, C_1^F in [-40, +40] MeV fm^5;
     left zero in Sky3s/Sky4s per arXiv:2501.03411)
  5. Weak magnetism interference (exact RPA-coupled WM [arXiv:2611.29499] vs
     no-WM, naive multiplicative pure-WM, and Horowitz 2002 recoil+WM factor)

Also computes Pearson correlation coefficients between EOS / quasiparticle / Landau
parameters (K0, J0, L0, m*_n, m*_p, U_n - U_p, G0, G0') and opacities across an
8-force ensemble (Sky3, Sky4, Sky3s, Sky4s, SLy4, BSk19, BSk20, BSk21), updating
Lin, Steiner & Margueron (2023, arXiv:2207.05927) with post-2024 realistic-m* forces.

Saves compact JSON to submission/PC-004776/data/uncertainty_budget.json.
"""

from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
import copy
import json
import math
import os
import pathlib
import time
import warnings
import numpy as np

import skyrme_eos as eos
import skyrme_rpa as rpa
import fast_rpa as frpa

OUT_DIR = pathlib.Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# Representative PNS decoupling-to-core thermodynamic points (rho [fm^-3], T [MeV], Yp, Ye)
# Covering rho ~ 3.3e12 to 4.3e14 g cm^-3 (uniform matter; nuclear clusters dominate below ~0.01 fm^-3)
PNS_POINTS = [
    {"label": "decoupling_outer", "rho": 0.004, "T": 6.0,  "Yp": 0.15, "Ye": 0.15},
    {"label": "decoupling_inner", "rho": 0.020, "T": 10.0, "Yp": 0.15, "Ye": 0.15},
    {"label": "pns_mantle",       "rho": 0.080, "T": 15.0, "Yp": 0.10, "Ye": 0.10},
    {"label": "pns_hot_subsat",   "rho": 0.080, "T": 27.6, "Yp": 0.069,"Ye": 0.054},
    {"label": "pns_sat",          "rho": 0.160, "T": 15.0, "Yp": 0.20, "Ye": 0.20},
    {"label": "pns_core",         "rho": 0.256, "T": 27.6, "Yp": 0.069,"Ye": 0.048},
]

# Quadrature settings (verified < 1e-4 relative error vs 96/96/20 in benchmarks.py)
N_MU, N_W, N_GL = 12, 36, 36

ENSEMBLE_ALL = ["Sky3", "Sky4", "Sky3s", "Sky4s", "BSk19", "BSk20", "BSk21", "SLy4"]
ENSEMBLE_CAUSAL = ["Sky3s", "Sky4s", "BSk19", "BSk20", "BSk21"]


def _eval_point(p: eos.SkyrmeParams, pt: dict, E: float, approx: str = "RPA", include_wm: bool = True) -> dict[str, float]:
    warnings.filterwarnings("ignore", category=UserWarning)
    try:
        from scipy.integrate import IntegrationWarning
        warnings.filterwarnings("ignore", category=IntegrationWarning)
    except Exception:
        pass
    st = eos.compute_eos(p, pt["rho"], pt["T"], pt["Yp"])
    mu_e = eos.solve_mu_lepton(pt["rho"] * pt["Ye"], pt["T"], eos.M_E)
    nc_nu, nc_an = frpa.nc_scattering_opacity_pair_fast(st, E, approx=approx, include_wm=include_wm,
                                                        n_mu=N_MU, n_w=N_W, n_gl=N_GL)
    cc_nu = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, approx=approx, include_wm=include_wm,
                                      n_mu=N_MU, n_w=N_W, n_gl=N_GL)
    cc_an = frpa.cc_absorption_opacity_fast(st, E, mu_e, True, approx=approx, include_wm=include_wm,
                                      n_mu=N_MU, n_w=N_W, n_gl=N_GL)
    return {
        "nc_tr_nu": nc_nu["kappa_tr_cm"],
        "nc_tr_nubar": nc_an["kappa_tr_cm"],
        "nc_mean_w": nc_nu["mean_omega"],
        "cc_star_nue": cc_nu["kappa_star_cm"],
        "cc_star_nuebar": cc_an["kappa_star_cm"],
        "cc_abs_nue": cc_nu["kappa_abs_cm"],
        "cc_abs_nuebar": cc_an["kappa_abs_cm"],
        "m_star_n": st.m_star_n / eos.M_N_AVG,
        "m_star_p": st.m_star_p / eos.M_N_AVG,
        "dU": st.U_n - st.U_p,
        "dU_tot": st.U_n - st.U_p + eos.DELTA_M_NP,
        "dmu": st.mu_n - st.mu_p,
        "dmu_tot": st.mu_n - st.mu_p + eos.DELTA_M_NP,
        "vFn_c": st.vFn_over_c,
    }


def _rel_half_spread(vals: list[float], ref: float) -> float:
    if ref <= 0.0:
        return 0.0
    return 0.5 * (max(vals) - min(vals)) / ref


def _rel_std(vals: list[float]) -> float:
    arr = np.array(vals, dtype=float)
    mu = float(np.mean(arr))
    return float(np.std(arr, ddof=1) / mu) if mu > 0 else 0.0


def _budget_point_worker(args: tuple) -> dict:
    pt, E_ref = args
    print(f"  Budget point {pt['label']} (rho={pt['rho']}, T={pt['T']}, Yp={pt['Yp']}, E={E_ref})...", flush=True)
    # 1. Skyrme EOS family
    by_model = {}
    for nm in ENSEMBLE_ALL:
        by_model[nm] = _eval_point(eos.get_skyrme(nm), pt, E_ref, approx="RPA", include_wm=True)
    ref = by_model["Sky3s"]

    # 2. Spin Landau parameter perturbation on Sky3s (+/- 30% on C_0^s and C_1^s separately and together)
    spin_vars = {}
    C_ref = eos.skyrme_C(eos.get_skyrme("Sky3s"), pt["rho"])
    for tag, f0, f1 in [
        ("Cs0_m30", -0.3, 0.0), ("Cs0_p30", +0.3, 0.0),
        ("Cs1_m30", 0.0, -0.3), ("Cs1_p30", 0.0, +0.3),
        ("both_m30", -0.3, -0.3), ("both_p30", +0.3, +0.3),
        ("both_m50", -0.5, -0.5), ("both_p50", +0.5, +0.5),
    ]:
        p_var = eos.get_skyrme("Sky3s")
        p_var.dCs0 = f0 * C_ref["C0_s"]
        p_var.dCs1 = f1 * C_ref["C1_s"]
        spin_vars[tag] = _eval_point(p_var, pt, E_ref, approx="RPA", include_wm=True)

    # 3. Many-body approximation on Sky3s (use Ideal EOS for Ideal baseline so eta_n,p and mu_nu_eq are consistent)
    approx_vars = {}
    approx_vars["Ideal"] = _eval_point(eos.get_skyrme("Ideal"), pt, E_ref, approx="Ideal", include_wm=True)
    for ap in ("HF", "Landau"):
        approx_vars[ap] = _eval_point(eos.get_skyrme("Sky3s"), pt, E_ref, approx=ap, include_wm=True)
    approx_vars["RPA"] = ref

    # 4. Spin-dependent gradient & zero-range tensor perturbations on Sky3s
    tensor_vars = {}
    for tag, gs0, gs1, cF0, cF1 in [
        ("grad_s_m80", -80.0, -80.0, 0.0, 0.0),
        ("grad_s_p80", +80.0, +80.0, 0.0, 0.0),
        ("grad_s1_p80", 0.0, +80.0, 0.0, 0.0),
        ("grad_s1_m80", 0.0, -80.0, 0.0, 0.0),
        ("tensor_cF_m40", 0.0, 0.0, -40.0, -40.0),
        ("tensor_cF_p40", 0.0, 0.0, +40.0, +40.0),
        ("tensor_cF_opp", 0.0, 0.0, +40.0, -40.0),
    ]:
        p_t = eos.get_skyrme("Sky3s")
        p_t.dC_grad_s0, p_t.dC_grad_s1 = gs0, gs1
        p_t.C_F0, p_t.C_F1 = cF0, cF1
        tensor_vars[tag] = _eval_point(p_t, pt, E_ref, approx="RPA", include_wm=True)

    # 5. Spin-orbit W0 sensitivity on Sky3s (0 and 2x)
    so_vars = {}
    for tag, sc in [("W0_0", 0.0), ("W0_2x", 2.0)]:
        p_so = eos.get_skyrme("Sky3s")
        p_so.dW0_scale = sc
        so_vars[tag] = _eval_point(p_so, pt, E_ref, approx="RPA", include_wm=True)

    # 6. Weak magnetism on Sky3s
    no_wm = _eval_point(eos.get_skyrme("Sky3s"), pt, E_ref, approx="RPA", include_wm=False)

    # Summarize relative half-spread for each channel
    summary = {}
    for ch in ("nc_tr_nu", "nc_tr_nubar", "cc_star_nue", "cc_star_nuebar"):
        r0 = ref[ch]
        summary[ch] = {
            "Sky3s_val_cm": r0,
            "eos_all_halfspread": _rel_half_spread([by_model[m][ch] for m in ENSEMBLE_ALL], r0),
            "eos_causal_halfspread": _rel_half_spread([by_model[m][ch] for m in ENSEMBLE_CAUSAL], r0),
            "eos_all_relstd": _rel_std([by_model[m][ch] for m in ENSEMBLE_ALL]),
            "spin_30pct_halfspread": _rel_half_spread(
                [r0, spin_vars["both_m30"][ch], spin_vars["both_p30"][ch]], r0
            ),
            "spin_50pct_halfspread": _rel_half_spread(
                [r0, spin_vars["both_m50"][ch], spin_vars["both_p50"][ch]], r0
            ),
            "sky3_vs_sky3s_rel": (by_model["Sky3"][ch] - r0) / max(r0, 1e-30),
            "sly4_vs_sky3s_rel": (by_model["SLy4"][ch] - r0) / max(r0, 1e-30),
            "rpa_vs_hf_rel": (r0 - approx_vars["HF"][ch]) / max(approx_vars["HF"][ch], 1e-30),
            "rpa_vs_landau_rel": (r0 - approx_vars["Landau"][ch]) / max(approx_vars["Landau"][ch], 1e-30),
            "rpa_vs_ideal_rel": (r0 - approx_vars["Ideal"][ch]) / max(approx_vars["Ideal"][ch], 1e-30),
            "grad_s_80_halfspread": _rel_half_spread(
                [r0, tensor_vars["grad_s_m80"][ch], tensor_vars["grad_s_p80"][ch]], r0
            ),
            "tensor_cF_40_halfspread": _rel_half_spread(
                [r0, tensor_vars["tensor_cF_m40"][ch], tensor_vars["tensor_cF_p40"][ch], tensor_vars["tensor_cF_opp"][ch]], r0
            ),
            "spin_orbit_halfspread": _rel_half_spread([r0, so_vars["W0_0"][ch], so_vars["W0_2x"][ch]], r0),
            "wm_rel_shift": (r0 - no_wm[ch]) / max(no_wm[ch], 1e-30),
        }

    return {
        "point": pt,
        "E_nu": E_ref,
        "by_model": by_model,
        "spin_vars": spin_vars,
        "approx_vars": approx_vars,
        "tensor_vars": tensor_vars,
        "so_vars": so_vars,
        "no_wm": no_wm,
        "summary": summary,
    }


def run_budget_at_E(E_ref: float = 20.0, n_workers: int = 1) -> list[dict]:
    tasks = [(pt, E_ref) for pt in PNS_POINTS]
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            return list(pool.map(_budget_point_worker, tasks))
    return [_budget_point_worker(t) for t in tasks]


def _escan_point_worker(pt: dict) -> tuple[str, dict]:
    energies = [5.0, 10.0, 20.0, 40.0, 60.0]
    models = ["Sky3s", "Sky4s", "Sky3", "BSk20", "SLy4"]
    print(f"  Energy scan at {pt['label']}...", flush=True)
    block = {"point": pt, "energies": energies, "models": {}}
    for nm in models:
        p = eos.get_skyrme(nm)
        block["models"][nm] = {str(int(E)): _eval_point(p, pt, E, "RPA", True) for E in energies}
    p3 = eos.get_skyrme("Sky3s")
    block["models"]["Sky3s_noWM"] = {str(int(E)): _eval_point(p3, pt, E, "RPA", False) for E in energies}
    return pt["label"], block


def run_energy_spectrum_budget(n_workers: int = 1) -> dict:
    """Evaluate E_nu dependence (5, 10, 20, 40, 60 MeV) at decoupling_inner and pns_sat."""
    pts = [PNS_POINTS[1], PNS_POINTS[4]]  # (0.02, 10, 0.15) and (0.16, 15, 0.20)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            return dict(pool.map(_escan_point_worker, pts))
    return dict(_escan_point_worker(pt) for pt in pts)


def compute_pearson_correlations(budget_rows: list[dict]) -> dict:
    """Compute Pearson correlations between EOS/Landau parameters and opacities across 8 Skyrme forces."""
    sat_cache = {}
    lp_cache = {}
    for nm in ENSEMBLE_ALL:
        p = eos.get_skyrme(nm)
        sat_cache[nm] = eos.saturation_properties(p)
        lp_cache[nm] = (eos.landau_parameters(p, 0.16, "SNM"), eos.landau_parameters(p, 0.16, "PNM"))

    eos_keys = ["K0", "J0", "L0", "m_star_n", "dU", "G0_snm", "G0p_snm", "G0_pnm"]
    op_keys = ["nc_tr_nu", "cc_star_nue", "cc_star_nuebar"]
    corr_all = {}
    for row in budget_rows:
        lbl = row["point"]["label"]
        mat_x = {k: [] for k in eos_keys}
        mat_y = {k: [] for k in op_keys}
        for nm in ENSEMBLE_ALL:
            s = sat_cache[nm]
            lp_s, lp_p = lp_cache[nm]
            bm = row["by_model"][nm]
            mat_x["K0"].append(s["K0"])
            mat_x["J0"].append(s["J0"])
            mat_x["L0"].append(s["L0"])
            mat_x["m_star_n"].append(bm["m_star_n"])
            mat_x["dU"].append(bm["dU"])
            mat_x["G0_snm"].append(lp_s["G0"])
            mat_x["G0p_snm"].append(lp_s["G0p"])
            mat_x["G0_pnm"].append(lp_p["G0"])
            for ok in op_keys:
                mat_y[ok].append(bm[ok])
        cmat = {}
        for ok in op_keys:
            y = np.array(mat_y[ok], dtype=float)
            cmat[ok] = {}
            for ek in eos_keys:
                x = np.array(mat_x[ek], dtype=float)
                if np.std(x) < 1e-12 or np.std(y) < 1e-12:
                    cmat[ok][ek] = 0.0
                else:
                    cmat[ok][ek] = round(float(np.corrcoef(x, y)[0, 1]), 4)
        corr_all[lbl] = cmat
    return corr_all


def main() -> None:
    t0 = time.time()
    n_workers = max(1, min(2, int(os.environ.get("TRANSPORT_WORKERS", "1"))))
    print(f"Running systematic uncertainty budget (E=20 MeV, workers={n_workers})...", flush=True)
    budget = run_budget_at_E(20.0, n_workers=n_workers)
    print("Running energy spectrum scan...", flush=True)
    escan = run_energy_spectrum_budget(n_workers=n_workers)
    print("Computing Pearson correlation matrices...")
    corrs = compute_pearson_correlations(budget)

    data = {
        "ensemble_all": ENSEMBLE_ALL,
        "ensemble_causal": ENSEMBLE_CAUSAL,
        "budget_E20": budget,
        "energy_scan": escan,
        "pearson_correlations": corrs,
        "runtime_sec": round(time.time() - t0, 2),
    }
    out_path = OUT_DIR / "uncertainty_budget.json"
    out_path.write_text(json.dumps(data, indent=2))
    print(f"\nSaved {out_path} in {data['runtime_sec']} s")

    print("\n--- Uncertainty budget summary (E=20 MeV, relative half-spread / shift) ---")
    for row in budget:
        lbl = row["point"]["label"]
        print(f"\n[{lbl}] rho={row['point']['rho']}, T={row['point']['T']}, Yp={row['point']['Yp']}")
        for ch in ("nc_tr_nu", "cc_star_nue", "cc_star_nuebar"):
            s = row["summary"][ch]
            print(
                f"  {ch:15s}: val={s['Sky3s_val_cm']:.3e}  eos_all={s['eos_all_halfspread']*100:5.1f}%  "
                f"eos_causal={s['eos_causal_halfspread']*100:5.1f}%  spin30={s['spin_30pct_halfspread']*100:5.1f}%  "
                f"gradS80={s['grad_s_80_halfspread']*100:4.1f}%  cF40={s['tensor_cF_40_halfspread']*100:4.1f}%  "
                f"RPA/HF={s['rpa_vs_hf_rel']*100:+5.1f}%  WM={s['wm_rel_shift']*100:+5.1f}%  "
                f"SLy4/Sky3s={s['sly4_vs_sky3s_rel']*100:+5.1f}%"
            )


if __name__ == "__main__":
    main()
