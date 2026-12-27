"""Self-contained canonical 9-parameter axion EDE tension & Q_DMAP analysis for PC-013790.

Reads `axiclass_inputs.json` in the same directory (exact AxiCLASS v3.3 n=3,
sum m_nu=0.06 eV fits, local Gauss-Newton/Fisher covariances, and direct
Py-BOBYQA Q_DMAP minimizations on CMB-SPA + ACT/Planck PR4 lensing + DESI DR2 +
uncalibrated Pantheon+) and writes `summary_results.json` plus a diagnostic
figure `tension_and_minimax.png`.

Reproduces every number reported in `solution.md`, `result.json`, `ISSUE.md`,
and `RESPONSE.md`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import chi2 as chi2_dist
from scipy.stats import norm

HERE = Path(__file__).resolve().parent

# Published external constraints (Gaussian / split-normal compressions)
EXTERNAL_PROBES = {
    "SH0ES_73.04": {"obs": "H0", "mu": 73.04, "sig_hi": 1.04, "sig_lo": 1.04, "ref": "Riess et al. 2022"},
    "SH0ES_73.17": {"obs": "H0", "mu": 73.17, "sig_hi": 0.86, "sig_lo": 0.86, "ref": "Breuval et al. 2024 (used in arXiv:2507.23355)"},
    "DES_Y6":      {"obs": "S8", "mu": 0.789, "sig_hi": 0.012, "sig_lo": 0.012, "ref": "DES Y6 3x2pt (cited in arXiv:2607.13283 Sec. V.6)"},
    "KiDS_Legacy": {"obs": "S8", "mu": 0.815, "sig_hi": 0.016, "sig_lo": 0.021, "ref": "Wright et al. 2025 (cited in arXiv:2607.13283 fn. 11)"},
    "eRASS1":      {"obs": "S8", "mu": 0.850, "sig_hi": 0.010, "sig_lo": 0.010, "ref": "arXiv:2609.07834 Table 2"},
}


def quad_tension(
    val: float,
    sig_model: float,
    mu: float,
    sig_ext_hi: float,
    sig_ext_lo: Optional[float] = None,
) -> float:
    """Signed Gaussian-quadrature tension (val - mu) / sqrt(sig_model^2 + sig_ext^2).

    Uses sig_ext_hi when val >= mu and sig_ext_lo when val < mu.
    """
    if sig_ext_lo is None:
        sig_ext_lo = sig_ext_hi
    sig_ext = sig_ext_hi if val >= mu else sig_ext_lo
    return float((val - mu) / np.hypot(sig_model, sig_ext))


def scalar_s8_minimax(mu_a: float, sig_a: float, mu_b: float, sig_b: float, sig_model: float) -> Dict[str, float]:
    """Exact minimax max(|T_a|, |T_b|) over S_8 in R for a model with uncertainty sig_model."""
    sa_eff = float(np.hypot(sig_a, sig_model))
    sb_eff = float(np.hypot(sig_b, sig_model))
    t_min = abs(mu_a - mu_b) / (sa_eff + sb_eff)
    s8_star = (mu_a * sb_eff + mu_b * sa_eff) / (sa_eff + sb_eff)
    return {
        "sigma_model_S8": float(sig_model),
        "minimax_sigma": float(t_min),
        "minimax_S8": float(s8_star),
        "passes_lt2sig": bool(t_min < 2.0),
    }


def exact_minimax_threshold(mu_a: float, sig_a: float, mu_b: float, sig_b: float, target_sigma: float = 2.0) -> Dict[str, float]:
    """Closed-form sigma_model(S_8) where minimax tension equals target_sigma."""
    delta = abs(mu_a - mu_b)
    S = delta / target_sigma
    var_crit = 0.25 * S * S - 0.5 * (sig_a * sig_a + sig_b * sig_b) + ((sig_b * sig_b - sig_a * sig_a) ** 2) / (4.0 * S * S)
    sig_crit = float(np.sqrt(max(0.0, var_crit)))
    res = scalar_s8_minimax(mu_a, sig_a, mu_b, sig_b, sig_crit)
    res["target_sigma"] = float(target_sigma)
    return res


def eval_point_tensions(
    h0: float,
    s8: float,
    sig_h0: float,
    sig_s8: float,
) -> Dict[str, Any]:
    t_h0 = quad_tension(h0, sig_h0, 73.04, 1.04)
    t_h0_86 = quad_tension(h0, sig_h0, 73.17, 0.86)
    t_des = quad_tension(s8, sig_s8, 0.789, 0.012)
    t_kids = quad_tension(s8, sig_s8, 0.815, 0.016, 0.021)
    t_er = quad_tension(s8, sig_s8, 0.850, 0.010)
    m_sh_des = max(abs(t_h0), abs(t_des))
    m_no_er = max(abs(t_h0), abs(t_des), abs(t_kids))
    m_no_des = max(abs(t_h0), abs(t_kids), abs(t_er))
    m_all4 = max(abs(t_h0), abs(t_des), abs(t_kids), abs(t_er))
    return {
        "sigma_model_H0": float(sig_h0),
        "sigma_model_S8": float(sig_s8),
        "T_SH0ES_73.04": t_h0,
        "T_SH0ES_73.17": t_h0_86,
        "T_DES_Y6": t_des,
        "T_KiDS_Legacy": t_kids,
        "T_eRASS1": t_er,
        "max_abs_T_SH0ES_DES": m_sh_des,
        "max_abs_T_SH0ES_DES_KiDS": m_no_er,
        "max_abs_T_SH0ES_KiDS_eRASS1": m_no_des,
        "max_abs_T_all4": m_all4,
        "passes_lt2sig_SH0ES_DES": bool(m_sh_des < 2.0),
        "passes_lt2sig_SH0ES_KiDS_eRASS1": bool(m_no_des < 2.0),
        "passes_lt2sig_all4": bool(m_all4 < 2.0),
    }


def two_dof_gaussian_equiv(dchi2: float) -> Tuple[float, float]:
    """Return (p-value, two-sided Gaussian equivalent sigma) for chi^2 with 2 dof."""
    p = float(chi2_dist.sf(max(dchi2, 0.0), df=2))
    nsig = float(norm.isf(p / 2.0)) if p > 0.0 else float("inf")
    return p, nsig


def main() -> None:
    inp = json.loads((HERE / "axiclass_inputs.json").read_text())

    # Extract direct AxiCLASS Fisher uncertainties on CMB_SPA_DESI_PP
    f_lcdm = inp["fisher"]["LCDM_CMB_SPA_DESI_PP"]
    f_ede = inp["fisher"]["EDE_CMB_SPA_DESI_PP"]
    sig_h0_lcdm_fish = float(f_lcdm["derived_stats"]["sigma_H0"])
    sig_s8_lcdm_fish = float(f_lcdm["derived_stats"]["sigma_S8"])
    sig_h0_ede_fish = float(f_ede["derived_stats"]["sigma_H0"])
    sig_s8_ede_fish = float(f_ede["derived_stats"]["sigma_S8"])
    sig_h0_fixf_fish = float(f_ede["conditional_stats"]["fixed_all3_EDE_params"]["sigma_H0"])
    sig_s8_fixf_fish = float(f_ede["conditional_stats"]["fixed_all3_EDE_params"]["sigma_S8"])

    # Literature benchmark uncertainty prescriptions
    # EDE: sigma(H0)=1.1 (arXiv:2505.08051), sigma(S8)=0.008..0.010 (arXiv:2609.07834 Table 2, arXiv:2607.13283 Table 12)
    # LCDM: sigma(H0)=0.30 (arXiv:2607.13283 Table 12 gives 0.28 w/ free m_nu), sigma(S8)=0.007 (range 0.006..0.008)
    EDE_PRESCRIPTIONS = {
        "fisher_direct": (sig_h0_ede_fish, sig_s8_ede_fish),
        "lit_sS8_0.008": (1.10, 0.008),
        "lit_sS8_0.009": (1.10, 0.009),
        "lit_sS8_0.010": (1.10, 0.010),
        "zero_model_err_orig": (0.0, 0.0),
    }
    LCDM_PRESCRIPTIONS = {
        "fisher_direct": (sig_h0_lcdm_fish, sig_s8_lcdm_fish),
        "lit_sS8_0.006": (0.30, 0.006),
        "lit_sS8_0.007": (0.30, 0.007),
        "lit_sS8_0.008": (0.30, 0.008),
        "zero_model_err_orig": (0.0, 0.0),
    }

    # 1. Revised scalar-S8 minimax analysis (Request 2)
    mu_e, sig_e = 0.85, 0.01
    mu_d, sig_d = 0.789, 0.012
    mu_k, sig_k_hi = 0.815, 0.016
    split_ed = float((mu_e - mu_d) / np.hypot(sig_e, sig_d))
    split_ek = float((mu_e - mu_k) / np.hypot(sig_e, sig_k_hi))
    thresh_ed_2sig = exact_minimax_threshold(mu_e, sig_e, mu_d, sig_d, target_sigma=2.0)

    sig_grid_mm = [0.0, 0.005, sig_s8_lcdm_fish, 0.008, sig_s8_ede_fish, 0.009, 0.010, thresh_ed_2sig["sigma_model_S8"], 0.011, 0.012, 0.015]
    mm_curve_ed = [scalar_s8_minimax(mu_e, sig_e, mu_d, sig_d, s) for s in sig_grid_mm]
    mm_curve_ek = [scalar_s8_minimax(mu_e, sig_e, mu_k, sig_k_hi, s) for s in [0.0, sig_s8_lcdm_fish, 0.008, sig_s8_ede_fish, 0.009, 0.010, 0.012]]

    scalar_s8_analysis = {
        "eRASS1_vs_DES_Y6_direct_split_sigma": split_ed,
        "eRASS1_vs_KiDS_direct_split_sigma": split_ek,
        "eRASS1_DES_Y6_2sigma_threshold": thresh_ed_2sig,
        "eRASS1_DES_Y6_minimax_vs_sigma_model": mm_curve_ed,
        "eRASS1_KiDS_minimax_vs_sigma_model": mm_curve_ek,
        "note": (
            "The 2.773 sigma minimax floor holds ONLY for sigma_model(S8)=0. Including model uncertainty "
            "reduces it to 2.240..2.050 sigma for sigma_model(S8)=0.008..0.010 (2.154 sigma at our direct "
            "EDE Fisher sigma_S8=0.00889) and below 2 sigma whenever sigma_model(S8) > 0.01054. "
            "Assumes independent Gaussian S_8 compressions and ignores DES Y3 weak-lensing mass-calibration overlap inside eRASS1."
        ),
    }

    # 2. Global converged dataset fits with quadrature tensions under all prescriptions (Request 1)
    datasets_out: List[Dict[str, Any]] = []
    for ds_name in ("CMB_SPA_DESI_PP", "P_ACT_L_DESI_PP", "CMB_SPA_DESI"):
        d = inp["datasets"][ds_name]
        c_lcdm = float(d["lcdm_chi2"])
        for kind, k_extra, presc in (("lcdm", 0, LCDM_PRESCRIPTIONS), ("ede", 3, EDE_PRESCRIPTIONS)):
            rec = d[kind]
            dchi2 = float(rec["chi2"] - c_lcdm)
            daic = float(dchi2 + 2 * k_extra)
            entry: Dict[str, Any] = {
                "label": f"{kind.upper()}_{ds_name}",
                "dataset": ds_name,
                "model": kind.upper(),
                "flag": int(d[f"{kind}_flag"]),
                "evals": int(d[f"{kind}_evals"]),
                "f_ede": float(rec.get("f_ede", 0.0)),
                "log10_ac": rec.get("log10_ac"),
                "z_c": float(10.0 ** (-rec["log10_ac"]) - 1.0) if rec.get("log10_ac") is not None else None,
                "theta_i": rec.get("theta_i"),
                "H0": float(rec["H0"]),
                "Omega_m": float(rec["Omega_m"]),
                "sigma8": float(rec["sigma8"]),
                "S8": float(rec["S8"]),
                "rs_drag": float(rec["rs_drag"]),
                "chi2": float(rec["chi2"]),
                "delta_chi2": dchi2,
                "delta_AIC": daic,
                "tensions": {
                    pname: eval_point_tensions(rec["H0"], rec["S8"], sh, ss)
                    for pname, (sh, ss) in presc.items()
                },
            }
            datasets_out.append(entry)

    # 3. Exact sigma_model(S8) threshold for DES Y6 < 2 sigma at the EDE global best fit
    ede_pp = inp["datasets"]["CMB_SPA_DESI_PP"]["ede"]
    s8_bf = float(ede_pp["S8"])
    des_2sig_needed = float(np.sqrt(max(0.0, ((s8_bf - 0.789) / 2.0) ** 2 - 0.012 ** 2)))

    # 4. 1D f_EDE profile on CMB_SPA_DESI_PP (intervals, 1D-profile Q_DMAP upper bounds, quadrature tensions)
    prof_pts = inp["profile_CMB_SPA_DESI_PP"]["points"]
    c0_prof = float(next(p["chi2"] for p in prof_pts if p["f_ede"] == 0.0))
    cmin_prof = float(min(p["chi2"] for p in prof_pts))

    fs = np.array([p["f_ede"] for p in prof_pts], dtype=float)
    chi2s = np.array([p["chi2"] for p in prof_pts], dtype=float)
    h0s = np.array([p["H0"] for p in prof_pts], dtype=float)
    s8s = np.array([p["S8"] for p in prof_pts], dtype=float)
    dchi2s = chi2s - cmin_prof

    f_grid = np.linspace(fs[0], fs[-1], 5000)
    sp_dc = PchipInterpolator(fs, dchi2s)
    sp_h0 = PchipInterpolator(fs, h0s)
    sp_s8 = PchipInterpolator(fs, s8s)
    dc_g = sp_dc(f_grid)
    dc_g -= dc_g.min()
    h0_g = sp_h0(f_grid)
    s8_g = sp_s8(f_grid)
    imin = int(np.argmin(dc_g))
    ok68 = f_grid[dc_g <= 1.0]
    ok95 = f_grid[dc_g <= 3.8415]

    profile_1d_intervals = {
        "f_best": float(f_grid[imin]),
        "wilks_68_f_EDE": [float(ok68[0]), float(ok68[-1])],
        "wilks_95_f_EDE": [float(ok95[0]), float(ok95[-1])],
        "wilks_68_H0": [float(sp_h0(ok68[0])), float(sp_h0(ok68[-1]))],
        "wilks_68_H0_halfwidth": float(0.5 * (sp_h0(ok68[-1]) - sp_h0(ok68[0]))),
        "wilks_68_S8": [float(sp_s8(ok68[0])), float(sp_s8(ok68[-1]))],
        "wilks_68_S8_halfwidth": float(0.5 * (sp_s8(ok68[-1]) - sp_s8(ok68[0]))),
    }

    profile_1d_qdmap_upper: Dict[str, Any] = {}
    for pname, meta in EXTERNAL_PROBES.items():
        obs_g = h0_g if meta["obs"] == "H0" else s8_g
        sigs = np.where(obs_g >= meta["mu"], meta["sig_hi"], meta["sig_lo"])
        tot = dc_g + ((obs_g - meta["mu"]) / sigs) ** 2
        j = int(np.argmin(tot))
        profile_1d_qdmap_upper[pname] = {
            "Q_DMAP_1d_profile_upper": float(np.sqrt(tot[j])),
            "f_ede_at_min": float(f_grid[j]),
            "obs_at_min": float(obs_g[j]),
            "base_dchi2": float(dc_g[j]),
            "prior_chi2": float(tot[j] - dc_g[j]),
        }

    profile_table: List[Dict[str, Any]] = []
    for p in prof_pts:
        fval = float(p["f_ede"])
        is_lcdm = fval == 0.0
        is_global = abs(fval - float(ede_pp["f_ede"])) < 1e-4
        dchi2_lcdm = float(p["chi2"] - c0_prof)
        daic_lcdm = float(dchi2_lcdm + (0.0 if is_lcdm else 6.0))
        # Appropriate uncertainty for each row:
        # - LCDM: LCDM Fisher (0.244, 0.00672) and lit (0.30, 0.007)
        # - Global best fit (9-param free): EDE Fisher (0.956, 0.00889) and lit (1.10, 0.008..0.010)
        # - Fixed-f profile slices: conditional Fisher (0.251, 0.00676), plus conservative free-EDE lit check (1.10, 0.009 / 0.010)
        t_dict: Dict[str, Any] = {}
        if is_lcdm:
            t_dict["fisher_appropriate"] = eval_point_tensions(p["H0"], p["S8"], sig_h0_lcdm_fish, sig_s8_lcdm_fish)
            t_dict["lit_benchmark"] = eval_point_tensions(p["H0"], p["S8"], 0.30, 0.007)
            t_dict["lit_generous"] = eval_point_tensions(p["H0"], p["S8"], 0.30, 0.008)
        elif is_global:
            t_dict["fisher_appropriate"] = eval_point_tensions(p["H0"], p["S8"], sig_h0_ede_fish, sig_s8_ede_fish)
            t_dict["lit_benchmark"] = eval_point_tensions(p["H0"], p["S8"], 1.10, 0.009)
            t_dict["lit_sS8_0.008"] = eval_point_tensions(p["H0"], p["S8"], 1.10, 0.008)
            t_dict["lit_generous"] = eval_point_tensions(p["H0"], p["S8"], 1.10, 0.010)
        else:
            t_dict["fisher_appropriate"] = eval_point_tensions(p["H0"], p["S8"], sig_h0_fixf_fish, sig_s8_fixf_fish)
            t_dict["lit_benchmark"] = eval_point_tensions(p["H0"], p["S8"], 1.10, 0.009)
            t_dict["lit_generous"] = eval_point_tensions(p["H0"], p["S8"], 1.10, 0.010)
        t_dict["zero_model_err_orig"] = eval_point_tensions(p["H0"], p["S8"], 0.0, 0.0)

        profile_table.append({
            "label": f"prof_f{fval:.4f}",
            "source": p.get("source"),
            "flag": int(p.get("flag", 0)),
            "evals": p.get("evals"),
            "f_ede": fval,
            "H0": float(p["H0"]),
            "Omega_m": float(p["Omega_m"]),
            "S8": float(p["S8"]),
            "rs_drag": float(p["rs_drag"]),
            "chi2": float(p["chi2"]),
            "delta_chi2_vs_lcdm": dchi2_lcdm,
            "delta_AIC_vs_lcdm": daic_lcdm,
            "delta_chi2_vs_best": float(p["chi2"] - cmin_prof),
            "tensions": t_dict,
        })

    # Profile minimax summaries across f_EDE > 0 points
    ede_prof_rows = [r for r in profile_table if r["f_ede"] > 0.0]
    profile_minimax = {}
    for key in ("fisher_appropriate", "lit_benchmark", "lit_generous", "zero_model_err_orig"):
        best_sh_des = min(ede_prof_rows, key=lambda r: r["tensions"][key]["max_abs_T_SH0ES_DES"])
        best_all4 = min(ede_prof_rows, key=lambda r: r["tensions"][key]["max_abs_T_all4"])
        min_des_only = min(ede_prof_rows, key=lambda r: abs(r["tensions"][key]["T_DES_Y6"]))
        profile_minimax[key] = {
            "best_SH0ES_DES": {
                "label": best_sh_des["label"],
                "f_ede": best_sh_des["f_ede"],
                "max_abs_T": best_sh_des["tensions"][key]["max_abs_T_SH0ES_DES"],
                "T_SH0ES_73.04": best_sh_des["tensions"][key]["T_SH0ES_73.04"],
                "T_DES_Y6": best_sh_des["tensions"][key]["T_DES_Y6"],
            },
            "best_all4": {
                "label": best_all4["label"],
                "f_ede": best_all4["f_ede"],
                "max_abs_T": best_all4["tensions"][key]["max_abs_T_all4"],
            },
            "smallest_abs_T_DES_Y6_for_f_gt_0": {
                "label": min_des_only["label"],
                "f_ede": min_des_only["f_ede"],
                "T_DES_Y6": min_des_only["tensions"][key]["T_DES_Y6"],
            },
            "any_f_gt_0_passes_SH0ES_and_DES": any(r["tensions"][key]["passes_lt2sig_SH0ES_DES"] for r in ede_prof_rows),
        }

    # 5. Direct AxiCLASS v3.3 Q_DMAP results (new converged/refined + SM evaluations + matched LCDM/EDE S8 comparisons)
    qdmap_raw = inp.get("qdmap_runs", {})
    qdmap_sm = inp.get("qdmap_sm_seeds", {})
    # Track lowest uncalibrated chi2_base observed across all evaluations on each (model, dataset)
    # so Q_DMAP is never artificially lowered by optimizer tolerance on flat valley directions.
    lowest_base: Dict[Tuple[str, str], float] = {
        ("ede_free", "CMB_SPA_DESI_PP"): float(inp["datasets"]["CMB_SPA_DESI_PP"]["ede"]["chi2"]),
        ("lcdm", "CMB_SPA_DESI_PP"): float(inp["datasets"]["CMB_SPA_DESI_PP"]["lcdm"]["chi2"]),
        ("ede_free", "CMB_SPA_DESI"): float(inp["datasets"]["CMB_SPA_DESI"]["ede"]["chi2"]),
    }
    for jid, rec_sm in qdmap_sm.items():
        info = rec_sm.get("info") or {}
        if "chi2_base" in info:
            kind = "lcdm" if "_lcdm_" in jid else "ede_free"
            ds = "CMB_SPA_DESI" if "_DESI_" in jid else "CMB_SPA_DESI_PP"
            lowest_base[(kind, ds)] = min(lowest_base[(kind, ds)], float(info["chi2_base"]))
    for jid, rec_opt in qdmap_raw.items():
        info = rec_opt.get("best") or {}
        if "chi2_base" in info:
            kind = rec_opt.get("kind", "lcdm" if "_lcdm_" in jid else "ede_free")
            ds = rec_opt.get("dataset", "CMB_SPA_DESI" if "_DESI_" in jid else "CMB_SPA_DESI_PP")
            lowest_base[(kind, ds)] = min(lowest_base[(kind, ds)], float(info["chi2_base"]))
    for k, rec in inp.get("polished_baselines", {}).items():
        if k == "EDE_CMB_SPA_DESI_PP":
            lowest_base[("ede_free", "CMB_SPA_DESI_PP")] = min(lowest_base[("ede_free", "CMB_SPA_DESI_PP")], float(rec["chi2"]))
        elif k == "LCDM_CMB_SPA_DESI_PP":
            lowest_base[("lcdm", "CMB_SPA_DESI_PP")] = min(lowest_base[("lcdm", "CMB_SPA_DESI_PP")], float(rec["chi2"]))

    qdmap_summary: Dict[str, Any] = {}
    all_jids = sorted(set(list(qdmap_raw.keys()) + list(qdmap_sm.keys())))
    for jid in all_jids:
        rec_opt = qdmap_raw.get(jid)
        rec_sm = qdmap_sm.get(jid)
        # Pick the lowest chi2 achieved between SM direct evaluation and Py-BOBYQA refinement
        best_chi2 = float("inf")
        best_info = None
        best_src = None
        base_ref = None
        flag = None
        evals = None
        kind = "lcdm" if "_lcdm_" in jid else "ede_free"
        ds = "CMB_SPA_DESI" if "_DESI_" in jid else "CMB_SPA_DESI_PP"
        if rec_sm is not None and rec_sm["chi2"] < best_chi2:
            best_chi2 = float(rec_sm["chi2"])
            best_info = rec_sm["info"]
            best_src = "sherman_morrison_direct_eval"
            base_ref = float(rec_sm["base_chi2_ref"])
        if rec_opt is not None and rec_opt.get("best") is not None:
            flag = int(rec_opt["bobyqa_flag"])
            evals = int(rec_opt["n_eval"])
            base_ref = float(rec_opt["base_chi2_ref"])
            kind = rec_opt.get("kind", kind)
            ds = rec_opt.get("dataset", ds)
            if rec_opt["best"]["chi2"] <= best_chi2:
                best_chi2 = float(rec_opt["best"]["chi2"])
                best_info = rec_opt["best"]
                best_src = "pybobyqa_refined"
        if best_info is None or base_ref is None:
            continue
        base_lo = lowest_base[(kind, ds)]
        dchi2_orig = float(best_chi2 - base_ref)
        dchi2_lo = float(best_chi2 - base_lo)
        q_orig = float(np.sqrt(max(0.0, dchi2_orig)))
        q_lo = float(np.sqrt(max(0.0, dchi2_lo)))
        entry_q: Dict[str, Any] = {
            "job_id": jid,
            "dataset": ds,
            "kind": kind,
            "source": best_src,
            "bobyqa_flag": flag,
            "n_eval": evals,
            "base_chi2_orig": base_ref,
            "base_chi2_lowest": base_lo,
            "chi2_total": best_chi2,
            "chi2_base_at_opt": float(best_info["chi2_base"]),
            "delta_chi2_vs_orig_base": dchi2_orig,
            "delta_chi2_vs_lowest_base": dchi2_lo,
            "Q_DMAP_vs_orig_base": q_orig,
            "Q_DMAP_sigma": q_lo,
            "f_ede": float(best_info.get("f_ede", 0.0)),
            "H0": float(best_info["H0"]),
            "Omega_m": float(best_info["Omega_m"]),
            "sigma8": float(best_info["sigma8"]),
            "S8": float(best_info["S8"]),
            "rs_drag": float(best_info["rs_drag"]),
            "parts": best_info.get("parts", {}),
        }
        if jid == "qdmap_ede_PP_SH0ES_73.04_DES_Y6":
            p2, sig2 = two_dof_gaussian_equiv(dchi2_lo)
            entry_q["two_dof_p_value"] = p2
            entry_q["two_dof_gaussian_equiv_sigma"] = sig2
        qdmap_summary[jid] = entry_q

    # Matched EDE vs LCDM S8-prior comparisons (fixes the original un-refitted LCDM bug!)
    s8_matched_comparisons: Dict[str, Any] = {}
    for probe, je, jl in (
        ("DES_Y6", "qdmap_ede_PP_DES_Y6", "qdmap_lcdm_PP_DES_Y6"),
        ("eRASS1", "qdmap_ede_PP_eRASS1", "qdmap_lcdm_PP_eRASS1"),
    ):
        if je in qdmap_summary and jl in qdmap_summary:
            ce = qdmap_summary[je]["chi2_total"]
            cl = qdmap_summary[jl]["chi2_total"]
            dc = float(ce - cl)
            s8_matched_comparisons[probe] = {
                "ede_chi2": ce,
                "lcdm_chi2": cl,
                "delta_chi2_ede_minus_lcdm": dc,
                "delta_AIC_ede_minus_lcdm": float(dc + 6.0),
                "ede_Q_DMAP": qdmap_summary[je]["Q_DMAP_sigma"],
                "lcdm_Q_DMAP": qdmap_summary[jl]["Q_DMAP_sigma"],
                "ede_f_ede": qdmap_summary[je]["f_ede"],
                "ede_H0": qdmap_summary[je]["H0"],
                "ede_S8": qdmap_summary[je]["S8"],
                "lcdm_H0": qdmap_summary[jl]["H0"],
                "lcdm_S8": qdmap_summary[jl]["S8"],
            }

    # 6. Full 2D sensitivity grid for EDE_CMB_SPA_DESI_PP global best fit
    sens_h0 = {}
    for sh in (0.87, sig_h0_ede_fish, 1.00, 1.10, 1.20, 1.40):
        sens_h0[f"{sh:.3f}"] = {
            "T_SH0ES_73.04": quad_tension(ede_pp["H0"], sh, 73.04, 1.04),
            "T_SH0ES_73.17": quad_tension(ede_pp["H0"], sh, 73.17, 0.86),
        }
    sens_s8 = {}
    for ss in (0.007, 0.008, sig_s8_ede_fish, 0.009, 0.010, 0.011, 0.012, 0.015):
        sens_s8[f"{ss:.5f}"] = {
            "T_DES_Y6": quad_tension(ede_pp["S8"], ss, 0.789, 0.012),
            "T_KiDS_Legacy": quad_tension(ede_pp["S8"], ss, 0.815, 0.016, 0.021),
            "T_eRASS1": quad_tension(ede_pp["S8"], ss, 0.850, 0.010),
        }

    # Joint 2D Fisher test for EDE_CMB_SPA_DESI_PP against SH0ES 73.04 + DES Y6
    sm_joint = f_ede["sherman_morrison"]["SH0ES_73.04_plus_DES_Y6"]
    p_2f, sig_2f = two_dof_gaussian_equiv(sm_joint["delta_chi2_joint_fisher"])

    out = {
        "external_probes": EXTERNAL_PROBES,
        "fisher_model_uncertainties": {
            "LCDM_CMB_SPA_DESI_PP": {
                "derived_stats": f_lcdm["derived_stats"],
                "param_sigmas": f_lcdm["param_sigmas"],
                "fd_validation_ratio_range": [
                    float(min(v["ratio_F_over_FD"] for v in f_lcdm["fd_validation"].values())),
                    float(max(v["ratio_F_over_FD"] for v in f_lcdm["fd_validation"].values())),
                ],
                "sherman_morrison_Q_DMAP": {
                    k: v.get("Q_DMAP_fisher", v.get("Q_DMAP_2dof_sqrt_dchi2"))
                    for k, v in f_lcdm["sherman_morrison"].items()
                },
            },
            "EDE_CMB_SPA_DESI_PP": {
                "derived_stats": f_ede["derived_stats"],
                "conditional_stats": f_ede["conditional_stats"],
                "param_sigmas": f_ede["param_sigmas"],
                "fd_validation_ratio_range": [
                    float(min(v["ratio_F_over_FD"] for v in f_ede["fd_validation"].values())),
                    float(max(v["ratio_F_over_FD"] for v in f_ede["fd_validation"].values())),
                ],
                "sherman_morrison_Q_DMAP": {
                    k: v.get("Q_DMAP_fisher", v.get("Q_DMAP_2dof_sqrt_dchi2"))
                    for k, v in f_ede["sherman_morrison"].items()
                },
                "joint_2probe_SH0ES_DES_Y6_fisher": {
                    "delta_chi2": float(sm_joint["delta_chi2_joint_fisher"]),
                    "sqrt_dchi2": float(sm_joint["Q_DMAP_2dof_sqrt_dchi2"]),
                    "two_dof_p_value": p_2f,
                    "two_dof_gaussian_equiv_sigma": sig_2f,
                    "pred_H0": float(sm_joint["pred_H0"]),
                    "pred_S8": float(sm_joint["pred_S8"]),
                },
            },
        },
        "scalar_s8_minimax_analysis": scalar_s8_analysis,
        "datasets": datasets_out,
        "ede_bestfit_des_y6_2sigma_required_sigma_S8": des_2sig_needed,
        "ede_bestfit_sensitivity": {"H0_sigma_sweep": sens_h0, "S8_sigma_sweep": sens_s8},
        "profile_CMB_SPA_DESI_PP": {
            "points": profile_table,
            "intervals_1d": profile_1d_intervals,
            "qdmap_1d_profile_upper_bounds": profile_1d_qdmap_upper,
            "minimax_summaries": profile_minimax,
        },
        "direct_qdmap_results": qdmap_summary,
        "matched_s8_prior_model_comparisons": s8_matched_comparisons,
        "omitted_requirements": [
            "Log Bayesian evidence (ln BF) for the uncalibrated growth-inclusive canonical 9-parameter EDE fit",
            "Galaxy full-shape EFTofLSS likelihood (BOSS/eBOSS/DESI FS)",
            "Full eRASS1 cluster forward-model likelihood properly accounting for DES Y3/Y6 weak-lensing mass-calibration covariance",
            "Full tomographic cosmic-shear likelihoods (DES Y6 and KiDS-Legacy xi_pm; cf. arXiv:2611.11835 for 1-parameter EDE)",
            "Global converged scan over (f_EDE, z_c, theta_i) across 10^3 <= z_c <= 10^4",
        ],
    }

    (HERE / "summary_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print("Wrote", HERE / "summary_results.json")

    # Generate diagnostic figure
    try:
        make_figure(out, HERE / "tension_and_minimax.png")
        print("Wrote", HERE / "tension_and_minimax.png")
    except Exception as e:
        print(f"Warning: could not generate figure: {e}")


def make_figure(out: Dict[str, Any], path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), dpi=160)

    # Panel A: Residual tensions vs f_EDE
    # Use consistent conditional fixed-f Fisher uncertainties along the 1D profile curve,
    # and highlight the free 9-parameter global best fit (Fisher, lit range, and direct Q_DMAP).
    pts = out["profile_CMB_SPA_DESI_PP"]["points"]
    fs = [p["f_ede"] for p in pts]
    sh_c = out["fisher_model_uncertainties"]["EDE_CMB_SPA_DESI_PP"]["conditional_stats"]["fixed_all3_EDE_params"]["sigma_H0"]
    ss_c = out["fisher_model_uncertainties"]["EDE_CMB_SPA_DESI_PP"]["conditional_stats"]["fixed_all3_EDE_params"]["sigma_S8"]
    sh_0 = out["fisher_model_uncertainties"]["LCDM_CMB_SPA_DESI_PP"]["derived_stats"]["sigma_H0"]
    ss_0 = out["fisher_model_uncertainties"]["LCDM_CMB_SPA_DESI_PP"]["derived_stats"]["sigma_S8"]

    t_sh, t_des, t_er, t_kd = [], [], [], []
    for p in pts:
        sh = sh_0 if p["f_ede"] == 0.0 else sh_c
        ss = ss_0 if p["f_ede"] == 0.0 else ss_c
        t_sh.append(abs(quad_tension(p["H0"], sh, 73.04, 1.04)))
        t_des.append(abs(quad_tension(p["S8"], ss, 0.789, 0.012)))
        t_er.append(abs(quad_tension(p["S8"], ss, 0.850, 0.010)))
        t_kd.append(abs(quad_tension(p["S8"], ss, 0.815, 0.016, 0.021)))

    ax1.plot(fs, t_sh, "o-", color="#1f77b4", lw=1.8, alpha=0.85, label=r"$|T_{\rm SH0ES}|$ (fixed-$f$ cond.)")
    ax1.plot(fs, t_des, "s-", color="#d62728", lw=1.8, alpha=0.85, label=r"$|T_{\rm DES\,Y6}|$ (fixed-$f$ cond.)")
    ax1.plot(fs, t_er, "^-", color="#2ca02c", lw=1.8, alpha=0.85, label=r"$|T_{\rm eRASS1}|$ (fixed-$f$ cond.)")
    ax1.plot(fs, t_kd, "d--", color="#9467bd", lw=1.4, alpha=0.85, label=r"$|T_{\rm KiDS}|$ (fixed-$f$ cond.)")

    # Highlight free 9-parameter global best fit (f=0.0915): literature quadrature + direct Q_DMAP
    bf = next(r for r in out["datasets"] if r["label"] == "EDE_CMB_SPA_DESI_PP")
    f_bf = bf["f_ede"]
    t_lit_sh = abs(bf["tensions"]["lit_sS8_0.009"]["T_SH0ES_73.04"])
    t_lit_des_lo = abs(bf["tensions"]["lit_sS8_0.010"]["T_DES_Y6"])
    t_lit_des_hi = abs(bf["tensions"]["lit_sS8_0.008"]["T_DES_Y6"])
    t_lit_er_lo = abs(bf["tensions"]["lit_sS8_0.010"]["T_eRASS1"])
    t_lit_er_hi = abs(bf["tensions"]["lit_sS8_0.008"]["T_eRASS1"])

    ax1.scatter([f_bf - 0.002], [t_lit_sh], marker="o", s=65, facecolor="white", edgecolor="#1f77b4", lw=2, zorder=6, label=r"Free-EDE quad ($\sigma_{H_0}=1.1$, $\sigma_{S_8}\in[0.008,0.010]$)")
    ax1.plot([f_bf - 0.002, f_bf - 0.002], [t_lit_des_lo, t_lit_des_hi], color="#d62728", lw=4.5, alpha=0.65, zorder=5)
    ax1.scatter([f_bf - 0.002], [0.5 * (t_lit_des_lo + t_lit_des_hi)], marker="s", s=55, facecolor="white", edgecolor="#d62728", lw=2, zorder=6)
    ax1.plot([f_bf - 0.002, f_bf - 0.002], [t_lit_er_lo, t_lit_er_hi], color="#2ca02c", lw=4.5, alpha=0.65, zorder=5)
    ax1.scatter([f_bf - 0.002], [0.5 * (t_lit_er_lo + t_lit_er_hi)], marker="^", s=60, facecolor="white", edgecolor="#2ca02c", lw=2, zorder=6)

    q = out["direct_qdmap_results"]
    plotted_star = False
    for jid, col in (
        ("qdmap_ede_PP_SH0ES_73.04", "#1f77b4"),
        ("qdmap_ede_PP_DES_Y6", "#d62728"),
        ("qdmap_ede_PP_eRASS1", "#2ca02c"),
    ):
        if jid in q:
            lbl = r"Direct AxiCLASS $Q_{\rm DMAP}$ (9-param)" if not plotted_star else None
            ax1.scatter([f_bf + 0.0025], [q[jid]["Q_DMAP_sigma"]], marker="*", s=155, color=col, edgecolor="k", lw=0.7, zorder=7, label=lbl)
            plotted_star = True

    ax1.axhline(2.0, color="k", ls=":", lw=1.4, label=r"$2\sigma$ threshold")
    ax1.axvline(f_bf, color="gray", ls="-.", lw=1.0, alpha=0.6)
    ax1.set_xlabel(r"$f_{\rm EDE}(z_c)$ on CMB-SPA + lensing + DESI DR2 + Pantheon+")
    ax1.set_ylabel(r"Residual tension $|T|$ or $Q_{\rm DMAP}$ [$\sigma$]")
    ax1.set_title("A. Tension trajectory with model uncertainty")
    ax1.set_ylim(0, 5.25)
    ax1.legend(fontsize=7.3, loc="upper right", frameon=True)
    ax1.grid(alpha=0.25)

    # Panel B: Scalar-S8 minimax floor vs sigma_model(S8)
    s_grid = np.linspace(0.0, 0.015, 300)
    t_ed = (0.85 - 0.789) / (np.hypot(0.01, s_grid) + np.hypot(0.012, s_grid))
    t_ek = (0.85 - 0.815) / (np.hypot(0.01, s_grid) + np.hypot(0.016, s_grid))
    s_crit = out["scalar_s8_minimax_analysis"]["eRASS1_DES_Y6_2sigma_threshold"]["sigma_model_S8"]
    s_ede_f = out["fisher_model_uncertainties"]["EDE_CMB_SPA_DESI_PP"]["derived_stats"]["sigma_S8"]
    s_lcdm_f = out["fisher_model_uncertainties"]["LCDM_CMB_SPA_DESI_PP"]["derived_stats"]["sigma_S8"]

    ax2.plot(s_grid, t_ed, color="#d62728", lw=2.2, label="eRASS1 vs DES Y6 minimax")
    ax2.plot(s_grid, t_ek, color="#9467bd", lw=1.8, ls="--", label="eRASS1 vs KiDS-Legacy minimax")
    ax2.axvspan(0.008, 0.010, color="#ff7f0e", alpha=0.18, label=r"Published EDE $\sigma(S_8)\in[0.008,0.010]$")
    ax2.axvline(s_ede_f, color="#ff7f0e", lw=1.5, ls="-.", label=rf"EDE Fisher $\sigma(S_8)={s_ede_f:.4f}$")
    ax2.axvline(s_lcdm_f, color="#1f77b4", lw=1.2, ls=":", label=rf"$\Lambda$CDM Fisher $\sigma(S_8)={s_lcdm_f:.4f}$")
    ax2.axhline(2.0, color="k", ls=":", lw=1.4)
    ax2.scatter([0.0], [2.7727], color="gray", s=50, zorder=5)
    ax2.annotate(r"$2.77\sigma\ (\sigma_{\rm mod}=0)$", xy=(0.0, 2.7727), xytext=(0.0007, 2.86), fontsize=8.2, color="#444444")
    ax2.scatter([s_crit], [2.0], color="k", s=55, zorder=6)
    ax2.annotate(
        rf"$2\sigma$ crossing" + "\n" + rf"$\sigma_{{\rm crit}}={s_crit:.4f}$",
        xy=(s_crit, 2.0), xytext=(s_crit + 0.0006, 2.26),
        arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=8.2,
    )
    ax2.set_xlabel(r"Fitted model uncertainty $\sigma_{\rm model}(S_8)$")
    ax2.set_ylabel(r"Minimax $\max(|T_{\rm eRASS1}|, |T_{\rm shear}|)$ [$\sigma$]")
    ax2.set_title(r"B. Scalar-$S_8$ minimax vs model uncertainty")
    ax2.set_xlim(-0.0004, 0.0153)
    ax2.set_ylim(0.50, 3.08)
    ax2.legend(fontsize=7.6, loc="lower left", frameon=True)
    ax2.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    main()
