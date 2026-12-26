"""Aggregates PC-003797 (and PC-013790 canonical 9-param) results and computes summary stats."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.interpolate import PchipInterpolator


def load_jsonl(path: Path) -> Dict[str, Dict[str, Any]]:
    out = {}
    if not path.exists():
        return out
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s:
                r = json.loads(s)
                out[r["job_id"]] = r
    return out


def tension_sigma(val: float, mu: float, sig_hi: float, sig_lo: float | None = None) -> float:
    if sig_lo is None:
        sig_lo = sig_hi
    sig = sig_hi if val >= mu else sig_lo
    return (val - mu) / sig


def profile_intervals(fs: np.ndarray, dchi2: np.ndarray) -> Dict[str, Any]:
    """Compute naive Wilks 68% (dchi2<=1) and 95% (dchi2<=3.84) + one-sided 95% (2.71) bounds."""
    order = np.argsort(fs)
    fs, dchi2 = fs[order], dchi2[order]
    f_dense = np.linspace(fs[0], fs[-1], 2000)
    sp = PchipInterpolator(fs, dchi2)
    y = sp(f_dense)
    y = y - y.min()
    f_min = float(f_dense[int(np.argmin(y))])

    def span(thr: float):
        ok = f_dense[y <= thr]
        if len(ok) == 0:
            return [None, None]
        return [float(ok[0]), float(ok[-1])]

    return {
        "f_best": f_min,
        "chi2_at_0_minus_min": float(sp(0.0) - y.min()),
        "wilks_68": span(1.0),
        "wilks_95": span(3.8415),
        "onesided_95_upper": float(f_dense[y <= 2.7055][-1]) if np.any(y <= 2.7055) else None,
        "note": "Wilks thresholds ignore f_EDE>=0 boundary and Davies look-elsewhere effect for (z_c, theta_i).",
    }


def main() -> None:
    data_dir = Path(__file__).resolve().parent / "data"
    plans = data_dir if (data_dir / "res_stage1_lcdm.jsonl").exists() else Path(".tmp/pc003797_plans")
    s1 = load_jsonl(plans / "res_stage1_lcdm.jsonl")
    s2 = load_jsonl(plans / "res_stage2_ede_free.jsonl")
    s3c = load_jsonl(plans / "res_stage3_c3.jsonl")
    s3w = load_jsonl(plans / "res_stage3_2w.jsonl")
    s3 = {**s3c, **s3w}

    summary: Dict[str, Any] = {"datasets": {}, "profile_CMB_SPA_DESI_PP": {}, "ablation": None, "pheno_fld": None, "s8_minimax": {}}

    # Pairwise LCDM vs EDE datasets
    pairs = [
        ("CMB_SPA_DESI", "lcdm_CMB_SPA_DESI", "ede_free_CMB_SPA_DESI"),
        ("P_ACT_L_DESI_PP", "lcdm_P_ACT_L_DESI_PP", "ede_free_P_ACT_L_DESI_PP"),
        ("CMB_SPA_DESI_PP", "lcdm_CMB_SPA_DESI_PP", "ede_free_CMB_SPA_DESI_PP"),
        ("CMB_SPA", "lcdm_CMB_SPA", "ede_free_CMB_SPA"),
    ]
    for label, kl, ke in pairs:
        if kl in s1 and ke in s2 | s3:
            rl = s1[kl]
            re = (s2 | s3)[ke]
            bl, be = rl["best"], re["best"]
            dchi2 = be["chi2"] - bl["chi2"]
            daic = dchi2 + 6.0
            part_diff = {k: round(be["parts"][k] - bl["parts"][k], 3) for k in bl["parts"] if k in be["parts"] and not k.startswith(("A_", "P_", "Tcal", "Ecal"))}
            summary["datasets"][label] = {
                "lcdm_chi2": bl["chi2"], "ede_chi2": be["chi2"],
                "delta_chi2": dchi2, "delta_AIC": daic,
                "Z0_local_upper_bound": float(np.sqrt(max(0.0, -dchi2))),
                "lcdm": bl, "ede": be,
                "delta_chi2_by_probe": part_diff,
                "lcdm_evals": rl["n_eval"], "ede_evals": re["n_eval"],
                "lcdm_flag": rl["bobyqa_flag"], "ede_flag": re["bobyqa_flag"],
                "tensions_ede_sigma": {
                    "SH0ES_73.04": tension_sigma(be["H0"], 73.04, 1.04),
                    "SH0ES_73.17": tension_sigma(be["H0"], 73.17, 0.86),
                    "DES_Y6": tension_sigma(be["S8"], 0.789, 0.012),
                    "KiDS_Legacy": tension_sigma(be["S8"], 0.815, 0.016, 0.021),
                    "eRASS1": tension_sigma(be["S8"], 0.85, 0.01),
                },
            }

    # 1D f_EDE profile on CMB_SPA_DESI_PP
    prof_pts = []
    if "lcdm_CMB_SPA_DESI_PP" in s1:
        b = s1["lcdm_CMB_SPA_DESI_PP"]["best"]
        prof_pts.append({"f_ede": 0.0, "chi2": b["chi2"], "H0": b["H0"], "S8": b["S8"], "Omega_m": b["Omega_m"], "rs_drag": b["rs_drag"], "source": "stage1_lcdm"})
    for jid in ("prof_f03_fixzt", "prof_f06_fixzt", "prof_f12_fixzt", "prof_f15_fixzt"):
        if jid in s3 and s3[jid]["best"] is not None:
            b = s3[jid]["best"]
            prof_pts.append({"f_ede": b["f_ede"], "chi2": b["chi2"], "H0": b["H0"], "S8": b["S8"], "Omega_m": b["Omega_m"], "rs_drag": b["rs_drag"], "evals": s3[jid]["n_eval"], "flag": s3[jid]["bobyqa_flag"], "source": jid})
    if "ede_free_CMB_SPA_DESI_PP" in s2:
        b = s2["ede_free_CMB_SPA_DESI_PP"]["best"]
        prof_pts.append({"f_ede": b["f_ede"], "chi2": b["chi2"], "H0": b["H0"], "S8": b["S8"], "Omega_m": b["Omega_m"], "rs_drag": b["rs_drag"], "source": "stage2_global"})
    prof_pts.sort(key=lambda d: d["f_ede"])
    if len(prof_pts) >= 4:
        cmin = min(p["chi2"] for p in prof_pts)
        for p in prof_pts:
            p["delta_chi2"] = p["chi2"] - cmin
            p["T_SH0ES_73.04"] = tension_sigma(p["H0"], 73.04, 1.04)
            p["T_DES_Y6"] = tension_sigma(p["S8"], 0.789, 0.012)
            p["T_KiDS"] = tension_sigma(p["S8"], 0.815, 0.016, 0.021)
            p["T_eRASS1"] = tension_sigma(p["S8"], 0.85, 0.01)
        fs = np.array([p["f_ede"] for p in prof_pts])
        dc = np.array([p["delta_chi2"] for p in prof_pts])
        summary["profile_CMB_SPA_DESI_PP"] = {"points": prof_pts, "intervals": profile_intervals(fs, dc)}

    # S8-prior refits (DES_Y6, eRASS1)
    summary["s8_refits"] = {}
    for jid in ("ede_free_DES_Y6", "ede_free_eRASS1", "lcdm_DES_Y6", "lcdm_eRASS1"):
        if jid in s3 and s3[jid]["best"] is not None:
            summary["s8_refits"][jid] = {"best": s3[jid]["best"], "n_eval": s3[jid]["n_eval"], "flag": s3[jid]["bobyqa_flag"]}

    # Exact scalar-S8 minimax bound between eRASS1 (0.85 +/- 0.01) and DES Y6 (0.789 +/- 0.012)
    summary["s8_minimax"] = {
        "eRASS1_vs_DESY6_split_sigma": (0.85 - 0.789) / np.hypot(0.01, 0.012),
        "minimax_S8": (0.85 * 0.012 + 0.789 * 0.01) / (0.01 + 0.012),
        "minimax_max_tension_sigma": (0.85 - 0.789) / (0.01 + 0.012),
        "note": "Exact lower bound for ANY cosmology predicting a single scale-independent S_8, ignoring DES Y3 WL mass-calibration covariance inside eRASS1.",
    }

    ab_path = plans / "res_ablation.json"
    if ab_path.exists():
        summary["ablation"] = json.loads(ab_path.read_text())
    ph_path = plans / "res_pheno_fld.json"
    if ph_path.exists():
        summary["pheno_fld"] = json.loads(ph_path.read_text())

    out_dir = Path("submission/PC-003797")
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary_results.json").write_text(json.dumps(summary, indent=2))
    print("Wrote submission/PC-003797/summary_results.json")


if __name__ == "__main__":
    main()
