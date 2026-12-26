"""Self-contained canonical 9-parameter axion EDE joint tension analysis for PC-013790.

Consumes the converged AxiCLASS profile/optimization summary produced in
submission/PC-003797/summary_results.json (read-only) and tests condition (i)
and the frequentist part (Delta AIC) of condition (ii) in PC-013790.

Honest scope (verdict='partial'):
  - Uses exact AxiCLASS (n=3, sum m_nu=0.06 eV, unmodified power-law P_R,
    no non-gravitational couplings, 10^3 <= z_c <= 10^4) on Planck cut +
    SRoll2 + Commander + ACT DR6 lite + SPT-3G D1 lite + ACT+Planck lensing +
    DESI DR2 BAO + uncalibrated Pantheon+.
  - External LSS and local-H0 checks use published Gaussian/split-normal
    compressions (DES Y6 S_8=0.789+/-0.012, KiDS-Legacy S_8=0.815+0.016/-0.021,
    eRASS1 S_8=0.85+/-0.01, SH0ES H_0=73.04+/-1.04 and 73.17+/-0.86).
  - Does NOT compute log Bayesian evidence (ln BF), EFTofLSS full-shape
    likelihood, eRASS1 forward-model cluster likelihood, or full tomographic
    cosmic-shear likelihood.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import numpy as np


def _sig(val: float, mu: float, s_hi: float, s_lo: float | None = None) -> float:
    if s_lo is None:
        s_lo = s_hi
    return (val - mu) / (s_hi if val >= mu else s_lo)


def main() -> None:
    src = Path("submission/PC-003797/summary_results.json")
    s = json.loads(src.read_text())

    # 1. Exact model-independent scalar-S8 minimax lower bound (eRASS1 vs DES Y6)
    mu_e, sig_e = 0.85, 0.01
    mu_d, sig_d = 0.789, 0.012
    split_sig = (mu_e - mu_d) / np.hypot(sig_e, sig_d)
    minimax_s8 = (mu_e * sig_d + mu_d * sig_e) / (sig_e + sig_d)
    minimax_t = (mu_e - mu_d) / (sig_e + sig_d)

    # Also check eRASS1 vs KiDS-Legacy (asymmetric split-normal: KiDS hi=0.016)
    mu_k, sig_k_hi, sig_k_lo = 0.815, 0.016, 0.021
    ek_split = (mu_e - mu_k) / np.hypot(sig_e, sig_k_hi)
    ek_minimax = (mu_e - mu_k) / (sig_e + sig_k_hi)

    # 2. Evaluate all converged canonical 9-param points (plus LCDM baselines)
    def pack_point(label: str, rec: Dict[str, Any], chi2_lcdm: float | None = None, k_extra: int = 3) -> Dict[str, Any]:
        h0, s8 = rec["H0"], rec["S8"]
        t_h0 = _sig(h0, 73.04, 1.04)
        t_h0_86 = _sig(h0, 73.17, 0.86)
        t_des = _sig(s8, 0.789, 0.012)
        t_kids = _sig(s8, 0.815, 0.016, 0.021)
        t_er = _sig(s8, 0.85, 0.01)
        out = {
            "label": label,
            "f_ede": rec.get("f_ede", 0.0),
            "log10_ac": rec.get("log10_ac", None),
            "z_c": float(10.0 ** (-rec["log10_ac"]) - 1.0) if rec.get("log10_ac") is not None else None,
            "theta_i": rec.get("theta_i", None),
            "H0": h0, "Omega_m": rec["Omega_m"], "sigma8": rec.get("sigma8"), "S8": s8,
            "rs_drag": rec["rs_drag"], "chi2": rec["chi2"],
            "T_SH0ES_73.04": t_h0, "T_SH0ES_73.17": t_h0_86,
            "T_DES_Y6": t_des, "T_KiDS_Legacy": t_kids, "T_eRASS1": t_er,
            "max_abs_T_with_DES_KiDS": max(abs(t_h0), abs(t_des), abs(t_kids)),
            "max_abs_T_all4": max(abs(t_h0), abs(t_des), abs(t_kids), abs(t_er)),
            "max_abs_T_with_eRASS1": max(abs(t_h0), abs(t_er)),
            "passes_lt2sig_SH0ES_DES_KiDS": max(abs(t_h0), abs(t_des), abs(t_kids)) < 2.0,
            "passes_lt2sig_all4": max(abs(t_h0), abs(t_des), abs(t_kids), abs(t_er)) < 2.0,
        }
        if chi2_lcdm is not None:
            dchi2 = rec["chi2"] - chi2_lcdm
            out["delta_chi2"] = dchi2
            out["delta_AIC"] = dchi2 + 2 * k_extra
        return out

    table = []
    for ds_name, d in s["datasets"].items():
        table.append(pack_point(f"LCDM_{ds_name}", d["lcdm"], d["lcdm_chi2"], 0))
        table.append(pack_point(f"EDE_{ds_name}", d["ede"], d["lcdm_chi2"], 3))

    profile_table = []
    if s.get("profile_CMB_SPA_DESI_PP", {}).get("points"):
        c0 = next(p["chi2"] for p in s["profile_CMB_SPA_DESI_PP"]["points"] if p["f_ede"] == 0.0)
        for p in s["profile_CMB_SPA_DESI_PP"]["points"]:
            profile_table.append(pack_point(f"prof_f{p['f_ede']:.4f}", p, c0, 3 if p["f_ede"] > 0 else 0))

    s8_refit_table = []
    for k, v in s.get("s8_refits", {}).items():
        # Compare chi2 against matched LCDM+same S8 prior if available
        ref = None
        if k == "ede_free_DES_Y6" and "lcdm_DES_Y6" in s["s8_refits"]:
            ref = s["s8_refits"]["lcdm_DES_Y6"]["best"]["chi2"]
        elif k == "ede_free_eRASS1" and "lcdm_eRASS1" in s["s8_refits"]:
            ref = s["s8_refits"]["lcdm_eRASS1"]["best"]["chi2"]
        s8_refit_table.append(pack_point(k, v["best"], ref, 0 if k.startswith("lcdm_") else 3))

    # Best-case minimax along canonical profile
    best_all4 = min(profile_table, key=lambda r: r["max_abs_T_all4"]) if profile_table else None
    best_no_er = min(profile_table, key=lambda r: r["max_abs_T_with_DES_KiDS"]) if profile_table else None
    best_er_only = min(profile_table, key=lambda r: r["max_abs_T_with_eRASS1"]) if profile_table else None

    out = {
        "scalar_s8_obstruction": {
            "eRASS1_vs_DES_Y6_split_sigma": float(split_sig),
            "eRASS1_DES_Y6_minimax_S8": float(minimax_s8),
            "eRASS1_DES_Y6_minimax_sigma": float(minimax_t),
            "eRASS1_vs_KiDS_split_sigma": float(ek_split),
            "eRASS1_KiDS_minimax_sigma": float(ek_minimax),
            "caveat": "Treats eRASS1 and DES Y6 as independent Gaussian S_8 constraints; note eRASS1 uses DES Y3 weak-lensing mass calibration overlap.",
        },
        "datasets": table,
        "profile_CMB_SPA_DESI_PP": profile_table,
        "s8_refits": s8_refit_table,
        "profile_minimax": {
            "best_all4_probes": best_all4,
            "best_SH0ES_DES_KiDS": best_no_er,
            "best_SH0ES_eRASS1": best_er_only,
        },
        "omitted_requirements": [
            "Bayesian evidence (ln BF) not computed directly (see arXiv:2607.13283 Table 6: ln BF = +10.51 +/- 0.07 WITH M_B prior and free sum m_nu)",
            "Galaxy full-shape EFTofLSS likelihood not included",
            "eRASS1 cluster forward-model likelihood replaced by published Gaussian S_8 = 0.85 +/- 0.01",
            "Tomographic cosmic shear likelihoods replaced by DES Y6 S_8 = 0.789 +/- 0.012 and KiDS-Legacy S_8 = 0.815 +0.016/-0.021 (see arXiv:2611.11835 for 1-param EDE KiDS-Legacy xi_pm Delta chi2 = +12.2 CBS, +22.7 CBSH)",
        ],
    }
    out_dir = Path("submission/PC-013790")
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary_results.json").write_text(json.dumps(out, indent=2))
    print(f"Wrote submission/PC-013790/summary_results.json | eRASS1-DESY6 minimax={minimax_t:.3f} sigma")


if __name__ == "__main__":
    main()
