#!/usr/bin/env python3
"""Cross-ensemble decomposition of direct TLS density and residual R = n_direct / n_Ji.

Factorizes the observed strict single-barrier bistable TLS density at Lambda = 0.040
and 0.060 in [0.05, 0.70)W into three multiplicative physical factors:
  n_0^direct = rho_1b(dE <= 0.40) * p_asym(dE <= E_hi | dE <= 0.40) / dE_bin
               * p_tunnel(TLS | 1b, dE <= E_hi)
and correlates ensemble-level microscopic properties (barrier, path length, separation,
curvilinearity, participation ratio, chi_MEP/chi_*) with n_0^direct and R.
"""
from __future__ import annotations

import csv
import io
import json
import math
import zipfile
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

BASE = Path(__file__).resolve().parent
ENS_ORDER = [
    "ipl12_Tp0.70", "ipl12_Tp0.35", "ipl12_Tp0.18",
    "ipl6_Tp0.35", "ipl6_Tp0.09",
    "tlj_Tp0.70", "tlj_Tp0.18",
]


def decompose(root: Path = BASE):
    data = root / "data"
    with (data / "scaled_comparison.csv").open(newline="", encoding="utf-8") as f:
        comp = list(csv.DictReader(f))
    with (data / "scaled_empirical_dos.csv").open(newline="", encoding="utf-8") as f:
        emp_rows = list(csv.DictReader(f))
    ens_map = {lbl: json.loads((data / f"scaled_ens_{lbl}.json").read_text()) for lbl in ENS_ORDER}

    # Read all accepted single-barrier paths with dE <= 0.40 (uniformly collected across all 460 cfgs)
    paths_by_lbl = {}
    with zipfile.ZipFile(data / "scaled_raw.zip") as z:
        for lbl in ENS_ORDER:
            rows = []
            for r in csv.DictReader(io.StringIO(z.read(f"{lbl}/double_wells.csv").decode("ascii"))):
                if int(r["ok"]) == 1 and float(r["fperp_max"]) < 0.05 and float(r["Vb"]) < 50.0:
                    if int(r["n_min"]) == 0 and float(r["dE"]) <= 0.40:
                        rows.append({k: float(v) for k, v in r.items() if k in ("dE", "Vb", "s_max", "delta", "pr_hop", "is_rev")})
            paths_by_lbl[lbl] = rows

    out = {}
    for lam in (0.040, 0.060):
        table = []
        for lbl in ENS_ORDER:
            e = ens_map[lbl]
            cr = [x for x in comp if x["label"] == lbl and abs(float(x["Lambda"]) - lam) < 1e-6
                  and x["bin"] == "W_0.05_0.70" and x["dmin_frac"] == "1e-04"][0]
            er = [x for x in emp_rows if x["label"] == lbl and abs(float(x["Lambda"]) - lam) < 1e-6
                  and x["bin"] == "W_0.05_0.70"][0]
            W = float(cr["W"])
            E_lo, E_hi = float(cr["E_lo"]), float(cr["E_hi"])
            dE_bin = E_hi - E_lo
            V_tot = e["n_cfg"] * (e["N"] / e["rho"])
            ps = paths_by_lbl[lbl]
            n_1b_040 = len(ps)
            low_asym = [p for p in ps if p["dE"] <= E_hi]
            n_asym = len(low_asym)
            K = int(cr["K_1b"])

            rho_1b = n_1b_040 / V_tot
            asym_density_per_dw = (n_asym / n_1b_040) / dE_bin if n_1b_040 else 0.0
            p_tunnel_given_asym = K / n_asym if n_asym else None
            # Verify exact identity: rho_1b * asym_density_per_dw * p_tunnel_given_asym == n0_direct_1b
            rebuilt = (rho_1b * asym_density_per_dw * p_tunnel_given_asym) if p_tunnel_given_asym is not None else 0.0
            assert math.isclose(rebuilt, float(cr["n0_direct_1b"]), rel_tol=1e-9, abs_tol=1e-12)

            # Ensemble microscopic medians over 1b paths with dE <= 0.40
            med_Vb = float(np.median([p["Vb"] for p in ps])) if ps else None
            med_smax = float(np.median([p["s_max"] for p in ps])) if ps else None
            med_delta = float(np.median([p["delta"] for p in ps])) if ps else None
            med_curv = float(np.median([p["s_max"] / max(p["delta"], 1e-12) for p in ps])) if ps else None
            med_pr = float(np.median([p["pr_hop"] for p in ps])) if ps else None
            med_chi_mep = float(np.median([384.0 * p["Vb"] / max(p["s_max"] ** 4, 1e-12) for p in ps])) if ps else None

            table.append(dict(
                label=lbl, Lambda=lam, W=W, E_hi=E_hi,
                n_1b_dE040=n_1b_040, n_asym_le_Ehi=n_asym, K_1b=K,
                rho_1b=rho_1b, asym_density_per_dw=asym_density_per_dw,
                p_tunnel_given_asym=p_tunnel_given_asym,
                n0_direct_1b=float(cr["n0_direct_1b"]),
                n0_Ji_A4=float(cr["n0_band"]),
                n0_Ji_emp=float(er["n0_Ji_emp"]),
                ratio_A4=float(cr["ratio_1b"]),
                ratio_emp=float(er["ratio_emp"]),
                med_Vb=med_Vb, med_Vb_over_W=(med_Vb / W if med_Vb else None),
                med_smax=med_smax, med_delta=med_delta, med_curv=med_curv,
                med_pr=med_pr, med_chi_mep_over_chi=(med_chi_mep / e["chi_c_med"] if med_chi_mep else None),
            ))

        # Spearman correlations across the 7 ensembles
        corrs = {}
        for target in ("n0_direct_1b", "ratio_A4", "ratio_emp"):
            y = np.array([r[target] for r in table], dtype=float)
            corrs[target] = {}
            for feat in ("rho_1b", "asym_density_per_dw", "p_tunnel_given_asym",
                         "med_Vb", "med_Vb_over_W", "med_smax", "med_delta",
                         "med_curv", "med_pr", "med_chi_mep_over_chi"):
                xs = np.array([np.nan if r[feat] is None else float(r[feat]) for r in table])
                mask = np.isfinite(xs) & np.isfinite(y)
                if mask.sum() >= 4:
                    rho_s, pval = spearmanr(xs[mask], y[mask])
                    corrs[target][feat] = dict(rho=float(rho_s), p=float(pval), n=int(mask.sum()))
        out[f"{lam:.4f}"] = dict(table=table, spearman=corrs)

    (data / "scaled_decomposition.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    for lam_s, obj in out.items():
        print(f"\n=== FACTOR DECOMPOSITION AT Lambda={lam_s} ===")
        for r in obj["table"]:
            pt = f"{r['p_tunnel_given_asym']:.3f}" if r["p_tunnel_given_asym"] is not None else "  —  "
            print(f"  {r['label']:13s} 1b={r['n_1b_dE040']:3d} asym={r['n_asym_le_Ehi']:2d} K={r['K_1b']:2d} | "
                  f"rho_1b={r['rho_1b']:.5f} asym/dw/dE={r['asym_density_per_dw']:5.2f} P(tun|asym)={pt} | "
                  f"medVb={r['med_Vb']:.3f} medVb/W={r['med_Vb_over_W']:5.1f} medSmax={r['med_smax']:.2f} "
                  f"nDir={r['n0_direct_1b']:.5f} R_A4={r['ratio_A4']:.3f} R_emp={r['ratio_emp']:.3f}")
        print("  Spearman with n0_direct_1b:", {k: round(v["rho"], 2) for k, v in obj["spearman"]["n0_direct_1b"].items()})
        print("  Spearman with ratio_A4    :", {k: round(v["rho"], 2) for k, v in obj["spearman"]["ratio_A4"].items()})
        print("  Spearman with ratio_emp   :", {k: round(v["rho"], 2) for k, v in obj["spearman"]["ratio_emp"].items()})


if __name__ == "__main__":
    decompose()
