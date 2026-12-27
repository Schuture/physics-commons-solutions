"""
Prepare self-contained cleaned observational datasets for PC-008073:
  1. data/atnf_clean.json — Official ATNF Pulsar Catalogue v2.9.0 cleaned sample
     of ordinary isolated radio pulsars (N=2,219), including Shklovskii-corrected
     Pdot_int, DM, distance, S1400 flux, and empirical L1400(P, Pdot) regression.
  2. data/kinematic_sample.json — All 39 isolated radio pulsars with independent
     kinematic ages and magnetic obliquities from Table 1 of Tokareva & Biryukov
     (Nov 2026, arXiv:2611.38210), cross-checked against ATNF v2.9.0.
"""

import json
import os
import re
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

RAW_ATNF = os.path.abspath(os.path.join(BASE_DIR, "..", "..", ".tmp", "PC-008073", "data", "psrcat_tar", "psrcat.db"))
RAW_TOK = os.path.abspath(os.path.join(BASE_DIR, "..", "..", ".tmp", "PC-008073", "tokareva26_table1.txt"))

YR_S = 3.15576e7
# Canonical dipole field B_eff = 3.2e19 * sqrt(P * Pdot) [G] (equatorial, R=10 km, I=1e45 g cm^2)
B_PREF = 3.2e19


def parse_atnf():
    records = []
    cur = {}
    with open(RAW_ATNF, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("@---"):
                if cur:
                    records.append(cur)
                    cur = {}
                continue
            parts = s.split()
            if len(parts) >= 2:
                k, v = parts[0], parts[1]
                if k not in cur:
                    cur[k] = v
    if cur:
        records.append(cur)

    def gf(r, k):
        try:
            return float(r[k])
        except Exception:
            return np.nan

    all_by_name = {}
    clean = []
    counts = {
        "total_catalog": len(records),
        "has_P_Pdot_pos": 0,
        "excluded_binary": 0,
        "excluded_gc_exgal": 0,
        "excluded_magnetar_nrad": 0,
        "excluded_msp_or_B_cut": 0,
        "clean_isolated_normal": 0,
        "with_S1400": 0,
        "with_PM_dist_shklovskii": 0,
    }

    for r in records:
        name = r.get("PSRJ", r.get("PSRB", ""))
        p0 = gf(r, "P0")
        p1 = gf(r, "P1")
        f0 = gf(r, "F0")
        f1 = gf(r, "F1")
        if np.isnan(p0) and not np.isnan(f0) and f0 > 0:
            p0 = 1.0 / f0
        if np.isnan(p1) and not np.isnan(f0) and not np.isnan(f1) and f0 > 0:
            p1 = -f1 / (f0 * f0)

        if name and not np.isnan(p0) and not np.isnan(p1):
            all_by_name[name] = (p0, p1)

        if np.isnan(p0) or np.isnan(p1) or p0 <= 0 or p1 <= 0:
            continue
        counts["has_P_Pdot_pos"] += 1

        if "BINARY" in r:
            counts["excluded_binary"] += 1
            continue
        assoc = r.get("ASSOC", "")
        ptype = r.get("TYPE", "")
        if any(tag in assoc for tag in ("GC:", "LMC", "SMC", "EXGAL")):
            counts["excluded_gc_exgal"] += 1
            continue
        if any(tag in ptype for tag in ("AXP", "NRAD", "XINS")):
            counts["excluded_magnetar_nrad"] += 1
            continue
        if "HE" in ptype and all(k not in r for k in ("S1400", "S400", "S350", "S150", "S700", "S600", "S2000")):
            counts["excluded_magnetar_nrad"] += 1
            continue

        B_eff = B_PREF * np.sqrt(p0 * p1)
        if p0 < 0.03 or B_eff < 1.0e10 or B_eff > 1.0e14:
            counts["excluded_msp_or_B_cut"] += 1
            continue

        dm = gf(r, "DM")
        s1400 = gf(r, "S1400")
        dist = gf(r, "DIST_DM")
        if np.isnan(dist):
            dist = gf(r, "DIST_DM1")
        px = gf(r, "PX")
        if not np.isnan(px) and px > 0:
            dist = 1.0 / px  # kpc

        pmra = gf(r, "PMRA")
        pmdec = gf(r, "PMDEC")
        p1_int = p1
        shkl_applied = False
        if (not np.isnan(pmra)) and (not np.isnan(pmdec)) and (not np.isnan(dist)) and dist > 0:
            mu2 = pmra**2 + pmdec**2  # (mas/yr)^2
            p1_shk = 2.4292e-21 * mu2 * dist * p0
            if p1 - p1_shk > 0:
                p1_int = p1 - p1_shk
                shkl_applied = True
                counts["with_PM_dist_shklovskii"] += 1

        if not np.isnan(s1400) and s1400 > 0:
            counts["with_S1400"] += 1

        counts["clean_isolated_normal"] += 1
        tau_ch_yr = p0 / (2.0 * p1 * YR_S)
        clean.append({
            "name": name,
            "P": round(float(p0), 8),
            "Pdot": float(f"{p1:.6e}"),
            "Pdot_int": float(f"{p1_int:.6e}"),
            "shklovskii": shkl_applied,
            "DM": None if np.isnan(dm) else round(float(dm), 3),
            "dist_kpc": None if np.isnan(dist) else round(float(dist), 4),
            "S1400_mJy": None if (np.isnan(s1400) or s1400 <= 0) else float(f"{s1400:.4g}"),
            "logB_eff": round(float(np.log10(B_eff)), 5),
            "logTau_yr": round(float(np.log10(tau_ch_yr)), 5),
        })

    # Compute empirical L1400 = S1400 * d^2 vs (log P, log Pdot) regression on ATNF sample
    l_rows = [(np.log10(x["P"]), np.log10(x["Pdot"]), np.log10(x["S1400_mJy"] * x["dist_kpc"] ** 2))
              for x in clean if x["S1400_mJy"] is not None and x["dist_kpc"] is not None and x["dist_kpc"] > 0]
    la = np.array(l_rows)
    X = np.column_stack([np.ones(len(la)), la[:, 0], la[:, 1]])
    beta, _, _, _ = np.linalg.lstsq(X, la[:, 2], rcond=None)
    resid = la[:, 2] - X @ beta
    cov = np.linalg.inv(X.T @ X) * np.var(resid, ddof=3)
    se = np.sqrt(np.diag(cov))

    # Also compute logB_eff vs logTau_ch slope on full, Shklovskii, flux-limited, and low-DM subsamples
    def sample_stats(sub):
        lp = np.log10([x["P"] for x in sub])
        lpd = np.log10([x["Pdot_int"] for x in sub])
        lb = np.log10(B_PREF * np.sqrt((10.0**lp) * (10.0**lpd)))
        lt = np.log10((10.0**lp) / (2.0 * (10.0**lpd) * YR_S))
        sl_bt = float(np.polyfit(lt, lb, 1)[0])
        sl_pdp = float(np.polyfit(lp, lpd, 1)[0])
        return {
            "N": len(sub),
            "med_logP": round(float(np.median(lp)), 4),
            "med_logPdot": round(float(np.median(lpd)), 4),
            "med_logB": round(float(np.median(lb)), 4),
            "med_logTau_yr": round(float(np.median(lt)), 4),
            "std_logP": round(float(np.std(lp)), 4),
            "std_logPdot": round(float(np.std(lpd)), 4),
            "slope_dlogB_dlogTau": round(sl_bt, 4),
            "slope_dlogPdot_dlogP": round(sl_pdp, 4),
        }

    sub_s05 = [x for x in clean if x["S1400_mJy"] is not None and x["S1400_mJy"] >= 0.5]
    sub_dm150 = [x for x in clean if x["DM"] is not None and x["DM"] <= 150.0]
    sub_shk = [x for x in clean if x["shklovskii"]]

    out = {
        "metadata": {
            "source": "Official ATNF Pulsar Catalogue v2.9.0 (psrcat_pkg.tar.gz, downloaded 2026-12-26)",
            "cleaning_cuts": "Isolated (no BINARY), Galactic field (no GC:/LMC/SMC/EXGAL), radio-loud non-magnetar (no AXP/NRAD/XINS), P >= 0.03 s, 1e10 <= B_eff <= 1e14 G",
            "counts": counts,
        },
        "empirical_L1400_regression": {
            "N_pulsars": len(la),
            "intercept": round(float(beta[0]), 4),
            "eps_P": round(float(beta[1]), 4),
            "eps_P_se": round(float(se[1]), 4),
            "eps_Pdot": round(float(beta[2]), 4),
            "eps_Pdot_se": round(float(se[2]), 4),
            "sigma_logL": round(float(np.std(resid, ddof=3)), 4),
        },
        "subsample_stats": {
            "S0_full_clean": sample_stats(clean),
            "S2_S1400_ge_0p5mJy": sample_stats(sub_s05),
            "S3_DM_le_150": sample_stats(sub_dm150),
            "S4_PM_Shklovskii_subset": sample_stats(sub_shk),
        },
        "pulsars": clean,
    }
    with open(os.path.join(DATA_DIR, "atnf_clean.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved atnf_clean.json:", json.dumps(out["subsample_stats"], indent=2))
    print("Empirical L1400 ~ P^eps_P * Pdot^eps_Pdot:", out["empirical_L1400_regression"])
    return all_by_name


def parse_tokareva_table1(all_by_name):
    pulsars = []
    with open(RAW_TOK) as f:
        for line in f:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) < 8 or not parts[0].isdigit():
                continue
            idx = int(parts[0])
            raw_name = parts[1]
            flagged = ("†" in raw_name)
            name = raw_name.replace("†", "").strip()
            alpha_deg = float(parts[2])
            P_s = float(parts[3])
            Pdot_15 = float(parts[4])
            Pdot = Pdot_15 * 1.0e-15
            B_12 = float(parts[5])
            log_tau_ch = float(parts[6])
            # Parse LaTeX log t_kin like "5.48^{+0.12}_{-0.18}"
            m = re.search(r"([0-9]+\.[0-9]+)\^\{\+([0-9]+\.[0-9]+)\}_\{-([0-9]+\.[0-9]+)\}", parts[7])
            if not m:
                raise ValueError(f"Cannot parse log t_kin: {parts[7]}")
            log_tkin = float(m.group(1))
            err_hi = float(m.group(2))
            err_lo = float(m.group(3))

            # Cross-check P and Pdot against ATNF v2.9.0
            atnf_match = all_by_name.get(name, None)
            p_rel = abs(atnf_match[0] - P_s) / P_s if atnf_match else np.nan
            pd_rel = abs(atnf_match[1] - Pdot) / Pdot if atnf_match else np.nan

            pulsars.append({
                "index": idx,
                "name": name,
                "flagged_dagger": flagged,
                "alpha_deg": alpha_deg,
                "P": P_s,
                "Pdot": float(f"{Pdot:.6e}"),
                "B_12_table": B_12,
                "log_tau_ch_table": log_tau_ch,
                "log_tau_ch_exact": round(float(np.log10(P_s / (2.0 * Pdot * YR_S))), 5),
                "log_tkin": log_tkin,
                "log_tkin_err_hi": err_hi,
                "log_tkin_err_lo": err_lo,
                "atnf_P_rel_diff": None if np.isnan(p_rel) else float(f"{p_rel:.3e}"),
                "atnf_Pdot_rel_diff": None if np.isnan(pd_rel) else float(f"{pd_rel:.3e}"),
            })

    out = {
        "metadata": {
            "source": "Tokareva & Biryukov (Nov 2026, arXiv:2611.38210), Table 1 (directly extracted from arXiv HTML)",
            "total_rows": len(pulsars),
            "core_unflagged": sum(1 for p in pulsars if not p["flagged_dagger"]),
            "flagged_dagger": sum(1 for p in pulsars if p["flagged_dagger"]),
        },
        "pulsars": pulsars,
    }
    with open(os.path.join(DATA_DIR, "kinematic_sample.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved kinematic_sample.json: {out['metadata']['total_rows']} total ({out['metadata']['core_unflagged']} core, {out['metadata']['flagged_dagger']} flagged).")
    max_pdiff = max(p["atnf_P_rel_diff"] for p in pulsars if p["atnf_P_rel_diff"] is not None)
    max_pddiff = max(p["atnf_Pdot_rel_diff"] for p in pulsars if p["atnf_Pdot_rel_diff"] is not None)
    print(f"ATNF v2.9.0 cross-check: max rel diff P={max_pdiff:.3e}, Pdot={max_pddiff:.3e}")


if __name__ == "__main__":
    all_by_name = parse_atnf()
    parse_tokareva_table1(all_by_name)
