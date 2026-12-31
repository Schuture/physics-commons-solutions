#!/usr/bin/env python3
"""
make_figures.py — Complete statistical analysis (including drift-filtered cage-relative
bounded overlap chi_qCR, independent-seed replicate spread, matched-pressure cross-protocol
comparisons, power-law FSS fits, decompression reversibility, and Wang-Pan-Jin gap scaling)
and publication-quality figures for PC-006002.

Usage:
  python3 make_figures.py [DATA_DIR] [OUT_DIR]
Defaults:
  DATA_DIR = <script_dir>/data
  OUT_DIR  = <script_dir>
"""
import glob
import io
import math
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(SCRIPT_DIR, "data")
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else SCRIPT_DIR
os.makedirs(OUT_DIR, exist_ok=True)


def sigma_bar_over_L(N, phi):
    return ((72.0 * phi) / (13.0 * math.pi * N)) ** (1.0 / 3.0)


def natural_key(path):
    return [int(tok) if tok.isdigit() else tok for tok in re.split(r"(\d+)", os.path.basename(path))]


def discover_scheme_files(scheme, N):
    """Find all *_pairs.csv files in DATA_DIR for a given (scheme, N), e.g., LS_N128_r1, LS_N128."""
    pattern1 = os.path.join(DATA_DIR, f"{scheme}_N{N}_r*_pairs.csv")
    pattern2 = os.path.join(DATA_DIR, f"{scheme}_N{N}_pairs.csv")
    files = sorted(glob.glob(pattern1), key=natural_key)
    if not files and os.path.exists(pattern2):
        files = [pattern2]
    return [f for f in files if os.path.getsize(f) > 100]


def load_pairs_files(files):
    dfs = []
    for f in files:
        tag = os.path.basename(f)[:-len("_pairs.csv")]
        d = pd.read_csv(f)
        if d.empty:
            continue
        d["src_tag"] = tag
        d["uid"] = tag + "_" + d["sample"].astype(str)
        dfs.append(d)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def boot_mean_se(vals, n_boot=1000, seed=7):
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return np.nan, np.nan
    m = float(np.mean(a))
    if len(a) < 2:
        return m, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    return m, float(np.std(a[idx].mean(axis=1), ddof=1))


def boot_ratio_stat(df_g, fn, n_boot=1000, seed=11):
    n = len(df_g)
    if n == 0:
        return np.nan, np.nan
    cols = {c: df_g[c].to_numpy() for c in df_g.columns}
    val = float(fn(cols))
    if n < 2:
        return val, 0.0
    rng = np.random.default_rng(seed)
    bs = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        bs[b] = fn({c: v[idx] for c, v in cols.items()})
    return val, float(np.std(bs, ddof=1))


def compute_detailed_table(df, cw_sel=512):
    if df.empty:
        return pd.DataFrame()
    sub = df[df["cw"] == cw_sel].copy()
    if sub.empty:
        return pd.DataFrame()
    rows = []
    for zi, g in sub.groupby("z_idx"):
        N = int(g["N"].iloc[0])
        ns = len(g)
        phi = float(g["phi"].mean())
        Z_s = float(g["Z_snap"].mean())
        Z_e = float(g["Z_end"].mean())

        def mk_chi_in(vc, ic, bb=False):
            def fn(c):
                neff = np.mean(c["N"] * c["frac_bb"]) if bb else N
                den = np.mean(c[ic])
                return neff * np.mean(c[vc]) / den if den > 1e-30 else 0.0
            return fn

        def mk_chi_tot(mc, vc, ic, bb=False):
            def fn(c):
                neff = np.mean(c["N"] * c["frac_bb"]) if bb else N
                den = np.mean(c[ic])
                if den <= 1e-30:
                    return 0.0
                vin = np.mean(c[vc])
                vs2s = np.var(c[mc], ddof=1) if len(c[mc]) > 1 else 0.0
                return neff * (vin + vs2s) / den
            return fn

        cq_in, cq_in_se = boot_ratio_stat(g, mk_chi_in("q_ab_var_in", "q_ab_i_var"))
        cq_tot, cq_tot_se = boot_ratio_stat(g, mk_chi_tot("q_ab_mean", "q_ab_var_in", "q_ab_i_var"))
        cq_disj, cq_disj_se = boot_ratio_stat(g, mk_chi_in("disj_q_var_in", "q_ab_i_var"))

        has_qcr = ("q_ab_CR_var_in" in g.columns) and g["q_ab_CR_var_in"].notna().all()
        if has_qcr:
            cqcr_in, cqcr_in_se = boot_ratio_stat(g, mk_chi_in("q_ab_CR_var_in", "q_ab_CR_i_var"))
            cqcr_tot, cqcr_tot_se = boot_ratio_stat(g, mk_chi_tot("q_ab_CR_mean", "q_ab_CR_var_in", "q_ab_CR_i_var"))
            cqcr_disj, cqcr_disj_se = boot_ratio_stat(g, mk_chi_in("disj_qCR_var_in", "q_ab_CR_i_var"))
            skqcr1, skqcr1_se = boot_mean_se(g["Sk_qCR_1"])
            skqcr2, skqcr2_se = boot_mean_se(g["Sk_qCR_2"])
            skqcr3, _ = boot_mean_se(g["Sk_qCR_3"])
            skqcr4, _ = boot_mean_se(g["Sk_qCR_4"])
            skqcr5, _ = boot_mean_se(g["Sk_qCR_5"])
            skqcr6, _ = boot_mean_se(g["Sk_qCR_6"])
        else:
            cqcr_in = cqcr_in_se = cqcr_tot = cqcr_tot_se = cqcr_disj = cqcr_disj_se = np.nan
            skqcr1 = skqcr1_se = skqcr2 = skqcr2_se = skqcr3 = skqcr4 = skqcr5 = skqcr6 = np.nan

        ccr_in, ccr_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_CR_var_in", "Delta_ab_CR_i_var"))
        ccr_tot, ccr_tot_se = boot_ratio_stat(g, mk_chi_tot("Delta_ab_CR_mean", "Delta_ab_CR_var_in", "Delta_ab_CR_i_var"))
        cbb_in, cbb_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        cbb_tot, cbb_tot_se = boot_ratio_stat(g, mk_chi_tot("Delta_ab_bb_mean", "Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        cD_in, cD_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_var_in", "Delta_ab_i_var"))

        sk1, sk1_se = boot_mean_se(g["Sk_q_1"])
        sk2, sk2_se = boot_mean_se(g["Sk_q_2"])
        sk3, _ = boot_mean_se(g["Sk_q_3"])
        sk4, _ = boot_mean_se(g["Sk_q_4"])
        sk5, _ = boot_mean_se(g["Sk_q_5"])
        sk6, _ = boot_mean_se(g["Sk_q_6"])
        skbb1, skbb1_se = boot_mean_se(g["Sk_bb_1"])
        skbb2, _ = boot_mean_se(g["Sk_bb_2"])

        dab_d, dab_d_se = boot_ratio_stat(g, lambda c: np.mean(c["Delta_ab_mean"]) / max(np.mean(c["Delta"]), 1e-30))
        dcr_d, _ = boot_ratio_stat(g, lambda c: np.mean(c["Delta_ab_CR_mean"]) / max(np.mean(c["Delta_CR"]), 1e-30))

        # Replicate-level spread if multiple src_tag replicates exist
        reps = g["src_tag"].unique() if "src_tag" in g.columns else []
        if len(reps) > 1:
            rq = [float(N * gr["q_ab_var_in"].mean() / max(gr["q_ab_i_var"].mean(), 1e-30)) for _, gr in g.groupby("src_tag")]
            rq_mean, rq_sd = float(np.mean(rq)), float(np.std(rq, ddof=1))
            if has_qcr:
                rqcr = [float(N * gr["q_ab_CR_var_in"].mean() / max(gr["q_ab_CR_i_var"].mean(), 1e-30)) for _, gr in g.groupby("src_tag")]
                rqcr_mean, rqcr_sd = float(np.mean(rqcr)), float(np.std(rqcr, ddof=1))
            else:
                rqcr_mean = rqcr_sd = np.nan
            n_rep = len(reps)
        else:
            n_rep = 1
            rq_mean, rq_sd = cq_in, np.nan
            rqcr_mean, rqcr_sd = cqcr_in, np.nan

        g16 = df[(df["cw"] == 16) & (df["z_idx"] == zi)]
        cq_16 = float(N * g16["q_ab_var_in"].mean() / max(g16["q_ab_i_var"].mean(), 1e-30)) if not g16.empty else np.nan
        cqcr_16 = float(N * g16["q_ab_CR_var_in"].mean() / max(g16["q_ab_CR_i_var"].mean(), 1e-30)) if (not g16.empty and has_qcr) else np.nan
        ccr_16 = float(N * g16["Delta_ab_CR_var_in"].mean() / max(g16["Delta_ab_CR_i_var"].mean(), 1e-30)) if not g16.empty else np.nan
        sk1_16 = float(g16["Sk_q_1"].mean()) if not g16.empty else np.nan
        skqcr1_16 = float(g16["Sk_qCR_1"].mean()) if (not g16.empty and has_qcr) else np.nan
        F_16 = float(g16["F_tw"].mean()) if not g16.empty else np.nan
        D_16 = float(g16["Delta"].mean()) if not g16.empty else np.nan

        rows.append({
            "N": N, "Ns": ns, "n_rep": n_rep, "z_idx": int(zi), "phi": phi,
            "L_over_sig": 1.0 / sigma_bar_over_L(N, phi),
            "Z_snap": Z_s, "Z_end": Z_e, "Z_relax": (Z_s - Z_e) / max(Z_s, 1.0),
            "Delta_16": D_16, "Delta": float(g["Delta"].mean()), "Delta_ab": float(g["Delta_ab_mean"].mean()),
            "Dab_over_D": dab_d, "Dab_over_D_se": dab_d_se, "Dcr_over_D": dcr_d,
            "F_16": F_16, "F_tw": float(g["F_tw"].mean()), "frac_large": float(g["frac_large"].mean()),
            "chi_q_16": cq_16, "chi_q_in": cq_in, "chi_q_in_se": cq_in_se,
            "chi_q_rep_mean": rq_mean, "chi_q_rep_sd": rq_sd,
            "chi_q_tot": cq_tot, "chi_q_tot_se": cq_tot_se,
            "chi_q_disj": cq_disj, "chi_q_disj_se": cq_disj_se,
            "chi_qCR_16": cqcr_16, "chi_qCR_in": cqcr_in, "chi_qCR_in_se": cqcr_in_se,
            "chi_qCR_rep_mean": rqcr_mean, "chi_qCR_rep_sd": rqcr_sd,
            "chi_qCR_tot": cqcr_tot, "chi_qCR_tot_se": cqcr_tot_se,
            "chi_qCR_disj": cqcr_disj, "chi_qCR_disj_se": cqcr_disj_se,
            "chi_CR_16": ccr_16, "chi_CR_in": ccr_in, "chi_CR_in_se": ccr_in_se,
            "chi_CR_tot": ccr_tot, "chi_CR_tot_se": ccr_tot_se,
            "chi_bb_in": cbb_in, "chi_bb_in_se": cbb_in_se,
            "chi_bb_tot": cbb_tot, "chi_bb_tot_se": cbb_tot_se,
            "chi_D_in": cD_in, "chi_D_in_se": cD_in_se,
            "Sk_q1_16": sk1_16, "Sk_q1": sk1, "Sk_q1_se": sk1_se,
            "Sk_q2": sk2, "Sk_q2_se": sk2_se, "Sk_q3": sk3, "Sk_q4": sk4, "Sk_q5": sk5, "Sk_q6": sk6,
            "Sk_qCR1_16": skqcr1_16, "Sk_qCR1": skqcr1, "Sk_qCR1_se": skqcr1_se,
            "Sk_qCR2": skqcr2, "Sk_qCR2_se": skqcr2_se, "Sk_qCR3": skqcr3, "Sk_qCR4": skqcr4, "Sk_qCR5": skqcr5, "Sk_qCR6": skqcr6,
            "Sk_bb1": skbb1, "Sk_bb1_se": skbb1_se, "Sk_bb2": skbb2,
        })
    return pd.DataFrame(rows)


def parse_gap_histograms(files):
    dfs = []
    for f in files:
        if os.path.exists(f) and os.path.getsize(f) > 50:
            lines = open(f).read().splitlines()
            clean = [lines[0]] + [ln for ln in lines[1:] if ln.count('"') == 2]
            if len(clean) > 1:
                dfs.append(pd.read_csv(io.StringIO("\n".join(clean))))
    if not dfs:
        return {}
    df = pd.concat(dfs, ignore_index=True)
    edges = np.linspace(-6.0, 0.0, 61)
    centers = 10.0 ** (0.5 * (edges[:-1] + edges[1:]))
    widths = 10.0 ** edges[1:] - 10.0 ** edges[:-1]
    res = {}
    for zi, g in df.groupby("z_idx"):
        counts = np.zeros(60)
        for hstr in g["hist"]:
            vals = np.array([float(x) for x in str(hstr).split(";")])
            if len(vals) == 60:
                counts += vals
        tot = counts.sum()
        rho = counts / (tot * widths) if tot > 0 else np.zeros(60)
        res[int(zi)] = {
            "Z": float(g["Z_snap"].mean()),
            "phi": float(g["phi"].mean()),
            "frac_large": float(g["frac_large"].mean()),
            "h": centers,
            "rho": rho,
            "counts": counts,
        }
    return res


def summarize_all_decomp():
    """Aggregate all *_decomp.csv files in DATA_DIR by (scheme, N, z_idx)."""
    files = sorted(glob.glob(os.path.join(DATA_DIR, "*_decomp.csv")))
    if not files:
        return pd.DataFrame()
    dfs = []
    for f in files:
        if os.path.getsize(f) <= 100:
            continue
        d = pd.read_csv(f)
        if d.empty:
            continue
        tag = os.path.basename(f)[:-len("_decomp.csv")]
        # Normalize tag to {scheme}_N{N} for pooling replicates
        m = re.match(r"^([A-Z]+_N\d+)", tag)
        d["group_tag"] = m.group(1) if m else tag
        dfs.append(d)
    if not dfs:
        return pd.DataFrame()
    all_d = pd.concat(dfs, ignore_index=True)
    rows = []
    for (gtag, zi), g in all_d.groupby(["group_tag", "z_idx"]):
        r_dec, r_dec_se = boot_ratio_stat(g, lambda c: np.mean(c["Dab_dec"]) / max(np.mean(c["Dab_ref"]), 1e-30))
        r_bb, r_bb_se = boot_ratio_stat(g, lambda c: np.mean(c["Dab_bb_dec"]) / max(np.mean(c["Dab_bb_ref"]), 1e-30))
        q_rec, q_rec_se = boot_ratio_stat(g, lambda c: np.mean(c["q_dec"]) / max(np.mean(c["q_ref"]), 1e-30))
        rows.append({
            "scheme": g["scheme"].iloc[0],
            "N": int(g["N"].iloc[0]),
            "Ns": len(g),
            "z_idx": int(zi),
            "phi": float(g["phi"].mean()),
            "Z_snap": float(g["Z_snap"].mean()),
            "Z_ref": float(g["Z_ref"].mean()),
            "hi_Dab_D": float(g["Dab_hi"].mean() / max(g["D_hi"].mean(), 1e-30)),
            "Dab_dec_over_ref": r_dec, "Dab_dec_over_ref_se": r_dec_se,
            "Dbb_dec_over_ref": r_bb, "Dbb_dec_over_ref_se": r_bb_se,
            "q_hi": float(g["q_hi"].mean()),
            "q_ref": float(g["q_ref"].mean()),
            "q_dec": float(g["q_dec"].mean()),
            "q_dec_over_ref": q_rec, "q_dec_over_ref_se": q_rec_se,
            "tag": gtag,
        })
    return pd.DataFrame(rows)


def main():
    print(f"=== Running make_figures.py | DATA_DIR={DATA_DIR} | OUT_DIR={OUT_DIR} ===")
    all_tabs = {"LS": {}, "MC": {}, "CM": {}}
    all_raw = {"LS": {}, "MC": {}, "CM": {}}
    rep_rows = []

    for scheme, sizes in [("LS", [128, 256, 512, 1024, 2048]), ("MC", [128, 256, 512]), ("CM", [128, 256, 512])]:
        for N in sizes:
            files = discover_scheme_files(scheme, N)
            if not files:
                # If no per-sample file in DATA_DIR (e.g., LS N=2048 original 2-sample table), check OUT_DIR
                existing = os.path.join(OUT_DIR, f"table_{scheme}_N{N}.csv")
                if os.path.exists(existing) and os.path.getsize(existing) > 100:
                    all_tabs[scheme][N] = pd.read_csv(existing)
                    print(f"[{scheme} N={N}] loaded existing summary table ({existing})")
                continue
            d = load_pairs_files(files)
            all_raw[scheme][N] = d
            t = compute_detailed_table(d, 512)
            if t.empty:
                continue
            all_tabs[scheme][N] = t
            t.to_csv(os.path.join(OUT_DIR, f"table_{scheme}_N{N}.csv"), index=False)

            # Record per-replicate summary rows (preserve natural replicate order r1..r10)
            for tag, dt in d.groupby("src_tag", sort=False):
                tr = compute_detailed_table(dt, 512)
                for _, r in tr.iterrows():
                    rep_rows.append({
                        "scheme": scheme, "N": N, "tag": tag, "Ns": int(r["Ns"]),
                        "z_idx": int(r["z_idx"]), "phi": r["phi"], "Z_snap": r["Z_snap"],
                        "chi_q_16": r["chi_q_16"], "chi_q_in": r["chi_q_in"], "chi_q_in_se": r["chi_q_in_se"],
                        "chi_qCR_16": r["chi_qCR_16"], "chi_qCR_in": r["chi_qCR_in"], "chi_qCR_in_se": r["chi_qCR_in_se"],
                        "chi_CR_in": r["chi_CR_in"], "chi_CR_in_se": r["chi_CR_in_se"],
                        "Sk_q1": r["Sk_q1"], "Sk_qCR1": r["Sk_qCR1"],
                    })

            print(f"\n[{scheme} N={N}] files={[os.path.basename(x) for x in files]} | total Ns(z=0)={int(t.Ns.iloc[0])}")
            for _, r in t.iterrows():
                rsd_q = f" (repSD={r.chi_q_rep_sd:.1f})" if np.isfinite(r.chi_q_rep_sd) else ""
                rsd_qcr = f" (repSD={r.chi_qCR_rep_sd:.1f})" if np.isfinite(r.chi_qCR_rep_sd) else ""
                print(
                    f"  z={int(r.z_idx)} Ns={int(r.Ns):2d} Z={r.Z_snap:6.1f}->{r.Z_end:6.1f} "
                    f"chi_q={r.chi_q_in:5.1f}+/-{r.chi_q_in_se:4.1f}{rsd_q} | "
                    f"chi_qCR={r.chi_qCR_in:5.1f}+/-{r.chi_qCR_in_se:4.1f}{rsd_qcr} | "
                    f"chi_CR={r.chi_CR_in:4.1f}+/-{r.chi_CR_in_se:3.1f} | "
                    f"Sk_q1={r.Sk_q1:.2f} Sk_qCR1={r.Sk_qCR1:.2f}"
                )

    if rep_rows:
        rep_df = pd.DataFrame(rep_rows)
        rep_df.to_csv(os.path.join(OUT_DIR, "summary_replicates.csv"), index=False)

    # Matched-pressure statistical comparison table (N=128 vs N=256 vs N=512 [vs N=1024])
    mp_rows = []
    print("\n=== MATCHED-PRESSURE CROSS-PROTOCOL SIZE TESTS (N_hi vs N=128) ===")
    for scheme in ["LS", "MC", "CM"]:
        avail = sorted(all_raw[scheme].keys())
        if 128 not in avail or len(avail) < 2:
            continue
        for zi in range(6):
            g128 = all_raw[scheme][128]
            s128 = g128[(g128["cw"] == 512) & (g128["z_idx"] == zi)]
            if s128.empty:
                continue
            for idx_N, N in enumerate(avail):
                gN = all_raw[scheme][N]
                sN = gN[(gN["cw"] == 512) & (gN["z_idx"] == zi)]
                if sN.empty:
                    continue
                tN = all_tabs[scheme][N]
                rN = tN[tN["z_idx"] == zi].iloc[0]
                per_q_N = (N * sN["q_ab_var_in"] / sN["q_ab_i_var"]).to_numpy()
                q_var_arr = sN["q_ab_var_in"].to_numpy()
                q_ivar_arr = sN["q_ab_i_var"].to_numpy()
                imax_q = int(np.argmax(q_var_arr))
                chi_q_max_share = float(q_var_arr[imax_q] / np.sum(q_var_arr)) if np.sum(q_var_arr) > 0 else np.nan
                chi_q_med = float(np.median(per_q_N))
                if len(q_var_arr) > 1:
                    mask_loo = np.arange(len(q_var_arr)) != imax_q
                    chi_q_loo = float(N * q_var_arr[mask_loo].mean() / max(q_ivar_arr[mask_loo].mean(), 1e-30))
                else:
                    chi_q_loo = np.nan
                has_qcr_col = ("q_ab_CR_var_in" in sN.columns) and ("q_ab_CR_var_in" in s128.columns)
                if has_qcr_col:
                    per_qcr_N = (N * sN["q_ab_CR_var_in"] / sN["q_ab_CR_i_var"]).to_numpy()
                    qcr_var_arr = sN["q_ab_CR_var_in"].to_numpy()
                    qcr_ivar_arr = sN["q_ab_CR_i_var"].to_numpy()
                    imax_qcr = int(np.argmax(qcr_var_arr))
                    chi_qCR_med = float(np.median(per_qcr_N))
                    if len(qcr_var_arr) > 1:
                        mask_loo_c = np.arange(len(qcr_var_arr)) != imax_qcr
                        chi_qCR_loo = float(N * qcr_var_arr[mask_loo_c].mean() / max(qcr_ivar_arr[mask_loo_c].mean(), 1e-30))
                    else:
                        chi_qCR_loo = np.nan
                else:
                    chi_qCR_med = chi_qCR_loo = np.nan

                p_mwu_q = p_mwu_qcr = p_rep_q = p_rep_qcr = np.nan
                p_mwu_q_prev = p_mwu_qcr_prev = p_rep_q_prev = p_rep_qcr_prev = np.nan
                if N > 128:
                    per_q_128 = (128 * s128["q_ab_var_in"] / s128["q_ab_i_var"]).to_numpy()
                    _, p_mwu_q = stats.mannwhitneyu(per_q_N, per_q_128, alternative="greater")
                    if has_qcr_col:
                        per_qcr_128 = (128 * s128["q_ab_CR_var_in"] / s128["q_ab_CR_i_var"]).to_numpy()
                        _, p_mwu_qcr = stats.mannwhitneyu(per_qcr_N, per_qcr_128, alternative="greater")
                    # Replicate-level Welch t-test if >=2 reps in both
                    r128 = [128 * gr["q_ab_var_in"].mean() / gr["q_ab_i_var"].mean() for _, gr in s128.groupby("src_tag", sort=False)]
                    rNs = [N * gr["q_ab_var_in"].mean() / gr["q_ab_i_var"].mean() for _, gr in sN.groupby("src_tag", sort=False)]
                    if len(r128) >= 2 and len(rNs) >= 2:
                        tval, p2 = stats.ttest_ind(rNs, r128, equal_var=False)
                        p_rep_q = float(p2 / 2.0 if tval > 0 else 1.0 - p2 / 2.0)
                    r128c = [128 * gr["q_ab_CR_var_in"].mean() / gr["q_ab_CR_i_var"].mean() for _, gr in s128.groupby("src_tag", sort=False)]
                    rNsc = [N * gr["q_ab_CR_var_in"].mean() / gr["q_ab_CR_i_var"].mean() for _, gr in sN.groupby("src_tag", sort=False)]
                    if len(r128c) >= 2 and len(rNsc) >= 2:
                        tval, p2 = stats.ttest_ind(rNsc, r128c, equal_var=False)
                        p_rep_qcr = float(p2 / 2.0 if tval > 0 else 1.0 - p2 / 2.0)

                    # Consecutive-step comparison against previous available size N_prev
                    N_prev = avail[idx_N - 1]
                    gP = all_raw[scheme][N_prev]
                    sP = gP[(gP["cw"] == 512) & (gP["z_idx"] == zi)]
                    if not sP.empty:
                        per_q_P = (N_prev * sP["q_ab_var_in"] / sP["q_ab_i_var"]).to_numpy()
                        _, p_mwu_q_prev = stats.mannwhitneyu(per_q_N, per_q_P, alternative="greater")
                        if has_qcr_col and "q_ab_CR_var_in" in sP.columns:
                            per_qcr_P = (N_prev * sP["q_ab_CR_var_in"] / sP["q_ab_CR_i_var"]).to_numpy()
                            _, p_mwu_qcr_prev = stats.mannwhitneyu(per_qcr_N, per_qcr_P, alternative="greater")
                        rP = [N_prev * gr["q_ab_var_in"].mean() / gr["q_ab_i_var"].mean() for _, gr in sP.groupby("src_tag", sort=False)]
                        if len(rP) >= 2 and len(rNs) >= 2:
                            tval, p2 = stats.ttest_ind(rNs, rP, equal_var=False)
                            p_rep_q_prev = float(p2 / 2.0 if tval > 0 else 1.0 - p2 / 2.0)
                        if has_qcr_col and "q_ab_CR_var_in" in sP.columns:
                            rPc = [N_prev * gr["q_ab_CR_var_in"].mean() / gr["q_ab_CR_i_var"].mean() for _, gr in sP.groupby("src_tag", sort=False)]
                            if len(rPc) >= 2 and len(rNsc) >= 2:
                                tval, p2 = stats.ttest_ind(rNsc, rPc, equal_var=False)
                                p_rep_qcr_prev = float(p2 / 2.0 if tval > 0 else 1.0 - p2 / 2.0)
                mp_rows.append({
                    "scheme": scheme, "z_idx": zi, "N": N, "Ns": int(rN["Ns"]), "n_rep": int(rN["n_rep"]),
                    "Z_snap": rN["Z_snap"],
                    "chi_q_in": rN["chi_q_in"], "chi_q_in_se": rN["chi_q_in_se"], "chi_q_rep_sd": rN["chi_q_rep_sd"],
                    "chi_qCR_in": rN["chi_qCR_in"], "chi_qCR_in_se": rN["chi_qCR_in_se"], "chi_qCR_rep_sd": rN["chi_qCR_rep_sd"],
                    "chi_CR_in": rN["chi_CR_in"], "chi_CR_in_se": rN["chi_CR_in_se"],
                    "p_MWU_q_gt128": p_mwu_q, "p_MWU_qCR_gt128": p_mwu_qcr,
                    "p_rep_q_gt128": p_rep_q, "p_rep_qCR_gt128": p_rep_qcr,
                    "p_MWU_q_gtPrev": p_mwu_q_prev, "p_MWU_qCR_gtPrev": p_mwu_qcr_prev,
                    "p_rep_q_gtPrev": p_rep_q_prev, "p_rep_qCR_gtPrev": p_rep_qcr_prev,
                    "chi_q_med": chi_q_med, "chi_q_loo": chi_q_loo, "chi_q_max_share": chi_q_max_share,
                    "chi_qCR_med": chi_qCR_med, "chi_qCR_loo": chi_qCR_loo,
                })
                if zi in (0, 2, 3, 4) and N in (128, 256, 512, 1024):
                    pstr = f" p_MWU_128=({p_mwu_q:.4f}/{p_mwu_qcr:.4f}) p_MWU_prev=({p_mwu_q_prev:.4f}/{p_mwu_qcr_prev:.4f})" if N > 128 else ""
                    print(f"  {scheme} z={zi} N={N:4d}(Ns={int(rN['Ns']):2d},Z={rN['Z_snap']:6.1f}): chi_q={rN['chi_q_in']:5.1f}+/-{rN['chi_q_in_se']:4.1f} (LOO={chi_q_loo:5.1f},med={chi_q_med:5.1f},max={100*chi_q_max_share:4.1f}%) chi_qCR={rN['chi_qCR_in']:5.1f}+/-{rN['chi_qCR_in_se']:4.1f}{pstr}")

    if mp_rows:
        pd.DataFrame(mp_rows).to_csv(os.path.join(OUT_DIR, "summary_matched_pressure.csv"), index=False)

    # Power-law fits for LS across established N=128..512 and extended N=128..1024
    ls_tabs = all_tabs["LS"]
    print("\n=== LS FINITE-SIZE SCALING FITS ===")
    for label_fit, fit_sizes in [("N=128..512", [128, 256, 512]), ("N=128..1024", [128, 256, 512, 1024])]:
        print(f"  [{label_fit}]")
        for zi in [0, 2, 3, 4]:
            Ns_fit = [N for N in fit_sizes if N in ls_tabs and zi in ls_tabs[N]["z_idx"].values]
            if len(Ns_fit) >= 3:
                pts = {N: ls_tabs[N][ls_tabs[N]["z_idx"] == zi].iloc[0] for N in Ns_fit}
                logN = np.log(Ns_fit)
                for col in ["chi_q_in", "chi_qCR_in", "chi_CR_in"]:
                    ys = np.array([pts[N][col] for N in Ns_fit], dtype=float)
                    if np.all(np.isfinite(ys)) and np.all(ys > 0):
                        sN, iN = np.polyfit(logN, np.log(ys), 1)
                        pred1024 = math.exp(iN + sN * math.log(1024))
                        pred2048 = math.exp(iN + sN * math.log(2048))
                        obs1024 = ls_tabs[1024][ls_tabs[1024]["z_idx"] == zi].iloc[0][col] if (1024 in ls_tabs and col in ls_tabs[1024].columns) else np.nan
                        obs2048 = ls_tabs[2048][ls_tabs[2048]["z_idx"] == zi].iloc[0][col] if (2048 in ls_tabs and col in ls_tabs[2048].columns) else np.nan
                        print(f"    z={zi} {col:10s}: ~ N^{sN:.3f} (L^{3*sN:.2f}) vals={[round(float(v),1) for v in ys]} pred1024={pred1024:.1f}(obs={obs1024:.1f}) pred2048={pred2048:.1f}(obs={obs2048:.1f})")

    # Decompression summary from DATA_DIR (recomputing cleanly for all schemes/sizes in DATA_DIR,
    # preserving any legacy tags like LS_N2048 or CONV_LS_* only if not present in DATA_DIR)
    new_dec = summarize_all_decomp()
    sdec_path = os.path.join(OUT_DIR, "summary_decomp.csv")
    if not new_dec.empty:
        if os.path.exists(sdec_path):
            old_dec = pd.read_csv(sdec_path)
            new_tags = set(new_dec["tag"].unique())
            def base_tag(t):
                m = re.match(r"^([A-Z]+_N\d+)", str(t))
                return m.group(1) if m else str(t)
            keep_old = old_dec[~old_dec["tag"].map(base_tag).isin(new_tags)]
            merged_dec = pd.concat([new_dec, keep_old], ignore_index=True).sort_values(["scheme", "N", "tag", "z_idx"])
        else:
            merged_dec = new_dec.sort_values(["scheme", "N", "tag", "z_idx"])
        merged_dec.to_csv(sdec_path, index=False)
        print("\n=== UPDATED DECOMPRESSION REVERSIBILITY RANGES (z>=3, Z>=600) ===")
        for sch in ["LS", "MC", "CM"]:
            sub = merged_dec[(merged_dec["scheme"] == sch) & (~merged_dec["tag"].str.startswith("CONV")) & (merged_dec["z_idx"] >= 3)]
            if not sub.empty:
                print(f"  {sch}: Dab_dec/ref in [{sub.Dab_dec_over_ref.min():.2f}, {sub.Dab_dec_over_ref.max():.2f}], q_dec/ref in [{sub.q_dec_over_ref.min():.2f}, {sub.q_dec_over_ref.max():.2f}]")

    # Gap histograms from LS data files
    gap_files = sorted(glob.glob(os.path.join(DATA_DIR, "LS_N*_gaps.csv")))
    gaps_LS = parse_gap_histograms(gap_files)

    # =========================================================================
    # GENERATE 4 PUBLICATION-QUALITY FIGURES
    # =========================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.labelsize": 10, "axes.titlesize": 10.5, "legend.fontsize": 8.0})

    # --- FIG 1: LS FSS (Lab-frame chi_q, Drift-filtered chi_qCR, Independent-seed Replicate Spread) ---
    if ls_tabs:
        fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))
        colors = {128: "#1f77b4", 256: "#ff7f0e", 512: "#2ca02c", 1024: "#d62728", 2048: "#9467bd"}
        for N, t in sorted(ls_tabs.items()):
            ns_lbl = f"{int(t['Ns'].min())}" if int(t["Ns"].min()) == int(t["Ns"].max()) else f"{int(t['Ns'].min())}–{int(t['Ns'].max())}"
            axes[0].errorbar(t["Z_snap"], t["chi_q_in"], yerr=t["chi_q_in_se"], marker="o", lw=1.6,
                             color=colors[N], label=f"$N={N}$ ($N_s={ns_lbl}$)")
            if "chi_qCR_in" in t.columns and t["chi_qCR_in"].notna().all():
                axes[1].errorbar(t["Z_snap"], t["chi_qCR_in"], yerr=t["chi_qCR_in_se"], marker="s", lw=1.6,
                                 color=colors[N], label=f"$N={N}$ ($q_{{\\rm CR}}$)")
        # Overlay unbounded chi_CR for N=128 and N=512 as faint dashed reference on panel (b)
        for N in [128, 512]:
            if N in ls_tabs:
                t = ls_tabs[N]
                axes[1].plot(t["Z_snap"], t["chi_CR_in"], "--", lw=1.1, alpha=0.55, color=colors[N],
                             label=f"$N={N}$ (unbounded $\\Delta_{{\\rm CR}}$)")

        axes[0].set_xscale("log"); axes[0].set_yscale("log")
        axes[0].set_xlabel("Reduced pressure $Z$"); axes[0].set_ylabel(r"Lab-frame overlap $\chi_{AB}^{(q),\mathrm{in}}$")
        axes[0].set_title(r"(a) Lab-frame overlap $\chi_{AB}^{(q),\mathrm{in}}$ (LS)")
        axes[0].legend(frameon=False, fontsize=7.8); axes[0].grid(True, alpha=0.25)

        axes[1].set_xscale("log"); axes[1].set_yscale("log")
        axes[1].set_xlabel("Reduced pressure $Z$"); axes[1].set_ylabel(r"Drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$")
        axes[1].set_title(r"(b) Drift-filtered bounded $q_{\rm CR}$ vs unbounded $\Delta_{\rm CR}$")
        axes[1].legend(frameon=False, fontsize=7.2, ncol=2); axes[1].grid(True, alpha=0.25)

        # Panel (c): Independent-seed replicates at Z~750 (z=3) vs Z~41 (z=0) control!
        if rep_rows:
            rdf = pd.DataFrame(rep_rows)
            r_ls = rdf[rdf["scheme"] == "LS"]
            for zi, col_c, mk_c, lbl_c in [(3, "#d62728", "o", r"$Z\approx 750$ ($\chi_{q}$)"),
                                           (3, "#1f77b4", "s", r"$Z\approx 750$ ($\chi_{q_{\rm CR}}$)"),
                                           (0, "#7f7f7f", "^", r"$Z\approx 41$ control ($\chi_{q_{\rm CR}}$)")]:
                sub_r = r_ls[r_ls["z_idx"] == zi]
                ycol = "chi_q_in" if "chi_{q}" in lbl_c else "chi_qCR_in"
                Ns_r = sorted(sub_r["N"].unique())
                means, sds = [], []
                for idx_n, Nv in enumerate(Ns_r):
                    vals = sub_r[sub_r["N"] == Nv][ycol].to_numpy()
                    jitter = 1.0 + (0.04 if "chi_{q}" in lbl_c else (-0.04 if zi == 3 else 0.0))
                    axes[2].scatter([Nv * jitter] * len(vals), vals, color=col_c, marker=mk_c, s=26, alpha=0.55)
                    means.append(np.mean(vals))
                    sds.append(np.std(vals, ddof=1) if len(vals) > 1 else 0.0)
                axes[2].errorbar(Ns_r, means, yerr=sds, color=col_c, marker=mk_c, lw=1.8, capsize=3, label=lbl_c)
            # Show N=2048 original lab-frame point distinctly as open star if available
            if 2048 in ls_tabs:
                r2048 = ls_tabs[2048][ls_tabs[2048]["z_idx"] == 3].iloc[0]
                axes[2].errorbar([2048], [r2048["chi_q_in"]], yerr=[r2048["chi_q_in_se"]], fmt="*", ms=9,
                                 color="#9467bd", mfc="none", mew=1.5, label=r"$N=2048$ ($N_s=2$, orig.)")
        axes[2].set_xscale("log"); axes[2].set_yscale("log")
        axes[2].set_xticks([128, 256, 512, 1024, 2048]); axes[2].set_xticklabels(["128", "256", "512", "1024", "2048"])
        axes[2].set_xlabel("System size $N$"); axes[2].set_ylabel(r"Susceptibility (independent-seed replicates)")
        axes[2].set_title(r"(c) $N$-growth vs independent-seed spread (LS)")
        axes[2].legend(frameon=False, fontsize=7.5); axes[2].grid(True, alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, "fig1_fss_collective.png"), dpi=160)
        plt.close(fig)

    # --- FIG 2: Matched-Pressure Cross-Protocol (LS, MC, CM) in chi_qCR & Decompression Memory ---
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))
    scheme_style = [
        ("LS", "LS (ballistic EDMD)", "#1f77b4", "o"),
        ("MC", "MC (stochastic local)", "#2ca02c", "s"),
        ("CM", "CM (athermal FIRE)", "#d62728", "^"),
    ]
    # Panel (a): Matched Z ~ 610-750 (z=3) drift-filtered chi_qCR vs N across all 3 schemes
    for sch, lbl, col, mk in scheme_style:
        Ns_s = sorted([N for N in [128, 256, 512, 1024]
                       if N in all_tabs[sch] and "chi_qCR_in" in all_tabs[sch][N].columns
                       and (all_tabs[sch][N]["z_idx"] == 3).any() and (all_tabs[sch][N]["z_idx"] == 0).any()])
        if not Ns_s:
            continue
        ys = [all_tabs[sch][N][all_tabs[sch][N]["z_idx"] == 3].iloc[0]["chi_qCR_in"] for N in Ns_s]
        es = [all_tabs[sch][N][all_tabs[sch][N]["z_idx"] == 3].iloc[0]["chi_qCR_in_se"] for N in Ns_s]
        axes[0].errorbar(Ns_s, ys, yerr=es, marker=mk, lw=1.8, capsize=3, color=col, label=f"{lbl} ($Z\\approx 610$–$750$)")
        # Dashed z=0 baseline
        y0 = [all_tabs[sch][N][all_tabs[sch][N]["z_idx"] == 0].iloc[0]["chi_qCR_in"] for N in Ns_s]
        axes[0].plot(Ns_s, y0, "--", marker=mk, ms=4, lw=1.0, alpha=0.45, color=col)
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xticks([128, 256, 512, 1024]); axes[0].set_xticklabels(["128", "256", "512", "1024"])
    axes[0].xaxis.set_minor_formatter(mticker.NullFormatter())
    axes[0].set_xlabel("System size $N$"); axes[0].set_ylabel(r"Drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$")
    axes[0].set_title(r"(a) Matched $Z\approx 610$–$750$ (dashed: $Z\approx 41$)")
    axes[0].legend(frameon=False, fontsize=7.5); axes[0].grid(True, alpha=0.25)

    # Panel (b): Matched Z ~ 1520-2000 (z=4) drift-filtered chi_qCR vs N across all 3 schemes
    for sch, lbl, col, mk in scheme_style:
        Ns_s = sorted([N for N in [128, 256, 512, 1024]
                       if N in all_tabs[sch] and "chi_qCR_in" in all_tabs[sch][N].columns
                       and (all_tabs[sch][N]["z_idx"] == 4).any()])
        if not Ns_s:
            continue
        ys = [all_tabs[sch][N][all_tabs[sch][N]["z_idx"] == 4].iloc[0]["chi_qCR_in"] for N in Ns_s]
        es = [all_tabs[sch][N][all_tabs[sch][N]["z_idx"] == 4].iloc[0]["chi_qCR_in_se"] for N in Ns_s]
        axes[1].errorbar(Ns_s, ys, yerr=es, marker=mk, lw=1.8, capsize=3, color=col, label=f"{lbl} ($Z\\approx 1520$–$2300$)")
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xticks([128, 256, 512, 1024]); axes[1].set_xticklabels(["128", "256", "512", "1024"])
    axes[1].xaxis.set_minor_formatter(mticker.NullFormatter())
    axes[1].set_xlabel("System size $N$"); axes[1].set_ylabel(r"Drift-filtered $\chi_{AB}^{(q_{\mathrm{CR}}),\mathrm{in}}$")
    axes[1].set_title(r"(b) Matched $Z\approx 1520$–$2300$ ($z=4$)")
    axes[1].legend(frameon=False, fontsize=7.5); axes[1].grid(True, alpha=0.25)

    # Panel (c): Decompression memory across all 3 schemes (including MC_N256!)
    if os.path.exists(sdec_path):
        dec = pd.read_csv(sdec_path)
        for tag, col, mk, lbl in [("LS_N128", "#aec7e8", "o", "LS $N=128$"),
                                  ("LS_N256", "#1f77b4", "o", "LS $N=256$"),
                                  ("LS_N512", "#08306b", "d", "LS $N=512$"),
                                  ("MC_N128", "#98df8a", "s", "MC $N=128$"),
                                  ("MC_N256", "#2ca02c", "s", "MC $N=256$"),
                                  ("CM_N256", "#d62728", "^", "CM $N=256$"),
                                  ("CM_N512", "#8c1515", "v", "CM $N=512$")]:
            g = dec[dec["tag"] == tag]
            if not g.empty:
                axes[2].errorbar(g["Z_snap"], g["Dab_dec_over_ref"], yerr=g["Dab_dec_over_ref_se"],
                                 marker=mk, ms=4.5, lw=1.3, color=col, label=lbl)
    axes[2].axhline(1.0, ls="--", color="k", alpha=0.6, label="100% reversible")
    axes[2].set_xscale("log")
    axes[2].set_xlabel("Compressed pressure $Z$"); axes[2].set_ylabel(r"$\langle\Delta_{ab}^{\rm dec}\rangle / \langle\Delta_{ab}^{\rm ref}\rangle$")
    axes[2].set_title("(c) Decompression reversibility memory")
    axes[2].legend(frameon=False, fontsize=7.0, ncol=2); axes[2].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_cross_protocol.png"), dpi=160)
    plt.close(fig)

    # --- FIG 3: Ultrametricity (Star-Null vs Shuffled-Null) & In-Flight Branching ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    for fname, col, mk, lbl in [("UMSTAR_LS_N128_um.csv", "#1f77b4", "o", "LS $N=128$"),
                                ("UMSTAR_MC_N128_um.csv", "#2ca02c", "s", "MC $N=128$")]:
        fp = os.path.join(OUT_DIR, fname)
        if not os.path.exists(fp):
            fp = os.path.join(DATA_DIR, fname)
        if os.path.exists(fp) and os.path.getsize(fp) > 50:
            ds = pd.read_csv(fp)
            if not ds.empty and "K_norm_star" in ds.columns:
                g = ds.groupby("z_idx").mean(numeric_only=True)
                axes[0].plot(g["Z_snap"], g["K_norm_null"] - g["K_norm"], ls="--", marker=mk, ms=4, alpha=0.55,
                             color=col, label=f"{lbl} vs shuf null")
                axes[0].plot(g["Z_snap"], g["K_norm_star"] - g["K_norm"], ls="-", marker=mk, lw=1.8,
                             color=col, label=f"{lbl} vs star null")
    axes[0].axhline(0.0, ls=":", color="k", alpha=0.6)
    axes[0].set_xscale("log")
    axes[0].set_xlabel("Reduced pressure $Z$"); axes[0].set_ylabel(r"Excess $K_{\rm norm}^{\rm null} - K_{\rm norm}$")
    axes[0].set_title(r"(a) Star-null vs shuffled-null ($N_c=24$)")
    if axes[0].get_legend_handles_labels()[0]:
        axes[0].legend(frameon=False, fontsize=7.5)
    axes[0].grid(True, alpha=0.25)

    sum_if_path = os.path.join(OUT_DIR, "summary_inflight.csv")
    if os.path.exists(sum_if_path):
        inf = pd.read_csv(sum_if_path)
        for tag, col, mk, lbl in [("IF_LS_N128", "#aec7e8", "o", "LS $N=128$"),
                                  ("IF_LS_N256", "#1f77b4", "o", "LS $N=256$"),
                                  ("IF_LS_N512", "#08306b", "d", "LS $N=512$")]:
            g = inf[inf["tag"] == tag]
            if not g.empty:
                axes[1].errorbar(g["Z_split"], g["D_contact"], yerr=g["D_contact_se"],
                                 marker=mk, lw=1.5, color=col, label=lbl)
                axes[2].errorbar(g["Z_split"], g["Sk_jam_1"], yerr=g["Sk_jam_1_se"],
                                 marker=mk, lw=1.5, color=col, label=lbl)
    axes[1].set_xscale("log"); axes[1].set_xlabel(r"Branching pressure $Z_{\rm split}$")
    axes[1].set_ylabel(r"Contact distance $1 - |c_a\cap c_b|/|c_a\cup c_b|$")
    axes[1].set_title("(b) In-flight contact-network sensitivity"); axes[1].legend(frameon=False); axes[1].grid(True, alpha=0.25)
    axes[2].set_xscale("log"); axes[2].axhline(1.0, ls="--", color="k", alpha=0.5)
    axes[2].set_xlabel(r"Branching pressure $Z_{\rm split}$"); axes[2].set_ylabel(r"Jammed-state $S_{AB}^{\rm jam}(k_{\min})$")
    axes[2].set_title("(c) Jammed-state $S_{AB}^{\\rm jam}(k_{\\min})$ (NVE control)"); axes[2].legend(frameon=False); axes[2].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_ultrametric_inflight.png"), dpi=160)
    plt.close(fig)

    # --- FIG 4: Static Gap Scalings & Waiting-Time Aging Growth (chi_q and chi_qCR) ---
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.0))
    if gaps_LS:
        cmap = plt.cm.viridis(np.linspace(0.1, 0.9, len(gaps_LS)))
        for idx, (zi, info) in enumerate(sorted(gaps_LS.items())):
            m = info["rho"] > 0
            axes[0].loglog(info["h"][m], info["rho"][m], lw=1.5, color=cmap[idx],
                           label=f"$Z\\approx{info['Z']:.0f}$ ($F_{{>0.1}}={info['frac_large']:.2f}$)")
        href = np.logspace(-3, -1, 50)
        axes[0].loglog(href, 1.5 * href ** (-0.413), "k--", lw=1.2, label=r"MFT $h^{-\alpha}$ ($\alpha=0.413$)")
        axes[0].set_xlabel(r"Scaled interparticle gap $h$"); axes[0].set_ylabel(r"Gap distribution $\rho(h)$")
        axes[0].set_title("(a) Emergence of jamming gap scaling (LS)")
        axes[0].legend(frameon=False, fontsize=7.5); axes[0].grid(True, alpha=0.25)

    # Panel (b): Waiting-time growth chi_q(cw) and chi_qCR(cw) at z=3 across N=128, 256, 512
    for N_w, col_w in [(128, "#1f77b4"), (256, "#ff7f0e"), (512, "#2ca02c"), (1024, "#d62728")]:
        if N_w not in all_raw["LS"]:
            continue
        d = all_raw["LS"][N_w]
        g = d[d["z_idx"] == 3]
        if g.empty:
            continue
        cws, cqs, cqcrs = [], [], []
        for cw, gc in g.groupby("cw"):
            cws.append(cw)
            cqs.append(N_w * gc["q_ab_var_in"].mean() / max(gc["q_ab_i_var"].mean(), 1e-30))
            if "q_ab_CR_var_in" in gc.columns:
                cqcrs.append(N_w * gc["q_ab_CR_var_in"].mean() / max(gc["q_ab_CR_i_var"].mean(), 1e-30))
        axes[1].plot(cws, cqs, "-", marker="o", ms=4, lw=1.5, color=col_w, label=f"LS $N={N_w}$ ($\\chi_q$)")
        if cqcrs:
            axes[1].plot(cws, cqcrs, "--", marker="s", ms=3.5, lw=1.2, alpha=0.75, color=col_w, label=f"LS $N={N_w}$ ($\\chi_{{q_{{\\rm CR}}}}$)")
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel(r"Waiting time $c_w$ (collisions/particle)"); axes[1].set_ylabel(r"Susceptibility at $Z\approx 750$")
    axes[1].set_title(r"(b) Aging growth $\chi_q(c_w)$ & $\chi_{q_{\rm CR}}(c_w)$ (rules out static phonons)")
    axes[1].legend(frameon=False, fontsize=7.2, ncol=2); axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_gaps_convergence.png"), dpi=160)
    plt.close(fig)
    print("\nSaved 4 updated figures and detailed CSV tables to", OUT_DIR)


if __name__ == "__main__":
    main()
