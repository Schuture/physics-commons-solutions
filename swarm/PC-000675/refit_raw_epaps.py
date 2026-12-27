#!/usr/bin/env python3
"""
Ready-to-run verification script for the deposited 3-column raw flight table
(APS EPAPS Document No. E-PRBMDO-68-041341, copied in codedata.zip of Zenodo
record 24050416; columns: temperature, heat capacity, uncertainty; no sensor IDs).

Usage:
    python3 refit_raw_epaps.py <path_to_3col_table> [--col-format auto|t|dT_K|dT_mK|dT_uK|T_K] [--sig-format abs|rel|pct] [--block largest|all|0] [--Tlam 2.1768] [--out results.json]
    python3 refit_raw_epaps.py --self-test

Key features:
  - Handles multi-section ASCII/CSV files (prints every detected numeric block's
    row count and column-1 range; defaults to --block largest because Lipa et al.
    Sec. VI.C notes EPAPS E-PRBMDO-68-041341 also appends the Fig. 15 bin-averaged
    table alongside the raw fit dataset; use --block all or --block 0 if needed).
  - Supports reduced temperature t, dT in K/mK/uK, or absolute T in K, and
    absolute, relative, or percent C_p uncertainties.
  - Uses exact O(N) 2x2 block-diagonal Cholesky whitening for paired readings,
    scaling cleanly to the full ~1,600+ row unbinned EPAPS table in < 2 seconds
    (algebraically verified against dense Cholesky to < 1e-12 in --self-test).
  - Runs band-by-band Delta_T (nK) and raw Delta_Cp / Delta_dev diagnostics,
    exact changepoint profile likelihood chi2(t_step) vs 13 uK, unbinned t < 1e-7
    mode-switch checks, 2- and 3-near-linear-term RG fits (cf. D. Z. Liu 2026),
    and all conditional offset-model refits.
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

T_LAM_DEFAULT = 2.1768
DELTA_MC = 0.5300
ALPHA_XY = -0.01515
ALPHA_CB = -0.01525
T_NULL2 = 13e-6 / T_LAM_DEFAULT  # 5.972e-6


def lipa_eq9(t):
    return (5.6537 / (-0.01264)) * (t ** 0.01264) * (1.0 - 0.0157 * (t ** 0.529) + 0.3311 * (t ** 1.058)) + 460.19


def load_3col_table(path, col_format="auto", sig_format="abs", block="largest", T_lam=T_LAM_DEFAULT, side="below"):
    """
    Load a 3-column ASCII/CSV table: (temperature, C_p, sigma_Cp).
    Detects contiguous numeric blocks separated by non-numeric text headers and
    reports every block's size and column-1 range so appended binned tables can
    be inspected or excluded via --block largest / --block 0.
    """
    blocks = []
    cur = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.replace(",", " ").split()
            parsed = None
            if len(parts) >= 3 and s[0] not in "#%!;/":
                try:
                    v0 = float(parts[0].replace("D", "E").replace("d", "e"))
                    v1 = float(parts[1].replace("D", "E").replace("d", "e"))
                    v2 = float(parts[2].replace("D", "E").replace("d", "e"))
                    if v1 > 0 and v2 > 0:
                        parsed = (v0, v1, v2)
                except ValueError:
                    parsed = None
            if parsed is not None:
                cur.append(parsed)
            else:
                if cur:
                    blocks.append(cur)
                    cur = []
    if cur:
        blocks.append(cur)
    if not blocks:
        raise ValueError(f"No valid 3-column numeric rows parsed from {path}")

    blk_info = [(len(b), min(r[0] for r in b), max(r[0] for r in b)) for b in blocks]
    if block == "all":
        rows = [r for b in blocks for r in b]
    elif block == "largest":
        rows = max(blocks, key=len)
    else:
        rows = blocks[int(block)]

    arr = np.array(rows, dtype=float)
    x0, cp, sig_in = arr[:, 0], arr[:, 1], arr[:, 2]

    if col_format == "auto":
        med_x = float(np.median(x0))
        max_abs = float(np.max(np.abs(x0)))
        if 2.0 <= med_x <= 2.35:
            col_format = "T_K"
        elif max_abs > 200.0:
            col_format = "dT_uK"
        elif max_abs > 1.0:
            col_format = "dT_mK"
        elif max_abs > 0.013:
            col_format = "dT_K"
        else:
            col_format = "t"

    if col_format == "T_K":
        t_signed = (x0 - T_lam) / T_lam
    elif col_format == "dT_K":
        t_signed = (x0 / T_lam) if np.any(x0 < 0) else (-x0 / T_lam)
    elif col_format == "dT_mK":
        t_signed = (x0 * 1e-3 / T_lam) if np.any(x0 < 0) else (-x0 * 1e-3 / T_lam)
    elif col_format == "dT_uK":
        t_signed = (x0 * 1e-6 / T_lam) if np.any(x0 < 0) else (-x0 * 1e-6 / T_lam)
    elif col_format == "t":
        t_signed = x0 if np.any(x0 < 0) else (-x0)
    else:
        raise ValueError(f"Unknown col_format: {col_format}")

    if sig_format == "abs":
        sig = sig_in
    elif sig_format == "rel":
        sig = sig_in * cp
    elif sig_format == "pct":
        sig = (sig_in / 100.0) * cp
    else:
        raise ValueError(f"Unknown sig_format: {sig_format}")

    m = (t_signed < 0) if side == "below" else (t_signed > 0)
    t = np.abs(t_signed[m])
    cp, sig = cp[m], sig[m]
    idx = np.argsort(t)
    return t[idx], cp[idx], sig[idx], col_format, blk_info


def pair_neighbours(t, cp, sig, max_dT_nK=25.0, max_rel_dt=0.025, max_sig_ratio=2.0, T_lam=T_LAM_DEFAULT):
    """
    Pair neighbouring readings in temperature (without sensor labels) and rank
    each pair by quoted fractional uncertainty: quiet (smaller sigma/C) vs noisy (larger sigma/C).
    For dense unbinned data at t < 1e-7, enforces a local isolation check
    (dt(i, j) < 0.35 * min(dt_left, dt_right)) so adjacent distinct pulses are not falsely paired.
    """
    n = len(t)
    used = set()
    pairs = []
    for i in range(n):
        if i in used:
            continue
        best_j = None
        best_score = 1e30
        for j in range(i + 1, min(n, i + 12)):
            if j in used:
                continue
            dt = abs(t[j] - t[i])
            dT_nK = dt * T_lam * 1e9
            rel_dt = dt / max(t[i], 1e-12)
            rel_lim = 0.05 if t[i] < 1e-6 else (max_rel_dt if t[i] < 1e-4 else 0.005)
            if rel_dt > rel_lim:
                if t[i] >= 1e-4 or dT_nK > max_dT_nK:
                    break
                continue
            if t[i] < 1e-4 and dT_nK > max_dT_nK and rel_dt > 0.002:
                continue
            if t[i] < 1e-7:
                # Require genuine same-pulse isolation relative to neighbouring pulses
                dt_left = abs(t[i] - t[i - 1]) if i > 0 else 1e9
                dt_right = abs(t[j + 1] - t[j]) if j + 1 < n else 1e9
                if dt > 0.35 * min(dt_left, dt_right):
                    continue
            si, sj = sig[i] / cp[i], sig[j] / cp[j]
            sr = max(si, sj) / min(si, sj)
            if sr >= max_sig_ratio:
                continue
            if rel_dt < best_score:
                best_score = rel_dt
                best_j = j
        if best_j is not None:
            used.add(i)
            used.add(best_j)
            si, sj = sig[i] / cp[i], sig[best_j] / cp[best_j]
            if si <= sj:
                pairs.append((i, best_j))
            else:
                pairs.append((best_j, i))
    singles = [i for i in range(n) if i not in used]
    return pairs, singles


def whiten_2x2(mat, sig, corr_pairs, r_pair):
    """
    Exact O(N) block-diagonal Cholesky whitening L^{-1} @ mat for paired covariance:
      Cov(i, j) = r_pair * sig[i] * sig[j] for (i, j) in corr_pairs, diagonal otherwise.
    For each pair (i, j):
      w[i] = mat[i] / sig[i]
      w[j] = (mat[j] / sig[j] - r_pair * w[i]) / sqrt(1 - r_pair^2).
    """
    is_1d = (mat.ndim == 1)
    M = mat[:, None] if is_1d else mat
    W = M / sig[:, None]
    if r_pair != 0.0 and corr_pairs:
        inv_s = 1.0 / math.sqrt(1.0 - r_pair * r_pair)
        idx_q = np.array([iq for iq, _ in corr_pairs], dtype=int)
        idx_n = np.array([ino for _, ino in corr_pairs], dtype=int)
        W[idx_n] = (W[idx_n] - r_pair * W[idx_q]) * inv_s
    return W[:, 0] if is_1d else W


def fit_profile(t, cp, sig, corr_pairs=(), r_pair=0.0, extra_cols=(), mode="M3_scalefield",
                Delta=DELTA_MC, fixed_alpha=None, reg_c1=None, reg_a01=None, reg_bc=None):
    """Exact O(N) GLS / profile-likelihood solver (linear in amplitudes + nuisance columns at fixed alpha)."""
    yw = whiten_2x2(cp, sig, corr_pairs, r_pair)
    extra_w = [whiten_2x2(col, sig, corr_pairs, r_pair) for col in extra_cols]

    def solve_lin(al):
        u0 = (t ** (-al)) / al
        if mode == "M1_eq9":
            base = [u0, np.ones_like(t), u0 * (t ** Delta), u0 * (t ** (2.0 * Delta))]
        elif mode == "M3_scalefield":
            base = [u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, u0 * (t ** (2.0 * Delta))]
        elif mode == "M3_all3":
            base = [u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, t, u0 * (t ** (2.0 * Delta))]
        else:
            raise ValueError(mode)
        Xw_base = whiten_2x2(np.column_stack(base), sig, corr_pairs, r_pair)
        Xw = np.column_stack([Xw_base] + extra_w) if extra_w else Xw_base
        if mode == "M3_all3" and (reg_c1 or reg_a01 or reg_bc):
            npar = Xw.shape[1]
            rows_p = []
            if reg_a01:
                r = np.zeros(npar); r[3] = 1.0 / (5.8 * reg_a01); rows_p.append(r)
            if reg_c1:
                r = np.zeros(npar); r[4] = 1.0 / reg_c1; rows_p.append(r)
            if reg_bc:
                r = np.zeros(npar); r[5] = 1.0 / (5.8 * reg_bc); rows_p.append(r)
            Xp = np.vstack([Xw] + rows_p)
            yp = np.concatenate([yw, np.zeros(len(rows_p))])
            th, _, _, _ = np.linalg.lstsq(Xp, yp, rcond=None)
            c2_tot = float(np.sum((Xp @ th - yp) ** 2))
            c2_dat = float(np.sum((Xw @ th - yw) ** 2))
            return th, c2_tot, c2_dat, len(t) - npar
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        c2 = float(np.sum((Xw @ th - yw) ** 2))
        return th, c2, c2, len(t) - Xw.shape[1]

    if fixed_alpha is not None:
        th, c2, c2d, dof = solve_lin(fixed_alpha)
        return {"alpha": fixed_alpha, "chi2": c2, "chi2_data": c2d, "dof": dof, "theta": th}

    grid = np.linspace(-0.025, -0.004, 421)
    i0 = int(np.argmin([solve_lin(a)[1] for a in grid]))
    a_lo, a_hi = grid[max(0, i0 - 2)], grid[min(len(grid) - 1, i0 + 2)]
    best_a = float(grid[i0])
    for _ in range(5):
        g2 = np.linspace(a_lo, a_hi, 101)
        j = int(np.argmin([solve_lin(a)[1] for a in g2]))
        a_lo, a_hi = g2[max(0, j - 1)], g2[min(len(g2) - 1, j + 1)]
        best_a = float(g2[j])
    th, c2, c2d, dof_fix = solve_lin(best_a)
    dof = dof_fix - 1
    h = 1e-5
    d2 = (solve_lin(best_a + h)[1] - 2.0 * c2 + solve_lin(best_a - h)[1]) / (h ** 2)
    err_raw = math.sqrt(2.0 / max(d2, 1e-12))
    err_sc = err_raw * math.sqrt(c2d / dof)
    return {"alpha": best_a, "err_raw": err_raw, "err_scaled": err_sc,
            "chi2": c2, "chi2_data": c2d, "dof": dof, "theta": th}


def analyze_dataset(t, cp, sig, label="dataset", T_lam=T_LAM_DEFAULT):
    t0_wall = time.perf_counter()
    N = len(t)
    print(f"\n==================== RAW-TABLE / 3-COLUMN AUDIT: {label} (N={N}) ====================")
    pairs, singles = pair_neighbours(t, cp, sig, T_lam=T_lam)
    print(f"Matched pairs: {len(pairs)} ({2*len(pairs)} pts), singles: {len(singles)}")

    tag = np.array(["single"] * N, dtype=object)
    for iq, ino in pairs:
        tag[iq] = "quiet"
        tag[ino] = "noisy"

    cp_ref = lipa_eq9(t)
    dev_pct = 100.0 * (cp - cp_ref) / cp_ref
    sig_pct = 100.0 * sig / cp

    pairs_hi = [(iq, ino) for iq, ino in pairs if 0.5 * (t[iq] + t[ino]) >= 1e-7]
    if len(pairs_hi) >= 5:
        zq = np.array([dev_pct[iq] / sig_pct[iq] for iq, _ in pairs_hi])
        zn = np.array([dev_pct[ino] / sig_pct[ino] for _, ino in pairs_hi])
        r_emp = max(0.0, float(np.corrcoef(zq, zn)[0, 1]))
    else:
        r_emp = 0.0
    print(f"Empirical pair residual correlation (t >= 1e-7, {len(pairs_hi)} pairs): r = {r_emp:.4f}")

    # 1. Band-by-band Delta_T (nK) and raw Delta_Cp / Delta_dev audit
    print("\n--- 1. Band-by-band paired Delta_T (nK) and heat-capacity offset (noisy - quiet) ---")
    bands = [
        ("[1e-8, 1e-7)  0.02-0.22 uK", 1e-8, 1e-7),
        ("[1e-7, 1e-6)  0.22-2.18 uK", 1e-7, 1e-6),
        ("[1e-6, 6e-6)  2.18-13 uK", 1e-6, 6e-6),
        ("[6e-6, 3e-5)  13-65 uK", 6e-6, 3e-5),
        ("[3e-5, 3e-4)  65-650 uK", 3e-5, 3e-4),
        ("[3e-4, 1e-2]  >650 uK", 3e-4, 1.1e-2),
    ]
    band_summary = []
    for blbl, lo, hi in bands:
        sub = [(iq, ino) for iq, ino in pairs if lo <= 0.5 * (t[iq] + t[ino]) < hi]
        if not sub:
            continue
        dt_nK = np.array([(t[ino] - t[iq]) * T_lam * 1e9 for iq, ino in sub])
        d_dev = np.array([dev_pct[ino] - dev_pct[iq] for iq, ino in sub])
        d_cp = np.array([100.0 * (cp[ino] - cp[iq]) / cp[iq] for iq, ino in sub])
        ep = np.array([math.sqrt(sig_pct[iq] ** 2 + sig_pct[ino] ** 2) for iq, ino in sub])
        w = 1.0 / (ep ** 2)
        ew = 1.0 / math.sqrt(np.sum(w))
        wm_dev = float(np.sum(w * d_dev) / np.sum(w))
        wm_cp = float(np.sum(w * d_cp) / np.sum(w))
        pos_dt = int(np.sum(dt_nK > 0))
        print(f"  {blbl:28s} n={len(sub):3d} | dT med={np.median(dt_nK):+6.2f} nK (mean={np.mean(dt_nK):+6.2f}, >0: {pos_dt}/{len(sub)}) | "
              f"d_dev={wm_dev:+.4f}±{ew:.4f}% ({wm_dev/ew:+5.2f}s) | raw d_Cp={wm_cp:+.4f}±{ew:.4f}% ({wm_cp/ew:+5.2f}s)")
        band_summary.append({"band": blbl, "n": len(sub), "dt_median_nK": float(np.median(dt_nK)),
                             "dt_mean_nK": float(np.mean(dt_nK)), "d_dev_pct": wm_dev,
                             "d_cp_pct": wm_cp, "err_pct": ew})

    # 1b. Changepoint profile likelihood on paired raw d_Cp (t >= 1e-7)
    if len(pairs_hi) >= 10:
        pt_h = np.array([0.5 * (t[iq] + t[ino]) for iq, ino in pairs_hi])
        pd_h = np.array([100.0 * (cp[ino] - cp[iq]) / cp[iq] for iq, ino in pairs_hi])
        pe_h = np.array([math.sqrt(sig_pct[iq] ** 2 + sig_pct[ino] ** 2) for iq, ino in pairs_hi])
        mids = [math.sqrt(pt_h[k] * pt_h[k + 1]) for k in range(len(pt_h) - 1) if pt_h[k] < 1e-4]
        prof = []
        for ts in mids:
            m = pt_h < ts
            if np.sum(m) < 2: continue
            w_m = 1.0 / (pe_h[m] ** 2); s_m = float(np.sum(w_m * pd_h[m]) / np.sum(w_m))
            c2_m = float(np.sum(((pd_h - np.where(m, s_m, 0.0)) / pe_h) ** 2))
            prof.append((ts, int(np.sum(m)), s_m, c2_m))
        if prof:
            bp = min(prof, key=lambda x: x[3])
            ci = [ts for ts, _, _, c2 in prof if c2 - bp[3] <= 3.841]
            m13 = pt_h <= T_NULL2
            if np.any(m13):
                w13 = 1.0 / (pe_h[m13] ** 2); s13 = float(np.sum(w13 * pd_h[m13]) / np.sum(w13))
                c2_13 = float(np.sum(((pd_h - np.where(m13, s13, 0.0)) / pe_h) ** 2))
                print(f"  Changepoint (raw d_Cp, t>=1e-7): best t_step={bp[0]:.3e} ({bp[0]*T_lam*1e6:.2f} uK, n={bp[1]}), "
                      f"95% CI=[{min(ci)*T_lam*1e6:.2f}, {max(ci)*T_lam*1e6:.2f}] uK; 13 uK Dchi2={c2_13-bp[3]:+.2f} ({math.sqrt(max(0,c2_13-bp[3])):.2f}s)")

    # 2. Check t < 1e-7 region around 92 nK mode switch (t = 4.23e-8)
    print("\n--- 2. Residuals below t = 1e-7 around 92 nK mode switch (vs Lipa Eq. 9) ---")
    for blbl, lo, hi in [
        ("[5e-10, 9e-9)  1-19 nK", 5e-10, 9e-9),
        ("[9e-9, 3.5e-8) 20-76 nK", 9e-9, 3.5e-8),
        ("[3.5e-8, 1e-7) 76-218 nK", 3.5e-8, 1e-7),
    ]:
        m = (t >= lo) & (t < hi)
        if not np.any(m):
            continue
        w = 1.0 / (sig_pct[m] ** 2)
        ew = 1.0 / math.sqrt(np.sum(w))
        wm = float(np.sum(w * dev_pct[m]) / np.sum(w))
        print(f"  {blbl:26s} n={int(np.sum(m)):4d}: wmean vs Eq.9 = {wm:+.3f}% ± {ew:.3f}% ({wm/ew:+.2f}s)")

    # 3. Core RG fits & conditional offset-model refits (O(N) exact block whitening!)
    wq_1e6 = ((t < 1e-6) & (tag == "quiet")).astype(float) + np.where((t < 1e-7) & (tag == "single"), 0.5, 0.0)
    wn_1e6 = ((t < 1e-6) & (tag == "noisy")).astype(float) + np.where((t < 1e-7) & (tag == "single"), 0.5, 0.0)
    wq_1e6_ind = ((t < 1e-6) & (t >= 1e-7) & (tag == "quiet")).astype(float)
    wn_1e6_ind = ((t < 1e-6) & (t >= 1e-7) & (tag == "noisy")).astype(float)
    wq_13 = ((t <= T_NULL2) & (tag == "quiet")).astype(float) + np.where((t < 1e-7) & (tag == "single"), 0.5, 0.0)
    wn_13 = ((t <= T_NULL2) & (tag == "noisy")).astype(float) + np.where((t < 1e-7) & (tag == "single"), 0.5, 0.0)
    lin13 = 1.0 - t / T_NULL2
    w92 = ((t >= 9e-9) & (t < 3.5e-8)).astype(float)

    print("\n--- 3. RG & Conditional Offset-Model Refits (Delta = 0.5300) ---")
    fits_spec = [
        ("M1 Eq.(9) stat", 0.0, (), "M1_eq9", {}),
        ("M3_scalefield (2 near-lin) stat", 0.0, (), "M3_scalefield", {}),
        ("M3_all3 (3 near-lin, unconst; cf. Liu 2026)", 0.0, (), "M3_all3", {}),
        ("M3_all3 (3 near-lin, natural priors; cf. Liu)", 0.0, (), "M3_all3", {"reg_c1": 50.0, "reg_a01": 5.0, "reg_bc": 5.0}),
        ("M3 + anti-sym diff [1e-7,1e-6) + u92 (r_emp)", r_emp, [(wn_1e6_ind - wq_1e6_ind) * cp, w92 * cp], "M3_scalefield", {}),
        ("M3 + const step <13 uK (sq,sn) + u92 (r_emp)", r_emp, [wq_13 * cp, wn_13 * cp, w92 * cp], "M3_scalefield", {}),
        ("M3 + free steps <1e-6 (sq,sn) NO u92 (r_emp)", r_emp, [wq_1e6 * cp, wn_1e6 * cp], "M3_scalefield", {}),
        ("M3 + free steps <1e-6 (sq,sn) + u92 (r_emp)", r_emp, [wq_1e6 * cp, wn_1e6 * cp, w92 * cp], "M3_scalefield", {}),
        ("M3 + free steps [1e-7,1e-6) + u92 (r_emp)", r_emp, [wq_1e6_ind * cp, wn_1e6_ind * cp, w92 * cp], "M3_scalefield", {}),
        ("M3 + 5-nuis <13 uK tilt + u92 [archival]", r_emp, [wq_13 * cp, wq_13 * lin13 * cp, wn_13 * cp, wn_13 * lin13 * cp, w92 * cp], "M3_scalefield", {}),
    ]
    fit_results = []
    for name, rp, cols, mode, kw in fits_spec:
        c_p = pairs_hi if rp > 0 else ()
        o = fit_profile(t, cp, sig, c_p, rp, cols, mode=mode, **kw)
        oxy = fit_profile(t, cp, sig, c_p, rp, cols, mode=mode, fixed_alpha=ALPHA_XY, **kw)
        ocb = fit_profile(t, cp, sig, c_p, rp, cols, mode=mode, fixed_alpha=ALPHA_CB, **kw)
        c2r = o["chi2_data"] / o["dof"]
        zxy = math.sqrt(max(0.0, (oxy["chi2"] - o["chi2"]) / c2r))
        zcb = math.sqrt(max(0.0, (ocb["chi2"] - o["chi2"]) / c2r))
        print(f"  {name:46s} | a={o['alpha']:+.5f}±{o['err_scaled']:.5f} | c2/dof={o['chi2_data']:6.1f}/{o['dof']:4d}({c2r:.2f}) | "
              f"z(-0.01515)={zxy:4.2f}s | z(-0.01525)={zcb:4.2f}s")
        fit_results.append({
            "model": name, "alpha": o["alpha"], "err_scaled": o["err_scaled"],
            "chi2": o["chi2_data"], "dof": o["dof"], "z_xy_01515": zxy, "z_cb_01525": zcb
        })

    # 4. Subset & leave-band-out checks (cf. Liu 2026 & channel separation)
    print("\n--- 4. Leave-Band-Out & Uncertainty-Ranked Subset Checks (M3_scalefield) ---")
    subset_specs = [
        ("Drop ONLY [1e-7, 1e-6)", ~((t >= 1e-7) & (t < 1e-6))),
        ("t >= 1e-6 (both channels)", t >= 1e-6),
        ("Quieter-quoted + singles (t >= 1e-7)", (t >= 1e-7) & (tag != "noisy")),
        ("Noisier-quoted + singles (t >= 1e-7)", (t >= 1e-7) & (tag != "quiet")),
    ]
    for sname, smask in subset_specs:
        if int(np.sum(smask)) < 15:
            continue
        o = fit_profile(t[smask], cp[smask], sig[smask], mode="M3_scalefield")
        oxy = fit_profile(t[smask], cp[smask], sig[smask], mode="M3_scalefield", fixed_alpha=ALPHA_XY)
        ocb = fit_profile(t[smask], cp[smask], sig[smask], mode="M3_scalefield", fixed_alpha=ALPHA_CB)
        c2r = o["chi2_data"] / o["dof"]
        zxy = math.sqrt(max(0.0, (oxy["chi2"] - o["chi2"]) / c2r))
        zcb = math.sqrt(max(0.0, (ocb["chi2"] - o["chi2"]) / c2r))
        print(f"  {sname:40s} (N={int(np.sum(smask)):4d}) | a={o['alpha']:+.5f}±{o['err_scaled']:.5f} | "
              f"c2/dof={o['chi2_data']:6.1f}/{o['dof']:4d}({c2r:.2f}) | z(-0.01515)={zxy:4.2f}s | z(-0.01525)={zcb:4.2f}s")
        fit_results.append({
            "model": f"Subset: {sname}", "N": int(np.sum(smask)), "alpha": o["alpha"], "err_scaled": o["err_scaled"],
            "chi2": o["chi2_data"], "dof": o["dof"], "z_xy_01515": zxy, "z_cb_01525": zcb
        })

    print(f"Elapsed: {time.perf_counter() - t0_wall:.2f}s")
    return {"label": label, "N": N, "n_pairs": len(pairs), "r_emp": r_emp,
            "bands": band_summary, "fits": fit_results}


def run_self_test():
    """Validate O(N) whitening vs dense Cholesky, EPS 190-pt dataset, and 1,600-pt synthetic unbinned EPAPS table."""
    from analysis_fits_and_leverage import t_all, cp_all, sig_all
    # 1. Exact algebraic check: O(N) whiten_2x2 vs dense np.linalg.inv(np.linalg.cholesky(C))
    pairs_chk, _ = pair_neighbours(t_all, cp_all, sig_all)
    pairs_hi_chk = [(iq, ino) for iq, ino in pairs_chk if 0.5 * (t_all[iq] + t_all[ino]) >= 1e-7]
    r_test = 0.3751
    C_dense = np.diag(sig_all ** 2)
    for iq, ino in pairs_hi_chk:
        C_dense[iq, ino] = C_dense[ino, iq] = r_test * sig_all[iq] * sig_all[ino]
    L_dense = np.linalg.cholesky(C_dense)
    w_dense = np.linalg.solve(L_dense, cp_all)
    w_fast = whiten_2x2(cp_all, sig_all, pairs_hi_chk, r_test)
    # Compare quadratic form y^T C^-1 y (invariant to pair index order iq < ino vs iq > ino)
    q_err = abs(float(np.sum(w_dense ** 2) - np.sum(w_fast ** 2))) / float(np.sum(w_dense ** 2))
    assert q_err < 1e-13, f"2x2 whitening quadratic-form mismatch: {q_err}"
    print(f"O(N) 2x2 whitening algebraic check vs dense Cholesky: rel_err(y^T C^-1 y) = {q_err:.2e} (PASS)")

    res_eps = analyze_dataset(t_all, cp_all, sig_all, label="190-pt EPS self-test")

    # 2. Realistic 1,600-point synthetic unbinned table (1,450 unpaired dense pts at t < 1e-7 + 75 pairs at t >= 1e-7)
    rng = np.random.default_rng(7)
    al, Am, Bm, ac, a01, bc = -0.01515, 5.8282, 396.59, -0.0530, 1.2697, -1.0284
    def c_true(tv):
        return (Am / al) * (tv ** (-al)) * (1.0 + ac * (tv ** DELTA_MC) + a01 * tv + bc * (tv ** (2 * DELTA_MC))) + Bm
    t_syn, cp_syn, sig_syn = [], [], []
    t_unb = np.geomspace(6e-10, 9.8e-8, 1450)
    for tv in t_unb:
        s_frac = min(0.25, 0.002 * ((1e-7 / tv) ** 0.7))
        bump = 0.008 if (9e-9 <= tv < 3.5e-8) else 0.0
        cv = c_true(tv) * (1.0 + bump + rng.normal(0.0, s_frac))
        t_syn.append(tv); cp_syn.append(cv); sig_syn.append(cv * s_frac)
    for tv in np.geomspace(1.05e-7, 8e-3, 75):
        sq = 0.0004 if tv < 1e-5 else 0.0001
        sn = 1.15 * sq
        tq = tv
        tn = tv + (6.5e-9 / T_LAM_DEFAULT if tv < 3e-5 else 0.0)
        cq = c_true(tq) * (1.0 + rng.normal(0.0, sq))
        bias = 0.0011 if tv < 1e-6 else 0.0
        cn = c_true(tq) * (1.0 + bias + rng.normal(0.0, sn))
        t_syn.extend([tq, tn]); cp_syn.extend([cq, cn]); sig_syn.extend([cq * sq, cn * sn])
    idx = np.argsort(t_syn)
    res_syn = analyze_dataset(np.array(t_syn)[idx], np.array(cp_syn)[idx], np.array(sig_syn)[idx],
                              label="Synthetic 1,600-pt unbinned EPAPS benchmark")
    assert res_syn["n_pairs"] == 75, f"Isolation filter should reject unpaired t<1e-7 points, got {res_syn['n_pairs']} pairs"
    print("Isolation filter verified: 0 false pairs among 1,450 dense unpaired t < 1e-7 points (PASS)")
    return {"eps_self_test": res_eps, "synthetic_1600_self_test": res_syn}


def main():
    ap = argparse.ArgumentParser(description="Refit Lipa et al. (2003) 3-column raw EPAPS flight table.")
    ap.add_argument("table", nargs="?", help="Path to 3-column EPAPS table (temperature, Cp, sigma_Cp)")
    ap.add_argument("--col-format", default="auto", choices=["auto", "t", "dT_K", "dT_mK", "dT_uK", "T_K"])
    ap.add_argument("--sig-format", default="abs", choices=["abs", "rel", "pct"], help="Column 3 units: abs J/(mol K) [default], rel, or pct")
    ap.add_argument("--block", default="largest", help="Numeric block to load: 'largest' (default, excludes appended Fig. 15 binned table), 'all', or 0-based index")
    ap.add_argument("--Tlam", type=float, default=T_LAM_DEFAULT)
    ap.add_argument("--out", help="Optional JSON output path")
    ap.add_argument("--self-test", action="store_true", help="Run validation on EPS table and 1,600-pt synthetic table")
    args = ap.parse_args()

    if args.self_test:
        out = run_self_test()
    elif args.table:
        t, cp, sig, fmt, blk_info = load_3col_table(
            args.table, col_format=args.col_format, sig_format=args.sig_format, block=args.block, T_lam=args.Tlam
        )
        print(f"Loaded {len(t)} below-T_lambda rows from {args.table} (col_format={fmt}, sig_format={args.sig_format}, selected={args.block})")
        for bi, (bn, bmin, bmax) in enumerate(blk_info):
            print(f"  Block {bi}: {bn:5d} rows, col1 in [{bmin:.6g}, {bmax:.6g}]")
        out = analyze_dataset(t, cp, sig, label=os.path.basename(args.table), T_lam=args.Tlam)
    else:
        ap.print_help()
        sys.exit(1)

    if args.out:
        with open(args.out, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Wrote JSON output to {args.out}")


if __name__ == "__main__":
    main()
