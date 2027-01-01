#!/usr/bin/env python3
"""
Rigorous spatial-concentration, marker-count convergence, uncertainty,
and like-for-like bulk-TQ comparison analysis for PC-011271.

Implements:
  - Exact wall polygon geometry & surface-area integration matching alpha_tq.cpp
  - Both original (s_wall, phi) grids (36x18, 72x36, 144x72) and exact
    equal-area physical grids (A = 1.00 m^2, 0.25 m^2, 0.10 m^2)
  - Half-bin alignment shift sensitivity (4 shifts)
  - Nested N-convergence with peak-bin marker counts k_peak and exact MC SE
  - Split-half cross-validated unbiased peak estimator (eliminating winner's curse)
  - Non-parametric bootstrap 95% CI and bias diagnostic
  - Like-for-like average-to-average, peak-to-peak (same-field, same-bin
    conductive bulk-TQ proxy), co-located bin, and mitigated radiative FW comparisons
"""
import json, math, os
import numpy as np
import pandas as pd

QE = 1.602176634e-19
TWOPI = 2.0 * math.pi


class WallGeom:
    def __init__(self, eq_meta_path):
        with open(eq_meta_path) as f:
            self.eq = json.load(f)
        wp = np.array(self.eq["wall_pts"], dtype=float)
        nw = len(wp)
        self.segs = []
        s0 = 0.0
        S0 = 0.0
        self.area_by_tag = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0}
        for k in range(nw):
            j = (k + 1) % nw
            r0, z0, tg = wp[k, 0], wp[k, 1], int(wp[k, 2])
            r1, z1 = wp[j, 0], wp[j, 1]
            ds = math.hypot(r1 - r0, z1 - z0)
            dS = TWOPI * 0.5 * (r0 + r1) * ds
            self.segs.append((r0, z0, r1, z1, ds, s0, S0, dS, tg))
            s0 += ds
            S0 += dS
            self.area_by_tag[tg] += dS
        self.L_wall = s0
        self.A_tot = S0
        self.A_fw = self.area_by_tag[0] + self.area_by_tag[1] + self.area_by_tag[2]
        self.A_div = self.area_by_tag[3]
        self._s0_arr = np.array([seg[5] for seg in self.segs])
        self._S0_arr = np.array([seg[6] for seg in self.segs])
        self._ds_arr = np.array([seg[4] for seg in self.segs])
        self._r0_arr = np.array([seg[0] for seg in self.segs])
        self._r1_arr = np.array([seg[2] for seg in self.segs])
        self._tg_arr = np.array([seg[8] for seg in self.segs], dtype=int)

    def s_to_cum_area(self, s_arr):
        """Exact monotone map s_wall in [0, L_wall] -> cumulative surface area S in [0, A_tot]."""
        s = np.clip(np.asarray(s_arr, dtype=float), 0.0, self.L_wall - 1e-12)
        idx = np.searchsorted(self._s0_arr, s, side="right") - 1
        idx = np.clip(idx, 0, len(self.segs) - 1)
        f = np.clip((s - self._s0_arr[idx]) / self._ds_arr[idx], 0.0, 1.0)
        r0 = self._r0_arr[idx]
        r1 = self._r1_arr[idx]
        dS_part = TWOPI * (r0 * f + 0.5 * (r1 - r0) * f * f) * self._ds_arr[idx]
        return np.clip(self._S0_arr[idx] + dS_part, 0.0, self.A_tot - 1e-12)

    def bin_areas_sphi(self, ns, np_, shift_s=0.0):
        """Exact 3D surface area [m^2] of each (ib, jb) bin on uniform (s_wall, phi) grid."""
        areas = np.zeros(ns, dtype=float)
        nsub = 16
        for r0, z0, r1, z1, ds, s0, S0, dS, tg in self.segs:
            for q in range(nsub):
                f = (q + 0.5) / nsub
                s_loc = s0 + f * ds
                R_loc = r0 + f * (r1 - r0)
                u = (s_loc / self.L_wall * ns + shift_s) % ns
                ib = min(ns - 1, int(u))
                areas[ib] += TWOPI * R_loc * (ds / nsub) / np_
        return areas

    def bin_tags_sphi(self, ns, shift_s=0.0):
        """Region tag at midpoint of each poloidal bin on (s_wall, phi) grid."""
        tags = np.zeros(ns, dtype=int)
        for ib in range(ns):
            s_mid = (((ib + 0.5 - shift_s) % ns) / ns) * self.L_wall
            idx = min(len(self.segs) - 1, max(0, int(np.searchsorted(self._s0_arr, s_mid, side="right") - 1)))
            tags[ib] = self._tg_arr[idx]
        return tags

    def bin_tags_ea(self, ns, shift_s=0.0):
        """Region tag at midpoint of each equal-area poloidal ring."""
        tags = np.zeros(ns, dtype=int)
        for ib in range(ns):
            S_mid = (((ib + 0.5 - shift_s) % ns) / ns) * self.A_tot
            idx = min(len(self.segs) - 1, max(0, int(np.searchsorted(self._S0_arr, S_mid, side="right") - 1)))
            tags[ib] = self._tg_arr[idx]
        return tags


# Standard + Equal-area grid specifications
GRID_SPECS = {
    "36x18":     dict(mode="sphi", ns=36,  np=18, label="36x18 (s,phi; mean 1.25 m^2)"),
    "72x36":     dict(mode="sphi", ns=72,  np=36, label="72x36 (s,phi; mean 0.31 m^2)"),
    "144x72":    dict(mode="sphi", ns=144, np=72, label="144x72 (s,phi; mean 0.078 m^2)"),
    "ea_1.0m2":  dict(mode="ea",   ns=30,  np=27, label="Equal-area 1.00 m^2 (30x27, FW panel scale)"),
    "ea_0.25m2": dict(mode="ea",   ns=60,  np=54, label="Equal-area 0.25 m^2 (60x54, sub-panel scale)"),
    "ea_0.10m2": dict(mode="ea",   ns=90,  np=90, label="Equal-area 0.10 m^2 (90x90, near FLR floor)"),
}


def load_pooled_batches(data_dir, case_names):
    """
    Load and pool one or more independent marker batches (identical physics,
    disjoint marker seeds) into a unified hit table with exact energy weights [MJ].
    """
    summaries = []
    dfs = []
    e_mj_list = []
    N_tot = 0
    W_loss_num = 0.0
    W_init_num = 0.0
    fE_loss_num = 0.0
    fN_loss_num = 0.0
    reg_num = {k: 0.0 for k in ["OUTBOARD_FW", "TOP_FW", "INBOARD_FW", "DIVERTOR"]}

    for name in case_names:
        sp = os.path.join(data_dir, f"{name}_summary.json")
        hp = os.path.join(data_dir, f"{name}_hits.csv")
        if not (os.path.exists(sp) and os.path.exists(hp)):
            return None
        with open(sp) as f:
            d = json.load(f)
        df = pd.read_csv(hp)
        Nb = int(d["N_particles"])
        summaries.append(d)
        N_tot += Nb
        W_loss_num += Nb * d["W_loss_MJ"]
        W_init_num += Nb * d["W_init_run_MJ"]
        fE_loss_num += Nb * d["fE_loss"]
        fN_loss_num += Nb * d["fN_loss"]
        for k in reg_num:
            reg_num[k] += Nb * d["fE_regions"][k]
        # Exact physical MJ per MeV-marker inside batch b:
        sum_e_mev = float(df["E_MeV"].sum()) if len(df) > 0 else 1.0
        scale_b = (d["W_loss_MJ"] / sum_e_mev) if len(df) > 0 else 0.0
        dfs.append(df)
        e_mj_list.append(df["E_MeV"].values * scale_b * Nb)  # divide by N_tot below

    hits_all = pd.concat(dfs, ignore_index=True)
    E_MJ = np.concatenate(e_mj_list) / float(N_tot) if len(hits_all) > 0 else np.array([])
    meta = dict(
        cases=list(case_names),
        N_tot=N_tot,
        n_hits=len(hits_all),
        W_loss_MJ=W_loss_num / N_tot,
        W_init_MJ=W_init_num / N_tot,
        W_alpha_inventory_MJ=summaries[0]["W_alpha_inventory_MJ"],
        W_th_MJ=summaries[0]["W_th_MJ"],
        fE_loss=fE_loss_num / N_tot,
        fN_loss=fN_loss_num / N_tot,
        fE_regions={k: reg_num[k] / N_tot for k in reg_num},
        bulk_thermal=bool(summaries[0].get("bulk_thermal", False)),
        phase_seed=summaries[0]["phase_seed"],
        topo=summaries[0]["topo"],
        dB_rms=summaries[0]["dB_rms"],
    )
    # Binomial SE on fE_loss
    se_n = math.sqrt(max(meta["fN_loss"] * (1.0 - meta["fN_loss"]), 0.0) / max(N_tot, 1))
    meta["fE_se"] = se_n * (meta["fE_loss"] / max(meta["fN_loss"], 1e-9)) if meta["fN_loss"] > 0 else 0.0
    return meta, hits_all, E_MJ


def bin_hits(hits_df, E_MJ, geom, spec_key, shift=(0.0, 0.0)):
    """Bin hits onto specified grid with optional fractional bin shift (shift_s, shift_p)."""
    spec = GRID_SPECS[spec_key]
    ns, np_ = spec["ns"], spec["np"]
    sh_s, sh_p = shift
    if spec["mode"] == "sphi":
        areas_1d = geom.bin_areas_sphi(ns, np_, shift_s=sh_s)
        tags_1d = geom.bin_tags_sphi(ns, shift_s=sh_s)
        u_s = (hits_df["s_wall"].values / geom.L_wall * ns + sh_s) % ns
    else:
        areas_1d = np.full(ns, geom.A_tot / (ns * np_), dtype=float)
        tags_1d = geom.bin_tags_ea(ns, shift_s=sh_s)
        S_vals = geom.s_to_cum_area(hits_df["s_wall"].values)
        u_s = (S_vals / geom.A_tot * ns + sh_s) % ns
    u_p = (hits_df["phi"].values / TWOPI * np_ + sh_p) % np_
    ibs = np.minimum(ns - 1, u_s.astype(int))
    jbs = np.minimum(np_ - 1, u_p.astype(int))
    flat = ibs * np_ + jbs
    nbin = ns * np_
    e_sum = np.bincount(flat, weights=E_MJ, minlength=nbin).reshape(ns, np_)
    e_sq  = np.bincount(flat, weights=E_MJ * E_MJ, minlength=nbin).reshape(ns, np_)
    cnt   = np.bincount(flat, minlength=nbin).reshape(ns, np_)
    area_2d = np.broadcast_to(areas_1d[:, None], (ns, np_)).copy()
    u = e_sum / area_2d
    u_se = np.sqrt(e_sq) / area_2d
    return dict(u=u, u_se=u_se, cnt=cnt, area_2d=area_2d, tags_1d=tags_1d, ibs=ibs, jbs=jbs, flat=flat)


def summarize_grid(meta, hits_df, E_MJ, geom, spec_key, shift=(0.0, 0.0)):
    b = bin_hits(hits_df, E_MJ, geom, spec_key, shift=shift)
    u, u_se, cnt, area_2d, tags_1d = b["u"], b["u_se"], b["cnt"], b["area_2d"], b["tags_1d"]
    ib, jb = np.unravel_index(int(np.argmax(u)), u.shape)
    u_pk = float(u[ib, jb])
    u_pk_se = float(u_se[ib, jb])
    k_pk = int(cnt[ib, jb])
    A_pk = float(area_2d[ib, jb])
    tg_pk = int(tags_1d[ib])
    # Main-chamber FW peak (tag != 3)
    fw_mask = (tags_1d != 3)[:, None]
    u_fw_only = np.where(fw_mask, u, -1.0)
    ib_fw, jb_fw = np.unravel_index(int(np.argmax(u_fw_only)), u.shape)
    u_pk_fw = float(u[ib_fw, jb_fw])
    u_pk_fw_se = float(u_se[ib_fw, jb_fw])
    k_pk_fw = int(cnt[ib_fw, jb_fw])

    u_mean_all = meta["W_loss_MJ"] / geom.A_tot
    fw_frac = (meta["fE_regions"]["OUTBOARD_FW"] + meta["fE_regions"]["TOP_FW"] + meta["fE_regions"]["INBOARD_FW"]) / max(meta["fE_loss"], 1e-12)
    W_fw_MJ = meta["W_loss_MJ"] * fw_frac
    u_mean_fw = W_fw_MJ / geom.A_fw

    wet10 = float(area_2d[u >= 0.10 * u_pk].sum()) if u_pk > 0 else 0.0
    wet50 = float(area_2d[u >= 0.50 * u_pk].sum()) if u_pk > 0 else 0.0
    # Mean R, Z of hits in peak bin
    in_pk = (b["ibs"] == ib) & (b["jbs"] == jb)
    R_pk = float(hits_df["R"].values[in_pk].mean()) if in_pk.any() else float("nan")
    Z_pk = float(hits_df["Z"].values[in_pk].mean()) if in_pk.any() else float("nan")
    return dict(
        grid=spec_key, shift=list(shift),
        N_tot=meta["N_tot"], n_hits=meta["n_hits"],
        u_mean_all=u_mean_all, u_mean_fw=u_mean_fw,
        u_peak=u_pk, u_peak_se=u_pk_se, k_peak=k_pk,
        A_peak_m2=A_pk, A_bin_mean_m2=float(area_2d.mean()),
        A_bin_min_m2=float(area_2d.min()), A_bin_max_m2=float(area_2d.max()),
        peak_ij=[int(ib), int(jb)], peak_tag=tg_pk, peak_R=R_pk, peak_Z=Z_pk,
        u_peak_fw=u_pk_fw, u_peak_fw_se=u_pk_fw_se, k_peak_fw=k_pk_fw,
        PF_all=u_pk / max(u_mean_all, 1e-12),
        PF_fw=u_pk_fw / max(u_mean_fw, 1e-12),
        wetted_10pct_m2=wet10, wetted_50pct_m2=wet50,
    )


def split_half_cv(data_dir, names_A, names_B, geom, spec_key):
    """Unbiased cross-validated peak fluence across two independent halves."""
    pA = load_pooled_batches(data_dir, names_A)
    pB = load_pooled_batches(data_dir, names_B)
    if pA is None or pB is None:
        return None
    mA, hA, eA = pA
    mB, hB, eB = pB
    bA = bin_hits(hA, eA, geom, spec_key)
    bB = bin_hits(hB, eB, geom, spec_key)
    ijA = np.unravel_index(int(np.argmax(bA["u"])), bA["u"].shape)
    ijB = np.unravel_index(int(np.argmax(bB["u"])), bB["u"].shape)
    uA_pk, uB_pk = float(bA["u"][ijA]), float(bB["u"][ijB])
    uB_at_A, seB_at_A = float(bB["u"][ijA]), float(bB["u_se"][ijA])
    uA_at_B, seA_at_B = float(bA["u"][ijB]), float(bA["u_se"][ijB])
    u_cv = 0.5 * (uB_at_A + uA_at_B)
    u_cv_se = 0.5 * math.sqrt(seB_at_A**2 + seA_at_B**2)
    # Pooled raw max for direct bias comparison
    pAB = load_pooled_batches(data_dir, list(names_A) + list(names_B))
    sAB = summarize_grid(pAB[0], pAB[1], pAB[2], geom, spec_key)
    bias_rel = (sAB["u_peak"] - u_cv) / max(u_cv, 1e-12)
    return dict(
        grid=spec_key,
        N_half=mA["N_tot"], N_tot=sAB["N_tot"],
        ij_A=[int(ijA[0]), int(ijA[1])], ij_B=[int(ijB[0]), int(ijB[1])],
        same_bin=(ijA == ijB),
        u_halfA_peak=uA_pk, u_halfB_peak=uB_pk,
        u_B_at_A=uB_at_A, u_A_at_B=uA_at_B,
        u_cv=u_cv, u_cv_se=u_cv_se,
        u_pooled_raw=sAB["u_peak"], u_pooled_se=sAB["u_peak_se"],
        k_pooled=sAB["k_peak"], A_peak_m2=sAB["A_peak_m2"],
        raw_minus_cv_pct=bias_rel * 100.0,
    )


def bootstrap_peak(meta, hits_df, E_MJ, geom, spec_key, n_boot=1000, seed=2026):
    """Non-parametric marker-level bootstrap for max bin fluence & 95% CI."""
    b = bin_hits(hits_df, E_MJ, geom, spec_key)
    ns, np_ = b["u"].shape
    nbin = ns * np_
    inv_area = (1.0 / b["area_2d"]).ravel()
    flat = b["flat"]
    n_hits = len(E_MJ)
    N_tot = meta["N_tot"]
    p_hit = n_hits / float(N_tot)
    u_raw = float(b["u"].max())

    rng = np.random.default_rng(seed)
    peaks = np.empty(n_boot, dtype=float)
    for k in range(n_boot):
        nh_star = int(rng.binomial(N_tot, p_hit))
        if nh_star == 0:
            peaks[k] = 0.0
            continue
        idx = rng.integers(0, n_hits, size=nh_star)
        e_b = np.bincount(flat[idx], weights=E_MJ[idx], minlength=nbin)
        peaks[k] = float((e_b * inv_area).max())
    boot_mean = float(peaks.mean())
    boot_sd = float(peaks.std(ddof=1))
    q025, q50, q975 = [float(x) for x in np.percentile(peaks, [2.5, 50.0, 97.5])]
    return dict(
        grid=spec_key, n_boot=n_boot, u_raw=u_raw,
        boot_mean=boot_mean, boot_sd=boot_sd,
        ci95_lo=q025, boot_median=q50, ci95_hi=q975,
        boot_bias=boot_mean - u_raw,
        u_boot_debiased=max(0.0, 2.0 * u_raw - boot_mean),
    )


def shift_sensitivity(meta, hits_df, E_MJ, geom, spec_key):
    """Evaluate 4 half-bin shifts (0,0), (0.5,0), (0,0.5), (0.5,0.5) to bound bin-alignment effect."""
    vals = []
    for sh in [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]:
        s = summarize_grid(meta, hits_df, E_MJ, geom, spec_key, shift=sh)
        vals.append(dict(shift=list(sh), u_peak=s["u_peak"], u_peak_se=s["u_peak_se"],
                         k_peak=s["k_peak"], A_peak_m2=s["A_peak_m2"]))
    us = [v["u_peak"] for v in vals]
    return dict(grid=spec_key, shifts=vals, u_min=min(us), u_max=max(us), u_mean=float(np.mean(us)))


def like_for_like_bulk_comparison(alpha_pack, bulk_pack, geom, spec_key):
    """
    Direct like-for-like comparison between fusion alphas and the same-field,
    same-bin conductive bulk-TQ proxy (plus mitigated radiative FW benchmark).
    """
    mA, hA, eA = alpha_pack
    mB, hB, eB = bulk_pack
    bA = bin_hits(hA, eA, geom, spec_key)
    bB = bin_hits(hB, eB, geom, spec_key)
    uA, seA, cntA = bA["u"], bA["u_se"], bA["cnt"]
    uB, seB, cntB = bB["u"], bB["u_se"], bB["cnt"]

    ijA = np.unravel_index(int(np.argmax(uA)), uA.shape)
    ijB = np.unravel_index(int(np.argmax(uB)), uB.shape)

    uA_pk, seA_pk = float(uA[ijA]), float(seA[ijA])
    uB_pk, seB_pk = float(uB[ijB]), float(seB[ijB])
    uB_at_A, seB_at_A = float(uB[ijA]), float(seB[ijA])
    uA_at_B, seA_at_B = float(uA[ijB]), float(seA[ijB])

    # Combined peak for f_cond = 1.0 (unmitigated) and f_cond = 0.10 (90% radiated)
    comb100 = uA + uB
    comb10  = uA + 0.10 * uB
    u_comb100_pk = float(comb100.max())
    u_comb10_pk  = float(comb10.max())

    # Averages
    W_th = mA["W_th_MJ"]
    u_th_avg_all = W_th / geom.A_tot
    u_th_avg_fw  = W_th / geom.A_fw
    u_rad90_avg_fw = 0.90 * W_th / geom.A_fw
    uA_avg_all = mA["W_loss_MJ"] / geom.A_tot
    fw_frac_A = (mA["fE_regions"]["OUTBOARD_FW"] + mA["fE_regions"]["TOP_FW"] + mA["fE_regions"]["INBOARD_FW"]) / max(mA["fE_loss"], 1e-12)
    uA_avg_fw = (mA["W_loss_MJ"] * fw_frac_A) / geom.A_fw
    uB_avg_all = mB["W_loss_MJ"] / geom.A_tot

    return dict(
        grid=spec_key,
        A_peak_alpha_m2=float(bA["area_2d"][ijA]),
        A_peak_bulk_m2=float(bB["area_2d"][ijB]),
        # Average-to-average
        u_alpha_avg_all=uA_avg_all,
        u_th_avg_all=u_th_avg_all,
        u_bulk_cond_avg_all=uB_avg_all,
        avg_ratio_vs_Wth_pct=100.0 * uA_avg_all / u_th_avg_all,
        avg_ratio_vs_bulk_cond_pct=100.0 * uA_avg_all / max(uB_avg_all, 1e-12),
        u_alpha_avg_fw=uA_avg_fw,
        u_th_avg_fw=u_th_avg_fw,
        u_rad90_avg_fw=u_rad90_avg_fw,
        avg_fw_ratio_vs_Wth_pct=100.0 * uA_avg_fw / u_th_avg_fw,
        # Peak-to-peak same bins
        alpha_peak_ij=[int(ijA[0]), int(ijA[1])],
        alpha_peak_tag=int(bA["tags_1d"][ijA[0]]),
        alpha_peak=uA_pk, alpha_peak_se=seA_pk, alpha_peak_k=int(cntA[ijA]),
        bulk_peak_ij=[int(ijB[0]), int(ijB[1])],
        bulk_peak_tag=int(bB["tags_1d"][ijB[0]]),
        bulk_cond_peak=uB_pk, bulk_cond_peak_se=seB_pk, bulk_cond_peak_k=int(cntB[ijB]),
        peak_ratio_alpha_over_bulk_cond_pct=100.0 * uA_pk / max(uB_pk, 1e-12),
        # Co-located
        bulk_cond_at_alpha_peak=uB_at_A, bulk_cond_at_alpha_peak_se=seB_at_A,
        alpha_at_bulk_peak=uA_at_B, alpha_at_bulk_peak_se=seA_at_B,
        coloc_ratio_at_alpha_peak_pct=100.0 * uA_pk / max(uB_at_A, 1e-12) if uB_at_A > 1e-9 else float("inf"),
        combined_unmit_peak=u_comb100_pk,
        combined_unmit_increment_pct=100.0 * (u_comb100_pk - uB_pk) / max(uB_pk, 1e-12),
        # Mitigated 90% radiative + 10% conductive residual
        bulk_cond10_peak=0.10 * uB_pk,
        peak_ratio_alpha_over_bulk_cond10_pct=100.0 * uA_pk / max(0.10 * uB_pk, 1e-12),
        combined_cond10_peak=u_comb10_pk,
        combined_cond10_increment_pct=100.0 * (u_comb10_pk - 0.10 * uB_pk) / max(0.10 * uB_pk, 1e-12),
        bulk_rad90_peak_PF1p5=1.5 * u_rad90_avg_fw,
        bulk_rad90_peak_PF2p0=2.0 * u_rad90_avg_fw,
        bulk_rad90_peak_PF2p5=2.5 * u_rad90_avg_fw,
        peak_ratio_alpha_over_rad90_PF1p5_pct=100.0 * uA_pk / (1.5 * u_rad90_avg_fw),
        peak_ratio_alpha_over_rad90_PF2p0_pct=100.0 * uA_pk / (2.0 * u_rad90_avg_fw),
        peak_ratio_alpha_over_rad90_PF2p5_pct=100.0 * uA_pk / (2.5 * u_rad90_avg_fw),
        # Spatial correlation across wetted bins
        pearson_r=float(np.corrcoef(uA.ravel(), uB.ravel())[0, 1]),
    )


def continuous_disk_and_ribbon_analysis(data_dir, names_A, names_B, bulk_names, geom):
    """
    Grid-free 3D continuous circular-patch (disk) peak fluence with exact wall
    surface area quadrature, unbiased split-half CV, like-for-like same-disk
    bulk proxy comparison, and physical strike-ribbon poloidal widths.
    """
    pA = load_pooled_batches(data_dir, names_A)
    pB = load_pooled_batches(data_dir, names_B)
    pAB = load_pooled_batches(data_dir, list(names_A) + list(names_B))
    pBlk = load_pooled_batches(data_dir, bulk_names)
    if not (pA and pB and pAB and pBlk):
        return None
    m1, h1, e1 = pA
    m2, h2, e2 = pB
    mF, hF, eF = pAB
    mK, hK, eK = pBlk

    # Fine 3D quadrature on exact axisymmetric wall (ds ~ 2.5 cm, dphi = 0.5 deg -> ~5 cm max)
    s_pts, R_pts, Z_pts, ds_pts = [], [], [], []
    for r0, z0, r1, z1, ds, s0, S0, dS, tg in geom.segs:
        n_sub = max(2, int(round(ds / 0.025)))
        for q in range(n_sub):
            f = (q + 0.5) / n_sub
            s_pts.append(s0 + f * ds)
            R_pts.append(r0 + f * (r1 - r0))
            Z_pts.append(z0 + f * (z1 - z0))
            ds_pts.append(ds / n_sub)
    s_pts, R_pts, Z_pts, ds_pts = map(np.array, (s_pts, R_pts, Z_pts, ds_pts))
    n_phi_q = 720
    dphi_q = TWOPI / n_phi_q
    phi_q = (np.arange(n_phi_q) + 0.5) * dphi_q
    cos_p, sin_p = np.cos(phi_q), np.sin(phi_q)

    def exact_disk_area(cx, cy, cz, r_disk):
        # Fast cylindrical pre-filter in (R, Z) before toroidal expansion
        r2 = r_disk * r_disk
        rc = math.hypot(cx, cy)
        # Keep only poloidal rings within r_disk in (R, Z)
        dz2 = (Z_pts - cz) ** 2
        dr_min2 = (R_pts - rc) ** 2
        rmask = (dz2 + dr_min2) <= r2
        if not rmask.any():
            return 0.0
        Rs = R_pts[rmask]; Zs = Z_pts[rmask]; dss = ds_pts[rmask]
        # 2D broadcast (n_rings_local, n_phi_q)
        X = Rs[:, None] * cos_p[None, :]
        Y = Rs[:, None] * sin_p[None, :]
        d2 = (X - cx)**2 + (Y - cy)**2 + (Zs[:, None] - cz)**2
        cnt_p = (d2 <= r2).sum(axis=1)
        return float(np.sum(Rs * dss * dphi_q * cnt_p))

    def hit_xyz(h):
        R, P, Z = h["R"].values, h["phi"].values, h["Z"].values
        return R * np.cos(P), R * np.sin(P), Z

    hxF, hyF, hzF = hit_xyz(hF)
    hx1, hy1, hz1 = hit_xyz(h1)
    hx2, hy2, hz2 = hit_xyz(h2)
    hxK, hyK, hzK = hit_xyz(hK)

    def eval_at(cx, cy, cz, r_disk, hx, hy, hz, e_mj):
        area = exact_disk_area(cx, cy, cz, r_disk)
        d2 = (hx - cx)**2 + (hy - cy)**2 + (hz - cz)**2
        mask = d2 <= (r_disk * r_disk)
        k = int(mask.sum())
        u = float(e_mj[mask].sum()) / area if area > 0 else 0.0
        use = float(np.sqrt((e_mj[mask]**2).sum())) / area if area > 0 else 0.0
        return u, use, k, area

    def find_peak(h, hx, hy, hz, e_mj, r_disk):
        s = h["s_wall"].values; p = h["phi"].values
        ib = np.minimum(71, (s / geom.L_wall * 72).astype(int))
        jb = np.minimum(35, (p / TWOPI * 36).astype(int))
        flat = ib * 36 + jb
        top_bins = np.argsort(np.bincount(flat, minlength=72*36))[-20:]
        cand = np.where(np.isin(flat, top_bins))[0]
        if len(cand) > 300:
            cand = cand[::max(1, len(cand)//300)]
        r2 = r_disk * r_disk
        es = np.empty(len(cand))
        for ci, idx in enumerate(cand):
            d2 = (hx - hx[idx])**2 + (hy - hy[idx])**2 + (hz - hz[idx])**2
            es[ci] = e_mj[d2 <= r2].sum()
        top_c = cand[np.argsort(es)[-15:]]
        best = (-1.0, 0.0, 0, 0.0, None)
        for idx in top_c:
            cx, cy, cz = float(hx[idx]), float(hy[idx]), float(hz[idx])
            u, use, k, area = eval_at(cx, cy, cz, r_disk, hx, hy, hz, e_mj)
            if u > best[0]:
                best = (u, use, k, area, (cx, cy, cz, float(h["R"].iloc[idx]), float(h["Z"].iloc[idx]), float(h["phi"].iloc[idx]), int(h["tag"].iloc[idx])))
        return best

    disks = []
    for A_nom in [1.00, 0.25, 0.10]:
        r_d = math.sqrt(A_nom / math.pi)
        uF, seF, kF, areaF, locF = find_peak(hF, hxF, hyF, hzF, eF, r_d)
        _, _, _, _, loc1 = find_peak(h1, hx1, hy1, hz1, e1, r_d)
        _, _, _, _, loc2 = find_peak(h2, hx2, hy2, hz2, e2, r_d)
        u2_1, se2_1, _, _ = eval_at(loc1[0], loc1[1], loc1[2], r_d, hx2, hy2, hz2, e2)
        u1_2, se1_2, _, _ = eval_at(loc2[0], loc2[1], loc2[2], r_d, hx1, hy1, hz1, e1)
        u_cv = 0.5 * (u2_1 + u1_2)
        se_cv = 0.5 * math.sqrt(se2_1**2 + se1_2**2)
        uK, seK, kK, areaK, _ = find_peak(hK, hxK, hyK, hzK, eK, r_d)
        uK_at_F, _, _, _ = eval_at(locF[0], locF[1], locF[2], r_d, hxK, hyK, hzK, eK)
        disks.append(dict(
            A_nom_m2=A_nom, r_disk_m=r_d, A_exact_alpha_m2=areaF, A_exact_bulk_m2=areaK,
            alpha_peak=uF, alpha_peak_se=seF, alpha_k=kF,
            alpha_R=locF[3], alpha_Z=locF[4], alpha_tag=locF[6],
            alpha_cv=u_cv, alpha_cv_se=se_cv, raw_minus_cv_pct=100.0*(uF - u_cv)/max(u_cv, 1e-12),
            bulk_peak=uK, bulk_peak_se=seK, bulk_k=kK,
            peak_ratio_pct=100.0*uF/max(uK, 1e-12),
            bulk_at_alpha_peak=uK_at_F,
        ))

    # Strike ribbon physical poloidal widths (energy-weighted)
    ribbons = []
    def wstats(x, w):
        ord_ = np.argsort(x); xs, ws = x[ord_], w[ord_]
        c = np.cumsum(ws) / ws.sum()
        q25, q75 = float(xs[np.searchsorted(c, 0.25)]), float(xs[np.searchsorted(c, 0.75)])
        mu = float(np.sum(x * w) / np.sum(w))
        sd = math.sqrt(float(np.sum(w * (x - mu)**2) / np.sum(w)))
        return mu, sd, q75 - q25, len(x)

    for rname, s_lo, s_hi, p_lo, p_hi in [
        ("top_fw_crown",    8.5, 10.2, 2.25, 2.80),
        ("lower_inboard_fw", 16.5, 18.2, 2.80, 3.30),
    ]:
        ma = (hF["s_wall"] >= s_lo) & (hF["s_wall"] <= s_hi) & (hF["phi"] >= p_lo) & (hF["phi"] <= p_hi)
        mb = (hK["s_wall"] >= s_lo) & (hK["s_wall"] <= s_hi) & (hK["phi"] >= p_lo) & (hK["phi"] <= p_hi)
        mu_a, sd_a, iqr_a, n_a = wstats(hF.loc[ma, "s_wall"].values, eF[ma])
        mu_b, sd_b, iqr_b, n_b = wstats(hK.loc[mb, "s_wall"].values, eK[mb])
        ribbons.append(dict(
            ribbon=rname, alpha_n=n_a, alpha_s_mean_m=mu_a, alpha_sigma_cm=sd_a*100.0, alpha_iqr_cm=iqr_a*100.0,
            bulk_n=n_b, bulk_s_mean_m=mu_b, bulk_sigma_cm=sd_b*100.0, bulk_iqr_cm=iqr_b*100.0,
        ))
    return dict(disks=disks, ribbons=ribbons)

