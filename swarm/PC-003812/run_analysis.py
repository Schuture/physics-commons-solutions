#!/usr/bin/env python3
"""
Homogeneous Censored Hierarchical Bayesian Multi-Element Inference for the
Nucleosynthetic Origin of CEMP-no Stars (PC-003812).

Reproduces all unit tests, exact censored multi-element marginal likelihoods,
hierarchical population channel fractions vs [Fe/H], host environment (Galactic
Halo vs Local Group UFD+dSph), binary status (Dixon+26, Arentsen+19, Hansen+16,
Yoon+16), 3D/NLTE spectroscopic regimes (1D_LTE; Norris & Yong 2019 3D_NLTE_CFe;
Table-2-anchored 3D_CFe_T2_NLTE using Placco+26 Table 2 with our parametric
metallicity extrapolation; and primary-source 3D_NLTE_LitExtended sensitivity),
mock injection-recovery calibration, element-group ablations, and full
convergence/sensitivity tables (including comprehensive 20-star 3D/NLTE
robustness sweeps across prior, IMF, library, dilution, error, scaling, and
Fe-reference choices).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 run_analysis.py
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import emcee
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.special import log_ndtr, logsumexp
from scipy.stats import qmc

# ---------------------------------------------------------------------------
# Physical constants & Asplund et al. (2009) solar abundance scale
# ---------------------------------------------------------------------------
SOLAR = {
    "H": 12.00, "C": 8.43, "N": 7.83, "O": 8.69, "Na": 6.24, "Mg": 7.60,
    "Al": 6.45, "Si": 7.51, "Ca": 6.34, "Sc": 3.15, "Ti": 4.95, "Cr": 5.64,
    "Mn": 5.43, "Fe": 7.50, "Co": 4.99, "Ni": 6.22, "Zn": 4.56,
}
ATOMIC_W = {
    "H": 1.00794, "C": 12.011, "N": 14.007, "O": 15.999, "Na": 22.990,
    "Mg": 24.305, "Al": 26.982, "Si": 28.086, "Ca": 40.078, "Sc": 44.956,
    "Ti": 47.867, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845, "Co": 58.933,
    "Ni": 58.693, "Zn": 65.38,
}
SOLAR_CN = float(np.log10(10.0 ** SOLAR["C"] + 10.0 ** SOLAR["N"]))

FIT_ELS = [
    "C", "N", "O", "Na", "Mg", "Al", "Si", "Ca",
    "Sc", "Ti", "Cr", "Mn", "Co", "Ni", "Zn",
]
NLTE_ROBUST_ELS = ["C", "N", "O", "Na", "Mg", "Si", "Ca", "Sc", "Ti", "Ni"]

# Typical high-resolution observational errors (dex), audited against
# Chiti+18 Table 4, Ji+20 Table 6, Chiti+23 Table 5, Placco+26 Table 2
SIGMA_OBS = {
    "C": 0.20, "N": 0.20, "O": 0.20, "Na": 0.15, "Mg": 0.12, "Al": 0.15,
    "Si": 0.15, "Ca": 0.12, "Sc": 0.15, "Ti": 0.12, "Cr": 0.12, "Mn": 0.15,
    "Co": 0.15, "Ni": 0.12, "Zn": 0.15, "Fe": 0.15, "CN": 0.20,
}

CHANNELS = ["FaintSN", "Spinstar", "NormalCCSN", "Multi-FN", "Multi-SN"]

DATA_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Exact Yield-to-Abundance Conversion & Channel Construction
# ---------------------------------------------------------------------------
def yields_to_predictions(Y_dict: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """
    Convert elemental ejected masses Y_e (in M_sun) to:
      - mu_ratios: shape (M, 16), predicted [X/Fe] for FIT_ELS (cols 0..14)
                   and [(C+N)/Fe] (col 15).
      - mu_Fe0:    shape (M,), predicted [Fe/H] at unit dilution M_H,dil = 1 M_sun.
                   For any dilution d = log10(M_H,dil / M_sun),
                   [Fe/H]_mod(d) = mu_Fe0 - d.
    """
    Y_Fe = np.maximum(np.asarray(Y_dict["Fe"], dtype=np.float64), 1e-30)
    M = len(Y_Fe)
    mu_ratios = np.full((M, 16), -12.0, dtype=np.float64)

    N_Fe = Y_Fe / ATOMIC_W["Fe"]
    mu_Fe0 = np.log10(N_Fe * ATOMIC_W["H"]) + 12.0 - SOLAR["Fe"]

    for j, el in enumerate(FIT_ELS):
        Y_e = np.maximum(np.asarray(Y_dict[el], dtype=np.float64), 1e-30)
        N_e = Y_e / ATOMIC_W[el]
        mu_ratios[:, j] = np.log10(N_e / N_Fe) - (SOLAR[el] - SOLAR["Fe"])

    N_C = np.maximum(np.asarray(Y_dict["C"], dtype=np.float64), 1e-30) / ATOMIC_W["C"]
    N_N = np.maximum(np.asarray(Y_dict["N"], dtype=np.float64), 1e-30) / ATOMIC_W["N"]
    mu_ratios[:, 15] = np.log10((N_C + N_N) / N_Fe) - (SOLAR_CN - SOLAR["Fe"])

    return mu_ratios, mu_Fe0


def compute_imf_weights(masses: np.ndarray, imf: str = "logflat") -> np.ndarray:
    """
    Prior weights over progenitor models normalized to sum to 1, accounting for
    irregular mass spacing across yield grids.
    """
    masses = np.asarray(masses, dtype=np.float64)
    uniq_m = np.sort(np.unique(masses))
    if len(uniq_m) == 1:
        return np.full(len(masses), 1.0 / len(masses), dtype=np.float64)
    lnm = np.log(uniq_m)
    edges = np.empty(len(uniq_m) + 1)
    edges[1:-1] = 0.5 * (lnm[:-1] + lnm[1:])
    edges[0] = lnm[0] - 0.5 * (lnm[1] - lnm[0])
    edges[-1] = lnm[-1] + 0.5 * (lnm[-1] - lnm[-2])
    dlnm = np.diff(edges)

    if imf == "logflat":
        bin_w = dlnm
    elif imf == "salpeter":
        bin_w = dlnm * (uniq_m ** -1.35)
    else:
        raise ValueError(f"Unknown IMF: {imf}")

    w = np.zeros(len(masses), dtype=np.float64)
    for m_val, bw in zip(uniq_m, bin_w):
        mask = masses == m_val
        w[mask] = bw / mask.sum()
    return w / w.sum()


def stratify_models(df: pd.DataFrame, k_sub: int, sort_col: str = "C_Fe") -> pd.DataFrame:
    """Deterministic quantile-stratified selection of k_sub models."""
    if len(df) <= k_sub:
        return df.copy().reset_index(drop=True)
    d = df.sort_values([sort_col, "Mass", "model_id"]).reset_index(drop=True)
    idx = np.unique(np.round(np.linspace(0, len(d) - 1, k_sub)).astype(int))
    return d.iloc[idx].reset_index(drop=True)


def build_single_star_hw10_mf(hw: pd.DataFrame, n_fej: int = 15, c_conditioned: bool = False) -> pd.DataFrame:
    """
    Construct single-star Pop III Umeda & Nomoto (2002, 2005) / Ishigaki+18
    mixing-and-fallback yields from Heger & Woosley (2010) S4 progenitors of
    the EXACT SAME progenitor mass M:
      Y_MF(M; E_hi, f_ej) = Y_outer(M, E_fallback) + f_ej * max(0, Y_full(M, E_hi) - Y_outer(M, E_fallback))
    This extends VizieR J/ApJ/724/341 (which stops at f_mix <= 0.00251) across
    the full physical Rayleigh-Taylor mixing-and-fallback ejection fraction
    f_ej in [1e-4, 0.50] for all 91 Pop III masses (10-100 M_sun) that undergo
    fallback at low explosion energy.
    """
    els_all = FIT_ELS + ["Fe"]
    hw_s4 = hw[hw["Cut"] == "S4"].copy()
    hw_s4["E_r"] = np.round(hw_s4["Energy"], 1)
    hw_s4["M_r"] = np.round(hw_s4["Mass"], 1)

    f_ej_grid = np.geomspace(1e-4, 0.50, n_fej)
    rows = []
    for mval, grp in hw_s4.groupby("M_r"):
        r_lo = grp.sort_values("Y_Fe").iloc[0]
        hi_grp = grp[grp["Y_Fe"] > 0.01]
        if r_lo["Y_Fe"] > 0.01 or hi_grp.empty:
            continue
        hi_sub = hi_grp[hi_grp["Mixing"] == hi_grp["Mixing"].max()].drop_duplicates("E_r").sort_values("E_r")
        if len(hi_sub) > 3:
            hi_sub = hi_sub.iloc[[0, len(hi_sub) // 2, len(hi_sub) - 1]]
        y_lo = np.array([r_lo[f"Y_{e}"] for e in els_all], dtype=np.float64)
        for _, r_hi in hi_sub.iterrows():
            y_hi = np.array([r_hi[f"Y_{e}"] for e in els_all], dtype=np.float64)
            dy_in = np.maximum(0.0, y_hi - y_lo)
            for fej in f_ej_grid:
                ym = y_lo + fej * dy_in
                if ym[-1] < 1e-6:
                    continue
                d = {
                    "Mass": float(mval),
                    "model_id": f"HW10_MF_M{mval:.1f}_E{r_hi['E_r']:.1f}_fej{fej:.4f}",
                }
                for e, v in zip(els_all, ym):
                    d[f"Y_{e}"] = float(v)
                rows.append(d)
    mf_df = pd.DataFrame(rows)
    mu_mf, _ = yields_to_predictions({e: mf_df[f"Y_{e}"].values for e in els_all})
    mf_df["C_Fe"] = mu_mf[:, 0]
    if c_conditioned:
        mf_df = mf_df[(mf_df["C_Fe"] >= 0.7) & (mf_df["C_Fe"] <= 5.0)].reset_index(drop=True)
    else:
        mf_df = mf_df[mf_df["C_Fe"] <= 5.0].reset_index(drop=True)
    return mf_df


def build_channel_models(
    ydf: pd.DataFrame,
    imf: str = "logflat",
    spinstar_mode: str = "full",
    include_hw10_mf: bool = True,
    n_fej: int = 25,
    c_conditioned_all: bool = False,
    n_mix: int = 32768,
    thin_single: int = 1,
    eta_range: tuple[float, float] = (0.05, 0.95),
    mix_seed: int = 12345,
) -> dict[str, dict]:
    """
    Construct the 5 physical progenitor channels with symmetric, purely
    progenitor-physics-based definitions (no asymmetric abundance pre-filtering)
    and normalized prior weights:
      - FaintSN:    Pop III low-Fe fallback (HW10 1e-6 <= Y_Fe < 0.02 M_sun)
                    plus exact same-mass Umeda-Nomoto mixing-and-fallback
                    (f_ej in [1e-4, 0.50]).
      - Spinstar:   Rotating massive stars (v_rot > 0; Roberti+24 Z=0..[Fe/H]=-4,
                    LC18 [Fe/H]=-3 SN+wind, Choplin+18 Z=1e-3).
      - NormalCCSN: Non-rotating, non-fallback CCSNe (v_rot = 0, Y_Fe >= 0.02).
      - Multi-FN / Multi-SN: Exact product-prior 3D scrambled Sobol QMC mixtures
                    combining physical FaintSN or Spinstar with NormalCCSN using
                    a symmetric logit-uniform mixing ratio r = eta/(1-eta) over
                    eta in eta_range (default [0.05, 0.95], i.e. within ~1.3 dex
                    of equal ejecta contribution).
    When c_conditioned_all=True, all 4 CEMP-producing channels (FaintSN,
    Spinstar, Multi-FN, Multi-SN) are equally conditioned to [C/Fe]_ej >= +0.7.
    """
    els_all = FIT_ELS + ["Fe"]

    def df_to_ydict(d: pd.DataFrame) -> dict[str, np.ndarray]:
        return {el: d[f"Y_{el}"].values.astype(np.float64) for el in els_all}

    # --- Channel 1: Pop III Faint / Mixing-and-Fallback SNe (physical fallback) ---
    hw = ydf[ydf["library"] == "HW10"].copy()
    hw_fb_u = hw[(hw["Y_Fe"] >= 1e-6) & (hw["Y_Fe"] < 0.02) & (hw["C_Fe"] <= 5.0)].sort_values("model_id").iloc[::thin_single].copy()
    if include_hw10_mf:
        mf_u = build_single_star_hw10_mf(hw, n_fej=n_fej, c_conditioned=False).iloc[::thin_single].copy()
        df_f_u = pd.concat([
            hw_fb_u[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]],
            mf_u[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]],
        ], ignore_index=True)
        w_f_u = np.concatenate([
            0.30 * compute_imf_weights(hw_fb_u["Mass"].values, imf=imf),
            0.70 * compute_imf_weights(mf_u["Mass"].values, imf=imf),
        ])
    else:
        df_f_u = hw_fb_u[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]].copy().reset_index(drop=True)
        w_f_u = compute_imf_weights(df_f_u["Mass"].values, imf=imf)
    w_f_u /= w_f_u.sum()

    if c_conditioned_all:
        hw_fb_c = hw_fb_u[hw_fb_u["C_Fe"] >= 0.7]
        if include_hw10_mf:
            mf_c = mf_u[mf_u["C_Fe"] >= 0.7]
            df_faint = pd.concat([
                hw_fb_c[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]],
                mf_c[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]],
            ], ignore_index=True)
            w_faint = np.concatenate([
                0.30 * compute_imf_weights(hw_fb_c["Mass"].values, imf=imf),
                0.70 * compute_imf_weights(mf_c["Mass"].values, imf=imf),
            ])
        else:
            df_faint = hw_fb_c[["Mass", "model_id", "C_Fe"] + [f"Y_{e}" for e in els_all]].copy().reset_index(drop=True)
            w_faint = compute_imf_weights(df_faint["Mass"].values, imf=imf)
        w_faint /= w_faint.sum()
    else:
        df_faint, w_faint = df_f_u, w_f_u
    mu_faint, fe0_faint = yields_to_predictions(df_to_ydict(df_faint))

    # --- Channel 2: Rotating Massive Stars / Spinstars (v_rot > 0, SN+wind) ---
    rob_rot = ydf[(ydf["library"] == "Roberti24") & (ydf["v_rot"] > 0)].copy()
    lc_rot = ydf[(ydf["library"] == "LC18") & (ydf["Z_init"] < 5e-5) & (ydf["v_rot"] > 0)].copy()
    ch_rot = ydf[(ydf["library"] == "Choplin18") & (ydf["v_rot"] > 0)].sort_values("model_id").iloc[::thin_single].copy()

    def build_sp_pool(cond_c: bool):
        r_u = rob_rot[rob_rot["C_Fe"] >= 0.7] if cond_c else rob_rot
        l_u = lc_rot[lc_rot["C_Fe"] >= 0.7] if cond_c else lc_rot
        c_u = ch_rot[ch_rot["C_Fe"] >= 0.7] if cond_c else ch_rot
        if spinstar_mode == "full":
            parts = [(r_u, 1.0 / 3.0), (l_u, 1.0 / 3.0), (c_u, 1.0 / 3.0)]
        elif spinstar_mode == "ultralowZ":
            parts = [(r_u, 0.5), (l_u, 0.5)]
        elif spinstar_mode == "choplin_only":
            parts = [(c_u, 1.0)]
        else:
            raise ValueError(f"Unknown spinstar_mode: {spinstar_mode}")
        dfs, ws = [], []
        for sub_df, lib_w in parts:
            if len(sub_df) == 0:
                continue
            dfs.append(sub_df)
            ws.append(lib_w * compute_imf_weights(sub_df["Mass"].values, imf=imf))
        d_out = pd.concat(dfs, ignore_index=True)
        w_out = np.concatenate(ws)
        w_out /= w_out.sum()
        return d_out, w_out

    df_sp, w_sp = build_sp_pool(c_conditioned_all)
    mu_sp, fe0_sp = yields_to_predictions(df_to_ydict(df_sp))
    df_sp_full, w_sp_full = build_sp_pool(False)

    # --- Channel 3: Normal Non-Rotating Non-Fallback Pop III / EMP CCSNe ---
    hw_norm = hw[hw["Y_Fe"] >= 0.02].sort_values("model_id").iloc[::thin_single].copy()
    rob_nr = ydf[(ydf["library"] == "Roberti24") & (ydf["v_rot"] == 0) & (ydf["Y_Fe"] >= 0.02)].copy()
    lc_nr = ydf[(ydf["library"] == "LC18") & (ydf["Z_init"] < 5e-5) & (ydf["v_rot"] == 0) & (ydf["Y_Fe"] >= 0.02)].copy()
    df_norm = pd.concat([hw_norm, rob_nr, lc_nr], ignore_index=True)
    w_norm = np.concatenate([
        0.50 * compute_imf_weights(hw_norm["Mass"].values, imf=imf),
        0.25 * compute_imf_weights(rob_nr["Mass"].values, imf=imf),
        0.25 * compute_imf_weights(lc_nr["Mass"].values, imf=imf),
    ])
    w_norm /= w_norm.sum()
    mu_norm, fe0_norm = yields_to_predictions(df_to_ydict(df_norm))

    # --- Two-Progenitor Exact Product-Prior 3D Sobol QMC Mixture Channels ---
    # Symmetric logit-uniform mixing ratio: log(eta/(1-eta)) ~ Uniform(log(r_lo), log(r_hi))
    r_lo = eta_range[0] / (1.0 - eta_range[0])
    r_hi = eta_range[1] / (1.0 - eta_range[1])
    log_r_lo, log_r_hi = np.log(r_lo), np.log(r_hi)

    def make_qmc_mixture(df1: pd.DataFrame, w1: np.ndarray, df2: pd.DataFrame, w2: np.ndarray, tag: str, n_draw: int, seed_off: int):
        ord1 = np.lexsort((df1["Mass"].values, df1["C_Fe"].values))
        ord2 = np.lexsort((df2["Mass"].values, df2["Mg_Fe"].values))
        d1 = df1.iloc[ord1].reset_index(drop=True)
        d2 = df2.iloc[ord2].reset_index(drop=True)
        cdf1 = np.cumsum(w1[ord1]); cdf1[-1] = 1.0
        cdf2 = np.cumsum(w2[ord2]); cdf2[-1] = 1.0

        m_pow = int(np.round(np.log2(n_draw)))
        sobol = qmc.Sobol(d=3, scramble=True, seed=mix_seed + seed_off)
        u = sobol.random_base2(m=m_pow)

        i1 = np.clip(np.searchsorted(cdf1, u[:, 0], side="right"), 0, len(d1) - 1)
        i2 = np.clip(np.searchsorted(cdf2, u[:, 1], side="right"), 0, len(d2) - 1)
        log_r = log_r_lo + u[:, 2] * (log_r_hi - log_r_lo)
        eta = 1.0 / (1.0 + np.exp(-log_r))

        Y1 = df_to_ydict(d1)
        Y2 = df_to_ydict(d2)
        Y_mix = {el: (1.0 - eta) * Y1[el][i1] + eta * Y2[el][i2] for el in els_all}
        mu_m, fe0_m = yields_to_predictions(Y_mix)
        ids = np.array([
            f"{tag}:{d1['model_id'].iloc[a]}+{d2['model_id'].iloc[b]}@eta={e:.4f}"
            for a, b, e in zip(i1, i2, eta)
        ])
        if c_conditioned_all:
            keep = (mu_m[:, 0] >= 0.7) & (mu_m[:, 0] <= 5.0)
            mu_m, fe0_m, ids = mu_m[keep], fe0_m[keep], ids[keep]
        w_m = np.full(len(fe0_m), 1.0 / max(len(fe0_m), 1), dtype=np.float64)
        return {"mu": mu_m, "fe0": fe0_m, "w": w_m, "ids": ids, "n_models": len(w_m)}

    ch_mfn = make_qmc_mixture(df_f_u, w_f_u, df_norm, w_norm, "MFN", n_mix, seed_off=0)
    ch_msn = make_qmc_mixture(df_sp_full, w_sp_full, df_norm, w_norm, "MSN", n_mix, seed_off=17)

    return {
        "FaintSN": {"mu": mu_faint, "fe0": fe0_faint, "w": w_faint, "ids": df_faint["model_id"].values, "n_models": len(w_faint)},
        "Spinstar": {"mu": mu_sp, "fe0": fe0_sp, "w": w_sp, "ids": df_sp["model_id"].values, "n_models": len(w_sp)},
        "NormalCCSN": {"mu": mu_norm, "fe0": fe0_norm, "w": w_norm, "ids": df_norm["model_id"].values, "n_models": len(w_norm)},
        "Multi-FN": ch_mfn,
        "Multi-SN": ch_msn,
    }


# ---------------------------------------------------------------------------
# 2. Spectroscopic 3D / NLTE Transformations
# ---------------------------------------------------------------------------
# Strictly verified Table 2 1D NLTE corrections for HE 0144-4657 ([Fe/H]=-4.11,
# Teff=5099 K, log g=1.89) from Placco et al. (2026, arXiv:2601.15974, Table 2):
#   Na I: +0.04 (Lind+11 via INSPECT at [Fe/H]=-4.0)
#   Mg I: +0.26 (Bergemann+15 via MPIA NLTE)
#   Al I: +0.80 (Nordlander & Lind 2017)
#   Si I: +0.09 (Bergemann+13 via MPIA NLTE)
#   Ca I: +0.35 (Mashonkina+07 via MPIA NLTE)
#   Ti II: +0.07 (Bergemann 2011 via MPIA NLTE)
#   Cr I: +0.92 (Bergemann & Cescutti 2010 via MPIA NLTE)
#   Mn I: +0.85 (Bergemann+19 via MPIA NLTE)
# Elements with \nodata (no NLTE entry) in Placco+26 Table 2:
#   N, O, Sc, Co, Ni, Zn -> set strictly to Delta A(X) = 0 in 3D_CFe_T2_NLTE.
PLACCO26_TABLE2_NLTE = {
    "Na": +0.04,
    "Mg": +0.26,
    "Al": +0.80,
    "Si": +0.09,
    "Ca": +0.35,
    "Ti": +0.07,
    "Cr": +0.92,
    "Mn": +0.85,
}


def apply_spectroscopic_regime(
    obs_df: pd.DataFrame,
    regime: str = "1D_LTE",
    uniform_dfe: bool = False,
    scale_fZ: bool = True,
    mn_dwarf: float | None = None,
    non_t2_atomic_1d_ref: bool = False,
    o_mode: str = "OI",
    extra_element_shifts: dict[str, tuple] | None = None,
) -> pd.DataFrame:
    """
    Apply 3D/NLTE abundance transformations on top of the 1D LTE baseline:
      - '1D_LTE':
          1D LTE + Placco+14 evolutionary C depletion correction.
      - '3D_NLTE_CFe':
          Strictly published Norris & Yong (2019, arXiv:1905.04810 §§3.1-3.2,
          3.3.2, 4.1) corrections for CH carbon and Fe I only:
            Delta A(C)_{3D-1D,LTE} = 0.087 + 0.170 * [Fe/H]_1D
            Delta [Fe/H]_{3D,NLTE} = 0.133 - 0.011*[Fe/H]_1D + 0.019*[Fe/H]_1D^2
          All other elements (N..Zn) have Delta A(X) = 0 and shift by -dFe.
      - '3D_CFe_T2_NLTE' (primary multi-element NLTE regime):
          Combines Norris & Yong (2019) C and Fe with ONLY the 8 atomic species
          that have explicit 1D NLTE entries in Table 2 of Placco et al. (2026,
          arXiv:2601.15974) for the single [Fe/H]=-4.11 giant HE 0144-4657
          (PLACCO26_TABLE2_NLTE; Na=+0.04, Mg=+0.26, Al=+0.80, Si=+0.09,
          Ca=+0.35, Ti=+0.07, Cr=+0.92, Mn=+0.85).
          When scale_fZ=True (baseline), these single-star values are rescaled
          across the sample using our own linear parametric extrapolation
            f_Z = clip((-[Fe/H]_1D - 1.5) / 2.61, 0.0, 1.25),
          which equals 1.0 at [Fe/H]=-4.11 and tapers to 0 at [Fe/H]=-1.5
          (scale_fZ=False tests constant unscaled f_Z=1.0).
          The 6 elements with no NLTE entry in Placco+26 Table 2 (N, O, Sc,
          Co, Ni, Zn) are left at Delta A(X) = 0 (shifted only by -dFe).
          By default, the 8 1D-NLTE Table 2 elements are referenced to Norris &
          Yong (2019) 1D NLTE Fe (dFe_1d = 0.013 - 0.011*[Fe/H] + 0.019*[Fe/H]^2,
          which gives +0.38 dex at [Fe/H]=-4.11, matching Placco+26 Table 2 Fe I
          +0.39 dex), while C and the 6 uncorrected elements are referenced to
          3D NLTE Fe (dFe). Setting uniform_dfe=True references all 15 elements
          uniformly to 3D NLTE dFe. Setting mn_dwarf=0.40 adopts Bergemann+19 /
          Lind & Amarsi (2024 §3.3.4) dwarf Mn I (+0.40 dex for log g >= 3.0).
      - '3D_NLTE_LitExtended' (checkable primary-literature sensitivity):
          Extends 3D_CFe_T2_NLTE (with dwarf Mn=+0.40) by adding checkable
          published literature estimates for the 6 Table-2-absent elements,
          each anchored at its source paper's metallicity via our parametric
          taper (capped at 1.0 for grids stopping near [Fe/H]=-2.5):
            N:  -0.50 * fZ3   Dobrovolskas+13 (arXiv:1310.7791 §4.3, NH 336 nm
                              at [M/H]=-3.0, log g=2.5, Teff=5020 K)
            O:  -0.20 * fZ3   Lind & Amarsi 2024 (arXiv:2401.00697 §3.3.2) /
                              Amarsi+19 (J/A+A/630/A104, atomic O I at [Fe/H]=-3)
            Sc: +0.16 * fZ25  Zhao+16 (arXiv:1610.00193 Table 3, Sc II mean of
                              lowest-[Fe/H] stars at [Fe/H]=-2.44..-2.62)
            Co: +0.88 (logg<3) / +0.70 (logg>=3) * fZ3
                              Bergemann+10 (arXiv:0909.2178 Table 4, Co I at
                              [Fe/H]=-3.0..-3.3)
            Ni: +0.30 * fZ25  Eitner+23 (arXiv:2206.10258 §2.2 & Fig. 2, Ni I
                              at [Fe/H]<=-2)
            Zn: +0.15 * fZ25  Sitnova+22 (arXiv:2205.05819 Table 2 & §6, Zn I
                              4722/4810 A in HD 122563/140283/84937 at -2.1..-2.6)
    """
    df = obs_df.copy()
    feh = df["FeH"].values.astype(np.float64)
    logg = df["logg"].fillna(2.0).values.astype(np.float64)

    if regime == "1D_LTE":
        df["dFe_applied"] = 0.0
        df["dC_applied"] = 0.0
        return df

    dC = 0.087 + 0.170 * feh
    dFe = 0.133 - 0.011 * feh + 0.019 * (feh ** 2)
    dFe_1d = 0.013 - 0.011 * feh + 0.019 * (feh ** 2)

    df["dFe_applied"] = dFe
    df["dC_applied"] = dC
    df["FeH"] = feh + dFe
    df["C_Fe"] = df["C_Fe"] + (dC - dFe)
    df["C_Fe_corr"] = df["C_Fe_corr"] + (dC - dFe)
    df["A_C_corr"] = df["C_Fe_corr"] + df["FeH"] + SOLAR["C"]

    if regime == "3D_NLTE_CFe":
        for el in FIT_ELS[1:]:
            df[f"{el}_Fe"] = df[f"{el}_Fe"] - dFe
        return df

    fZ = np.clip((-feh - 1.5) / 2.61, 0.0, 1.25) if scale_fZ else np.ones_like(feh)

    if regime == "3D_CFe_T2_NLTE":
        fZ3 = np.clip((-feh - 1.5) / 1.5, 0.0, 1.33) if scale_fZ else np.ones_like(feh)
        fZ25 = np.clip((-feh - 1.0) / 1.5, 0.0, 1.0) if scale_fZ else np.ones_like(feh)
        extra_shifts = extra_element_shifts or {}
        for el in FIT_ELS[1:]:
            if el in PLACCO26_TABLE2_NLTE:
                if el == "Mn" and mn_dwarf is not None:
                    dAx = np.where(logg < 3.0, PLACCO26_TABLE2_NLTE["Mn"], float(mn_dwarf)) * fZ
                else:
                    dAx = PLACCO26_TABLE2_NLTE[el] * fZ
                ref_fe = dFe if uniform_dfe else dFe_1d
                df[f"{el}_Fe"] = df[f"{el}_Fe"] + (dAx - ref_fe)
            elif el in extra_shifts:
                val, scale_nm, ref_nm = extra_shifts[el]
                sc = fZ3 if scale_nm == "fZ3" else fZ25
                dAx = (np.where(logg < 3.0, val[0], val[1]) if isinstance(val, tuple) else float(val)) * sc
                ref_fe = dFe if (uniform_dfe or ref_nm == "3d") else dFe_1d
                df[f"{el}_Fe"] = df[f"{el}_Fe"] + (dAx - ref_fe)
            else:
                ref_fe = dFe_1d if (non_t2_atomic_1d_ref and (not uniform_dfe) and el not in ("N", "O")) else dFe
                df[f"{el}_Fe"] = df[f"{el}_Fe"] - ref_fe
        return df

    if regime == "3D_NLTE_LitExtended":
        fZ3 = np.clip((-feh - 1.5) / 1.5, 0.0, 1.33) if scale_fZ else np.ones_like(feh)
        fZ25 = np.clip((-feh - 1.0) / 1.5, 0.0, 1.0) if scale_fZ else np.ones_like(feh)
        o_shift = -0.20 if o_mode == "OI" else -0.50
        shifts_A = {
            "N": -0.50 * fZ3,
            "O": o_shift * fZ3,
            "Na": PLACCO26_TABLE2_NLTE["Na"] * fZ,
            "Mg": PLACCO26_TABLE2_NLTE["Mg"] * fZ,
            "Al": PLACCO26_TABLE2_NLTE["Al"] * fZ,
            "Si": PLACCO26_TABLE2_NLTE["Si"] * fZ,
            "Ca": PLACCO26_TABLE2_NLTE["Ca"] * fZ,
            "Sc": +0.16 * fZ25,
            "Ti": PLACCO26_TABLE2_NLTE["Ti"] * fZ,
            "Cr": PLACCO26_TABLE2_NLTE["Cr"] * fZ,
            "Mn": np.where(logg < 3.0, PLACCO26_TABLE2_NLTE["Mn"], 0.40) * fZ,
            "Co": np.where(logg < 3.0, 0.88, 0.70) * fZ3,
            "Ni": +0.30 * fZ25,
            "Zn": +0.15 * fZ25,
        }
        for el, dAx in shifts_A.items():
            ref_fe = dFe if (uniform_dfe or el in ("N", "O")) else dFe_1d
            df[f"{el}_Fe"] = df[f"{el}_Fe"] + (dAx - ref_fe)
        return df

    raise ValueError(f"Unknown regime: {regime}")


# ---------------------------------------------------------------------------
# 3. Exact Censored Multi-Element Marginal Likelihood Computation
# ---------------------------------------------------------------------------
def compute_star_evidences(
    obs_df: pd.DataFrame,
    channel_models: dict[str, dict],
    sigma_mod: float = 0.25,
    d_bounds: tuple[float, float] | None = (2.5, 6.5),
    use_cn_invariant: bool = True,
    elements_subset: list[str] | None = None,
    nlte_extra_sig: float = 0.0,
    n_dil_quad: int | None = None,
) -> tuple[np.ndarray, pd.DataFrame]:
    """
    Compute exact Bayesian marginal log-evidences log Z_{s, k} for every star s
    and channel k in CHANNELS.
    """
    els_use = set(FIT_ELS if elements_subset is None else elements_subset)
    n_stars = len(obs_df)
    n_ch = len(CHANNELS)
    logZ = np.zeros((n_stars, n_ch), dtype=np.float64)
    diag_rows = []

    ch_mu = [channel_models[c]["mu"] for c in CHANNELS]
    ch_fe0 = [channel_models[c]["fe0"] for c in CHANNELS]
    ch_logw = [np.log(np.maximum(channel_models[c]["w"], 1e-300)) for c in CHANNELS]
    ch_ids = [channel_models[c]["ids"] for c in CHANNELS]

    for s_idx, (_, star) in enumerate(obs_df.iterrows()):
        feh_obs = float(star["FeH"])
        del_c = float(star["Del_C_Placco"])
        evolved_giant = del_c > 0.10

        constraints = []
        c_val_corr = float(star["C_Fe_corr"])
        c_val_raw = float(star["C_Fe"])
        n_val = star["N_Fe"]
        n_ul = bool(star["ul_N"])
        has_n_det = pd.notna(n_val) and (not n_ul)

        if "C" in els_use:
            if use_cn_invariant and evolved_giant and has_n_det and ("N" in els_use):
                ac_raw = c_val_raw + feh_obs + SOLAR["C"]
                an_raw = float(n_val) + feh_obs + SOLAR["N"]
                cn_fe = float(np.log10(10.0 ** ac_raw + 10.0 ** an_raw) - SOLAR_CN - feh_obs)
                s_cn = np.hypot(SIGMA_OBS["CN"], nlte_extra_sig)
                s_n = np.hypot(SIGMA_OBS["N"], nlte_extra_sig)
                constraints.append((15, cn_fe, np.hypot(s_cn, sigma_mod), False))
                constraints.append((1, float(n_val), np.hypot(s_n, sigma_mod), True))
            else:
                sig_c_obs = np.hypot(np.hypot(SIGMA_OBS["C"], 0.10 if evolved_giant else 0.0), nlte_extra_sig)
                constraints.append((0, c_val_corr, np.hypot(sig_c_obs, sigma_mod), False))
                if ("N" in els_use) and pd.notna(n_val):
                    s_n = np.hypot(SIGMA_OBS["N"], nlte_extra_sig)
                    constraints.append((1, float(n_val), np.hypot(s_n, sigma_mod), bool(n_ul or evolved_giant)))

        for j in range(2, len(FIT_ELS)):
            el = FIT_ELS[j]
            if el not in els_use:
                continue
            val = star[f"{el}_Fe"]
            if pd.isna(val):
                continue
            is_ul = bool(star[f"ul_{el}"])
            s_obs = np.hypot(SIGMA_OBS[el], nlte_extra_sig)
            constraints.append((j, float(val), np.hypot(s_obs, sigma_mod), is_ul))

        det_c = [c for c in constraints if not c[3]]
        ul_c = [c for c in constraints if c[3]]
        n_det, n_ul = len(det_c), len(ul_c)

        det_cols = np.array([c[0] for c in det_c], dtype=int) if n_det > 0 else np.array([], dtype=int)
        det_y = np.array([c[1] for c in det_c], dtype=np.float64) if n_det > 0 else np.array([])
        det_sig = np.array([c[2] for c in det_c], dtype=np.float64) if n_det > 0 else np.array([])
        det_const = float(-0.5 * np.sum(np.log(2.0 * np.pi * (det_sig ** 2)))) if n_det > 0 else 0.0

        ul_cols = np.array([c[0] for c in ul_c], dtype=int) if n_ul > 0 else np.array([], dtype=int)
        ul_y = np.array([c[1] for c in ul_c], dtype=np.float64) if n_ul > 0 else np.array([])
        ul_sig = np.array([c[2] for c in ul_c], dtype=np.float64) if n_ul > 0 else np.array([])

        sig_fe = np.hypot(np.hypot(SIGMA_OBS["Fe"], nlte_extra_sig), sigma_mod)

        star_diag = {
            "Name": star["Name"], "Env": star["Env"], "FeH": feh_obs,
            "C_Fe_corr": c_val_corr, "A_C_corr": float(star["A_C_corr"]),
            "Binary_status": star["Binary_status"], "n_det": n_det, "n_ul": n_ul,
        }

        for k in range(n_ch):
            mu = ch_mu[k]
            fe0 = ch_fe0[k]
            logw = ch_logw[k]
            M_k = len(fe0)

            ll = np.full(M_k, det_const, dtype=np.float64)
            if n_det > 0:
                resid = (det_y[None, :] - mu[:, det_cols]) / det_sig[None, :]
                chi2 = np.sum(resid * resid, axis=1)
                ll -= 0.5 * chi2
            else:
                chi2 = np.zeros(M_k)

            if n_ul > 0:
                z_ul = (ul_y[None, :] - mu[:, ul_cols]) / ul_sig[None, :]
                ll += np.sum(log_ndtr(z_ul), axis=1)

            d_star = fe0 - feh_obs
            if d_bounds is not None:
                d_lo, d_hi = d_bounds
                if n_dil_quad is None:
                    z_hi = (d_hi - d_star) / sig_fe
                    z_lo = (d_lo - d_star) / sig_fe
                    pos = z_lo > 0
                    a = np.where(pos, log_ndtr(-z_lo), log_ndtr(z_hi))
                    b = np.where(pos, log_ndtr(-z_hi), log_ndtr(z_lo))
                    diff = np.minimum(b - a, -1e-15)
                    log_dil = a + np.log(-np.expm1(diff)) - np.log(d_hi - d_lo)
                else:
                    dd = (d_hi - d_lo) / n_dil_quad
                    d_grid = d_lo + (np.arange(n_dil_quad) + 0.5) * dd
                    zf = (feh_obs - (fe0[:, None] - d_grid[None, :])) / sig_fe
                    log_p = -0.5 * zf * zf - 0.5 * np.log(2.0 * np.pi * sig_fe * sig_fe)
                    log_dil = logsumexp(log_p, axis=1) + np.log(dd / (d_hi - d_lo))
                ll_tot = ll + log_dil
            else:
                ll_tot = ll

            logZ[s_idx, k] = float(logsumexp(logw + ll_tot))
            ibest = int(np.argmax(ll_tot))
            star_diag[f"logZ_{CHANNELS[k]}"] = logZ[s_idx, k]
            star_diag[f"chi2red_{CHANNELS[k]}"] = float(chi2[ibest] / max(n_det, 1))
            star_diag[f"dstar_{CHANNELS[k]}"] = float(d_star[ibest])
            star_diag[f"best_{CHANNELS[k]}"] = str(ch_ids[k][ibest])

        lpost = logZ[s_idx] - logsumexp(logZ[s_idx])
        probs = np.exp(lpost)
        star_diag["best_channel"] = CHANNELS[int(np.argmax(probs))]
        star_diag["max_prob"] = float(np.max(probs))
        star_diag["best_chi2red"] = float(min(star_diag[f"chi2red_{c}"] for c in CHANNELS))
        for k, c in enumerate(CHANNELS):
            star_diag[f"p_{c}"] = float(probs[k])
        diag_rows.append(star_diag)

    return logZ, pd.DataFrame(diag_rows)


# ---------------------------------------------------------------------------
# 4. Exact Hierarchical Bayesian Mixture Inference (Gibbs + emcee Cross-Check)
# ---------------------------------------------------------------------------
def summarize_pi_samples(pi_samps: np.ndarray, N: int, max_rhat: float, pi_em: np.ndarray) -> dict:
    """Summarize both 5-channel posteriors and exact aggregated physical posteriors."""
    q16, q50, q84 = np.percentile(pi_samps, [16, 50, 84], axis=0)
    q025, q975 = np.percentile(pi_samps, [2.5, 97.5], axis=0)

    # Exact aggregated posteriors computed on joint draws (no quadrature error!)
    # CHANNELS = ["FaintSN", "Spinstar", "NormalCCSN", "Multi-FN", "Multi-SN"]
    faint_tot = pi_samps[:, 0] + pi_samps[:, 3]
    spin_tot = pi_samps[:, 1] + pi_samps[:, 4]
    norm_tot = pi_samps[:, 2]
    mono_tot = pi_samps[:, 0] + pi_samps[:, 1] + pi_samps[:, 2]
    multi_tot = pi_samps[:, 3] + pi_samps[:, 4]

    def qdict(arr):
        a025, a16, a50, a84, a975 = np.percentile(arr, [2.5, 16, 50, 84, 97.5])
        return {"med": round(float(a50), 4), "q16": round(float(a16), 4), "q84": round(float(a84), 4),
                "q025": round(float(a025), 4), "q975": round(float(a975), 4), "mean": round(float(np.mean(arr)), 4)}

    return {
        "N": int(N),
        "channels": CHANNELS,
        "pi_mean": [round(float(x), 4) for x in pi_samps.mean(axis=0)],
        "pi_med": [round(float(x), 4) for x in q50],
        "pi_q16": [round(float(x), 4) for x in q16],
        "pi_q84": [round(float(x), 4) for x in q84],
        "pi_q025": [round(float(x), 4) for x in q025],
        "pi_q975": [round(float(x), 4) for x in q975],
        "pi_em": [round(float(x), 4) for x in pi_em],
        "max_rhat": round(float(max_rhat), 5),
        "agg": {
            "FaintSN_powered": qdict(faint_tot),
            "Spinstar_powered": qdict(spin_tot),
            "NormalCCSN": qdict(norm_tot),
            "Mono_enriched": qdict(mono_tot),
            "Multi_enriched": qdict(multi_tot),
        },
        "samples": pi_samps,
    }


def fit_mixture_em(logZ: np.ndarray, alpha0: float = 0.5, max_iter: int = 500, tol: float = 1e-10) -> np.ndarray:
    N, K = logZ.shape
    if N == 0:
        return np.full(K, 1.0 / K)
    pi = np.full(K, 1.0 / K)
    for _ in range(max_iter):
        lnum = logZ + np.log(np.maximum(pi, 1e-300))[None, :]
        resp = np.exp(lnum - logsumexp(lnum, axis=1, keepdims=True))
        pi_new = np.maximum(resp.sum(axis=0) + alpha0, 1e-12)
        pi_new /= pi_new.sum()
        if np.max(np.abs(pi_new - pi)) < tol:
            return pi_new
        pi = pi_new
    return pi


def fit_mixture_gibbs(
    logZ: np.ndarray,
    alpha0: float = 0.5,
    n_chains: int = 4,
    n_steps: int = 4000,
    burn: int = 1000,
    seed: int = 42,
) -> dict:
    """
    Exact data-augmentation Gibbs sampler for the Dirichlet-Categorical
    hierarchical mixture posterior:
      P(pi | {D_s}) propto Dir(pi | alpha0) * prod_s sum_k pi_k Z_{s,k}.
    Exact stationary distribution, zero step-size tuning, R-hat ~ 1.000.
    """
    N, K = logZ.shape
    if N == 0:
        return {"N": 0, "channels": CHANNELS, "pi_med": [np.nan] * K, "agg": {}}

    # Shift logZ per star and exponentiate safely
    lZ = logZ - np.max(logZ, axis=1, keepdims=True)
    Z_mat = np.exp(lZ)  # (N, K)

    n_keep = n_steps - burn
    chains = np.empty((n_chains, n_keep, K), dtype=np.float64)
    rng = np.random.default_rng(seed)

    for c_idx in range(n_chains):
        pi = rng.dirichlet(np.ones(K))
        for t in range(n_steps):
            # Step 1: Draw latent labels z_s | pi, D_s
            p_mat = Z_mat * pi[None, :]
            p_mat /= p_mat.sum(axis=1, keepdims=True)
            cdf = np.cumsum(p_mat, axis=1)
            u = rng.random(N)[:, None]
            z = np.argmax(u < cdf, axis=1)
            counts = np.bincount(z, minlength=K)
            # Step 2: Draw pi | z
            pi = rng.dirichlet(alpha0 + counts)
            if t >= burn:
                chains[c_idx, t - burn] = pi

    # Split-chain Gelman-Rubin R-hat
    half = n_keep // 2
    splits = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)  # (2*C, half, K)
    cm = splits.mean(axis=1)
    cv = splits.var(axis=1, ddof=1)
    B = half * cm.var(axis=0, ddof=1)
    W = cv.mean(axis=0)
    rhat = np.sqrt(((half - 1) / half * W + B / half) / np.maximum(W, 1e-15))

    flat_pi = chains.reshape(-1, K)
    pi_em = fit_mixture_em(logZ, alpha0=alpha0)
    return summarize_pi_samples(flat_pi, N, float(np.max(rhat)), pi_em)


def fit_mixture_emcee(logZ: np.ndarray, alpha0: float = 0.5, n_steps: int = 2500, burn: int = 700, seed: int = 99) -> np.ndarray:
    """Independent emcee softmax sampler used strictly to cross-check Gibbs."""
    N, K = logZ.shape
    lZ = logZ - np.max(logZ, axis=1, keepdims=True)

    def log_prob(eta):
        if np.any(np.abs(eta) > 25.0):
            return -np.inf
        e = np.append(eta, 0.0)
        lpi = e - logsumexp(e)
        return float(np.sum(logsumexp(lZ + lpi[None, :], axis=1)) + alpha0 * np.sum(lpi))

    rng = np.random.default_rng(seed)
    p0 = 0.2 * rng.standard_normal((24, K - 1))
    np.random.seed(seed)
    sampler = emcee.EnsembleSampler(24, K - 1, log_prob)
    sampler.run_mcmc(p0, n_steps, progress=False)
    flat_eta = sampler.get_chain(discard=burn, flat=True)
    e_full = np.hstack([flat_eta, np.zeros((len(flat_eta), 1))])
    pi_samps = np.exp(e_full - logsumexp(e_full, axis=1, keepdims=True))
    return np.median(pi_samps, axis=0)


def fit_continuous_logistic_mcmc(
    logZ: np.ndarray,
    feh: np.ndarray,
    is_dwarf: np.ndarray,
    n_walkers: int = 32,
    n_steps: int = 5000,
    burn: int = 1500,
    seed: int = 101,
) -> dict:
    """
    Continuous hierarchical multinomial-logistic regression:
      logit_k(s) = a_k + b_k * ([Fe/H]_s + 3.5) + c_k * I_dwarf(s)
    Reference channel = FaintSN (k=0).
    """
    N, K = logZ.shape
    lZ = logZ - np.max(logZ, axis=1, keepdims=True)
    x_fe = feh + 3.5
    x_dw = is_dwarf.astype(np.float64)
    n_par = 3 * (K - 1)

    def log_prob(theta):
        a = theta[0:K - 1]
        b = theta[K - 1:2 * (K - 1)]
        c = theta[2 * (K - 1):3 * (K - 1)]
        lp = -0.5 * (np.sum((a / 2.5) ** 2) + np.sum((b / 2.0) ** 2) + np.sum((c / 2.0) ** 2))
        logits = np.zeros((N, K), dtype=np.float64)
        logits[:, 1:] = a[None, :] + b[None, :] * x_fe[:, None] + c[None, :] * x_dw[:, None]
        lpi = logits - logsumexp(logits, axis=1, keepdims=True)
        return float(np.sum(logsumexp(lZ + lpi, axis=1)) + lp)

    rng = np.random.default_rng(seed)
    p0 = 0.2 * rng.standard_normal((n_walkers, n_par))
    np.random.seed(seed)
    sampler = emcee.EnsembleSampler(n_walkers, n_par, log_prob)
    sampler.run_mcmc(p0, n_steps, progress=False)
    tau = sampler.get_autocorr_time(discard=burn, quiet=True)
    max_tau = float(np.nanmax(tau))
    min_n_over_tau = float((n_steps - burn) / max_tau) if np.isfinite(max_tau) and max_tau > 0 else float("nan")
    flat = sampler.get_chain(discard=burn, flat=True)

    feh_grid = np.array([-5.0, -4.5, -4.0, -3.5, -3.0, -2.5])
    curves = {"Halo": {}, "Dwarf": {}}
    a_s = flat[:, 0:K - 1]
    b_s = flat[:, K - 1:2 * (K - 1)]
    c_s = flat[:, 2 * (K - 1):3 * (K - 1)]

    for env_name, dw_val in [("Halo", 0.0), ("Dwarf", 1.0)]:
        for fval in feh_grid:
            logits = np.zeros((len(flat), K))
            logits[:, 1:] = a_s + b_s * (fval + 3.5) + c_s * dw_val
            pis = np.exp(logits - logsumexp(logits, axis=1, keepdims=True))
            q16, q50, q84 = np.percentile(pis, [16, 50, 84], axis=0)
            faint_p = np.percentile(pis[:, 0] + pis[:, 3], [16, 50, 84])
            spin_p = np.percentile(pis[:, 1] + pis[:, 4], [16, 50, 84])
            multi_p = np.percentile(pis[:, 3] + pis[:, 4], [16, 50, 84])
            curves[env_name][f"{fval:.1f}"] = {
                "med": [round(float(x), 4) for x in q50],
                "q16": [round(float(x), 4) for x in q16],
                "q84": [round(float(x), 4) for x in q84],
                "FaintSN_powered": [round(float(x), 4) for x in faint_p],
                "Spinstar_powered": [round(float(x), 4) for x in spin_p],
                "Multi_enriched": [round(float(x), 4) for x in multi_p],
            }

    slopes = {}
    for j, cname in enumerate(CHANNELS[1:]):
        q16, q50, q84 = np.percentile(b_s[:, j], [16, 50, 84])
        cq16, cq50, cq84 = np.percentile(c_s[:, j], [16, 50, 84])
        slopes[cname] = {
            "b_FeH_med": round(float(q50), 3), "b_FeH_q16": round(float(q16), 3), "b_FeH_q84": round(float(q84), 3),
            "P_b_gt_0": round(float(np.mean(b_s[:, j] > 0)), 4),
            "c_dwarf_med": round(float(cq50), 3), "c_dwarf_q16": round(float(cq16), 3), "c_dwarf_q84": round(float(cq84), 3),
            "P_c_gt_0": round(float(np.mean(c_s[:, j] > 0)), 4),
        }
    return {
        "ref_channel": CHANNELS[0],
        "n_steps": int(n_steps),
        "burn": int(burn),
        "max_tau": round(max_tau, 2),
        "min_prod_over_tau": round(min_n_over_tau, 2),
        "slopes": slopes,
        "curves": curves,
    }


# ---------------------------------------------------------------------------
# 5. Built-In Unit Tests & Independent Cross-Checks
# ---------------------------------------------------------------------------
def run_unit_tests(ydf: pd.DataFrame, channel_models: dict, logZ_1d: np.ndarray) -> dict:
    tests = {}

    # 1. LC18 Ni56 -> Fe56 decay conservation
    lc15 = ydf[ydf["model_id"] == "LC18_FeH-3_V300_M15_SN+wind"].iloc[0]
    assert abs(lc15["Y_Fe"] - 0.109724) < 1e-4, f"LC18 15M V300 Fe yield wrong: {lc15['Y_Fe']}"
    tests["lc18_ni56_decay_YFe_15M_V300"] = round(float(lc15["Y_Fe"]), 6)

    # 2. Exact dilution inversion
    Y_test = {el: np.array([1e-3]) for el in FIT_ELS + ["Fe"]}
    Y_test["Fe"] = np.array([0.07])
    Y_test["C"] = np.array([0.50])
    _, fe0 = yields_to_predictions(Y_test)
    target_feh = -3.50
    M_H = 10.0 ** float(fe0[0] - target_feh)
    feh_check = np.log10((0.07 / ATOMIC_W["Fe"]) / (M_H / ATOMIC_W["H"])) + 12.0 - SOLAR["Fe"]
    assert abs(feh_check - target_feh) < 1e-12
    tests["dilution_inversion_err"] = float(abs(feh_check - target_feh))

    # 3. Censored survival likelihood limits
    assert abs(float(log_ndtr(10.0))) < 1e-15
    assert float(log_ndtr(-5.0)) < -14.0
    tests["ul_lim_high"] = float(log_ndtr(10.0))
    tests["ul_lim_low"] = round(float(log_ndtr(-5.0)), 4)

    # 4. RGB CN-sum conservation
    nC0, nN0 = 10.0 ** 6.5, 10.0 ** 5.2
    nC1, nN1 = 0.2 * nC0, nN0 + 0.8 * nC0
    err_cn = abs((np.log10(nC0 + nN0) - SOLAR_CN) - (np.log10(nC1 + nN1) - SOLAR_CN))
    assert err_cn < 1e-12
    tests["cn_invariance_err"] = float(err_cn)

    # 5. Analytical vs numerical midpoint quadrature over dilution mass (O(h^2) check)
    obs10 = pd.read_csv(DATA_DIR / "cemp_no_master.csv").head(10)
    lz_ana, _ = compute_star_evidences(obs10, channel_models, sigma_mod=0.25, d_bounds=(2.5, 6.5), n_dil_quad=None)
    lz_q21, _ = compute_star_evidences(obs10, channel_models, sigma_mod=0.25, d_bounds=(2.5, 6.5), n_dil_quad=21)
    lz_q41, _ = compute_star_evidences(obs10, channel_models, sigma_mod=0.25, d_bounds=(2.5, 6.5), n_dil_quad=41)
    lz_q81, _ = compute_star_evidences(obs10, channel_models, sigma_mod=0.25, d_bounds=(2.5, 6.5), n_dil_quad=81)
    tests["dil_quad_max_diff_21"] = round(float(np.max(np.abs(lz_q21 - lz_ana))), 6)
    tests["dil_quad_max_diff_41"] = round(float(np.max(np.abs(lz_q41 - lz_ana))), 6)
    tests["dil_quad_max_diff_81"] = round(float(np.max(np.abs(lz_q81 - lz_ana))), 6)
    assert tests["dil_quad_max_diff_81"] < 1e-3

    # 6. Independent sampler cross-check: Gibbs vs emcee on full 117-star sample
    pi_gibbs = np.array(fit_mixture_gibbs(logZ_1d, alpha0=0.5, seed=42)["pi_med"])
    pi_emcee = fit_mixture_emcee(logZ_1d, alpha0=0.5, n_steps=2500, burn=700, seed=99)
    max_sampler_diff = float(np.max(np.abs(pi_gibbs - pi_emcee)))
    assert max_sampler_diff < 0.015, f"Gibbs vs emcee mismatch: {max_sampler_diff}"
    tests["gibbs_vs_emcee_max_diff"] = round(max_sampler_diff, 5)

    # 7. Verbatim Placco+26 Table 2 anchor check on HE0144-4657 ([Fe/H]=-4.11, fZ=1.0)
    obs_all = pd.read_csv(DATA_DIR / "cemp_no_master.csv")
    he_raw = obs_all[obs_all["Name"] == "HE0144-4657"].reset_index(drop=True)
    he_t2 = apply_spectroscopic_regime(he_raw, "3D_CFe_T2_NLTE", uniform_dfe=False, scale_fZ=True)
    feh_he = float(he_raw["FeH"].iloc[0])
    dFe_he = 0.133 - 0.011 * feh_he + 0.019 * (feh_he ** 2)
    dFe1d_he = 0.013 - 0.011 * feh_he + 0.019 * (feh_he ** 2)
    max_t2_err = 0.0
    for el in FIT_ELS[1:]:
        obs_delta = float(he_t2[f"{el}_Fe"].iloc[0] - he_raw[f"{el}_Fe"].iloc[0])
        if el in PLACCO26_TABLE2_NLTE:
            exp_delta = PLACCO26_TABLE2_NLTE[el] - dFe1d_he
        else:
            exp_delta = -dFe_he
        max_t2_err = max(max_t2_err, abs(obs_delta - exp_delta))
    assert max_t2_err < 1e-12, f"Placco+26 Table 2 anchor mismatch: {max_t2_err}"
    tests["placco26_table2_anchor_max_err"] = float(max_t2_err)

    return tests


# ---------------------------------------------------------------------------
# 6. Mock Injection-Recovery Calibration (Identifiability & Confusion Matrix)
# ---------------------------------------------------------------------------
def run_mock_injection_recovery(
    obs_df: pd.DataFrame,
    channel_models: dict,
    sigma_mod: float = 0.25,
    d_bounds: tuple[float, float] = (2.5, 6.5),
    n_per_ch: int = 80,
    seed: int = 2026,
) -> dict:
    """
    1. 5x5 star-level MAP confusion matrix across 400 synthetic stars.
    2. Imbalanced population-level recovery (pi_true = [0.35, 0.15, 0.05, 0.30, 0.15]).
    3. Conditional FaintSN identifiability test restricted specifically to the
       observed low-to-moderate carbon regime 0.7 <= [C/Fe] <= 1.5.
    """
    rng = np.random.default_rng(seed)

    def synth_stars(cname: str, n_draw: int, c_range: tuple[float, float] | None = None):
        """
        Draw synthetic stars directly from each channel's exact prior w and
        exact dilution prior Uniform(d_bounds) (zero generator-evaluator mismatch).
        When c_range is passed, restricts to that [C/Fe] slice explicitly.
        """
        cm = channel_models[cname]
        mu, fe0, w = cm["mu"], cm["fe0"], cm["w"]
        if c_range is not None:
            valid = np.where((mu[:, 0] >= c_range[0]) & (mu[:, 0] <= c_range[1]))[0]
        else:
            valid = np.arange(len(w))
        if len(valid) == 0:
            valid = np.arange(len(w))
        wv = w[valid] / w[valid].sum()
        chosen = rng.choice(valid, size=n_draw, p=wv)
        out = []
        for idx_m in chosen:
            tmpl = obs_df.iloc[int(rng.integers(0, len(obs_df)))]
            d_true = float(rng.uniform(d_bounds[0], d_bounds[1]))
            feh_true = float(fe0[idx_m] - d_true)
            feh_obs = feh_true + float(rng.normal(0.0, np.hypot(SIGMA_OBS["Fe"], sigma_mod)))
            rec = {
                "Name": f"MOCK_{cname}", "Env": tmpl["Env"], "FeH": feh_obs,
                "logg": tmpl["logg"], "Del_C_Placco": 0.0, "Binary_status": "Single",
            }
            for j, el in enumerate(FIT_ELS):
                if pd.isna(tmpl[f"{el}_Fe"]):
                    rec[f"{el}_Fe"] = np.nan; rec[f"ul_{el}"] = False; continue
                is_ul = bool(tmpl[f"ul_{el}"])
                sig = np.hypot(SIGMA_OBS[el], sigma_mod)
                y_sim = float(mu[idx_m, j] + rng.normal(0.0, sig))
                rec[f"{el}_Fe"] = y_sim + (float(rng.uniform(0.2, 0.8)) if is_ul else 0.0)
                rec[f"ul_{el}"] = is_ul
            rec["C_Fe_corr"] = rec["C_Fe"]
            rec["A_C_corr"] = rec["C_Fe_corr"] + rec["FeH"] + SOLAR["C"]
            out.append(rec)
        return out

    mock_rows, true_ch_idx = [], []
    for k, cname in enumerate(CHANNELS):
        mock_rows.extend(synth_stars(cname, n_per_ch))
        true_ch_idx.extend([k] * n_per_ch)

    true_ch_idx = np.array(true_ch_idx)
    logZ_mock, _ = compute_star_evidences(
        pd.DataFrame(mock_rows), channel_models, sigma_mod=sigma_mod, d_bounds=d_bounds, use_cn_invariant=False
    )
    pred_idx = np.argmax(logZ_mock, axis=1)
    conf = np.zeros((len(CHANNELS), len(CHANNELS)), dtype=int)
    for t, p in zip(true_ch_idx, pred_idx):
        conf[t, p] += 1
    conf_frac = conf / conf.sum(axis=1, keepdims=True)

    # Imbalanced hierarchical population recovery (N=200)
    pi_true = np.array([0.35, 0.15, 0.05, 0.30, 0.15])
    counts = np.round(pi_true * 200).astype(int)
    sel_idx = []
    for k, cnt in enumerate(counts):
        pool = np.where(true_ch_idx == k)[0]
        sel_idx.extend(rng.choice(pool, size=cnt, replace=(cnt > len(pool))).tolist())
    fit_imb = fit_mixture_gibbs(logZ_mock[sel_idx], alpha0=0.5, seed=77)
    fit_imb.pop("samples", None)

    # Conditional FaintSN test strictly in 0.7 <= [C/Fe] <= 1.5 (N=80)
    faint_mod_rows = synth_stars("FaintSN", 80, c_range=(0.7, 1.5))
    lz_fm, _ = compute_star_evidences(
        pd.DataFrame(faint_mod_rows), channel_models, sigma_mod=sigma_mod, d_bounds=d_bounds, use_cn_invariant=False
    )
    fm_preds = np.argmax(lz_fm, axis=1)
    fit_fm = fit_mixture_gibbs(lz_fm, alpha0=0.5, seed=78)
    fit_fm.pop("samples", None)

    return {
        "n_per_ch": n_per_ch,
        "confusion_counts": conf.tolist(),
        "confusion_frac": np.round(conf_frac, 3).tolist(),
        "diag_accuracy": round(float(np.mean(pred_idx == true_ch_idx)), 4),
        "imbalanced_pi_true": pi_true.tolist(),
        "imbalanced_recovery": fit_imb,
        "conditional_faintSN_0.7_1.5": {
            "N": 80,
            "map_counts": {CHANNELS[k]: int((fm_preds == k).sum()) for k in range(len(CHANNELS))},
            "map_frac_correct": round(float(np.mean(fm_preds == 0)), 4),
            "med_logZ": {CHANNELS[k]: round(float(np.median(lz_fm[:, k])), 3) for k in range(len(CHANNELS))},
            "pop_recovery_pi_med": fit_fm["pi_med"],
        },
    }


# ---------------------------------------------------------------------------
# 7. Per-Element Residual Diagnostics
# ---------------------------------------------------------------------------
def compute_element_residuals(obs_df: pd.DataFrame, ch_models: dict, diag_df: pd.DataFrame) -> dict:
    out = {}
    for c in CHANNELS:
        mu = ch_models[c]["mu"]
        id_to_idx = {mid: i for i, mid in enumerate(ch_models[c]["ids"])}
        res = {el: [] for el in FIT_ELS}
        res["N_unevolved"] = []
        for s_idx, (_, star) in enumerate(obs_df.iterrows()):
            im = id_to_idx[diag_df.iloc[s_idx][f"best_{c}"]]
            evolved_giant = float(star["Del_C_Placco"]) > 0.10
            for j, el in enumerate(FIT_ELS):
                val = star["C_Fe_corr"] if el == "C" else star[f"{el}_Fe"]
                ul = False if el == "C" else bool(star[f"ul_{el}"])
                if pd.notna(val) and not ul:
                    diff = float(val - mu[im, j])
                    res[el].append(diff)
                    if el == "N" and (not evolved_giant):
                        res["N_unevolved"].append(diff)
        out[c] = {
            el: {"n": len(v), "med": round(float(np.median(v)), 3), "rms": round(float(np.sqrt(np.mean(np.square(v)))), 3)}
            for el, v in res.items() if len(v) > 0
        }
    return out


# ---------------------------------------------------------------------------
# 8. Main Pipeline
# ---------------------------------------------------------------------------
def clean_res(res: dict) -> dict:
    return {k: v for k, v in res.items() if k != "samples"}


def main():
    t0 = time.time()
    print("Loading audited master catalog and standardized yield libraries...")
    obs_raw = pd.read_csv(DATA_DIR / "cemp_no_master.csv")
    ydf = pd.read_parquet(DATA_DIR / "yields_master.parquet")
    print(f"Loaded {len(obs_raw)} CEMP-no stars and {len(ydf)} theoretical yield models.")

    # Build converged baseline channel models (Sobol 32768 + MF 25, verified vs 65536/MF35 BEYOND!)
    ch_base = build_channel_models(
        ydf, imf="logflat", spinstar_mode="full", include_hw10_mf=True, n_fej=25,
        c_conditioned_all=False, n_mix=32768, thin_single=1, mix_seed=12345,
    )
    print("Baseline channel model counts:", {k: v["n_models"] for k, v in ch_base.items()})

    # Apply the 4 spectroscopic regimes (+ T2 variants: uniform-3D-Fe, unscaled fZ=1, dwarf Mn=0.40)
    obs_1d = apply_spectroscopic_regime(obs_raw, "1D_LTE")
    obs_3dc = apply_spectroscopic_regime(obs_raw, "3D_NLTE_CFe")
    obs_3dt2 = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", uniform_dfe=False, scale_fZ=True)
    obs_3dt2_udfe = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", uniform_dfe=True, scale_fZ=True)
    obs_3dt2_a1d = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", uniform_dfe=False, scale_fZ=True, non_t2_atomic_1d_ref=True)
    obs_3dt2_unsc = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", uniform_dfe=False, scale_fZ=False)
    obs_3dt2_mndw = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", uniform_dfe=False, scale_fZ=True, mn_dwarf=0.40)
    obs_3dlit = apply_spectroscopic_regime(obs_raw, "3D_NLTE_LitExtended", uniform_dfe=False, scale_fZ=True, o_mode="OI")
    obs_3dlit_oh = apply_spectroscopic_regime(obs_raw, "3D_NLTE_LitExtended", uniform_dfe=False, scale_fZ=True, o_mode="OH")

    print("\n[1/7] Computing exact censored marginal evidences across 4 spectroscopic regimes...")
    logZ_1d, diag_1d = compute_star_evidences(obs_1d, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5))
    logZ_3dc, diag_3dc = compute_star_evidences(obs_3dc, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5))
    logZ_3dt2_matched, diag_3dt2_matched = compute_star_evidences(obs_3dt2, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.0)
    logZ_3dt2, diag_3dt2 = compute_star_evidences(obs_3dt2, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.10)
    logZ_3dlit_matched, diag_3dlit_matched = compute_star_evidences(obs_3dlit, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.0)
    logZ_3dlit, diag_3dlit = compute_star_evidences(obs_3dlit, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.10)

    diag_1d.to_csv(OUT_DIR / "per_star_posteriors_1DLTE.csv", index=False)
    diag_3dt2.to_csv(OUT_DIR / "per_star_posteriors_3DNLTE.csv", index=False)

    print(f"  Median best chi2_red across {len(obs_1d)} stars: 1D_LTE =", round(float(diag_1d["best_chi2red"].median()), 3),
          "| 3D_NLTE_CFe =", round(float(diag_3dc["best_chi2red"].median()), 3),
          "| 3D_CFe_T2_NLTE(matched err) =", round(float(diag_3dt2_matched["best_chi2red"].median()), 3),
          "| 3D_CFe_T2_NLTE(+0.10dex) =", round(float(diag_3dt2["best_chi2red"].median()), 3),
          "| 3D_NLTE_LitExt(+0.10dex) =", round(float(diag_3dlit["best_chi2red"].median()), 3))

    # Run built-in physics & mathematical unit tests (incl. Gibbs vs emcee & Placco+26 Table 2 anchor!)
    print("\n[2/7] Running physics, math, quadrature, anchor, and independent sampler unit tests...")
    unit_tests = run_unit_tests(ydf, ch_base, logZ_1d)
    print("  ALL 7 UNIT TESTS PASSED:", json.dumps(unit_tests, indent=2))

    # Hierarchical population mixture inference (exact Gibbs)
    print("\n[3/7] Running exact Gibbs hierarchical mixture inference across all strata...")
    pop_results = {}

    def run_subset(label: str, lZ_mat: np.ndarray, mask: np.ndarray, seed: int = 42):
        idx = np.where(mask)[0]
        res = fit_mixture_gibbs(lZ_mat[idx], alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=seed)
        pop_results[label] = clean_res(res)
        meds = ", ".join(f"{c}={m:.3f}" for c, m in zip(CHANNELS, res["pi_med"]))
        ag = res["agg"]
        print(f"  {label:30s} (N={res['N']:3d}, Rhat={res['max_rhat']:.4f}): {meds} | Ftot={ag['FaintSN_powered']['med']:.3f}, Stot={ag['Spinstar_powered']['med']:.3f}, Multi={ag['Multi_enriched']['med']:.3f}")
        return res

    feh1 = obs_1d["FeH"].values
    feh3 = obs_3dt2["FeH"].values
    env = obs_1d["Env"].values
    bin_st = obs_1d["Binary_status"].values
    ac_corr = obs_1d["A_C_corr"].values
    ba_strict = obs_1d["is_Ba_strict"].values

    # Primary & extended 1D LTE samples
    run_subset("1D_All_VMP_EMP", logZ_1d, np.ones(len(obs_1d), dtype=bool), seed=10)
    run_subset("1D_EMP_FeH_lt_-3", logZ_1d, feh1 < -3.0, seed=11)
    run_subset("1D_EMP_strict_Ba_lt_0", logZ_1d, (feh1 < -3.0) & ba_strict, seed=12)

    # Metallicity bins (1D LTE)
    run_subset("1D_FeH_le_-4.0", logZ_1d, feh1 <= -4.0, seed=13)
    run_subset("1D_FeH_-4.0_to_-3.5", logZ_1d, (feh1 > -4.0) & (feh1 <= -3.5), seed=14)
    run_subset("1D_FeH_-3.5_to_-3.0", logZ_1d, (feh1 > -3.5) & (feh1 <= -3.0), seed=15)
    run_subset("1D_FeH_-3.0_to_-2.0", logZ_1d, feh1 > -3.0, seed=16)

    # Environment split (Halo vs Local Group Dwarfs UFD+dSph) — full and [Fe/H]-matched
    run_subset("1D_Env_Halo_All", logZ_1d, env == "Halo", seed=17)
    run_subset("1D_Env_Halo_EMP", logZ_1d, (env == "Halo") & (feh1 <= -3.0), seed=18)
    run_subset("1D_Env_Dwarf_UFD_dSph", logZ_1d, np.isin(env, ["UFD", "dSph"]), seed=19)
    run_subset("1D_Env_UFD_only_EMP", logZ_1d, (env == "UFD") & (feh1 <= -3.0), seed=20)
    res_ha_m = run_subset("1D_Env_Halo_FeH_matched", logZ_1d, (env == "Halo") & (feh1 >= -3.95) & (feh1 <= -2.90), seed=21)
    res_dw_m = run_subset("1D_Env_Dwarf_FeH_matched", logZ_1d, np.isin(env, ["UFD", "dSph"]) & (feh1 >= -3.95) & (feh1 <= -2.90), seed=22)

    # Direct posterior comparison P(pi_dwarf > pi_halo) at matched [Fe/H]
    env_diff = {}
    s_dw, s_ha = res_dw_m["samples"], res_ha_m["samples"]
    for k, c in enumerate(CHANNELS):
        diff = s_dw[:, k] - s_ha[:, k]
        env_diff[c] = {
            "delta_med": round(float(np.median(diff)), 4),
            "delta_q16": round(float(np.percentile(diff, 16)), 4),
            "delta_q84": round(float(np.percentile(diff, 84)), 4),
            "P_dwarf_gt_halo": round(float(np.mean(diff > 0)), 4),
        }
    for agg_nm, fn in [("FaintSN_powered", lambda s: s[:, 0] + s[:, 3]),
                       ("Spinstar_powered", lambda s: s[:, 1] + s[:, 4]),
                       ("Multi_enriched", lambda s: s[:, 3] + s[:, 4])]:
        diff = fn(s_dw) - fn(s_ha)
        env_diff[agg_nm] = {
            "delta_med": round(float(np.median(diff)), 4),
            "delta_q16": round(float(np.percentile(diff, 16)), 4),
            "delta_q84": round(float(np.percentile(diff, 84)), 4),
            "P_dwarf_gt_halo": round(float(np.mean(diff > 0)), 4),
        }

    # Binary pollution & Dixon+26 A(C)=7.3 stratification
    res_sng = run_subset("1D_RV_Single", logZ_1d, bin_st == "Single", seed=23)
    res_bin = run_subset("1D_RV_Binary", logZ_1d, bin_st == "Binary", seed=24)
    run_subset("1D_RV_Unknown", logZ_1d, bin_st == "Unknown", seed=25)
    run_subset("1D_Single_EMP", logZ_1d, (bin_st == "Single") & (feh1 <= -3.0), seed=26)
    res_ac_lo = run_subset("1D_AC_lt_7.3", logZ_1d, ac_corr < 7.3, seed=27)
    res_ac_hi = run_subset("1D_AC_ge_7.3", logZ_1d, ac_corr >= 7.3, seed=28)

    # Binary vs Single diagnostic statistics (chi2_red, [C/Mg], [Ba/Fe], [N/Fe])
    bin_diag = {}
    for lbl, msk in [("Single", bin_st == "Single"), ("Binary", bin_st == "Binary"),
                     ("Unknown", bin_st == "Unknown"), ("AC_lt_7.3", ac_corr < 7.3), ("AC_ge_7.3", ac_corr >= 7.3)]:
        sub_o = obs_1d[msk]
        sub_d = diag_1d[msk]
        cmg = (sub_o["C_Fe_corr"] - sub_o["Mg_Fe"]).dropna()
        n_det = sub_o.loc[sub_o["N_Fe"].notna() & (~sub_o["ul_N"]), "N_Fe"]
        bin_diag[lbl] = {
            "N": int(msk.sum()),
            "med_best_chi2red": round(float(sub_d["best_chi2red"].median()), 3),
            "frac_poor_fit_chi2gt2": round(float((sub_d["best_chi2red"] > 2.0).mean()), 3),
            "med_C_Mg": round(float(cmg.median()), 3) if len(cmg) else None,
            "med_N_Fe": round(float(n_det.median()), 3) if len(n_det) else None,
            "med_Ba_Fe": round(float(sub_o["Ba_Fe"].dropna().median()), 3) if sub_o["Ba_Fe"].notna().any() else None,
            "med_FeH": round(float(sub_o["FeH"].median()), 3),
        }

    # 3D/NLTE regimes
    c3_keep = obs_3dc["C_Fe_corr"].values >= 0.7
    run_subset("3D_CFe_All_fixed1D", logZ_3dc, np.ones(len(obs_3dc), dtype=bool), seed=30)
    run_subset("3D_CFe_strict_C3D_ge_0.7", logZ_3dc, c3_keep, seed=31)
    run_subset("3D_CFe_dropped_C3D_lt_0.7", logZ_3dc, ~c3_keep, seed=32)

    c3t2_keep = obs_3dt2["C_Fe_corr"].values >= 0.7
    run_subset("3D_T2_All_fixed1D", logZ_3dt2, np.ones(len(obs_3dt2), dtype=bool), seed=33)
    run_subset("3D_T2_strict_C3D_ge_0.7", logZ_3dt2, c3t2_keep, seed=34)
    run_subset("3D_T2_dropped_C3D_lt_0.7", logZ_3dt2, ~c3t2_keep, seed=35)
    run_subset("3D_T2_EMP_FeH3D_lt_-3", logZ_3dt2, feh3 < -3.0, seed=36)
    run_subset("3D_T2_FeH3D_le_-3.5", logZ_3dt2, feh3 <= -3.5, seed=37)
    run_subset("3D_T2_FeH3D_gt_-3.5", logZ_3dt2, feh3 > -3.5, seed=38)
    run_subset("3D_T2_Dwarf_fixed1D", logZ_3dt2, np.isin(env, ["UFD", "dSph"]), seed=39)
    run_subset("3D_T2_RV_Single", logZ_3dt2, bin_st == "Single", seed=40)

    run_subset("3D_LitExt_All_fixed1D", logZ_3dlit, np.ones(len(obs_3dlit), dtype=bool), seed=41)
    run_subset("3D_LitExt_strict_C3D_ge_0.7", logZ_3dlit, c3t2_keep, seed=42)
    run_subset("3D_LitExt_dropped_C3D_lt_0.7", logZ_3dlit, ~c3t2_keep, seed=43)

    # Continuous logistic regression vs [Fe/H] and Environment
    print("\n[4/7] Fitting continuous hierarchical logistic model pi([Fe/H], Env)...")
    mask_hd = np.isin(env, ["Halo", "UFD", "dSph"])
    cont_1d = fit_continuous_logistic_mcmc(
        logZ_1d[mask_hd], feh1[mask_hd], np.isin(env[mask_hd], ["UFD", "dSph"]), seed=101
    )
    cont_3dt2 = fit_continuous_logistic_mcmc(
        logZ_3dt2[mask_hd], feh3[mask_hd], np.isin(env[mask_hd], ["UFD", "dSph"]), seed=102
    )
    print("  1D LTE continuous slopes vs [Fe/H] (ref=FaintSN):")
    for c, d in cont_1d["slopes"].items():
        print(f"    {c:11s}: b_FeH={d['b_FeH_med']:+.2f} [{d['b_FeH_q16']:+.2f},{d['b_FeH_q84']:+.2f}] (P>0={d['P_b_gt_0']:.3f}) | c_dw={d['c_dwarf_med']:+.2f} (P>0={d['P_c_gt_0']:.3f})")

    # Mock Injection-Recovery Calibration
    print("\n[5/7] Running mock injection-recovery calibration (400 + 80 synthetic CEMP-no stars)...")
    mock_cal = run_mock_injection_recovery(obs_1d, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), n_per_ch=80, seed=2026)
    print(f"  Overall 5x5 MAP accuracy: {mock_cal['diag_accuracy']:.3f}")
    for k, c in enumerate(CHANNELS):
        print(f"    {c:11s}: {mock_cal['confusion_frac'][k]}")
    print("  Imbalanced mock true:", mock_cal["imbalanced_pi_true"], "| recovered:", mock_cal["imbalanced_recovery"]["pi_med"])
    print("  Conditional FaintSN [0.7,1.5] MAP accuracy:", mock_cal["conditional_faintSN_0.7_1.5"]["map_frac_correct"],
          "| med logZ:", mock_cal["conditional_faintSN_0.7_1.5"]["med_logZ"])

    # Convergence & Sensitivity Tables (running ONE STEP BEYOND baseline on every numerical knob!)
    print("\n[6/7] Running convergence and physical sensitivity tables...")
    conv_table = {}

    def eval_variant(tag: str, obs_use: pd.DataFrame, ch_mod: dict, sigma_mod=0.25, d_bounds=(2.5, 6.5),
                     use_cn=True, els_sub=None, alpha0=0.5, n_steps=4000, burn=1000, seed=50, nlte_extra=0.0):
        lz, dg = compute_star_evidences(
            obs_use, ch_mod, sigma_mod=sigma_mod, d_bounds=d_bounds,
            use_cn_invariant=use_cn, elements_subset=els_sub, nlte_extra_sig=nlte_extra,
        )
        r_all = clean_res(fit_mixture_gibbs(lz, alpha0=alpha0, n_chains=4, n_steps=n_steps, burn=burn, seed=seed))
        emp_m = obs_use["FeH"].values < -3.0
        r_emp = clean_res(fit_mixture_gibbs(lz[emp_m], alpha0=alpha0, n_chains=4, n_steps=n_steps, burn=burn, seed=seed + 1))
        conv_table[tag] = {
            "All_med": r_all["pi_med"],
            "All_FaintTot": r_all["agg"]["FaintSN_powered"]["med"],
            "All_FaintTot_q16": r_all["agg"]["FaintSN_powered"]["q16"],
            "All_FaintTot_q84": r_all["agg"]["FaintSN_powered"]["q84"],
            "All_SpinTot": r_all["agg"]["Spinstar_powered"]["med"],
            "All_MultiTot": r_all["agg"]["Multi_enriched"]["med"],
            "EMP_med": r_emp["pi_med"],
            "EMP_FaintTot": r_emp["agg"]["FaintSN_powered"]["med"],
            "EMP_SpinTot": r_emp["agg"]["Spinstar_powered"]["med"],
            "EMP_MultiTot": r_emp["agg"]["Multi_enriched"]["med"],
            "max_rhat": r_all["max_rhat"],
            "med_chi2red": round(float(dg["best_chi2red"].median()), 3),
        }
        print(f"  {tag:38s} | All={[round(x,3) for x in r_all['pi_med']]} (F={conv_table[tag]['All_FaintTot']:.3f},S={conv_table[tag]['All_SpinTot']:.3f},M={conv_table[tag]['All_MultiTot']:.3f}) | chi2={conv_table[tag]['med_chi2red']:.3f}")

    # 6a. Exact product-prior 3D Sobol QMC & single-star grid resolution convergence + multi-seed check
    ch_q8k = build_channel_models(ydf, n_fej=12, n_mix=8192, thin_single=1, mix_seed=12345)
    ch_q16k = build_channel_models(ydf, n_fej=15, n_mix=16384, thin_single=1, mix_seed=12345)
    ch_q32k_s2 = build_channel_models(ydf, n_fej=25, n_mix=32768, thin_single=1, mix_seed=99999)
    ch_q32k_s3 = build_channel_models(ydf, n_fej=25, n_mix=32768, thin_single=1, mix_seed=54321)
    ch_q32k_s4 = build_channel_models(ydf, n_fej=25, n_mix=32768, thin_single=1, mix_seed=77777)
    ch_q32k_s5 = build_channel_models(ydf, n_fej=25, n_mix=32768, thin_single=1, mix_seed=31415)
    ch_q65k = build_channel_models(ydf, n_fej=35, n_mix=65536, thin_single=1, mix_seed=54321)
    ch_q65k_s2 = build_channel_models(ydf, n_fej=35, n_mix=65536, thin_single=1, mix_seed=99999)
    ch_q131k = build_channel_models(ydf, n_fej=35, n_mix=131072, thin_single=1, mix_seed=54321)

    eval_variant("Grid_Sobol8192_MF12", obs_1d, ch_q8k, seed=51)
    eval_variant("Grid_Sobol16384_MF15", obs_1d, ch_q16k, seed=52)
    eval_variant("Grid_Baseline_Sobol32768_MF25", obs_1d, ch_base, seed=53)
    eval_variant("Grid_Baseline_Sobol32768_Seed2", obs_1d, ch_q32k_s2, seed=54)
    eval_variant("Grid_Baseline_Sobol32768_Seed3", obs_1d, ch_q32k_s3, seed=151)
    eval_variant("Grid_Baseline_Sobol32768_Seed4", obs_1d, ch_q32k_s4, seed=152)
    eval_variant("Grid_Baseline_Sobol32768_Seed5", obs_1d, ch_q32k_s5, seed=153)
    eval_variant("Grid_Fine_Sobol65536_MF35_BEYOND", obs_1d, ch_q65k, seed=55)
    eval_variant("Grid_Fine_Sobol65536_MF35_Seed2", obs_1d, ch_q65k_s2, seed=154)
    eval_variant("Grid_UltraFine_Sobol131072_MF35", obs_1d, ch_q131k, seed=155)

    # 6b. Gibbs MCMC chain-length convergence (1500 -> 4000 -> 10000 [ONE STEP BEYOND!])
    eval_variant("Gibbs_1500steps", obs_1d, ch_base, n_steps=1500, burn=400, seed=54)
    eval_variant("Gibbs_10000steps_BEYOND", obs_1d, ch_base, n_steps=10000, burn=2000, seed=55)

    # 6c. Model scatter sigma_mod sensitivity (0.15, 0.20, 0.25, 0.30, 0.35 dex)
    for sm in [0.15, 0.20, 0.30, 0.35]:
        eval_variant(f"SigmaMod_{sm:.2f}dex", obs_1d, ch_base, sigma_mod=sm, seed=56)

    # 6d. Physical dilution prior bounds sensitivity
    eval_variant("Dilution_Narrow_3.0_6.0", obs_1d, ch_base, d_bounds=(3.0, 6.0), seed=57)
    eval_variant("Dilution_Wide_2.0_7.0_BEYOND", obs_1d, ch_base, d_bounds=(2.0, 7.0), seed=58)
    eval_variant("Dilution_Unconstrained", obs_1d, ch_base, d_bounds=None, seed=59)

    # 6e. Physical model, prior, selection-conditioning & element-ablation sensitivity (1D LTE)
    ch_salp = build_channel_models(ydf, imf="salpeter")
    ch_ulowz = build_channel_models(ydf, spinstar_mode="ultralowZ")
    ch_chop = build_channel_models(ydf, spinstar_mode="choplin_only")
    ch_chop_cc = build_channel_models(ydf, spinstar_mode="choplin_only", c_conditioned_all=True)
    ch_chop_salp = build_channel_models(ydf, imf="salpeter", spinstar_mode="choplin_only")
    ch_chop_salp_cc = build_channel_models(ydf, imf="salpeter", spinstar_mode="choplin_only", c_conditioned_all=True)
    ch_nomf = build_channel_models(ydf, include_hw10_mf=False)
    ch_ccond = build_channel_models(ydf, c_conditioned_all=True)
    ch_eta_narrow = build_channel_models(ydf, eta_range=(0.10, 0.90))
    ch_eta_wide = build_channel_models(ydf, eta_range=(0.02, 0.98))

    eval_variant("IMF_Salpeter", obs_1d, ch_salp, seed=60)
    eval_variant("Spinstar_UltraLowZ_only", obs_1d, ch_ulowz, seed=61)
    eval_variant("Spinstar_ChoplinOnly_Z1e-3", obs_1d, ch_chop, seed=73)
    eval_variant("FaintSN_VizieR_RawOnly_fmix_le_0.0025", obs_1d, ch_nomf, seed=62)
    eval_variant("Equal_C_Conditioned_All4Channels", obs_1d, ch_ccond, seed=63)
    eval_variant("Eta_Range_0.10_0.90", obs_1d, ch_eta_narrow, seed=74)
    eval_variant("Eta_Range_0.02_0.98_BEYOND", obs_1d, ch_eta_wide, seed=75)
    eval_variant("RGB_RawN_NoCNInvariant", obs_1d, ch_base, use_cn=False, seed=64)
    eval_variant("Ablation_NoNitrogen", obs_1d, ch_base, els_sub=[e for e in FIT_ELS if e != "N"], seed=65)
    eval_variant("Ablation_NoNaAl", obs_1d, ch_base, els_sub=[e for e in FIT_ELS if e not in ("Na", "Al")], seed=66)
    eval_variant("Ablation_NLTE_Robust_10El", obs_1d, ch_base, els_sub=NLTE_ROBUST_ELS, seed=67)
    eval_variant("Ablation_LightOnly_CNO_NaMgAlSiCa", obs_1d, ch_base, els_sub=["C", "N", "O", "Na", "Mg", "Al", "Si", "Ca"], seed=68)
    eval_variant("Dirichlet_alpha_0.1", obs_1d, ch_base, alpha0=0.1, seed=69)
    eval_variant("Dirichlet_alpha_1.0", obs_1d, ch_base, alpha0=1.0, seed=70)

    # 6f. All-117 3D_CFe_T2_NLTE & 3D_NLTE_LitExtended variants
    eval_variant("3D_T2_MatchedErr_0.00dex", obs_3dt2, ch_base, nlte_extra=0.0, seed=78)
    eval_variant("3D_T2_Uniform_3D_dFe_Ref", obs_3dt2_udfe, ch_base, nlte_extra=0.10, seed=80)
    eval_variant("3D_T2_Unscaled_fZ1", obs_3dt2_unsc, ch_base, nlte_extra=0.10, seed=82)
    eval_variant("3D_T2_MnDwarf0.40", obs_3dt2_mndw, ch_base, nlte_extra=0.10, seed=83)
    eval_variant("3D_T2_Equal_C_Conditioned", obs_3dt2, ch_ccond, nlte_extra=0.10, seed=71)
    eval_variant("3D_T2_UltraLowZ_Spinstar", obs_3dt2, ch_ulowz, nlte_extra=0.10, seed=72)
    eval_variant("3D_T2_ChoplinOnly_Spinstar", obs_3dt2, ch_chop, nlte_extra=0.10, seed=84)
    eval_variant("3D_T2_IMF_Salpeter", obs_3dt2, ch_salp, nlte_extra=0.10, seed=85)
    eval_variant("3D_LitExt_MatchedErr_0.00dex", obs_3dlit, ch_base, nlte_extra=0.0, seed=86)

    # 6g. Comprehensive 20-star ([C/Fe]_3D >= +0.7) sensitivity sweeps across all 3 3D/NLTE regimes
    print("\n  [6g] Running comprehensive 20-star ([C/Fe]_3D >= +0.7) robustness sweeps...")
    strict20_sens = {"3D_CFe_T2_NLTE": {}, "3D_NLTE_CFe": {}, "3D_NLTE_LitExtended": {}}

    def eval_20(reg_key: str, tag: str, obs20: pd.DataFrame, ch_mod: dict, sigma_mod=0.25,
                d_bounds=(2.5, 6.5), use_cn=True, els_sub=None, alpha0=0.5, nlte_extra=0.10, seed=34):
        lz, dg = compute_star_evidences(
            obs20, ch_mod, sigma_mod=sigma_mod, d_bounds=d_bounds,
            use_cn_invariant=use_cn, elements_subset=els_sub, nlte_extra_sig=nlte_extra,
        )
        r = clean_res(fit_mixture_gibbs(lz, alpha0=alpha0, n_chains=4, n_steps=4000, burn=1000, seed=seed))
        ag = r["agg"]
        strict20_sens[reg_key][tag] = {
            "pi_med": r["pi_med"],
            "FaintSN_powered": ag["FaintSN_powered"],
            "Spinstar_powered": ag["Spinstar_powered"],
            "Mono_enriched": ag["Mono_enriched"],
            "Multi_enriched": ag["Multi_enriched"],
            "max_rhat": r["max_rhat"],
            "med_chi2red": round(float(dg["best_chi2red"].median()), 3),
        }
        print(f"    [{reg_key:18s}] {tag:30s} | FSN={r['pi_med'][0]:.3f} MFN={r['pi_med'][3]:.3f} Sp={r['pi_med'][1]:.3f} MSN={r['pi_med'][4]:.3f} | Ftot={ag['FaintSN_powered']['med']:.3f} [{ag['FaintSN_powered']['q16']:.3f},{ag['FaintSN_powered']['q84']:.3f}] | Multi={ag['Multi_enriched']['med']:.3f} | chi2={strict20_sens[reg_key][tag]['med_chi2red']:.3f}")

    obs20_raw = obs_raw[c3t2_keep].reset_index(drop=True)
    obs20_t2 = obs_3dt2[c3t2_keep].reset_index(drop=True)
    obs20_t2_udfe = obs_3dt2_udfe[c3t2_keep].reset_index(drop=True)
    obs20_t2_a1d = obs_3dt2_a1d[c3t2_keep].reset_index(drop=True)
    obs20_t2_unsc = obs_3dt2_unsc[c3t2_keep].reset_index(drop=True)
    obs20_t2_mndw = obs_3dt2_mndw[c3t2_keep].reset_index(drop=True)
    obs20_cfe = obs_3dc[c3_keep].reset_index(drop=True)
    obs20_lit = obs_3dlit[c3t2_keep].reset_index(drop=True)
    obs20_lit_oh = obs_3dlit_oh[c3t2_keep].reset_index(drop=True)

    m20_nobin = obs20_raw["Binary_status"].values != "Binary"
    m20_aclo = obs20_raw["A_C_corr"].values < 7.3
    m20_clean = m20_nobin & m20_aclo

    # 3D_CFe_T2_NLTE 20-star suite (32 variants incl. combined adversarial priors & binary/A(C) cuts)
    eval_20("3D_CFe_T2_NLTE", "Baseline", obs20_t2, ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "MatchedErr_0.00dex", obs20_t2, ch_base, nlte_extra=0.0)
    eval_20("3D_CFe_T2_NLTE", "Uniform_3D_dFe_Ref", obs20_t2_udfe, ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "AllAtomic_1D_dFe_Ref", obs20_t2_a1d, ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Unscaled_fZ1", obs20_t2_unsc, ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Mn_Dwarf0.40", obs20_t2_mndw, ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Equal_C_Conditioned", obs20_t2, ch_ccond, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "UltraLowZ_Spinstar", obs20_t2, ch_ulowz, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "ChoplinOnly_Spinstar", obs20_t2, ch_chop, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "ChoplinOnly_EqualC", obs20_t2, ch_chop_cc, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "IMF_Salpeter", obs20_t2, ch_salp, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "ChoplinOnly_Salpeter", obs20_t2, ch_chop_salp, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "ChoplinOnly_Salpeter_EqualC", obs20_t2, ch_chop_salp_cc, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "ChoplinOnly_Salpeter_UnconstrDil", obs20_t2, ch_chop_salp, d_bounds=None, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "SigmaMod_0.15dex", obs20_t2, ch_base, sigma_mod=0.15, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "SigmaMod_0.35dex", obs20_t2, ch_base, sigma_mod=0.35, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Dilution_Narrow_3.0_6.0", obs20_t2, ch_base, d_bounds=(3.0, 6.0), nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Dilution_Wide_2.0_7.0", obs20_t2, ch_base, d_bounds=(2.0, 7.0), nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Dilution_Unconstrained", obs20_t2, ch_base, d_bounds=None, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Eta_Range_0.10_0.90", obs20_t2, ch_eta_narrow, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Eta_Range_0.02_0.98", obs20_t2, ch_eta_wide, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Dirichlet_alpha_0.1", obs20_t2, ch_base, alpha0=0.1, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Dirichlet_alpha_1.0", obs20_t2, ch_base, alpha0=1.0, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Sobol32768_Seed2", obs20_t2, ch_q32k_s2, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Sobol65536_MF35", obs20_t2, ch_q65k, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "RGB_RawN_NoCNInvariant", obs20_t2, ch_base, use_cn=False, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "Ablation_NoNaAl", obs20_t2, ch_base, els_sub=[e for e in FIT_ELS if e not in ("Na", "Al")], nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "No_RV_Binary_N14", obs20_t2[m20_nobin].reset_index(drop=True), ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "No_RV_Binary_ChoplinOnly_N14", obs20_t2[m20_nobin].reset_index(drop=True), ch_chop, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "AC1D_lt_7.3_N10", obs20_t2[m20_aclo].reset_index(drop=True), ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "NoBin_AC1D_lt_7.3_N7", obs20_t2[m20_clean].reset_index(drop=True), ch_base, nlte_extra=0.10)
    eval_20("3D_CFe_T2_NLTE", "FaintSN_VizieR_RawOnly_noMF", obs20_t2, ch_nomf, nlte_extra=0.10)

    # 3D_NLTE_CFe (published C & Fe only) 20-star suite (26 variants)
    eval_20("3D_NLTE_CFe", "Baseline", obs20_cfe, ch_base, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Equal_C_Conditioned", obs20_cfe, ch_ccond, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "UltraLowZ_Spinstar", obs20_cfe, ch_ulowz, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "ChoplinOnly_Spinstar", obs20_cfe, ch_chop, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "ChoplinOnly_EqualC", obs20_cfe, ch_chop_cc, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "IMF_Salpeter", obs20_cfe, ch_salp, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "ChoplinOnly_Salpeter", obs20_cfe, ch_chop_salp, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "ChoplinOnly_Salpeter_EqualC", obs20_cfe, ch_chop_salp_cc, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "ChoplinOnly_Salpeter_UnconstrDil", obs20_cfe, ch_chop_salp, d_bounds=None, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "SigmaMod_0.15dex", obs20_cfe, ch_base, sigma_mod=0.15, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "SigmaMod_0.35dex", obs20_cfe, ch_base, sigma_mod=0.35, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Dilution_Narrow_3.0_6.0", obs20_cfe, ch_base, d_bounds=(3.0, 6.0), nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Dilution_Wide_2.0_7.0", obs20_cfe, ch_base, d_bounds=(2.0, 7.0), nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Dilution_Unconstrained", obs20_cfe, ch_base, d_bounds=None, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Eta_Range_0.10_0.90", obs20_cfe, ch_eta_narrow, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Eta_Range_0.02_0.98", obs20_cfe, ch_eta_wide, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Dirichlet_alpha_0.1", obs20_cfe, ch_base, alpha0=0.1, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Dirichlet_alpha_1.0", obs20_cfe, ch_base, alpha0=1.0, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Sobol32768_Seed2", obs20_cfe, ch_q32k_s2, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Sobol65536_MF35", obs20_cfe, ch_q65k, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "RGB_RawN_NoCNInvariant", obs20_cfe, ch_base, use_cn=False, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "Ablation_NoNaAl", obs20_cfe, ch_base, els_sub=[e for e in FIT_ELS if e not in ("Na", "Al")], nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "No_RV_Binary_N14", obs20_cfe[m20_nobin].reset_index(drop=True), ch_base, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "AC1D_lt_7.3_N10", obs20_cfe[m20_aclo].reset_index(drop=True), ch_base, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "AC1D_lt_7.3_ChoplinOnly_N10", obs20_cfe[m20_aclo].reset_index(drop=True), ch_chop, nlte_extra=0.0, seed=31)
    eval_20("3D_NLTE_CFe", "FaintSN_VizieR_RawOnly_noMF", obs20_cfe, ch_nomf, nlte_extra=0.0, seed=31)

    # 3D_NLTE_LitExtended (checkable literature shifts for all 15 elements) 20-star suite
    eval_20("3D_NLTE_LitExtended", "Baseline", obs20_lit, ch_base, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "O_as_OH_-0.50", obs20_lit_oh, ch_base, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "MatchedErr_0.00dex", obs20_lit, ch_base, nlte_extra=0.0, seed=42)
    eval_20("3D_NLTE_LitExtended", "Equal_C_Conditioned", obs20_lit, ch_ccond, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "UltraLowZ_Spinstar", obs20_lit, ch_ulowz, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "ChoplinOnly_Spinstar", obs20_lit, ch_chop, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "IMF_Salpeter", obs20_lit, ch_salp, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "ChoplinOnly_Salpeter", obs20_lit, ch_chop_salp, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "ChoplinOnly_Salpeter_EqualC", obs20_lit, ch_chop_salp_cc, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "ChoplinOnly_Salpeter_UnconstrDil", obs20_lit, ch_chop_salp, d_bounds=None, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "Dilution_Unconstrained", obs20_lit, ch_base, d_bounds=None, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "No_RV_Binary_N14", obs20_lit[m20_nobin].reset_index(drop=True), ch_base, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "AC1D_lt_7.3_N10", obs20_lit[m20_aclo].reset_index(drop=True), ch_base, nlte_extra=0.10, seed=42)
    eval_20("3D_NLTE_LitExtended", "FaintSN_VizieR_RawOnly_noMF", obs20_lit, ch_nomf, nlte_extra=0.10, seed=42)

    # 6h. 20-star diagnostics: single-element literature shift decomposition, jackknife,
    #     sample composition, and verbatim Placco+26 Table 2 1D NLTE check on HE0144-4657
    print("\n  [6h] Running 20-star single-element perturbation, jackknife, and HE0144-4657 1D NLTE checks...")
    elem_decomp = {}
    decomp_specs = [
        ("N_Dobr13_-0.50", {"N": (-0.50, "fZ3", "3d")}),
        ("N_Collet07_-1.00", {"N": (-1.00, "fZ3", "3d")}),
        ("O_Amarsi19_OI_-0.20", {"O": (-0.20, "fZ3", "3d")}),
        ("O_Dobr13_OH_-0.50", {"O": (-0.50, "fZ3", "3d")}),
        ("Sc_Zhao16_+0.16", {"Sc": (+0.16, "fZ25", "1d")}),
        ("Co_Bergemann10_+0.88_0.70", {"Co": ((0.88, 0.70), "fZ3", "1d")}),
        ("Ni_Eitner23_+0.30", {"Ni": (+0.30, "fZ25", "1d")}),
        ("Zn_Sitnova22_+0.15", {"Zn": (+0.15, "fZ25", "1d")}),
        ("N_-0.50_plus_O_OH_-0.50", {"N": (-0.50, "fZ3", "3d"), "O": (-0.50, "fZ3", "3d")}),
    ]
    for dtag, sh in decomp_specs:
        df_p = apply_spectroscopic_regime(obs_raw, "3D_CFe_T2_NLTE", extra_element_shifts=sh)
        lz_p, dg_p = compute_star_evidences(df_p[c3t2_keep].reset_index(drop=True), ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.10)
        rp = clean_res(fit_mixture_gibbs(lz_p, alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=34))
        elem_decomp[dtag] = {
            "pi_med": rp["pi_med"],
            "FaintSN_powered": rp["agg"]["FaintSN_powered"],
            "Multi_enriched": rp["agg"]["Multi_enriched"],
            "med_chi2red": round(float(dg_p["best_chi2red"].median()), 3),
        }

    # Leave-one-star-out jackknife on the 20 stars
    lz20_t2_jk = logZ_3dt2[c3t2_keep]
    lz20_cfe_jk = logZ_3dc[c3_keep]
    lz20_cfe_ch_jk, _ = compute_star_evidences(obs20_cfe, ch_chop, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.0)
    jackknife20 = {}
    for jnm, lzm, sdj in [("3D_CFe_T2_NLTE", lz20_t2_jk, 34), ("3D_NLTE_CFe", lz20_cfe_jk, 31), ("3D_NLTE_CFe_ChoplinOnly", lz20_cfe_ch_jk, 31)]:
        ft_l, fsn_l, mu_l = [], [], []
        for idx_drop in range(len(lzm)):
            msk_jk = np.ones(len(lzm), dtype=bool); msk_jk[idx_drop] = False
            rj = fit_mixture_gibbs(lzm[msk_jk], alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=sdj)
            st_nm = str(obs20_raw.iloc[idx_drop]["Name"])
            ft_l.append((rj["agg"]["FaintSN_powered"]["med"], st_nm))
            fsn_l.append((rj["pi_med"][0], st_nm))
            mu_l.append((rj["agg"]["Multi_enriched"]["med"], st_nm))
        jackknife20[jnm] = {
            "FaintSN_powered_min": [round(min(ft_l)[0], 4), min(ft_l)[1]],
            "FaintSN_powered_max": [round(max(ft_l)[0], 4), max(ft_l)[1]],
            "FaintSN_min": [round(min(fsn_l)[0], 4), min(fsn_l)[1]],
            "FaintSN_max": [round(max(fsn_l)[0], 4), max(fsn_l)[1]],
            "Multi_min": [round(min(mu_l)[0], 4), min(mu_l)[1]],
            "Multi_max": [round(max(mu_l)[0], 4), max(mu_l)[1]],
        }

    # [C/Fe]_3D threshold sweep (0.5..1.0) and Lind et al. (2011) negative Na I NLTE check
    c3d_sweep = {"3D_CFe_T2_NLTE": {}, "3D_NLTE_CFe": {}}
    for thr in [0.5, 0.6, 0.7, 0.8, 1.0]:
        msk_t = obs_3dc["C_Fe_corr"].values >= thr
        tkey = f"C3D_ge_{thr:.1f}"
        for reg_nm, lzm, sd_t in [("3D_CFe_T2_NLTE", logZ_3dt2, 34), ("3D_NLTE_CFe", logZ_3dc, 31)]:
            rt = clean_res(fit_mixture_gibbs(lzm[msk_t], alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=sd_t))
            c3d_sweep[reg_nm][tkey] = {
                "N": int(msk_t.sum()),
                "n_dwarfs": int(obs_raw.loc[msk_t, "Env"].isin(["UFD", "dSph"]).sum()),
                "pi_med": rt["pi_med"],
                "FaintSN_powered": rt["agg"]["FaintSN_powered"],
                "Multi_enriched": rt["agg"]["Multi_enriched"],
            }

    na_lind11 = {}
    fZ_raw = np.clip((-obs_raw["FeH"].values - 1.5) / 2.61, 0.0, 1.25)
    for na_sh in [-0.20, -0.35]:
        df_na = obs_3dt2.copy()
        df_na["Na_Fe"] = df_na["Na_Fe"] + (na_sh - PLACCO26_TABLE2_NLTE["Na"]) * fZ_raw
        lz_na, dg_na = compute_star_evidences(df_na, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.10)
        r_na20 = clean_res(fit_mixture_gibbs(lz_na[c3t2_keep], alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=34))
        r_naall = clean_res(fit_mixture_gibbs(lz_na, alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=33))
        na_lind11[f"Na_{na_sh:+.2f}"] = {
            "strict20": {
                "pi_med": r_na20["pi_med"],
                "FaintSN_powered": r_na20["agg"]["FaintSN_powered"],
                "Multi_enriched": r_na20["agg"]["Multi_enriched"],
                "med_chi2red": round(float(dg_na.loc[c3t2_keep, "best_chi2red"].median()), 3),
            },
            "all117": {
                "pi_med": r_naall["pi_med"],
                "FaintSN_powered": r_naall["agg"]["FaintSN_powered"],
                "Multi_enriched": r_naall["agg"]["Multi_enriched"],
                "med_chi2red": round(float(dg_na["best_chi2red"].median()), 3),
            },
        }

    # Non-parametric star-resampling bootstrap (B=1000, EM MAP mixture) on N=20
    boot_rng = np.random.default_rng(2026)
    boot20 = {}
    for bnm, lzm in [("3D_CFe_T2_NLTE", logZ_3dt2[c3t2_keep]),
                     ("3D_NLTE_CFe", logZ_3dc[c3_keep]),
                     ("3D_NLTE_LitExtended", logZ_3dlit[c3t2_keep])]:
        bm = np.zeros((1000, len(CHANNELS)), dtype=np.float64)
        for bi in range(1000):
            bidx = boot_rng.integers(0, len(lzm), size=len(lzm))
            bm[bi] = fit_mixture_em(lzm[bidx], alpha0=0.5)
        ft_b = bm[:, 0] + bm[:, 3]
        fsn_b = bm[:, 0]
        mu_b = bm[:, 3] + bm[:, 4]
        def _bq(a):
            q025, q16, q50, q84, q975 = np.percentile(a, [2.5, 16, 50, 84, 97.5])
            return {"med": round(float(q50), 4), "q16": round(float(q16), 4), "q84": round(float(q84), 4),
                    "q025": round(float(q025), 4), "q975": round(float(q975), 4)}
        boot20[bnm] = {"B": 1000, "FaintSN_powered": _bq(ft_b), "FaintSN": _bq(fsn_b), "Multi_enriched": _bq(mu_b)}

    # Non-linear f_Z functional-form sensitivity on 3D_CFe_T2_NLTE (N=20)
    fz_forms = {}
    feh20_raw = obs20_raw["FeH"].values.astype(np.float64)
    fZ20_lin = np.clip((-feh20_raw - 1.5) / 2.61, 0.0, 1.25)
    for fnm, fZ_cur in [("fZ_sqrt_concave", np.sqrt(np.clip(fZ20_lin, 0.0, None))),
                        ("fZ_quad_convex", fZ20_lin ** 2),
                        ("fZ_step_FeH_lt_-3", np.where(feh20_raw < -3.0, 1.0, 0.5))]:
        df_fz = obs20_t2.copy()
        for el, val_t2 in PLACCO26_TABLE2_NLTE.items():
            df_fz[f"{el}_Fe"] = df_fz[f"{el}_Fe"] + val_t2 * (fZ_cur - fZ20_lin)
        lz_fz, dg_fz = compute_star_evidences(df_fz, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.10)
        rfz = clean_res(fit_mixture_gibbs(lz_fz, alpha0=0.5, n_chains=4, n_steps=4000, burn=1000, seed=34))
        fz_forms[fnm] = {
            "pi_med": rfz["pi_med"],
            "FaintSN_powered": rfz["agg"]["FaintSN_powered"],
            "Multi_enriched": rfz["agg"]["Multi_enriched"],
            "med_chi2red": round(float(dg_fz["best_chi2red"].median()), 3),
        }

    # Verbatim Placco+26 Table 2 1D NLTE check on HE0144-4657 (no 3D CH shift, exact Fe I +0.39)
    he_1dnlte = obs_raw[obs_raw["Name"] == "HE0144-4657"].copy().reset_index(drop=True)
    he_1dnlte["FeH"] = he_1dnlte["FeH"] + 0.39
    he_1dnlte["C_Fe"] = he_1dnlte["C_Fe"] - 0.39
    he_1dnlte["C_Fe_corr"] = he_1dnlte["C_Fe_corr"] - 0.39
    he_1dnlte["A_C_corr"] = he_1dnlte["C_Fe_corr"] + he_1dnlte["FeH"] + SOLAR["C"]
    for el in FIT_ELS[1:]:
        he_1dnlte[f"{el}_Fe"] = he_1dnlte[f"{el}_Fe"] + (PLACCO26_TABLE2_NLTE.get(el, 0.0) - 0.39)
    _, dg_he1d = compute_star_evidences(he_1dnlte, ch_base, sigma_mod=0.25, d_bounds=(2.5, 6.5), nlte_extra_sig=0.0)
    rh = dg_he1d.iloc[0]
    strict20_diag = {
        "composition": {
            "N": int(len(obs20_raw)),
            "by_env": obs20_raw["Env"].value_counts().to_dict(),
            "by_binary": obs20_raw["Binary_status"].value_counts().to_dict(),
            "n_AC1D_ge_7.3": int((obs20_raw["A_C_corr"] >= 7.3).sum()),
            "n_AC1D_lt_7.3": int((obs20_raw["A_C_corr"] < 7.3).sum()),
        },
        "single_element_perturbations_on_T2": elem_decomp,
        "na_lind11_sensitivity": na_lind11,
        "c3d_threshold_sweep": c3d_sweep,
        "fZ_functional_form_sensitivity": fz_forms,
        "nonparametric_bootstrap_B1000": boot20,
        "leave_one_out_jackknife": jackknife20,
        "HE0144_4657_verbatim_Placco26_1DNLTE": {
            "best_channel": str(rh["best_channel"]),
            "P": {c: round(float(rh[f"p_{c}"]), 4) for c in CHANNELS},
            "best_chi2red": round(float(rh["best_chi2red"]), 3),
            "best_FaintSN": str(rh["best_FaintSN"]),
        },
    }

    # 7. Per-element residuals and iconic benchmark stars
    print("\n[7/7] Computing per-element residual audit and iconic star benchmark...")
    res_1d = compute_element_residuals(obs_1d, ch_base, diag_1d)
    res_3dt2 = compute_element_residuals(obs_3dt2, ch_base, diag_3dt2)
    res_3dlit = compute_element_residuals(obs_3dlit, ch_base, diag_3dlit)

    bench_names = [
        "HE0144-4657", "HE1327-2326", "HE0107-5240", "CS22949-037", "BD+44493",
        "CarIII-1120", "TucII-305", "Seg1_SDSS J100639+160008", "Boo-1137", "UMa-S1", "Draco19219",
    ]
    bench_summary = []
    for bn in bench_names:
        m = diag_1d["Name"] == bn
        if m.any():
            r1 = diag_1d[m].iloc[0]
            r3 = diag_3dt2[m].iloc[0]
            rl = diag_3dlit[m].iloc[0]
            bench_summary.append({
                "Name": bn, "Env": r1["Env"], "FeH_1D": round(float(r1["FeH"]), 2),
                "C_Fe_1D": round(float(r1["C_Fe_corr"]), 2), "C_Fe_3D": round(float(r3["C_Fe_corr"]), 2),
                "Binary": r1["Binary_status"],
                "Best_1D": r1["best_channel"], "P_1D": {c: round(float(r1[f"p_{c}"]), 3) for c in CHANNELS},
                "chi2_1D": round(float(r1["best_chi2red"]), 2),
                "Best_3DT2": r3["best_channel"], "P_3DT2": {c: round(float(r3[f"p_{c}"]), 3) for c in CHANNELS},
                "chi2_3DT2": round(float(r3["best_chi2red"]), 2),
                "Best_3DLitExt": rl["best_channel"], "P_3DLitExt": {c: round(float(rl[f"p_{c}"]), 3) for c in CHANNELS},
                "chi2_3DLitExt": round(float(rl["best_chi2red"]), 2),
            })
            print(f"  {bn:24s} ({r1['Env']:4s}, [Fe/H]={r1['FeH']:5.2f}, C1D={r1['C_Fe_corr']:4.2f}->C3D={r3['C_Fe_corr']:5.2f}): 1D={r1['best_channel']:10s}({r1['max_prob']:.2f},chi2={r1['best_chi2red']:.2f}) | 3DT2={r3['best_channel']:10s}({r3['max_prob']:.2f},chi2={r3['best_chi2red']:.2f})")

    summary = {
        "runtime_sec": round(time.time() - t0, 2),
        "sample_counts": {
            "total_VMP_EMP": int(len(obs_1d)),
            "EMP_lt_-3": int((feh1 < -3.0).sum()),
            "EMP_le_-3": int((feh1 <= -3.0).sum()),
            "strict_Ba_lt_0": int(ba_strict.sum()),
            "UMP_BaH_lt_-3.5_addons": int((~ba_strict).sum()),
            "by_env": obs_1d["Env"].value_counts().to_dict(),
            "by_binary": obs_1d["Binary_status"].value_counts().to_dict(),
            "strict_3D_CFe_ge_0.7": int(c3_keep.sum()),
            "dropped_under_3D_CFe": int((~c3_keep).sum()),
            "med_chi2red_1D": round(float(diag_1d["best_chi2red"].median()), 3),
            "med_chi2red_3D_CFe": round(float(diag_3dc["best_chi2red"].median()), 3),
            "med_chi2red_3D_T2_matched_err": round(float(diag_3dt2_matched["best_chi2red"].median()), 3),
            "med_chi2red_3D_T2": round(float(diag_3dt2["best_chi2red"].median()), 3),
            "med_chi2red_3D_LitExt_matched_err": round(float(diag_3dlit_matched["best_chi2red"].median()), 3),
            "med_chi2red_3D_LitExt": round(float(diag_3dlit["best_chi2red"].median()), 3),
        },
        "channel_model_counts_baseline": {k: int(v["n_models"]) for k, v in ch_base.items()},
        "unit_tests": unit_tests,
        "population_fractions": pop_results,
        "environment_diff_matched_FeH": env_diff,
        "binary_diagnostics": bin_diag,
        "continuous_logistic_1D": cont_1d,
        "continuous_logistic_3DT2": cont_3dt2,
        "mock_injection_recovery": mock_cal,
        "convergence_and_sensitivity": conv_table,
        "strict_20star_3D_sensitivity": strict20_sens,
        "strict_20star_diagnostics": strict20_diag,
        "element_residuals_1D": res_1d,
        "element_residuals_3DT2": res_3dt2,
        "element_residuals_3DLitExt": res_3dlit,
        "benchmark_stars": bench_summary,
    }
    out_json = OUT_DIR / "results_summary.json"
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    make_figures(summary, OUT_DIR / "figures")
    print(f"\nDONE in {summary['runtime_sec']} s! Saved {out_json} and figures/")


def make_figures(summary: dict, fig_dir: Path) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    pop = summary["population_fractions"]
    colors = ["#1f77b4", "#ff7f0e", "#7f7f7f", "#2ca02c", "#d62728"]

    # Figure 1: Stacked channel fractions across [Fe/H], Environment, Binary, and 3D/NLTE
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), sharey=True)
    panels = [
        ("Metallicity Trend (1D LTE)", [
            (f"<= -4.0\n(N={pop['1D_FeH_le_-4.0']['N']})", "1D_FeH_le_-4.0"),
            (f"-4.0..-3.5\n(N={pop['1D_FeH_-4.0_to_-3.5']['N']})", "1D_FeH_-4.0_to_-3.5"),
            (f"-3.5..-3.0\n(N={pop['1D_FeH_-3.5_to_-3.0']['N']})", "1D_FeH_-3.5_to_-3.0"),
            (f"-3.0..-2.0\n(N={pop['1D_FeH_-3.0_to_-2.0']['N']})", "1D_FeH_-3.0_to_-2.0"),
        ]),
        ("Environment & Binaries (1D LTE)", [
            (f"Halo\nmatched ({pop['1D_Env_Halo_FeH_matched']['N']})", "1D_Env_Halo_FeH_matched"),
            (f"UFD+dSph\nmatched ({pop['1D_Env_Dwarf_FeH_matched']['N']})", "1D_Env_Dwarf_FeH_matched"),
            (f"RV Single\n(N={pop['1D_RV_Single']['N']})", "1D_RV_Single"),
            (f"RV Binary\n(N={pop['1D_RV_Binary']['N']})", "1D_RV_Binary"),
        ]),
        ("3D / NLTE Spectroscopic Regimes", [
            (f"1D LTE\nAll ({pop['1D_All_VMP_EMP']['N']})", "1D_All_VMP_EMP"),
            (f"3D(C,Fe)\nC>=0.7 ({pop['3D_CFe_strict_C3D_ge_0.7']['N']})", "3D_CFe_strict_C3D_ge_0.7"),
            (f"3D+T2\nAll ({pop['3D_T2_All_fixed1D']['N']})", "3D_T2_All_fixed1D"),
            (f"3D+T2\nC>=0.7 ({pop['3D_T2_strict_C3D_ge_0.7']['N']})", "3D_T2_strict_C3D_ge_0.7"),
            (f"3D+LitExt\nC>=0.7 ({pop['3D_LitExt_strict_C3D_ge_0.7']['N']})", "3D_LitExt_strict_C3D_ge_0.7"),
        ]),
    ]
    for ax, (title, items) in zip(axes, panels):
        x = np.arange(len(items))
        bottom = np.zeros(len(items))
        for k, (cname, col) in enumerate(zip(CHANNELS, colors)):
            vals = np.array([pop[key]["pi_mean"][k] for _, key in items])
            ax.bar(x, vals, bottom=bottom, width=0.62, color=col, label=cname, edgecolor="white", linewidth=0.5)
            bottom += vals
        ax.set_xticks(x)
        ax.set_xticklabels([lbl for lbl, _ in items], fontsize=8.0)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_ylim(0, 1.05)
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Posterior Mean Channel Fraction", fontsize=10)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, fontsize=9, framealpha=0.95, bbox_to_anchor=(0.5, 1.01))
    plt.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(fig_dir / "channel_fractions_summary.png", dpi=150)
    plt.close(fig)

    # Figure 2: Mock 5x5 Confusion Matrix + Per-Element Residual Comparison (1D vs 3D+T2 NLTE)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.6))
    cm = np.array(summary["mock_injection_recovery"]["confusion_frac"])
    im = ax1.imshow(cm, vmin=0, vmax=1, cmap="Blues")
    for i in range(len(CHANNELS)):
        for j in range(len(CHANNELS)):
            ax1.text(j, i, f"{cm[i,j]:.2f}", ha="center", va="center",
                     color="white" if cm[i, j] > 0.5 else "black", fontsize=9)
    ax1.set_xticks(range(len(CHANNELS))); ax1.set_xticklabels(CHANNELS, rotation=25, ha="right", fontsize=8.5)
    ax1.set_yticks(range(len(CHANNELS))); ax1.set_yticklabels(CHANNELS, fontsize=8.5)
    ax1.set_xlabel("Predicted MAP Channel"); ax1.set_ylabel("Injected True Channel")
    ax1.set_title(f"Mock Calibration Matrix (N=400, Acc={summary['mock_injection_recovery']['diag_accuracy']:.2f})", fontsize=10, fontweight="bold")
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)

    # Panel 2: Per-element RMS residual for Multi-FN in 1D LTE vs Table-2-anchored 3D+T2 NLTE
    r1 = summary["element_residuals_1D"]["Multi-FN"]
    r3 = summary["element_residuals_3DT2"]["Multi-FN"]
    els_p = [e for e in FIT_ELS if e in r1 and e in r3]
    x2 = np.arange(len(els_p))
    ax2.bar(x2 - 0.18, [r1[e]["rms"] for e in els_p], width=0.35, label="1D LTE (Multi-FN)", color="#1f77b4", alpha=0.85)
    ax2.bar(x2 + 0.18, [r3[e]["rms"] for e in els_p], width=0.35, label="3D(C,Fe)+Placco26 T2 NLTE", color="#2ca02c", alpha=0.85)
    ax2.set_xticks(x2); ax2.set_xticklabels(els_p, fontsize=8.5)
    ax2.set_ylabel("Per-Element Residual RMS (dex)")
    ax2.set_title("15-Element Residual RMS: 1D LTE vs 3D(C,Fe)+T2 NLTE", fontsize=10, fontweight="bold")
    ax2.legend(fontsize=8.5)
    ax2.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    fig.savefig(fig_dir / "calibration_and_residuals.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
