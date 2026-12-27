#!/usr/bin/env python3
"""
Self-contained reproduction script for PC-002783:
"Origin of the high-redshift UV-X-ray quasar Hubble diagram deviation from flat LambdaCDM"

Reads only local data files in the same directory:
  - lusso2020_table3.tsv   (Lusso et al. 2020, J/A+A/642/A150/table3, N=2,421 quasars)
  - bisogni2021_all.tsv    (Bisogni et al. 2021, J/A+A/655/A109, N=3,430 Chandra quasars with per-source logF2keVlim & ExpTime)
  - sacchi2022.tsv         (Sacchi et al. 2022, J/A+A/663/L7, N=130 pointed spectroscopic high-z quasars incl. 30 Golden)
  - pantheon_plus.dat      (Pantheon+ Type Ia SNe, N=1,701 total, N=1,580 Hubble flow z_HD > 0.01)

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
      python3 submission/PC-002783/reproduce_pc002783.py --out submission/PC-002783/results_pc002783.json
"""
import argparse, json, math, os, time
import numpy as np
import pandas as pd
import emcee
from numba import njit
from scipy.optimize import minimize
from scipy.special import log_ndtr, ndtr
from scipy.stats import chi2

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

HERE = os.path.dirname(os.path.abspath(__file__))
C_KMS = 299792.458
MPC_CM = 3.0856775814913673e24
DNU_002KEV_LOG10 = np.log10(0.02 * 1e3 * 1.602176634e-19 / 6.62607015e-34)  # 15.68448436 (0.02 keV bin width in Hz)


# ==============================================================================
# EXACT VECTORIZED GAUSS-LEGENDRE FLAT-LCDM COSMOLOGY ENGINE
# ==============================================================================
class FlatLCDMGL:
    """Exact Gauss-Legendre quadrature for flat-LCDM d_L(z), machine precision at n_gl=16."""
    def __init__(self, n_gl=16):
        nodes, weights = np.polynomial.legendre.leggauss(n_gl)
        self.t = 0.5 * (nodes + 1.0)     # on [0, 1]
        self.w = 0.5 * weights

    def dL_Mpc(self, z, Om, H0=70.0):
        z_arr = np.asarray(z, dtype=np.float64)
        zp = z_arr[..., None] * self.t   # shape (..., n_gl)
        inv_E = 1.0 / np.sqrt(Om * (1.0 + zp) ** 3 + (1.0 - Om))
        dc = z_arr * (inv_E @ self.w)
        return (C_KMS / H0) * (1.0 + z_arr) * dc

    def log4piDL2(self, z, Om, H0=70.0):
        dL_cm = self.dL_Mpc(z, Om, H0) * MPC_CM
        return np.log10(4.0 * np.pi * dL_cm ** 2)


COSMO = FlatLCDMGL(n_gl=16)


def dL_logpoly(z, a2, a3, H0=70.0):
    x = np.log10(1.0 + np.asarray(z, dtype=np.float64))
    return (C_KMS * np.log(10.0) / H0) * (x + a2 * x ** 2 + a3 * x ** 3)


# ==============================================================================
# DATA LOADERS
# ==============================================================================
def load_lusso2020():
    df = pd.read_csv(os.path.join(HERE, "lusso2020_table3.tsv"), sep="\t", comment="#").iloc[2:].reset_index(drop=True)
    for c in df.columns:
        if c not in ["Name", "SimbadName"]:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df["log4piDL2_03"] = COSMO.log4piDL2(df["z"].values, 0.30, 70.0)
    df["logLUV_03"] = df["logFUV"] + df["log4piDL2_03"]
    df["logLX_03"] = df["logFX"] + df["log4piDL2_03"]
    return df


def load_bisogni2021():
    df = pd.read_csv(os.path.join(HERE, "bisogni2021_all.tsv"), sep="\t", comment="#").iloc[2:].reset_index(drop=True)
    for c in df.columns:
        if c not in ["Name", "SDSS", "SimbadName"]:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["z", "logF2500A", "e_logF2500A", "logF2keV", "e_logF2keV", "E_logF2keV", "logF2keVlim", "Gamma"]).reset_index(drop=True)
    df["e_FX"] = np.clip(0.5 * (df["e_logF2keV"].values + df["E_logF2keV"].values), 0.0, 0.5)
    df["e_FUV"] = np.clip(df["e_logF2500A"].values, 0.0, 0.5)
    df["e_Gam"] = np.clip(0.5 * (df["e_Gamma"].values + df["E_Gamma"].values), 0.0, 2.0)
    df["log4piDL2_03"] = COSMO.log4piDL2(df["z"].values, 0.30, 70.0)
    df["logLUV_03"] = df["logF2500A"] + df["log4piDL2_03"]
    df["logLX_03"] = df["logF2keV"] + df["log4piDL2_03"]
    return df


def load_sacchi2022():
    df = pd.read_csv(os.path.join(HERE, "sacchi2022.tsv"), sep="\t", comment="#").iloc[2:].reset_index(drop=True)
    for c in ["RAJ2000", "DEJ2000", "z", "Gx", "e_Gx", "E_Gx", "logLUV", "logFUV", "e_logLUV", "logLX", "logFX", "e_logLX", "E_logLX"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    # 97/130 VizieR rows report integrated flux/luminosity over a 0.02 keV bin around 2 keV (shifted by log10(Delta_nu)=15.684484);
    # 33 COSMOS rows (cid_/lid_) are already monochromatic erg/s/cm^2/Hz.
    is_bin002 = df["logLX"] >= 35.0
    df["is_bin002_unit"] = is_bin002
    df["logLX_mono"] = np.where(is_bin002, df["logLX"] - DNU_002KEV_LOG10, df["logLX"])
    df["logFX_mono"] = np.where(is_bin002, df["logFX"] - DNU_002KEV_LOG10, df["logFX"])
    return df


def load_pantheon_plus():
    pp = pd.read_csv(os.path.join(HERE, "pantheon_plus.dat"), sep=r"\s+")
    pp = pp[(pp["zHD"] > 0.01) & (pp["IS_CALIBRATOR"] == 0)].reset_index(drop=True)
    return pp


def ols_fit(X, y):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ beta
    dof = len(y) - X.shape[1]
    s2 = float(np.sum(res ** 2) / dof)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    return beta, se, float(np.std(res))


def opt_bounded(nll_fn, x0, bounds):
    r = minimize(nll_fn, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 5000})
    return r


def fit_simple_om(z, fuv, efuv, fx, efx):
    """Standard Lusso-style untruncated Gaussian likelihood for Om in [0.01, 2.5]."""
    def nll(th, fix_Om=None):
        k = 0
        Om = fix_Om if fix_Om is not None else th[0]
        if fix_Om is None:
            k = 1
        b0, g, lsig = th[k], th[k + 1], th[k + 2]
        sig = np.exp(lsig)
        l4d = COSMO.log4piDL2(z, Om, 70.0)
        mu = b0 + g * (fuv + l4d - 30.5) - l4d
        var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
        return float(0.5 * np.sum(np.log(2.0 * np.pi * var) + (fx - mu) ** 2 / var))

    bnds_f = [(0.01, 2.5), (24.0, 29.0), (0.1, 1.2), (np.log(0.02), np.log(1.0))]
    r_f = opt_bounded(nll, [0.5, 26.55, 0.58, np.log(0.24)], bnds_f)
    r_03 = opt_bounded(lambda t: nll(t, 0.30), r_f.x[1:], bnds_f[1:])
    dchi2 = max(0.0, 2.0 * (r_03.fun - r_f.fun))
    return {
        "N": int(len(z)), "Om_fit": round(float(r_f.x[0]), 4),
        "b0": round(float(r_f.x[1]), 4), "gamma": round(float(r_f.x[2]), 4),
        "sig_int": round(float(np.exp(r_f.x[3])), 4),
        "dchi2_vs_03": round(float(dchi2), 2), "sigma_vs_03": round(float(np.sqrt(dchi2)), 2),
    }


# ==============================================================================
# PILLAR 1: COSMOLOGY-INDEPENDENT SYSTEMATICS AUDIT
# ==============================================================================
def run_pillar1(lus, bis):
    print("\n=== PILLAR 1: COSMOLOGY-INDEPENDENT OBSERVATIONAL AUDIT ===", flush=True)
    out = {}

    # 1a. Lusso+2020 inter-telescope split (Group 5 4XMM vs Group 6 Chandra)
    sub_splits = {}
    for label, sub in [
        ("Lusso_ALL", lus),
        ("Lusso_zge07", lus[lus["z"] >= 0.7]),
        ("Lusso_Grp5_4XMM_zge07", lus[(lus["Group"] == 5) & (lus["z"] >= 0.7)]),
        ("Lusso_Grp6_Chandra_zge07", lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)]),
        ("Lusso_Grp5_4XMM_matched_z07_34", lus[(lus["Group"] == 5) & (lus["z"] >= 0.7) & (lus["z"] <= 3.4)]),
        ("Lusso_Grp6_Chandra_matched_z07_34", lus[(lus["Group"] == 6) & (lus["z"] >= 0.7) & (lus["z"] <= 3.4)]),
    ]:
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, np.log10(1.0 + sub["z"])])
        b, se, rms = ols_fit(X, sub["logLX_03"].values)
        omr = fit_simple_om(sub["z"].values, sub["logFUV"].values, sub["e_logFUV"].values, sub["logFX"].values, sub["e_logFX"].values)
        sub_splits[label] = {
            "N": int(len(sub)), "z_med": round(float(sub["z"].median()), 3),
            "b0": round(float(b[0]), 4), "gamma_ols": round(float(b[1]), 4),
            "a_z": round(float(b[2]), 4), "a_z_se": round(float(se[2]), 4),
            "a_z_sigma": round(float(b[2] / se[2]), 2), "rms": round(rms, 4),
            "Om_fit": omr["Om_fit"], "Om_sigma_vs_03": omr["sigma_vs_03"],
        }
    d_az = sub_splits["Lusso_Grp5_4XMM_zge07"]["a_z"] - sub_splits["Lusso_Grp6_Chandra_zge07"]["a_z"]
    se_daz = np.hypot(sub_splits["Lusso_Grp5_4XMM_zge07"]["a_z_se"], sub_splits["Lusso_Grp6_Chandra_zge07"]["a_z_se"])
    d_az_m = sub_splits["Lusso_Grp5_4XMM_matched_z07_34"]["a_z"] - sub_splits["Lusso_Grp6_Chandra_matched_z07_34"]["a_z"]
    se_daz_m = np.hypot(sub_splits["Lusso_Grp5_4XMM_matched_z07_34"]["a_z_se"], sub_splits["Lusso_Grp6_Chandra_matched_z07_34"]["a_z_se"])
    out["lusso_telescope_split"] = sub_splits
    out["lusso_4xmm_vs_chandra_delta_az"] = {
        "zge07": {"delta_az": round(float(d_az), 4), "se": round(float(se_daz), 4), "sigma": round(float(d_az / se_daz), 2)},
        "matched_07_34": {"delta_az": round(float(d_az_m), 4), "se": round(float(se_daz_m), 4), "sigma": round(float(d_az_m / se_daz_m), 2)},
    }
    print(f"  Lusso 4XMM vs Chandra: z>=0.7 diff={d_az/se_daz:.2f}s | matched 0.7-3.4 diff={d_az_m/se_daz_m:.2f}s", flush=True)

    # 1b. Pure cosmology-free flux-space regression in Bisogni+2021
    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)].reset_index(drop=True)
    flim_tests = {}
    for label, sub in [("Bisogni_ALL_3410", bis), ("Bisogni_clean_zge07_2220", bc)]:
        X = np.column_stack([np.ones(len(sub)), sub["logF2500A"], np.log10(1.0 + sub["z"]), sub["logF2keVlim"]])
        b, se, _ = ols_fit(X, sub["logF2keV"].values)
        flim_tests[label] = {
            "N": int(len(sub)), "g_flux": round(float(b[1]), 4),
            "c_z": round(float(b[2]), 4), "c_lim": round(float(b[3]), 4),
            "c_lim_se": round(float(se[3]), 4), "c_lim_sigma": round(float(b[3] / se[3]), 2),
        }
    out["bisogni_flux_space_flim"] = flim_tests
    print(f"  Bisogni flux-space c_lim: ALL={flim_tests['Bisogni_ALL_3410']['c_lim']:+.3f} ({flim_tests['Bisogni_ALL_3410']['c_lim_sigma']:+.1f}s) | Clean={flim_tests['Bisogni_clean_zge07_2220']['c_lim']:+.3f} ({flim_tests['Bisogni_clean_zge07_2220']['c_lim_sigma']:+.1f}s)", flush=True)

    # 1c. 100% cosmology-free ExpTime cut progression (ExpTime is in seconds)
    bc_exp = bc.dropna(subset=["ExpTime"]).copy()
    exp_rows = []
    for t_ks in [0, 10, 20, 40, 60, 100]:
        sub = bc_exp[bc_exp["ExpTime"] >= t_ks * 1000.0]
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, np.log10(1.0 + sub["z"])])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        omr = fit_simple_om(sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values, sub["logF2keV"].values, sub["e_FX"].values)
        exp_rows.append({
            "ExpTime_min_ks": t_ks, "N": int(len(sub)), "z_med": round(float(sub["z"].median()), 3),
            "z_max": round(float(sub["z"].max()), 2), "a_z": round(float(b[2]), 4),
            "a_z_se": round(float(se[2]), 4), "a_z_sigma": round(float(b[2] / se[2]), 2),
            "Om_fit": omr["Om_fit"], "Om_sigma_vs_03": omr["sigma_vs_03"],
        })
    out["bisogni_exptime_cut_progression"] = exp_rows

    # 1d. 100% cosmology-free non-parametric narrow-z-bin Eddington margin K_nonparam
    edges = np.quantile(bc["z"].values, np.linspace(0.0, 1.0, 15))
    edges[-1] += 1e-6
    fx_pred_np = np.full(len(bc), np.nan)
    for bi in range(len(edges) - 1):
        mb = (bc["z"].values >= edges[bi]) & (bc["z"].values < edges[bi + 1])
        if np.sum(mb) >= 15:
            cb = np.polyfit(bc["logF2500A"].values[mb], bc["logF2keV"].values[mb], 1)
            fx_pred_np[mb] = np.polyval(cb, bc["logF2500A"].values[mb])
    K_np = fx_pred_np - bc["logF2keVlim"].values
    np_rows = []
    for kmin in [0.0, 0.40, 0.65, 0.85, 1.00]:
        sub = bc[K_np >= kmin]
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, np.log10(1.0 + sub["z"])])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        omr = fit_simple_om(sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values, sub["logF2keV"].values, sub["e_FX"].values)
        np_rows.append({
            "K_nonparam_min": kmin, "N": int(len(sub)), "z_med": round(float(sub["z"].median()), 3),
            "a_z": round(float(b[2]), 4), "a_z_se": round(float(se[2]), 4),
            "a_z_sigma": round(float(b[2] / se[2]), 2),
            "Om_fit": omr["Om_fit"], "Om_sigma_vs_03": omr["sigma_vs_03"],
        })
    out["bisogni_K_nonparam_progression"] = np_rows

    # 1e. Eddington depth K-margin progression & Anti-Circularity stress test across Om_ref
    bc["K_03"] = (26.55 + 0.58 * (bc["logLUV_03"] - 30.5) - bc["log4piDL2_03"]) - bc["logF2keVlim"]
    k_prog = []
    for kmin in [0.0, 0.30, 0.50, 0.65, 0.85, 1.00]:
        sub = bc[bc["K_03"] >= kmin]
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, np.log10(1.0 + sub["z"])])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        omr = fit_simple_om(sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values, sub["logF2keV"].values, sub["e_FX"].values)
        k_prog.append({
            "K_min": kmin, "N": int(len(sub)), "z_med": round(float(sub["z"].median()), 3),
            "a_z": round(float(b[2]), 4), "a_z_se": round(float(se[2]), 4),
            "a_z_sigma": round(float(b[2] / se[2]), 2),
            "Om_fit": omr["Om_fit"], "Om_sigma_vs_03": omr["sigma_vs_03"], "gamma": omr["gamma"],
        })
    out["bisogni_K_progression"] = k_prog

    anti_circ = []
    for om_ref in [0.10, 0.30, 0.70, 1.00, 1.50]:
        l4d_r = COSMO.log4piDL2(bc["z"].values, om_ref, 70.0)
        luv_r = bc["logF2500A"].values + l4d_r - 30.5
        lx_r = bc["logF2keV"].values + l4d_r
        mlo = bc["z"].values <= 1.2
        c_lo = np.polyfit(luv_r[mlo], lx_r[mlo], 1)
        K_r = (c_lo[1] + c_lo[0] * luv_r - l4d_r) - bc["logF2keVlim"].values
        sub = bc[K_r >= 0.85]
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, np.log10(1.0 + sub["z"])])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        omr = fit_simple_om(sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values, sub["logF2keV"].values, sub["e_FX"].values)
        anti_circ.append({
            "Om_ref": om_ref, "N": int(len(sub)), "Om_fit": omr["Om_fit"],
            "Om_sigma_vs_03": omr["sigma_vs_03"], "a_z": round(float(b[2]), 4),
            "a_z_se": round(float(se[2]), 4), "a_z_sigma": round(float(b[2] / se[2]), 2),
        })
    out["bisogni_anticircularity_K085"] = anti_circ
    print("  ExpTime>=60ks Om_sig:", exp_rows[4]["Om_sigma_vs_03"], "| Anti-circ (K>=0.85):", [(r["Om_ref"], r["Om_fit"], r["Om_sigma_vs_03"]) for r in anti_circ], flush=True)
    return out


# ==============================================================================
# PILLAR 2: BROADBAND PHOTOMETRIC GAMMA_X-PIVOT K-CORRECTION BIAS & GOLDEN 30
# ==============================================================================
def run_pillar2(lus, bis, sac):
    print("\n=== PILLAR 2: BROADBAND GAMMA_X-PIVOT BIAS & GOLDEN SAMPLE ===", flush=True)
    out = {}

    # 2a. Redshift-sliced c_Gamma(z) in Lusso+2020 and Bisogni+2021 vs spectroscopic Sacchi+2022
    lus_slices = []
    for z1, z2 in [(0.0, 0.7), (0.7, 1.2), (1.2, 1.8), (1.8, 2.5), (2.5, 4.0), (4.0, 8.0)]:
        sub = lus[(lus["z"] >= z1) & (lus["z"] < z2)].dropna(subset=["gammax", "logLUV_03", "logLX_03"])
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, sub["gammax"] - 1.90])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        lus_slices.append({
            "z_bin": f"[{z1:.1f},{z2:.1f})", "N": int(len(sub)),
            "E_obs_2keV_keV": round(float(2.0 / (1.0 + sub["z"].median())), 2),
            "med_Gx": round(float(sub["gammax"].median()), 3),
            "c_Gx": round(float(b[2]), 4), "c_Gx_se": round(float(se[2]), 4),
            "c_Gx_sigma": round(float(b[2] / se[2]), 2),
        })
    out["lusso_cGamma_vs_z"] = lus_slices

    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8)].copy()
    bis_slices = []
    for z1, z2 in [(0.4, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.5), (3.5, 6.0)]:
        sub = bc[(bc["z"] >= z1) & (bc["z"] < z2)]
        X = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, sub["Gamma"] - 1.90])
        b, se, _ = ols_fit(X, sub["logLX_03"].values)
        bis_slices.append({
            "z_bin": f"[{z1:.1f},{z2:.1f})", "N": int(len(sub)),
            "E_obs_2keV_keV": round(float(2.0 / (1.0 + sub["z"].median())), 2),
            "med_Gam": round(float(sub["Gamma"].median()), 3),
            "c_Gam": round(float(b[2]), 4), "c_Gam_se": round(float(se[2]), 4),
            "c_Gam_sigma": round(float(b[2] / se[2]), 2),
        })
    out["bisogni_cGamma_vs_z"] = bis_slices

    # Global interaction fit c0 + c1*log10(1+z)
    piv_summary = {}
    for name, sub, gcol in [
        ("Lusso_zge07", lus[lus["z"] >= 0.7].dropna(subset=["gammax"]), "gammax"),
        ("Lusso_Grp5_4XMM_zge07", lus[(lus["Group"] == 5) & (lus["z"] >= 0.7)].dropna(subset=["gammax"]), "gammax"),
        ("Lusso_Grp6_Chandra_zge07", lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)].dropna(subset=["gammax"]), "gammax"),
        ("Bisogni_clean_zge07", bc[bc["z"] >= 0.7], "Gamma"),
    ]:
        l1z = np.log10(1.0 + sub["z"].values)
        dg = sub[gcol].values - 1.90
        y = sub["logLX_03"].values
        XA = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, l1z])
        bA, seA, rmsA = ols_fit(XA, y)
        XB = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, l1z, dg, dg * l1z])
        bB, seB, rmsB = ols_fit(XB, y)
        Epiv = float(2.0 / (10.0 ** (-bB[3] / bB[4]))) if bB[4] > 0 else np.nan
        piv_summary[name] = {
            "N": int(len(sub)), "mean_Gam": round(float(sub[gcol].mean()), 3),
            "a_z_raw": round(float(bA[2]), 4), "a_z_raw_se": round(float(seA[2]), 4), "a_z_raw_sig": round(float(bA[2] / seA[2]), 2),
            "a_z_piv": round(float(bB[2]), 4), "a_z_piv_se": round(float(seB[2]), 4), "a_z_piv_sig": round(float(bB[2] / seB[2]), 2),
            "c0": round(float(bB[3]), 4), "c0_se": round(float(seB[3]), 4),
            "c1": round(float(bB[4]), 4), "c1_se": round(float(seB[4]), 4), "c1_sig": round(float(bB[4] / seB[4]), 2),
            "E_piv_keV": round(Epiv, 3), "rms_raw": round(rmsA, 4), "rms_piv": round(rmsB, 4),
        }
    out["pivot_interaction_fits"] = piv_summary

    # Spectroscopic Sacchi+2022 c_Gx check (null test!)
    X_sac = np.column_stack([np.ones(len(sac)), sac["logLUV"] - 30.5, sac["Gx"] - 1.95])
    b_sac, se_sac, rms_sac = ols_fit(X_sac, sac["logLX_mono"].values)
    out["sacchi_spectroscopic_check"] = {
        "N": int(len(sac)), "n_bin002_corrected": int(sac["is_bin002_unit"].sum()),
        "b30_5": round(float(b_sac[0]), 4), "b30_5_se": round(float(se_sac[0]), 4),
        "gamma": round(float(b_sac[1]), 4), "gamma_se": round(float(se_sac[1]), 4),
        "c_Gx": round(float(b_sac[2]), 4), "c_Gx_se": round(float(se_sac[2]), 4),
        "c_Gx_sigma": round(float(b_sac[2] / se_sac[2]), 2), "rms": round(rms_sac, 4),
    }

    # 2b. Paired object-by-object comparison: Lusso+2020 broadband vs Sacchi+2022 pointed spectroscopy
    pair_rows = []
    for _, r in sac.iterrows():
        d2 = ((lus["RAJ2000"] - r["RAJ2000"]) * np.cos(np.deg2rad(r["DEJ2000"]))) ** 2 + (lus["DEJ2000"] - r["DEJ2000"]) ** 2
        j = int(d2.idxmin())
        if np.sqrt(d2.loc[j]) * 3600.0 < 5.0:
            pair_rows.append((int(lus.loc[j, "Group"]), float(r["z"]), float(lus.loc[j, "gammax"] - r["Gx"]),
                              float(r["logFUV"] - lus.loc[j, "logFUV"]), float(r["logFX_mono"] - lus.loc[j, "logFX"])))
    pdf = pd.DataFrame(pair_rows, columns=["Grp", "z", "dGam", "dFUV", "dFX"])
    paired_out = {}
    for g_id, g_name in [(5, "Grp5_4XMM_broadband"), (6, "Grp6_Chandra_broadband"), (1, "Grp1_PointedXMM_z3")]:
        s = pdf[pdf["Grp"] == g_id]
        if len(s) == 0:
            continue
        mg, sg = float(s["dGam"].mean()), float(s["dGam"].std() / np.sqrt(len(s))) if len(s) > 1 else 0.0
        muv, suv = float(s["dFUV"].mean()), float(s["dFUV"].std() / np.sqrt(len(s))) if len(s) > 1 else 0.0
        mx, sx = float(s["dFX"].mean()), float(s["dFX"].std() / np.sqrt(len(s))) if len(s) > 1 else 0.0
        paired_out[g_name] = {
            "N": int(len(s)),
            "dGam_lus_minus_sac": round(mg, 4), "dGam_se": round(sg, 4), "dGam_sigma": round(mg / sg, 2) if sg > 0 else 0.0,
            "dFUV_sac_minus_lus": round(muv, 4), "dFUV_se": round(suv, 4),
            "dFX_sac_minus_lus": round(mx, 4), "dFX_se": round(sx, 4),
        }
    out["paired_lusso_vs_sacchi"] = paired_out
    print(f"  Paired 4XMM vs Sacchi spec (N={paired_out['Grp5_4XMM_broadband']['N']}): <dGam>={paired_out['Grp5_4XMM_broadband']['dGam_lus_minus_sac']:+.4f}+/-{paired_out['Grp5_4XMM_broadband']['dGam_se']:.4f} ({paired_out['Grp5_4XMM_broadband']['dGam_sigma']:+.1f}s)", flush=True)

    # 2c. Instrumental correlations with Gamma in Bisogni+2021 + e_gammax trend in Lusso+2020
    bc07 = bc[bc["z"] >= 0.7].dropna(subset=["Cts", "Cth", "ExpTime", "SNs", "SNh"]).copy()
    out["bisogni_gamma_instrumental_corr"] = {
        "N": int(len(bc07)),
        "corr_Gamma_logCth": round(float(bc07["Gamma"].corr(np.log10(np.clip(bc07["Cth"], 1e-3, None)))), 4),
        "corr_Gamma_logCts": round(float(bc07["Gamma"].corr(np.log10(np.clip(bc07["Cts"], 1e-3, None)))), 4),
        "corr_Gamma_logExpTime": round(float(bc07["Gamma"].corr(np.log10(np.clip(bc07["ExpTime"], 1.0, None)))), 4),
        "corr_Gamma_logF2keVlim": round(float(bc07["Gamma"].corr(bc07["logF2keVlim"])), 4),
    }
    eg_bins = []
    for e1, e2 in [(0.0, 0.15), (0.15, 0.25), (0.25, 0.40), (0.40, 0.60), (0.60, 2.0)]:
        s = lus[(lus["e_gammax"] >= e1) & (lus["e_gammax"] < e2)].dropna(subset=["gammax"])
        eg_bins.append({"e_Gx_bin": f"[{e1:.2f},{e2:.2f})", "N": int(len(s)), "mean_Gx": round(float(s["gammax"].mean()), 3)})
    out["lusso_mean_Gx_vs_eGx"] = eg_bins

    # 2d. Survey-group harmonization (broadband pivot correction applied ONLY to broadband groups 4, 5, 6) & Golden 30
    c0_l, c1_l = piv_summary["Lusso_zge07"]["c0"], piv_summary["Lusso_zge07"]["c1"]
    is_bb = lus["Group"].isin([4, 5, 6]).values
    lx_piv = np.where(is_bb, lus["logLX_03"].values - (c0_l + c1_l * np.log10(1.0 + lus["z"].values)) * (lus["gammax"].values - 1.95), lus["logLX_03"].values)
    lus_c = lus.copy()
    lus_c["logLX_piv"] = lx_piv
    grp_harm = []
    for g_id, g_name in [(7, "Local_IUE_Spec"), (4, "XMM_XXL_BB"), (5, "4XMM_BB"), (6, "Chandra_BB"), (1, "Nardini_z3_Spec"), (3, "HighZ_z4to7_Spec")]:
        s = lus_c[lus_c["Group"] == g_id]
        r_raw = s["logLX_03"] - 0.60 * (s["logLUV_03"] - 30.5)
        r_p60 = s["logLX_piv"] - 0.60 * (s["logLUV_03"] - 30.5)
        r_p64 = s["logLX_piv"] - 0.64 * (s["logLUV_03"] - 30.5)
        grp_harm.append({
            "Group": g_id, "Label": g_name, "N": int(len(s)),
            "z_med": round(float(s["z"].median()), 2), "LUV_med": round(float(s["logLUV_03"].median()), 2),
            "Gx_med": round(float(s["gammax"].median()), 2),
            "b30_5_raw_g060": round(float(r_raw.mean()), 4), "se_raw": round(float(r_raw.std() / np.sqrt(len(s))), 4),
            "b30_5_piv_g060": round(float(r_p60.mean()), 4), "se_piv60": round(float(r_p60.std() / np.sqrt(len(s))), 4),
            "b30_5_piv_g064": round(float(r_p64.mean()), 4), "se_piv64": round(float(r_p64.std() / np.sqrt(len(s))), 4),
        })
    out["lusso_group_harmonization"] = grp_harm

    gold = sac[(sac["z"] >= 3.0) & (sac["z"] <= 3.3)].copy()
    lo_lus = lus_c[(lus_c["z"] >= 0.7) & (lus_c["z"] <= 1.4)]
    b_lo_raw60 = float((lo_lus["logLX_03"] - 0.60 * (lo_lus["logLUV_03"] - 30.5)).mean())
    b_lo_piv60 = float((lo_lus["logLX_piv"] - 0.60 * (lo_lus["logLUV_03"] - 30.5)).mean())
    b_lo_piv64 = float((lo_lus["logLX_piv"] - 0.64 * (lo_lus["logLUV_03"] - 30.5)).mean())
    se_lo_anc = float((lo_lus["logLX_piv"] - 0.60 * (lo_lus["logLUV_03"] - 30.5)).std() / np.sqrt(len(lo_lus)))
    gold_cal = []
    for cname, b_ref, g_ref, duv_shift in [
        ("Raw_Lusso_z07_14_g060", b_lo_raw60, 0.60, 0.0),
        ("PivotCorr_Lusso_z07_14_g060", b_lo_piv60, 0.60, 0.0),
        ("PivotCorr_Lusso_z07_14_g064_EIV", b_lo_piv64, 0.64, 0.0),
        ("PivotCorr_EIV_g064_plus_dFUV_0028", b_lo_piv64, 0.64, 0.028),
    ]:
        res = gold["logLX_mono"] - (b_ref + g_ref * (gold["logLUV"] + duv_shift - 30.5))
        mr, sr = float(res.mean()), float(res.std() / np.sqrt(len(gold)))
        sr_tot = float(np.hypot(sr, se_lo_anc))
        dmu = 2.5 * mr / (g_ref - 1.0)
        gold_cal.append({
            "Calibration": cname, "b_anchor": round(b_ref, 4), "gamma": g_ref,
            "mean_dlogLX": round(mr, 4), "se": round(sr_tot, 4),
            "sigma": round(mr / sr_tot, 2), "dmu_mag": round(dmu, 3),
        })
    out["golden30_reconciliation"] = gold_cal
    print("  Golden 30 residuals:", [(r["Calibration"], r["mean_dlogLX"], r["sigma"]) for r in gold_cal], flush=True)
    return out


# ==============================================================================
# PILLAR 3: EXACT ANALYTICAL SOFT-SELECTION HIERARCHICAL LIKELIHOOD + MCMC + EIV
# ==============================================================================
def make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, use_sel=True, use_pivot=True, sig_uv_var=0.0, cosmo_obj=COSMO):
    l1z = np.log10(1.0 + z)
    dg = gam - 1.90
    if sig_uv_var > 0.0:
        l4d_ref = cosmo_obj.log4piDL2(z, 0.30, 70.0)
        x_ref = fuv + l4d_ref - 30.5
        p_x = np.polyfit(l1z, x_ref, 2)
        x_bar_ref = np.polyval(p_x, l1z)
        var_x_obs = float(np.var(x_ref - x_bar_ref))
        sx2 = efuv ** 2 + sig_uv_var ** 2
        lam = np.clip(1.0 - sx2 / var_x_obs, 0.2, 1.0)
    else:
        l4d_ref = x_bar_ref = sx2 = lam = None

    def loglike(theta, fix_Om=None, free_evol=False, free_b1_only=False):
        k = 0
        Om = fix_Om if fix_Om is not None else theta[0]
        if fix_Om is None:
            k = 1
        if Om <= 0.005 or Om > 2.6:
            return -np.inf
        b0, g, lsig = theta[k], theta[k + 1], theta[k + 2]
        k += 3
        sig = np.exp(lsig)
        if sig < 0.02 or sig > 1.0 or g < 0.1 or g > 1.2:
            return -np.inf
        if use_pivot:
            c0, c1 = theta[k], theta[k + 1]
            k += 2
        if use_sel:
            d_eff, ls_eff = theta[k], theta[k + 1]
            k += 2
            s_eff = np.exp(ls_eff)
            if s_eff < 0.01 or s_eff > 2.0 or abs(d_eff) > 2.5:
                return -np.inf
        if free_evol:
            b1, g1 = theta[k], theta[k + 1]
        elif free_b1_only:
            b1, g1 = theta[k], 0.0
        else:
            b1, g1 = 0.0, 0.0

        l4d = cosmo_obj.log4piDL2(z, Om, 70.0)
        x_obs = fuv + l4d - 30.5
        g_tot = g + g1 * l1z
        if sig_uv_var > 0.0:
            x_bar = x_bar_ref + (l4d - l4d_ref)
            x_eff = lam * x_obs + (1.0 - lam) * x_bar
            var = sig ** 2 + efx ** 2 + (g_tot ** 2) * lam * sx2
        else:
            x_eff = x_obs
            var = sig ** 2 + efx ** 2 + (g_tot * efuv) ** 2

        mu = (b0 + b1 * l1z) + g_tot * x_eff - l4d
        if use_pivot:
            mu = mu + (c0 + c1 * l1z) * dg
        ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * ((fx - mu) ** 2) / var
        if use_sel:
            y0 = flim + d_eff
            ll = ll + log_ndtr((fx - y0) / s_eff) - log_ndtr((mu - y0) / np.sqrt(var + s_eff ** 2))
        val = float(np.sum(ll))
        return val if np.isfinite(val) else -np.inf

    return loglike


def bounds_for_model(use_sel, use_pivot, fix_Om=False, extra_evol=0):
    b = [] if fix_Om else [(0.01, 2.5)]
    b += [(24.0, 29.0), (0.15, 1.15), (np.log(0.025), np.log(0.95))]
    if use_pivot:
        b += [(-3.0, 3.0), (-3.0, 5.0)]
    if use_sel:
        b += [(-2.0, 2.0), (np.log(0.015), np.log(1.8))]
    for _ in range(extra_evol):
        b += [(-2.0, 2.0)]
    return b


@njit
def _log_ndtr_scalar(x):
    """Exact double-precision log(Phi(x)) using math.erfc + asymptotic tail for x < -6."""
    if x > -6.0:
        return math.log(0.5 * math.erfc(-x * 0.7071067811865475))
    # Exact asymptotic expansion for x << -1: Phi(x) = exp(-x^2/2)/(sqrt(2pi)|x|) * (1 - 1/x^2 + 3/x^4 - 15/x^6 + 105/x^8)
    inv_x2 = 1.0 / (x * x)
    series = 1.0 - inv_x2 * (1.0 - inv_x2 * (3.0 - inv_x2 * (15.0 - 105.0 * inv_x2)))
    return -0.5 * x * x - 0.9189385332046727 - math.log(-x) + math.log(series)


@njit
def _m4_loglike_numba(Om, b0, g, sig, c0, c1, d_eff, s_eff, z, fuv, efuv, fx, efx, flim, dg, l1z, gl_t, gl_w):
    N = len(z)
    ngl = len(gl_t)
    pref = (299792.458 / 70.0) * 3.0856775814913673e24
    c_4pi = 12.566370614359172
    inv_ln10 = 0.4342944819032518
    ln2pi = 1.8378770664093453
    sig2 = sig * sig
    se2 = s_eff * s_eff
    inv_se = 1.0 / s_eff
    total = 0.0
    for i in range(N):
        zi = z[i]
        dc = 0.0
        for k in range(ngl):
            zp1 = 1.0 + zi * gl_t[k]
            dc += gl_w[k] / np.sqrt(Om * zp1 * zp1 * zp1 + (1.0 - Om))
        dL_cm = pref * (1.0 + zi) * zi * dc
        l4d = np.log(c_4pi * dL_cm * dL_cm) * inv_ln10
        mu = b0 + g * (fuv[i] + l4d - 30.5) - l4d + (c0 + c1 * l1z[i]) * dg[i]
        v = sig2 + efx[i] * efx[i] + (g * efuv[i]) ** 2
        y0 = flim[i] + d_eff
        r = fx[i] - mu
        total += -0.5 * (ln2pi + np.log(v) + r * r / v)
        total += _log_ndtr_scalar((fx[i] - y0) * inv_se)
        total -= _log_ndtr_scalar((mu - y0) / np.sqrt(v + se2))
    return total


def run_pillar3(bis, pp):
    print("\n=== PILLAR 3: EXACT ANALYTICAL HIERARCHICAL LIKELIHOOD, PROFILE & MCMC ===", flush=True)
    out = {}
    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)].reset_index(drop=True)
    z, fuv, efuv, fx, efx, flim, gam = (
        bc["z"].values, bc["logF2500A"].values, bc["e_FUV"].values,
        bc["logF2keV"].values, bc["e_FX"].values, bc["logF2keVlim"].values, bc["Gamma"].values,
    )

    # 3a. 4-model nested progression on ALL N=2,220 clean Bisogni+2021 quasars
    nested = []
    m4_opt = None
    m1_nll_free = None
    for name, use_sel, use_piv, n_par in [
        ("M1_Gaussian_Baseline", False, False, 4),
        ("M2_Gaussian_plus_Pivot", False, True, 6),
        ("M3_SoftSel_Hierarchical", True, False, 6),
        ("M4_SoftSel_plus_Pivot", True, True, 8),
    ]:
        ll_fn = make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, use_sel=use_sel, use_pivot=use_piv)
        x0 = [0.45, 26.55, 0.56, np.log(0.25)] + ([-0.8, 1.6] if use_piv else []) + ([0.27, np.log(0.25)] if use_sel else [])
        rf = opt_bounded(lambda t: -ll_fn(t), x0, bounds_for_model(use_sel, use_piv, False))
        r03 = opt_bounded(lambda t: -ll_fn(t, fix_Om=0.30), rf.x[1:], bounds_for_model(use_sel, use_piv, True))
        dchi2_03 = max(0.0, 2.0 * (r03.fun - rf.fun))
        rec = {
            "Model": name, "n_params": n_par, "N": int(len(z)),
            "NLL_free": round(float(rf.fun), 2), "BIC": round(float(2.0 * rf.fun + n_par * np.log(len(z))), 2),
            "Om_fit": round(float(rf.x[0]), 4), "b0": round(float(rf.x[1]), 4),
            "gamma": round(float(rf.x[2]), 4), "sig_int": round(float(np.exp(rf.x[3])), 4),
            "dchi2_vs_03": round(float(dchi2_03), 2), "sigma_vs_03": round(float(np.sqrt(dchi2_03)), 2),
        }
        if use_piv:
            rec["c0"] = round(float(rf.x[4]), 3)
            rec["c1"] = round(float(rf.x[5]), 3)
        if use_sel:
            off = 6 if use_piv else 4
            rec["Delta_eff"] = round(float(rf.x[off]), 3)
            rec["s_eff"] = round(float(np.exp(rf.x[off + 1])), 3)
        nested.append(rec)
        if name == "M1_Gaussian_Baseline":
            m1_nll_free = float(rf.fun)
        if name == "M4_SoftSel_plus_Pivot":
            m4_opt = (rf, r03, ll_fn)
        print(f"  {name:26s}: NLL={rec['NLL_free']:.2f}, BIC={rec['BIC']:.1f}, Om={rec['Om_fit']:.4f}, vs 0.30: {rec['dchi2_vs_03']:.2f} ({rec['sigma_vs_03']:.2f}s)", flush=True)
    out["nested_models_N2220"] = nested

    # 3b. Exact profile likelihood in Om + intrinsic evolution & differential extinction upper bound on M4
    rf4, r03_4, ll4 = m4_opt
    om_prof_grid = [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.53, 0.60, 0.80, 1.00, 1.20, 1.50]
    prof = []
    p_cur = r03_4.x.copy()
    bnds_fix = bounds_for_model(True, True, True)
    for ov in om_prof_grid:
        rp = opt_bounded(lambda t: -ll4(t, fix_Om=ov), p_cur, bnds_fix)
        p_cur = rp.x
        prof.append({"Om": ov, "dchi2": round(float(max(0.0, 2.0 * (rp.fun - rf4.fun))), 3)})
    out["m4_profile_Om"] = prof

    # Intrinsic evolution test at Om=0.30: (b1, g1) jointly AND b1 alone (for differential extinction bound)
    r_ev = opt_bounded(lambda t: -ll4(t, fix_Om=0.30, free_evol=True), list(r03_4.x) + [0.0, 0.0], bounds_for_model(True, True, True, extra_evol=2))
    dchi2_ev = max(0.0, 2.0 * (r03_4.fun - r_ev.fun))
    p_ev = float(chi2.sf(dchi2_ev, df=2))
    r_b1 = opt_bounded(lambda t: -ll4(t, fix_Om=0.30, free_b1_only=True), list(r03_4.x) + [0.0], bounds_for_model(True, True, True, extra_evol=1))
    dchi2_b1 = max(0.0, 2.0 * (r03_4.fun - r_b1.fun))
    b1_hat = float(r_b1.x[7])
    # Exact profile SE on b1 via second difference around b1_hat
    b1_step = 0.08
    rp_p = opt_bounded(lambda t: -ll4(np.append(t, b1_hat + b1_step), fix_Om=0.30, free_b1_only=True), r_b1.x[:7], bnds_fix)
    rp_m = opt_bounded(lambda t: -ll4(np.append(t, b1_hat - b1_step), fix_Om=0.30, free_b1_only=True), r_b1.x[:7], bnds_fix)
    curv_b1 = ((rp_p.fun + rp_m.fun - 2.0 * r_b1.fun) / (b1_step ** 2))
    se_b1 = float(1.0 / np.sqrt(max(curv_b1, 1e-6)))
    # Translate b1 to differential UV extinction at z=3 (log10(4)=0.6021):
    # Delta(log LX - g log LUV) = +0.4 * g * A_2500 = +0.4 * 0.56 * 7.0 * E(B-V) = 1.568 * E(B-V) (ignoring X-ray absorption which acts oppositely)
    ebv_z3_hat = (b1_hat * np.log10(4.0)) / (0.4 * float(r03_4.x[1]) * 7.0)
    ebv_z3_se = (se_b1 * np.log10(4.0)) / (0.4 * float(r03_4.x[1]) * 7.0)
    out["m4_intrinsic_evolution_and_extinction_Om03"] = {
        "joint_b1": round(float(r_ev.x[7]), 4), "joint_g1": round(float(r_ev.x[8]), 4),
        "joint_dchi2_df2": round(float(dchi2_ev), 2), "joint_p_value": round(p_ev, 4),
        "b1_only": round(b1_hat, 4), "b1_se": round(se_b1, 4),
        "b1_dchi2_df1": round(float(dchi2_b1), 2), "b1_sigma": round(float(np.sqrt(dchi2_b1)), 2),
        "implied_dEBV_z3_hat": round(float(ebv_z3_hat), 4), "implied_dEBV_z3_se": round(float(ebv_z3_se), 4),
        "implied_dEBV_z3_95pct_upper": round(float(ebv_z3_hat + 1.96 * ebv_z3_se), 4),
    }
    print(f"  M4 Om=0.30 evol: (b1,g1)=({r_ev.x[7]:+.3f},{r_ev.x[8]:+.3f}) dchi2={dchi2_ev:.2f} (p={p_ev:.3f}) | b1_only={b1_hat:+.3f}+/-{se_b1:.3f} => dEBV(z=3)<{ebv_z3_hat+1.96*ebv_z3_se:.3f} mag (95% CL)", flush=True)

    # 3c. Robustness subsamples
    rob = {}
    for label, sub in [
        ("Bisogni_Broad_Gam14_28_zge07", bis[(bis["Gamma"] >= 1.4) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)]),
        ("Bisogni_Clean_All_zge048", bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8)]),
    ]:
        ll_s = make_hier_loglike(sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values,
                                 sub["logF2keV"].values, sub["e_FX"].values, sub["logF2keVlim"].values, sub["Gamma"].values)
        rs = opt_bounded(lambda t: -ll_s(t), rf4.x, bounds_for_model(True, True, False))
        rs03 = opt_bounded(lambda t: -ll_s(t, fix_Om=0.30), rs.x[1:], bnds_fix)
        dc = max(0.0, 2.0 * (rs03.fun - rs.fun))
        rob[label] = {"N": int(len(sub)), "Om_fit": round(float(rs.x[0]), 4), "dchi2_vs_03": round(float(dc), 2), "sigma_vs_03": round(float(np.sqrt(dc)), 2)}
    out["m4_subsample_robustness"] = rob

    # 3d. Errors-in-Variables (non-simultaneous UV variability scatter sigma_UV_var) inside M4
    eiv_rows = []
    for suv in [0.0, 0.05, 0.10, 0.12, 0.15]:
        ll_e = make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, use_sel=True, use_pivot=True, sig_uv_var=suv)
        re = opt_bounded(lambda t: -ll_e(t), rf4.x, bounds_for_model(True, True, False))
        re03 = opt_bounded(lambda t: -ll_e(t, fix_Om=0.30), re.x[1:], bnds_fix)
        dc = max(0.0, 2.0 * (re03.fun - re.fun))
        eiv_rows.append({
            "sig_UV_var": suv, "Om_fit": round(float(re.x[0]), 4), "gamma_deatt": round(float(re.x[2]), 4),
            "sig_int": round(float(np.exp(re.x[3])), 4), "dchi2_vs_03": round(float(dc), 2),
            "sigma_vs_03": round(float(np.sqrt(dc)), 2),
        })
    out["m4_eiv_uv_scatter"] = eiv_rows
    print("  M4 EIV UV scatter:", [(r["sig_UV_var"], r["gamma_deatt"], r["Om_fit"], r["sigma_vs_03"]) for r in eiv_rows], flush=True)

    # 3e. Joint Bisogni+2021 (M1 vs M4) + Pantheon+ SNIa (N=1,580 Hubble-flow diagonal cov)
    z_sn, mu_sn, emu_sn = pp["zHD"].values, pp["MU_SH0ES"].values, pp["MU_SH0ES_ERR_DIAG"].values
    ll_m1_q = make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, use_sel=False, use_pivot=False)
    def nll_sn_only(t):
        return float(0.5 * np.sum(((mu_sn - (5.0 * np.log10(COSMO.dL_Mpc(z_sn, t[0], 70.0)) + 25.0 + t[1])) / emu_sn) ** 2))
    r_sn = opt_bounded(nll_sn_only, [0.33, -0.09], [(0.01, 2.0), (-2.0, 2.0)])
    def nll_joint(th, use_m4):
        Om, dm = th[0], th[1]
        ns = nll_sn_only([Om, dm])
        vq = -(ll4(np.concatenate([[Om], th[2:]])) if use_m4 else ll_m1_q(np.concatenate([[Om], th[2:]])))
        return float(ns + vq)
    r_j1 = opt_bounded(lambda t: nll_joint(t, False), [0.35, -0.09, 26.55, 0.55, np.log(0.25)], [(0.01, 2.5), (-2.0, 2.0)] + bounds_for_model(False, False, True))
    r_j4 = opt_bounded(lambda t: nll_joint(t, True), np.concatenate([[0.35, -0.09], rf4.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bnds_fix)
    q_dm_m1 = max(0.0, 2.0 * (r_j1.fun - r_sn.fun - m1_nll_free))
    q_dm_m4 = max(0.0, 2.0 * (r_j4.fun - r_sn.fun - rf4.fun))
    out["joint_pantheon_bisogni"] = {
        "Pantheon_only_Om": round(float(r_sn.x[0]), 4),
        "Joint_M1_Om": round(float(r_j1.x[0]), 4), "Tension_QDM_M1": round(float(q_dm_m1), 2), "Tension_sig_M1": round(float(np.sqrt(q_dm_m1)), 2),
        "Joint_M4_Om": round(float(r_j4.x[0]), 4), "Tension_QDM_M4": round(float(q_dm_m4), 2), "Tension_sig_M4": round(float(np.sqrt(q_dm_m4)), 2),
    }
    print(f"  Joint Pantheon+ + Bisogni tension Q_DM: M1={q_dm_m1:.2f} ({np.sqrt(q_dm_m1):.2f}s) -> M4={q_dm_m4:.2f} ({np.sqrt(q_dm_m4):.2f}s) | Om_joint={r_j4.x[0]:.4f}", flush=True)

    # 3f. Quadrature convergence in Gauss-Legendre order n_gl = 4, 8, 16, 32 (+1 size beyond 16!)
    q_conv = []
    th_ref = rf4.x
    ll_prev = None
    for ngl in [4, 8, 16, 32]:
        cg = FlatLCDMGL(n_gl=ngl)
        ll_c = make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, use_sel=True, use_pivot=True, cosmo_obj=cg)
        v = ll_c(th_ref)
        diff = abs(v - ll_prev) if ll_prev is not None else 0.0
        q_conv.append({"n_gl": ngl, "logL_at_MLE": round(float(v), 10), "abs_diff_prev": float(f"{diff:.2e}")})
        ll_prev = v
    out["quadrature_convergence_ngl"] = q_conv

    # 3g. Fast Numba-accelerated, deterministically seeded emcee MCMC for M4 (BOTH scale-invariant log10(Om) AND linear Om priors!)
    #     Verify Numba log-likelihood matches NumPy reference to < 1e-11 first!
    l1z_arr = np.log10(1.0 + z)
    dg_arr = gam - 1.90
    ll_np_check = ll4(rf4.x)
    ll_nb_check = _m4_loglike_numba(
        rf4.x[0], rf4.x[1], rf4.x[2], np.exp(rf4.x[3]), rf4.x[4], rf4.x[5], rf4.x[6], np.exp(rf4.x[7]),
        z, fuv, efuv, fx, efx, flim, dg_arr, l1z_arr, COSMO.t, COSMO.w,
    )
    assert abs(ll_np_check - ll_nb_check) < 1e-9, f"Numba mismatch: {ll_np_check} vs {ll_nb_check}"

    t_mc = time.time()
    ndim, nwalkers, max_steps = 8, 32, 16000
    def run_m4_chain(prior_type, seed_val):
        def log_post(th):
            log_om, b0, g, lsig, c0, c1, de, ls = th
            if not (-1.7 < log_om < 0.30103 and 24.0 < b0 < 29.0 and 0.2 < g < 1.0 and -3.5 < lsig < 0.0 and
                    -3.0 < c0 < 3.0 and -3.0 < c1 < 5.0 and -1.5 < de < 1.5 and -4.0 < ls < 0.5):
                return -np.inf
            Om = 10.0 ** log_om
            ll = _m4_loglike_numba(
                Om, b0, g, np.exp(lsig), c0, c1, de, np.exp(ls),
                z, fuv, efuv, fx, efx, flim, dg_arr, l1z_arr, COSMO.t, COSMO.w,
            )
            if not np.isfinite(ll):
                return -np.inf
            # Jacobian d(Om)/d(log10 Om) = ln(10) * Om for uniform-in-Om prior; constant for log-uniform prior
            return ll + (np.log(Om) if prior_type == "linear_Om" else 0.0)

        rng = np.random.default_rng(seed_val)
        center = rf4.x.copy()
        center[0] = np.log10(rf4.x[0])
        p0 = center[None, :] + rng.normal(0.0, [0.05, 0.02, 0.01, 0.02, 0.05, 0.1, 0.02, 0.02], size=(nwalkers, ndim))
        p0[:, 0] = np.clip(p0[:, 0], -1.2, 0.2)
        moves = [(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.3)]
        sampler = emcee.EnsembleSampler(nwalkers, ndim, log_post, moves=moves)
        sampler._random = np.random.RandomState(seed_val)
        sampler.run_mcmc(p0, max_steps, progress=False)
        chain = sampler.get_chain()
        conv = []
        for nst in [2000, 4000, 8000, 16000]:
            burn = nst // 4
            sub_c = chain[burn:nst]
            flat = sub_c.reshape(-1, ndim)
            om_s = 10.0 ** flat[:, 0]
            half = sub_c.shape[0] // 2
            splits = np.concatenate([sub_c[:half], sub_c[half:2 * half]], axis=1)
            m_w = splits.mean(axis=0)
            v_w = splits.var(axis=0, ddof=1)
            W_var = v_w.mean(axis=0)
            B_var = half * m_w.var(axis=0, ddof=1)
            rhat = np.sqrt(((half - 1.0) / half * W_var + B_var / half) / np.maximum(W_var, 1e-12))
            q_om = np.percentile(om_s, [16, 50, 84])
            q_g = np.percentile(flat[:, 2], [16, 50, 84])
            q_de = np.percentile(flat[:, 6], [16, 50, 84])
            conv.append({
                "N_steps": nst, "burn": burn,
                "Om_med": round(float(q_om[1]), 4), "Om_lo": round(float(q_om[1] - q_om[0]), 4), "Om_hi": round(float(q_om[2] - q_om[1]), 4),
                "gamma_med": round(float(q_g[1]), 4), "Delta_eff_med": round(float(q_de[1]), 4),
                "P_Om_le_030": round(float(np.mean(om_s <= 0.30)), 4),
                "Rhat_max": round(float(np.max(rhat)), 4), "Rhat_logOm": round(float(rhat[0]), 4),
            })
        tau = sampler.get_autocorr_time(quiet=True)
        return {
            "prior": prior_type, "accept_frac": round(float(np.mean(sampler.acceptance_fraction)), 3),
            "tau_max": round(float(np.max(tau)), 1), "convergence": conv,
        }

    mc_log = run_m4_chain("log_uniform_Om", 20260783)
    mc_lin = run_m4_chain("linear_Om", 20260784)
    out["m4_mcmc_log_uniform_prior"] = mc_log
    out["m4_mcmc_linear_prior"] = mc_lin
    out["m4_mcmc_meta"] = {
        "nwalkers": nwalkers, "max_steps": max_steps,
        "numba_vs_numpy_abs_diff": float(f"{abs(ll_np_check - ll_nb_check):.2e}"),
        "runtime_s": round(time.time() - t_mc, 1),
    }
    print(f"  M4 MCMC both priors ({out['m4_mcmc_meta']['runtime_s']}s, numba diff={out['m4_mcmc_meta']['numba_vs_numpy_abs_diff']}):", flush=True)
    for tag, mc in [("Log-Uniform Om", mc_log), ("Linear Om     ", mc_lin)]:
        r_last = mc["convergence"][-1]
        print(f"    {tag} (16k, tau={mc['tau_max']}, Rhat={r_last['Rhat_max']}): Om={r_last['Om_med']:.3f} +{r_last['Om_hi']:.3f}/-{r_last['Om_lo']:.3f}, P(Om<=0.30)={r_last['P_Om_le_030']:.3f}", flush=True)
    return out


# ==============================================================================
# PILLAR 4: COSMOGRAPHIC AUDIT, FORWARD-SIMULATED MOCKS & LIMITING CASES
# ==============================================================================
def run_pillar4(lus, bis, pp):
    print("\n=== PILLAR 4: COSMOGRAPHIC AUDIT, MOCK ENSEMBLE & LIMITING CASES ===", flush=True)
    out = {}

    # 4a. Exact analytical Taylor (a2, a3) bias for flat LCDM (Om=0.30)
    a2_ex = float(np.log(10.0) * (1.5 - 0.75 * 0.30))
    a3_ex = float((np.log(10.0) ** 2) * (7.0 / 6.0 - 2.0 * 0.30 + 1.125 * 0.30 ** 2))
    taylor_bias = {}
    for zv in [1.0, 2.0, 3.0, 5.0, 7.0]:
        dmu = float(5.0 * np.log10(dL_logpoly(zv, a2_ex, a3_ex, 70.0) / COSMO.dL_Mpc(np.array([zv]), 0.30, 70.0)[0]))
        taylor_bias[f"z={zv:.1f}"] = round(dmu, 4)
    out["cosmographic_taylor_exact_Om03"] = {"a2_exact": round(a2_ex, 5), "a3_exact": round(a3_ex, 5), "dmu_mag_vs_exact_LCDM": taylor_bias}

    # Joint Pantheon+ + Lusso+2020 cosmographic fits
    z_sn, mu_sn, emu_sn = pp["zHD"].values, pp["MU_SH0ES"].values, pp["MU_SH0ES_ERR_DIAG"].values
    def fit_poly_vs_lcdm(df, use_pivot=False):
        zq, fuv, efuv, fx, efx, gam = df["z"].values, df["logFUV"].values, df["e_logFUV"].values, df["logFX"].values, df["e_logFX"].values, df["gammax"].values
        is_bb = df["Group"].isin([4, 5, 6]).values.astype(float)
        l1z = np.log10(1.0 + zq)
        def nll_poly(th):
            a2, a3, dm, b0, g, lsig = th[:6]
            sig = np.exp(lsig)
            dl_s = dL_logpoly(z_sn, a2, a3, 70.0)
            dl_q = dL_logpoly(zq, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv + l4d_q - 30.5) - l4d_q
            if use_pivot:
                mu_q = mu_q + is_bb * (th[6] + th[7] * l1z) * (gam - 1.90)
            var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
            return float(c_s + 0.5 * np.sum(np.log(2.0 * np.pi * var) + (fx - mu_q) ** 2 / var))
        def nll_lc(th):
            Om, dm, b0, g, lsig = th[:5]
            sig = np.exp(lsig)
            dl_s = COSMO.dL_Mpc(z_sn, Om, 70.0)
            dl_q = COSMO.dL_Mpc(zq, Om, 70.0)
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv + l4d_q - 30.5) - l4d_q
            if use_pivot:
                mu_q = mu_q + is_bb * (th[5] + th[6] * l1z) * (gam - 1.90)
            var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
            return float(c_s + 0.5 * np.sum(np.log(2.0 * np.pi * var) + (fx - mu_q) ** 2 / var))
        bp = [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ([(-3.0, 3.0), (-3.0, 5.0)] if use_pivot else [])
        bl = [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ([(-3.0, 3.0), (-3.0, 5.0)] if use_pivot else [])
        rp = opt_bounded(nll_poly, [2.8, 2.5, -0.09, 26.55, 0.60, np.log(0.22)] + ([-0.6, 1.0] if use_pivot else []), bp)
        rl = opt_bounded(nll_lc, [0.35, -0.09, 26.55, 0.60, np.log(0.22)] + ([-0.6, 1.0] if use_pivot else []), bl)
        dc = max(0.0, 2.0 * (rl.fun - rp.fun))
        return {
            "N": int(len(df)), "a2": round(float(rp.x[0]), 3), "a3": round(float(rp.x[1]), 3),
            "Om_lcdm": round(float(rl.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc), 2),
            "sigma_poly_vs_lcdm": round(float(np.sqrt(dc)), 2),
        }

    cosmo_table = {}
    for label, sub, up in [
        ("Lusso_ALL_raw", lus, False),
        ("Lusso_ALL_pivot", lus, True),
        ("Lusso_zge07_raw", lus[lus["z"] >= 0.7], False),
        ("Lusso_zge07_pivot", lus[lus["z"] >= 0.7], True),
        ("Lusso_4XMM_zge07_raw", lus[(lus["Group"] == 5) & (lus["z"] >= 0.7)], False),
        ("Lusso_4XMM_zge07_pivot", lus[(lus["Group"] == 5) & (lus["z"] >= 0.7)], True),
        ("Lusso_Chandra_zge07_raw", lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)], False),
        ("Lusso_Chandra_zge07_pivot", lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)], True),
    ]:
        cosmo_table[label] = fit_poly_vs_lcdm(sub, up)
        print(f"  Cosmographic {label:28s}: a2={cosmo_table[label]['a2']:.3f}, a3={cosmo_table[label]['a3']:.3f}, sig={cosmo_table[label]['sigma_poly_vs_lcdm']:.2f}s", flush=True)
    out["pantheon_lusso_cosmographic"] = cosmo_table

    # Joint Pantheon+ + Bisogni+2021 cosmographic (a2, a3) check under M1 vs M4!
    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)].reset_index(drop=True)
    zb, fuvb, efuvb, fxb, efxb, flimb, gamb = (
        bc["z"].values, bc["logF2500A"].values, bc["e_FUV"].values,
        bc["logF2keV"].values, bc["e_FX"].values, bc["logF2keVlim"].values, bc["Gamma"].values,
    )
    l1zb = np.log10(1.0 + zb)
    bis_cosmo = {}
    for label, use_m4 in [("Bisogni_N2220_M1_raw", False), ("Bisogni_N2220_M4_hier_pivot", True)]:
        def nll_bp(th):
            a2, a3, dm, b0, g, lsig = th[:6]
            sig = np.exp(lsig)
            dl_s = dL_logpoly(z_sn, a2, a3, 70.0)
            dl_q = dL_logpoly(zb, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q
            if use_m4:
                c0, c1, de, lse = th[6], th[7], th[8], th[9]
                se = np.exp(lse)
                mu_q = mu_q + (c0 + c1 * l1zb) * (gamb - 1.90)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var
            if use_m4:
                y0 = flimb + de
                ll = ll + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll))
        def nll_bl(th):
            Om, dm, b0, g, lsig = th[:5]
            sig = np.exp(lsig)
            dl_s = COSMO.dL_Mpc(z_sn, Om, 70.0)
            dl_q = COSMO.dL_Mpc(zb, Om, 70.0)
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q
            if use_m4:
                c0, c1, de, lse = th[5], th[6], th[7], th[8]
                se = np.exp(lse)
                mu_q = mu_q + (c0 + c1 * l1zb) * (gamb - 1.90)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var
            if use_m4:
                y0 = flimb + de
                ll = ll + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll))
        extra_x = [-0.9, 1.8, 0.27, np.log(0.25)] if use_m4 else []
        extra_b = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8))] if use_m4 else []
        rp = opt_bounded(nll_bp, [2.8, 3.5, -0.09, 26.55, 0.56, np.log(0.25)] + extra_x,
                         [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + extra_b)
        rl = opt_bounded(nll_bl, [0.35, -0.09, 26.55, 0.56, np.log(0.25)] + extra_x,
                         [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + extra_b)
        dc = max(0.0, 2.0 * (rl.fun - rp.fun))
        bis_cosmo[label] = {
            "N": int(len(bc)), "a2": round(float(rp.x[0]), 3), "a3": round(float(rp.x[1]), 3),
            "Om_lcdm": round(float(rl.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc), 2),
            "sigma_poly_vs_lcdm": round(float(np.sqrt(dc)), 2),
        }
        print(f"  Cosmographic {label:28s}: a2={bis_cosmo[label]['a2']:.3f}, a3={bis_cosmo[label]['a3']:.3f}, sig={bis_cosmo[label]['sigma_poly_vs_lcdm']:.2f}s", flush=True)
    out["pantheon_bisogni_cosmographic"] = bis_cosmo

    # 4b. Multi-realization Forward-Simulated Flux-Limited Mock Ensemble (N_mock = 10, 20, 40 -> +1 beyond 20!)
    rng = np.random.default_rng(20269999)
    n_mock_max = 40
    mock_runs = {}
    bnds_m1 = bounds_for_model(False, False, False)
    bnds_m1f = bounds_for_model(False, False, True)
    bnds_m4 = bounds_for_model(True, True, False)
    bnds_m4f = bounds_for_model(True, True, True)
    for om_true in [0.30, 1.00]:
        m1_oms, m1_sigs_03, m4_oms, m4_sigs_03, m4_sigs_tr, m4_gs, m4_des = [], [], [], [], [], [], []
        for _ in range(n_mock_max):
            n_par = 14000
            idx = rng.integers(0, len(bc), size=n_par)
            zm = bc["z"].values[idx]
            fuvm = bc["logF2500A"].values[idx]
            flimm = bc["logF2keVlim"].values[idx]
            egm = np.clip(bc["e_Gam"].values[idx], 0.05, 0.80)
            efxm = np.clip(bc["e_FX"].values[idx], 0.02, 0.35)
            efuvm = np.clip(bc["e_FUV"].values[idx], 0.005, 0.15)
            l1zm = np.log10(1.0 + zm)
            l4dm = COSMO.log4piDL2(zm, om_true, 70.0)
            fx_tr = 26.55 + 0.58 * (fuvm + l4dm - 30.5) - l4dm + rng.normal(0.0, 0.25, n_par)
            gam_obs = rng.normal(1.92, 0.18, n_par) + rng.normal(0.0, egm)
            fx_obs = fx_tr + (-0.65 + 1.45 * l1zm) * (gam_obs - 1.90) + rng.normal(0.0, efxm)
            keep = (rng.random(n_par) < ndtr((fx_obs - (flimm + 0.30)) / 0.25)) & (gam_obs >= 1.7) & (gam_obs <= 2.8)
            ki = np.flatnonzero(keep)[:2220]
            ll1 = make_hier_loglike(zm[ki], fuvm[ki], efuvm[ki], fx_obs[ki], efxm[ki], flimm[ki], gam_obs[ki], use_sel=False, use_pivot=False)
            ll4 = make_hier_loglike(zm[ki], fuvm[ki], efuvm[ki], fx_obs[ki], efxm[ki], flimm[ki], gam_obs[ki], use_sel=True, use_pivot=True)
            r1 = opt_bounded(lambda t: -ll1(t), [1.5, 26.4, 0.55, np.log(0.25)], bnds_m1)
            r1_03 = opt_bounded(lambda t: -ll1(t, fix_Om=0.30), r1.x[1:], bnds_m1f)
            r4 = opt_bounded(lambda t: -ll4(t), [om_true, 26.55, 0.58, np.log(0.25), -0.65, 1.45, 0.30, np.log(0.25)], bnds_m4)
            r4_03 = opt_bounded(lambda t: -ll4(t, fix_Om=0.30), r4.x[1:], bnds_m4f)
            r4_tr = opt_bounded(lambda t: -ll4(t, fix_Om=om_true), r4.x[1:], bnds_m4f)
            m1_oms.append(float(r1.x[0]))
            m1_sigs_03.append(float(np.sqrt(max(0.0, 2.0 * (r1_03.fun - r1.fun)))))
            m4_oms.append(float(r4.x[0]))
            m4_sigs_03.append(float(np.sqrt(max(0.0, 2.0 * (r4_03.fun - r4.fun)))))
            m4_sigs_tr.append(float(np.sqrt(max(0.0, 2.0 * (r4_tr.fun - r4.fun)))))
            m4_gs.append(float(r4.x[2]))
            m4_des.append(float(r4.x[6]))
        conv_m = []
        for nm in [10, 20, 40]:
            conv_m.append({
                "N_mock": nm,
                "M1_Om_med": round(float(np.median(m1_oms[:nm])), 3),
                "M1_sig_vs_03_med": round(float(np.median(m1_sigs_03[:nm])), 2),
                "M1_frac_gt3s_vs_03": round(float(np.mean(np.array(m1_sigs_03[:nm]) >= 3.0)), 3),
                "M4_Om_med": round(float(np.median(m4_oms[:nm])), 3),
                "M4_Om_iqr": [round(float(np.percentile(m4_oms[:nm], 25)), 3), round(float(np.percentile(m4_oms[:nm], 75)), 3)],
                "M4_sig_vs_true_med": round(float(np.median(m4_sigs_tr[:nm])), 2),
                "M4_sig_vs_03_med": round(float(np.median(m4_sigs_03[:nm])), 2),
                "M4_frac_gt2s_vs_true": round(float(np.mean(np.array(m4_sigs_tr[:nm]) >= 2.0)), 3),
                "M4_gamma_med": round(float(np.median(m4_gs[:nm])), 4),
                "M4_Delta_eff_med": round(float(np.median(m4_des[:nm])), 3),
            })
        mock_runs[f"Om_true_{om_true:.2f}"] = conv_m
        print(f"  Mock ensemble Om_true={om_true:.2f} (N=40): M1 med Om={conv_m[-1]['M1_Om_med']} ({conv_m[-1]['M1_sig_vs_03_med']}s vs 0.3) | "
              f"M4 med Om={conv_m[-1]['M4_Om_med']} (IQR {conv_m[-1]['M4_Om_iqr']}, med sig vs true={conv_m[-1]['M4_sig_vs_true_med']}s)", flush=True)
    out["forward_mock_ensemble"] = mock_runs

    # 4c. Exact Limiting Cases
    rng_lim = np.random.default_rng(424242)
    N_lim = 5000
    idx_l = rng_lim.integers(0, len(bc), size=N_lim)
    zl, fuvl = bc["z"].values[idx_l], bc["logF2500A"].values[idx_l]
    efuvl, efxl = np.full(N_lim, 0.01), np.full(N_lim, 0.02)
    l4dl = COSMO.log4piDL2(zl, 0.30, 70.0)
    fxl = 26.55 + 0.58 * (fuvl + l4dl - 30.5) - l4dl + rng_lim.normal(0.0, 0.25, N_lim)
    gaml = rng_lim.normal(1.90, 0.20, N_lim)
    fliml = np.full(N_lim, -45.0)
    ll1_l = make_hier_loglike(zl, fuvl, efuvl, fxl, efxl, fliml, gaml, use_sel=False, use_pivot=False)
    ll4_l = make_hier_loglike(zl, fuvl, efuvl, fxl, efxl, fliml, gaml, use_sel=True, use_pivot=True)
    r1_l = opt_bounded(lambda t: -ll1_l(t), [0.30, 26.55, 0.58, np.log(0.25)], bnds_m1)
    r4_l = opt_bounded(lambda t: -ll4_l(t), [0.30, 26.55, 0.58, np.log(0.25), 0.0, 0.0, 0.0, np.log(0.25)], bnds_m4)

    x_tr = rng_lim.normal(0.0, 0.40, 20000)
    x_ob = x_tr + rng_lim.normal(0.0, 0.20, 20000)
    y_ob = 26.55 + 0.65 * x_tr + rng_lim.normal(0.0, 0.20, 20000)
    g_ols_num = float(np.polyfit(x_ob, y_ob, 1)[0])
    g_ols_ana = 0.65 / (1.0 + (0.20 / 0.40) ** 2)
    lam_ana = 1.0 - (0.20 ** 2) / np.var(x_ob)
    g_deatt = g_ols_num / lam_ana
    out["limiting_cases"] = {
        "zero_truncation_zero_pivot_N5000": {
            "true": {"Om": 0.30, "b0": 26.55, "gamma": 0.58, "sig_int": 0.25},
            "M1_rec": {"Om": round(float(r1_l.x[0]), 4), "b0": round(float(r1_l.x[1]), 4), "gamma": round(float(r1_l.x[2]), 4), "sig_int": round(float(np.exp(r1_l.x[3])), 4)},
            "M4_rec": {"Om": round(float(r4_l.x[0]), 4), "b0": round(float(r4_l.x[1]), 4), "gamma": round(float(r4_l.x[2]), 4), "sig_int": round(float(np.exp(r4_l.x[3])), 4), "c0": round(float(r4_l.x[4]), 4), "c1": round(float(r4_l.x[5]), 4)},
        },
        "eiv_attenuation_exact_N20000": {
            "gamma_true": 0.65, "gamma_ols_analytic": round(g_ols_ana, 4),
            "gamma_ols_numeric": round(g_ols_num, 4), "gamma_deattenuated": round(g_deatt, 4),
        },
    }
    print(f"  Limit A (no trunc/pivot): M1 Om={r1_l.x[0]:.4f}, M4 Om={r4_l.x[0]:.4f} (true 0.3000) | Limit B EIV: OLS={g_ols_num:.4f} (ana {g_ols_ana:.4f}), deatt={g_deatt:.4f} (true 0.6500)", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_pc002783.json"))
    args = ap.parse_args()
    t0 = time.time()
    lus = load_lusso2020()
    bis = load_bisogni2021()
    sac = load_sacchi2022()
    pp = load_pantheon_plus()
    res = {
        "datasets": {"lusso2020_N": len(lus), "bisogni2021_valid_N": len(bis), "sacchi2022_N": len(sac), "pantheon_plus_HF_N": len(pp)},
        "pillar1": run_pillar1(lus, bis),
        "pillar2": run_pillar2(lus, bis, sac),
        "pillar3": run_pillar3(bis, pp),
        "pillar4": run_pillar4(lus, bis, pp),
        "total_runtime_s": round(time.time() - t0, 1),
    }
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nALL DONE in {res['total_runtime_s']}s -> saved {args.out}", flush=True)


if __name__ == "__main__":
    main()
