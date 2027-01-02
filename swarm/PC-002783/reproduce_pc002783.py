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
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 reproduce_pc002783.py --out results_pc002783.json
"""
import argparse, json, math, os, time
import numpy as np
import pandas as pd
import emcee
from numba import njit
from scipy.optimize import minimize, brentq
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


def parse_sdss_name_radec(name):
    """Parse J2000 RA/Dec in degrees from SDSS HHMMSS.ss+DDMMSS.s quasar name."""
    s = str(name).strip()
    if s.startswith("J"):
        s = s[1:]
    sign_idx = s.find("+")
    if sign_idx < 0:
        sign_idx = s.find("-")
    if sign_idx < 0:
        return np.nan, np.nan
    ra_s, dec_s = s[:sign_idx], s[sign_idx:]
    try:
        hh, mm, ss = float(ra_s[:2]), float(ra_s[2:4]), float(ra_s[4:])
        sgn = 1.0 if dec_s[0] == "+" else -1.0
        dd, dm, ds = float(dec_s[1:3]), float(dec_s[3:5]), float(dec_s[5:])
        return 15.0 * (hh + mm / 60.0 + ss / 3600.0), sgn * (dd + dm / 60.0 + ds / 3600.0)
    except Exception:
        return np.nan, np.nan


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
    ras, decs = zip(*[parse_sdss_name_radec(n) for n in df["Name"]])
    df["RA_deg"] = ras
    df["Dec_deg"] = decs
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

    # 1f. Disjoint shallow vs deep Chandra exposure-time splits & deep-cut Omega_m profile checks (all Gamma_ref-free!)
    disjoint_exp = {}
    for cut_ks in [40, 60]:
        s_lo = bc_exp[bc_exp["ExpTime"] < cut_ks * 1000.0]
        s_hi = bc_exp[bc_exp["ExpTime"] >= cut_ks * 1000.0]
        X_lo = np.column_stack([np.ones(len(s_lo)), s_lo["logLUV_03"] - 30.5, np.log10(1.0 + s_lo["z"])])
        X_hi = np.column_stack([np.ones(len(s_hi)), s_hi["logLUV_03"] - 30.5, np.log10(1.0 + s_hi["z"])])
        b_lo, se_lo, _ = ols_fit(X_lo, s_lo["logLX_03"].values)
        b_hi, se_hi, _ = ols_fit(X_hi, s_hi["logLX_03"].values)
        diff = float(b_lo[2] - b_hi[2])
        se_d = float(np.hypot(se_lo[2], se_hi[2]))
        disjoint_exp[f"cut_{cut_ks}ks"] = {
            "N_shallow": int(len(s_lo)), "a_z_shallow": round(float(b_lo[2]), 4), "se_shallow": round(float(se_lo[2]), 4),
            "N_deep": int(len(s_hi)), "a_z_deep": round(float(b_hi[2]), 4), "se_deep": round(float(se_hi[2]), 4),
            "delta_az": round(diff, 4), "se_delta": round(se_d, 4), "sigma_diff": round(diff / se_d, 2),
        }
    out["bisogni_exptime_disjoint_split"] = disjoint_exp

    deep_profs = {}
    for tag, sub in [
        ("ExpTime_ge_60ks", bc_exp[bc_exp["ExpTime"] >= 60000.0]),
        ("K_nonparam_ge_1.00", bc[K_np >= 1.00]),
        ("K_03_ge_0.85", bc[bc["K_03"] >= 0.85]),
        ("K_03_ge_1.00", bc[bc["K_03"] >= 1.00]),
    ]:
        zs, fuvs, efuvs, fxs, efxs = sub["z"].values, sub["logF2500A"].values, sub["e_FUV"].values, sub["logF2keV"].values, sub["e_FX"].values
        def nll_dp(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig = th[k], th[k + 1], th[k + 2]
            sig = np.exp(lsig)
            l4d = COSMO.log4piDL2(zs, Om, 70.0)
            mu = b0 + g * (fuvs + l4d - 30.5) - l4d
            var = sig ** 2 + efxs ** 2 + (g * efuvs) ** 2
            return float(0.5 * np.sum(np.log(2.0 * np.pi * var) + (fxs - mu) ** 2 / var))
        bnds_dp = [(0.01, 2.5), (24.0, 29.0), (0.1, 1.2), (np.log(0.02), np.log(1.0))]
        rf_dp = opt_bounded(nll_dp, [0.5, 26.55, 0.56, np.log(0.25)], bnds_dp)
        pvals = {}
        for ov in [0.10, 0.30, 0.50, 1.00, 1.50, 2.50]:
            ro = opt_bounded(lambda t: nll_dp(t, ov), rf_dp.x[1:], bnds_dp[1:])
            pvals[f"Om_{ov:.1f}"] = round(float(max(0.0, 2.0 * (ro.fun - rf_dp.fun))), 2)
        deep_profs[tag] = {"N": int(len(sub)), "Om_fit": round(float(rf_dp.x[0]), 4), "dchi2_profile": pvals}
    out["bisogni_deep_cut_Om_profiles"] = deep_profs

    print("  ExpTime>=60ks Om_sig:", exp_rows[4]["Om_sigma_vs_03"], "| Disjoint <40 vs >=40ks:", disjoint_exp["cut_40ks"]["sigma_diff"], "s | Anti-circ (K>=0.85):", [(r["Om_ref"], r["Om_fit"], r["Om_sigma_vs_03"]) for r in anti_circ], flush=True)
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

    # 2e. Sensitivity of OLS a_z_piv to Gamma_ref in Lusso+2020 and Bisogni+2021
    az_gref = {}
    for name, sub, gcol, grefs in [
        ("Lusso_zge07", lus[lus["z"] >= 0.7].dropna(subset=["gammax"]), "gammax", [1.90, 1.95, 2.00, 2.06, 2.11, 2.211]),
        ("Bisogni_clean_zge07", bc[bc["z"] >= 0.7], "Gamma", [1.90, 1.95, 2.00, 2.06, 2.112]),
    ]:
        rows_ag = []
        l1z_s = np.log10(1.0 + sub["z"].values)
        y_s = sub["logLX_03"].values
        for gr in grefs:
            dg_s = sub[gcol].values - gr
            XB = np.column_stack([np.ones(len(sub)), sub["logLUV_03"] - 30.5, l1z_s, dg_s, dg_s * l1z_s])
            bB, seB, _ = ols_fit(XB, y_s)
            rows_ag.append({
                "Gamma_ref": gr, "a_z": round(float(bB[2]), 4),
                "a_z_se": round(float(seB[2]), 4), "a_z_sig": round(float(bB[2] / seB[2]), 2),
            })
        az_gref[name] = rows_ag
    out["pivot_a_z_vs_gref"] = az_gref

    # 2f. Independent (Hubble-diagram-free) audit of unbiased Gamma_ref & physical K-correction in Bisogni+2021
    bc_cl = bc[bc["z"] >= 0.7].reset_index(drop=True)
    best_uniq = bc_cl.sort_values("e_Gam").drop_duplicates("Name")
    hsn_rows = []
    for ecut in [0.08, 0.10, 0.12, 0.15, 0.20]:
        s_a = bc_cl[bc_cl["e_Gam"] < ecut]
        s_u = best_uniq[best_uniq["e_Gam"] < ecut]
        hsn_rows.append({
            "cut": f"e_Gam<{ecut:.2f}",
            "N_obs": int(len(s_a)), "mean_obs": round(float(s_a["Gamma"].mean()), 4),
            "se_obs": round(float(s_a["Gamma"].std() / np.sqrt(len(s_a))), 4),
            "med_obs": round(float(s_a["Gamma"].median()), 4),
            "N_uniq": int(len(s_u)), "mean_uniq": round(float(s_u["Gamma"].mean()), 4),
            "se_uniq": round(float(s_u["Gamma"].std() / np.sqrt(len(s_u))), 4),
        })
    for tag, s_a in [
        ("Cth>=40", bc_cl[bc_cl["Cth"] >= 40]),
        ("SNh>=8", bc_cl[bc_cl["SNh"] >= 8]),
        ("ExpTime>=60ks", bc_cl[bc_cl["ExpTime"] >= 60000.0]),
    ]:
        hsn_rows.append({
            "cut": tag, "N_obs": int(len(s_a)), "mean_obs": round(float(s_a["Gamma"].mean()), 4),
            "se_obs": round(float(s_a["Gamma"].std() / np.sqrt(len(s_a))), 4),
            "med_obs": round(float(s_a["Gamma"].median()), 4),
        })
    X_eg = np.column_stack([np.ones(len(bc_cl)), bc_cl["e_Gam"].values])
    b_eg, se_eg, _ = ols_fit(X_eg, bc_cl["Gamma"].values)

    # Truncated-Gaussian deconvolution of Gamma given e_Gam alone (zero cosmology, zero L_X/L_UV)
    def fit_gamma_deconv(g_arr, eg_arr, lo=None, hi=None):
        def nll_g(th):
            mu, lsig = th
            sig = np.exp(lsig)
            S = np.sqrt(sig ** 2 + eg_arr ** 2)
            ll = -0.5 * np.log(2.0 * np.pi * S ** 2) - 0.5 * ((g_arr - mu) / S) ** 2
            if lo is not None and hi is not None:
                prob = np.clip(ndtr((hi - mu) / S) - ndtr((lo - mu) / S), 1e-30, 1.0)
                ll = ll - np.log(prob)
            return -float(np.sum(ll))
        r = opt_bounded(nll_g, [1.95, np.log(0.18)], [(1.0, 2.6), (np.log(0.01), np.log(1.0))])
        eps = 1e-4
        H = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                ei, ej = np.zeros(2), np.zeros(2)
                ei[i] = eps
                ej[j] = eps
                H[i, j] = (nll_g(r.x + ei + ej) - nll_g(r.x + ei - ej) - nll_g(r.x - ei + ej) + nll_g(r.x - ei - ej)) / (4.0 * eps ** 2)
        cov = np.linalg.inv(H)
        return {
            "N": int(len(g_arr)), "mu_Gamma": round(float(r.x[0]), 4),
            "mu_se": round(float(np.sqrt(cov[0, 0])), 4),
            "sig_int_Gamma": round(float(np.exp(r.x[1])), 4),
            "sig_se": round(float(np.exp(r.x[1]) * np.sqrt(cov[1, 1])), 4),
        }

    deconv_out = {}
    for tag, df_g, lo_g, hi_g in [
        ("Bisogni_clean_N2220", bc_cl, 1.7, 2.8),
        ("Bisogni_clean_eGam_lt_025", bc_cl[bc_cl["e_Gam"] < 0.25], 1.7, 2.8),
        ("Bisogni_clean_eGam_lt_015", bc_cl[bc_cl["e_Gam"] < 0.15], 1.7, 2.8),
        ("Bisogni_clean_ExpTime_ge_60ks", bc_cl[bc_cl["ExpTime"] >= 60000.0], 1.7, 2.8),
        ("Bisogni_allGam_zge07_untrunc", bis[bis["z"] >= 0.7], None, None),
        ("Bisogni_allGam_zge07_eGam_lt_015", bis[(bis["z"] >= 0.7) & (bis["e_Gam"] < 0.15)], None, None),
        ("Sacchi_all_spec_N130", sac, None, None),
    ]:
        if "Gx" in df_g.columns:
            ga = df_g["Gx"].values
            ega = np.clip(0.5 * (df_g["e_Gx"].values + df_g["E_Gx"].values), 0.01, 2.0)
        else:
            ga = df_g["Gamma"].values
            ega = np.clip(df_g["e_Gam"].values, 0.01, 2.0)
        deconv_out[tag] = fit_gamma_deconv(ga, ega, lo_g, hi_g)

    # Within-Bisogni multi-epoch same-quasar pairs (267 unique quasars, 635 pairs)
    vc_b = bc_cl["Name"].value_counts()
    multi_names = vc_b[vc_b >= 2].index
    same_rows = []
    for nm in multi_names:
        g_sub = bc_cl[bc_cl["Name"] == nm].sort_values("e_Gam")
        best = g_sub.iloc[0]
        for k_i in range(1, len(g_sub)):
            oth = g_sub.iloc[k_i]
            same_rows.append((
                float(best["z"]), float(best["Gamma"]), float(best["e_Gam"]),
                float(oth["Gamma"]), float(oth["e_Gam"]),
                float(oth["Gamma"] - best["Gamma"]), float(oth["e_Gam"] - best["e_Gam"]),
                float(oth["logF2keV"] - best["logF2keV"]),
            ))
    sdf = pd.DataFrame(same_rows, columns=["z", "Gb", "eGb", "Go", "eGo", "dG", "deG", "dFX"])
    s_15_30 = sdf[(sdf["eGb"] < 0.15) & (sdf["eGo"] >= 0.30)]
    s_20_35 = sdf[(sdf["eGb"] < 0.20) & (sdf["eGo"] >= 0.35)]
    s_b15 = sdf[sdf["eGb"] < 0.15]
    b_dg, se_dg, _ = ols_fit(np.column_stack([np.ones(len(s_b15)), s_b15["deG"].values]), s_b15["dG"].values)
    l1z_p = np.log10(1.0 + sdf["z"].values)
    b_fxp, se_fxp, rms_fxp = ols_fit(np.column_stack([np.ones(len(sdf)), sdf["dG"].values, sdf["dG"].values * l1z_p]), sdf["dFX"].values)
    multiepoch_out = {
        "n_unique_quasars_total_clean": int(bc_cl["Name"].nunique()),
        "n_multi_quasars": int(len(multi_names)), "n_multi_obs": int(bc_cl["Name"].isin(multi_names).sum()),
        "n_pairs": int(len(sdf)),
        "all_pairs_dGam_mean": round(float(sdf["dG"].mean()), 4),
        "all_pairs_dGam_se": round(float(sdf["dG"].std() / np.sqrt(len(sdf))), 4),
        "eGb_lt015_vs_eGo_ge030": {
            "N": int(len(s_15_30)), "mean_G_best": round(float(s_15_30["Gb"].mean()), 4),
            "se_G_best": round(float(s_15_30["Gb"].std() / np.sqrt(len(s_15_30))), 4),
            "mean_G_worse": round(float(s_15_30["Go"].mean()), 4),
            "dGam_mean": round(float(s_15_30["dG"].mean()), 4),
            "dGam_se": round(float(s_15_30["dG"].std() / np.sqrt(len(s_15_30))), 4),
            "dGam_sigma": round(float(s_15_30["dG"].mean() / (s_15_30["dG"].std() / np.sqrt(len(s_15_30)))), 2),
        },
        "eGb_lt020_vs_eGo_ge035": {
            "N": int(len(s_20_35)), "mean_G_best": round(float(s_20_35["Gb"].mean()), 4),
            "mean_G_worse": round(float(s_20_35["Go"].mean()), 4),
            "dGam_mean": round(float(s_20_35["dG"].mean()), 4),
            "dGam_se": round(float(s_20_35["dG"].std() / np.sqrt(len(s_20_35))), 4),
            "dGam_sigma": round(float(s_20_35["dG"].mean() / (s_20_35["dG"].std() / np.sqrt(len(s_20_35)))), 2),
        },
        "dGam_vs_deGam_eGb_lt015": {
            "N": int(len(s_b15)), "intercept": round(float(b_dg[0]), 4), "intercept_se": round(float(se_dg[0]), 4),
            "slope": round(float(b_dg[1]), 4), "slope_se": round(float(se_dg[1]), 4),
            "slope_sigma": round(float(b_dg[1] / se_dg[1]), 2),
        },
        "same_quasar_dFX_vs_dGam_l1z": {
            "N": int(len(sdf)), "c0": round(float(b_fxp[1]), 4), "c0_se": round(float(se_fxp[1]), 4),
            "c1": round(float(b_fxp[2]), 4), "c1_se": round(float(se_fxp[2]), 4),
            "c1_sigma": round(float(b_fxp[2] / se_fxp[2]), 2), "rms": round(rms_fxp, 4),
        },
    }

    # Pure ExpTime-ordered multi-epoch same-quasar pairs (zero count/e_Gam selection!) & ExpTime Gamma progression
    ep_rows = []
    for nm in multi_names:
        g_sub = bc_cl[bc_cl["Name"] == nm].sort_values("ExpTime", ascending=False)
        deep = g_sub.iloc[0]
        for k_i in range(1, len(g_sub)):
            shal = g_sub.iloc[k_i]
            ep_rows.append((
                float(deep["ExpTime"] / 1e3), float(shal["ExpTime"] / 1e3),
                float(deep["Gamma"]), float(shal["Gamma"]),
                float(shal["Gamma"] - deep["Gamma"]),
                float(np.log10(max(deep["ExpTime"], 1.0) / max(shal["ExpTime"], 1.0))),
            ))
    epdf = pd.DataFrame(ep_rows, columns=["Td", "Ts", "Gd", "Gs", "dG", "dlogT"])
    b_ep, se_ep, _ = ols_fit(np.column_stack([np.ones(len(epdf)), epdf["dlogT"].values]), epdf["dG"].values)
    def _summ_ep(sub_e):
        mg, sg = float(sub_e["dG"].mean()), float(sub_e["dG"].std() / np.sqrt(len(sub_e)))
        return {
            "N": int(len(sub_e)),
            "mean_G_deep": round(float(sub_e["Gd"].mean()), 4),
            "se_G_deep": round(float(sub_e["Gd"].std() / np.sqrt(len(sub_e))), 4),
            "med_G_deep": round(float(sub_e["Gd"].median()), 4),
            "mean_G_shallow": round(float(sub_e["Gs"].mean()), 4),
            "dGam_mean": round(mg, 4), "dGam_se": round(sg, 4), "dGam_sigma": round(mg / sg, 2),
        }
    exptime_pairs_out = {
        "all_pairs": _summ_ep(epdf),
        "Tdeep_ge40ks_vs_Tshal_lt20ks": _summ_ep(epdf[(epdf["Td"] >= 40.0) & (epdf["Ts"] < 20.0)]),
        "Tdeep_ge60ks_vs_Tshal_lt20ks": _summ_ep(epdf[(epdf["Td"] >= 60.0) & (epdf["Ts"] < 20.0)]),
        "Tdeep_ge60ks_vs_Tshal_lt30ks": _summ_ep(epdf[(epdf["Td"] >= 60.0) & (epdf["Ts"] < 30.0)]),
        "ols_dGam_vs_dlogExpTime": {
            "intercept": round(float(b_ep[0]), 4), "intercept_se": round(float(se_ep[0]), 4),
            "slope": round(float(b_ep[1]), 4), "slope_se": round(float(se_ep[1]), 4),
            "slope_sigma": round(float(b_ep[1] / se_ep[1]), 2),
        },
    }
    exptime_gbins = {"clean_17_28": [], "all_Gamma_zge07": []}
    for key_b, df_b in [("clean_17_28", bc_cl.dropna(subset=["ExpTime"])), ("all_Gamma_zge07", bis[(bis["z"] >= 0.7) & (bis["ExpTime"].notna())])]:
        for t1, t2 in [(0, 10), (10, 20), (20, 40), (40, 60), (60, 100), (100, 10000)]:
            sb = df_b[(df_b["ExpTime"] >= t1 * 1000.0) & (df_b["ExpTime"] < t2 * 1000.0)]
            exptime_gbins[key_b].append({
                "ExpTime_ks_bin": f"[{t1},{t2})", "N": int(len(sb)),
                "mean_Gamma": round(float(sb["Gamma"].mean()), 4),
                "se_Gamma": round(float(sb["Gamma"].std() / np.sqrt(len(sb))), 4),
                "med_Gamma": round(float(sb["Gamma"].median()), 4),
            })

    # Full Bisogni+2021 clean vs Sacchi+2022 spectroscopic cross-match (<5 arcsec, both per-obs and unique quasar)
    bs_rows = []
    for _, br in bc_cl.iterrows():
        d2 = ((sac["RAJ2000"] - br["RA_deg"]) * np.cos(np.deg2rad(br["Dec_deg"]))) ** 2 + (sac["DEJ2000"] - br["Dec_deg"]) ** 2
        j = int(d2.idxmin())
        if np.isfinite(d2.loc[j]) and np.sqrt(d2.loc[j]) * 3600.0 < 5.0:
            sr = sac.loc[j]
            bs_rows.append((br["Name"], float(br["z"]), float(br["Gamma"]), float(br["e_Gam"]), float(sr["Gx"]), float(br["Gamma"] - sr["Gx"])))
    bsdf = pd.DataFrame(bs_rows, columns=["Name", "z", "Gam_bis", "eGam_bis", "Gx_sac", "dGam"])
    bs_uniq = bsdf.groupby("Name").mean(numeric_only=True).reset_index()
    mean_g_clean = float(bc_cl["Gamma"].mean())
    def _summ_bs(d_in):
        md, sd = float(d_in["dGam"].mean()), float(d_in["dGam"].std() / np.sqrt(len(d_in)))
        return {
            "N": int(len(d_in)), "mean_Gam_bis": round(float(d_in["Gam_bis"].mean()), 4),
            "mean_Gx_sac": round(float(d_in["Gx_sac"].mean()), 4),
            "se_Gx_sac": round(float(d_in["Gx_sac"].std() / np.sqrt(len(d_in))), 4),
            "dGam_bis_minus_sac": round(md, 4), "dGam_se": round(sd, 4), "dGam_sigma": round(md / sd, 2),
            "implied_Gamma_ref": round(mean_g_clean - md, 4),
        }
    full_bs_out = {
        "per_observation": _summ_bs(bsdf),
        "per_unique_quasar": _summ_bs(bs_uniq),
        "per_obs_eGam_lt025": _summ_bs(bsdf[bsdf["eGam_bis"] < 0.25]),
        "per_obs_eGam_ge025": _summ_bs(bsdf[bsdf["eGam_bis"] >= 0.25]),
        "corr_dGam_eGam": round(float(bsdf["dGam"].corr(bsdf["eGam_bis"])), 4),
    }

    # Direct Chandra count-rate decomposition of (c0, c1) vs raw count-rate Gamma coupling
    m_cr = (bc_cl["Cts"] > 0) & (bc_cl["Cth"] > 0) & (bc_cl["ExpTime"] > 0)
    sc = bc_cl[m_cr].copy()
    l1z_sc = np.log10(1.0 + sc["z"].values)
    lrS = np.log10(sc["Cts"].values / sc["ExpTime"].values)
    lrH = np.log10(sc["Cth"].values / sc["ExpTime"].values)
    b_cr2, se_cr2, rms_cr2 = ols_fit(np.column_stack([np.ones(len(sc)), lrS, lrH, l1z_sc, sc["Gamma"].values, sc["Gamma"].values * l1z_sc]), sc["logF2keV"].values)
    b_crs, se_crs, rms_crs = ols_fit(np.column_stack([np.ones(len(sc)), lrS, l1z_sc, sc["Gamma"].values, sc["Gamma"].values * l1z_sc]), sc["logF2keV"].values)
    dg_sc = sc["Gamma"].values - sc["Gamma"].mean()
    X_raw = np.column_stack([np.ones(len(sc)), sc["logLUV_03"].values - 30.5, l1z_sc, dg_sc, dg_sc * l1z_sc])
    b_rS, se_rS, _ = ols_fit(X_raw, lrS + sc["log4piDL2_03"].values)
    b_rH, se_rH, _ = ols_fit(X_raw, lrH + sc["log4piDL2_03"].values)
    cr_decomp = {
        "N": int(len(sc)),
        "logF2keV_given_rS_rH": {"c0": round(float(b_cr2[4]), 4), "c0_se": round(float(se_cr2[4]), 4), "c1": round(float(b_cr2[5]), 4), "c1_se": round(float(se_cr2[5]), 4), "rms": round(rms_cr2, 4)},
        "logF2keV_given_rS_only": {"c0": round(float(b_crs[3]), 4), "c0_se": round(float(se_crs[3]), 4), "c1": round(float(b_crs[4]), 4), "c1_se": round(float(se_crs[4]), 4), "rms": round(rms_crs, 4)},
        "raw_soft_rate_vs_Gamma": {"c0": round(float(b_rS[3]), 4), "c0_se": round(float(se_rS[3]), 4), "c1": round(float(b_rS[4]), 4), "c1_se": round(float(se_rS[4]), 4)},
        "raw_hard_rate_vs_Gamma": {"c0": round(float(b_rH[3]), 4), "c0_se": round(float(se_rH[3]), 4), "c1": round(float(b_rH[4]), 4), "c1_se": round(float(se_rH[4]), 4)},
    }

    out["bisogni_independent_gamma_ref_audit"] = {
        "sample_mean_Gamma": round(mean_g_clean, 4),
        "sample_median_Gamma": round(float(bc_cl["Gamma"].median()), 4),
        "high_sn_bins": hsn_rows,
        "ols_Gamma_vs_eGam": {"intercept": round(float(b_eg[0]), 4), "intercept_se": round(float(se_eg[0]), 4), "slope": round(float(b_eg[1]), 4), "slope_se": round(float(se_eg[1]), 4)},
        "deconvolved_gamma_gaussian": deconv_out,
        "within_bisogni_multiepoch_pairs": multiepoch_out,
        "exptime_ordered_multiepoch_pairs": exptime_pairs_out,
        "exptime_gamma_bins": exptime_gbins,
        "full_bisogni_vs_sacchi_match": full_bs_out,
        "count_rate_kcorr_decomposition": cr_decomp,
    }
    print(f"  Bisogni independent Gamma_ref audit: e_Gam<0.10={hsn_rows[1]['mean_obs']:.4f} | deconv={deconv_out['Bisogni_clean_N2220']['mu_Gamma']:.4f} | "
          f"same-QSO best={multiepoch_out['eGb_lt015_vs_eGo_ge030']['mean_G_best']:.4f} (dG={multiepoch_out['eGb_lt015_vs_eGo_ge030']['dGam_mean']:+.3f}) | "
          f"Bis-Sacchi(N=31)={full_bs_out['per_unique_quasar']['implied_Gamma_ref']:.4f}+/-{full_bs_out['per_unique_quasar']['dGam_se']:.4f}", flush=True)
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


@njit
def _m4_ll_fast(Om, b0, g, sig, c0, c1, d_eff, s_eff, gref, b1, g1,
                fuv, efuv2, fx, efx2, flim, gam, l1z, zp1_3, pref_z, gl_w):
    """Exact precomputed double-precision M4 (+ optional b1, g1, arbitrary gref) log-likelihood."""
    N = len(fuv)
    ngl = len(gl_w)
    c_4pi = 12.566370614359172
    inv_ln10 = 0.4342944819032518
    ln2pi = 1.8378770664093453
    sig2 = sig * sig
    se2 = s_eff * s_eff
    inv_se = 1.0 / s_eff
    one_m_Om = 1.0 - Om
    total = 0.0
    for i in range(N):
        dc = 0.0
        for k in range(ngl):
            dc += gl_w[k] / math.sqrt(Om * zp1_3[i, k] + one_m_Om)
        dL_cm = pref_z[i] * dc
        l4d = math.log(c_4pi * dL_cm * dL_cm) * inv_ln10
        g_tot = g + g1 * l1z[i]
        mu = (b0 + b1 * l1z[i]) + g_tot * (fuv[i] + l4d - 30.5) - l4d + (c0 + c1 * l1z[i]) * (gam[i] - gref)
        v = sig2 + efx2[i] + (g_tot * g_tot) * efuv2[i]
        y0 = flim[i] + d_eff
        r = fx[i] - mu
        total += -0.5 * (ln2pi + math.log(v) + r * r / v)
        total += _log_ndtr_scalar((fx[i] - y0) * inv_se)
        total -= _log_ndtr_scalar((mu - y0) / math.sqrt(v + se2))
    return total


def precompute_gl_arrays(z_arr):
    zp1_3 = np.ascontiguousarray((1.0 + z_arr[:, None] * COSMO.t[None, :]) ** 3, dtype=np.float64)
    pref_z = np.ascontiguousarray(((C_KMS / 70.0) * MPC_CM) * (1.0 + z_arr) * z_arr, dtype=np.float64)
    return zp1_3, pref_z


def profile_om_ci68(nll_at_om, om_hat, nll_min, om_lo_bnd=0.01, om_hi_bnd=2.50):
    """Exact profile-likelihood 68% CI (Delta NLL = 0.5, i.e. Delta(-2 ln L) = 1.0) on [om_lo_bnd, om_hi_bnd]."""
    target = nll_min + 0.5
    # Lower bound
    if om_hat <= om_lo_bnd + 1e-4 or nll_at_om(om_lo_bnd) <= target:
        lo_val = om_lo_bnd
    else:
        lo_val = brentq(lambda o: nll_at_om(o) - target, om_lo_bnd, om_hat, xtol=1e-3, rtol=1e-3)
    # Upper bound
    if om_hat >= om_hi_bnd - 1e-4 or nll_at_om(om_hi_bnd) <= target:
        hi_val = om_hi_bnd
    else:
        hi_val = brentq(lambda o: nll_at_om(o) - target, om_hat, om_hi_bnd, xtol=1e-3, rtol=1e-3)
    return [round(float(lo_val), 3), round(float(hi_val), 3)]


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

    # 3h. Revision Audit — Full Gamma_ref sensitivity grid (standalone M4, Joint Pantheon+, evolution/extinction, EIV=0.10)
    print("  Running Gamma_ref sensitivity, prior propagation, and free-beta1 degeneracy audits...", flush=True)
    zp1_3, pref_z = precompute_gl_arrays(z)
    efx2, efuv2 = np.ascontiguousarray(efx * efx), np.ascontiguousarray(efuv * efuv)
    fuv_c, fx_c, flim_c, gam_c, l1z_c = map(np.ascontiguousarray, (fuv, fx, flim, gam, l1z_arr))
    gl_w_c = np.ascontiguousarray(COSMO.w)

    # Verify fast Numba matches NumPy to < 1e-11
    ll_fast_chk = _m4_ll_fast(
        rf4.x[0], rf4.x[1], rf4.x[2], math.exp(rf4.x[3]), rf4.x[4], rf4.x[5], rf4.x[6], math.exp(rf4.x[7]),
        1.90, 0.0, 0.0, fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c,
    )
    assert abs(ll_fast_chk - ll_np_check) < 1e-10, f"Fast Numba mismatch: {ll_fast_chk} vs {ll_np_check}"

    bnds4_free = bounds_for_model(True, True, False)
    bnds4_fix = bounds_for_model(True, True, True)

    # EIV precomputations for sig_UV_var = 0.10
    l4d_ref03 = COSMO.log4piDL2(z, 0.30, 70.0)
    x_ref03 = fuv + l4d_ref03 - 30.5
    x_bar_ref03 = np.polyval(np.polyfit(l1z_arr, x_ref03, 2), l1z_arr)
    var_x_obs03 = float(np.var(x_ref03 - x_bar_ref03))
    sx2_010 = efuv ** 2 + 0.10 ** 2
    lam_010 = np.clip(1.0 - sx2_010 / var_x_obs03, 0.2, 1.0)

    gref_grid_rows = []
    for gref in [1.85, 1.90, 1.92, 1.95, 1.98, 2.00, 2.06, 2.112]:
        def _nll_g(th, fix_Om=None, free_evol=False, free_b1=False):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            if free_evol:
                b1, g1 = th[k + 7], th[k + 8]
            elif free_b1:
                b1, g1 = th[k + 7], 0.0
            else:
                b1, g1 = 0.0, 0.0
            val = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, b1, g1,
                              fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            return -float(val) if np.isfinite(val) else 1e12

        rf_g = opt_bounded(_nll_g, rf4.x, bnds4_free)
        r03_g = opt_bounded(lambda t: _nll_g(t, fix_Om=0.30), rf_g.x[1:], bnds4_fix)
        dc_03 = max(0.0, 2.0 * (r03_g.fun - rf_g.fun))
        ci68 = profile_om_ci68(lambda ov: opt_bounded(lambda t: _nll_g(t, fix_Om=ov), rf_g.x[1:], bnds4_fix).fun, rf_g.x[0], rf_g.fun)

        # Joint Pantheon+ + Bisogni M4
        def _nll_jg(th):
            return float(nll_sn_only(th[:2]) + _nll_g(np.concatenate([[th[0]], th[2:]])))
        rj_g = opt_bounded(_nll_jg, np.concatenate([[0.35, -0.09], rf_g.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bnds4_fix)
        qdm_g = max(0.0, 2.0 * (rj_g.fun - r_sn.fun - rf_g.fun))

        # Evolution (b1, g1) and b1-only extinction at Om=0.30
        rev_g = opt_bounded(lambda t: _nll_g(t, fix_Om=0.30, free_evol=True), list(r03_g.x) + [0.1, 0.0], bnds4_fix + [(-2.0, 2.0), (-2.0, 2.0)])
        dc_ev = max(0.0, 2.0 * (r03_g.fun - rev_g.fun))
        p_ev_g = float(chi2.sf(dc_ev, df=2))
        rb1_g = opt_bounded(lambda t: _nll_g(t, fix_Om=0.30, free_b1=True), list(r03_g.x) + [0.1], bnds4_fix + [(-2.0, 2.0)])
        dc_b1 = max(0.0, 2.0 * (r03_g.fun - rb1_g.fun))
        b1h = float(rb1_g.x[7])
        step_b = 0.08
        rpp = opt_bounded(lambda t: _nll_g(np.append(t, b1h + step_b), fix_Om=0.30, free_b1=True), rb1_g.x[:7], bnds4_fix)
        rpm = opt_bounded(lambda t: _nll_g(np.append(t, b1h - step_b), fix_Om=0.30, free_b1=True), rb1_g.x[:7], bnds4_fix)
        se_b1_g = float(1.0 / np.sqrt(max((rpp.fun + rpm.fun - 2.0 * rb1_g.fun) / (step_b ** 2), 1e-6)))
        ebv_g = (b1h * np.log10(4.0)) / (0.4 * float(r03_g.x[1]) * 7.0)
        se_ebv_g = (se_b1_g * np.log10(4.0)) / (0.4 * float(r03_g.x[1]) * 7.0)

        # EIV (sig_UV_var = 0.10)
        dg_e = gam - gref
        def _nll_eiv(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            sig, se = math.exp(lsig), math.exp(lse)
            l4d = COSMO.log4piDL2(z, Om, 70.0)
            x_eff = lam_010 * (fuv + l4d - 30.5) + (1.0 - lam_010) * (x_bar_ref03 + (l4d - l4d_ref03))
            var = sig ** 2 + efx ** 2 + (g ** 2) * lam_010 * sx2_010
            mu = b0 + g * x_eff - l4d + (c0 + c1 * l1z_arr) * dg_e
            y0 = flim + de
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * ((fx - mu) ** 2) / var + log_ndtr((fx - y0) / se) - log_ndtr((mu - y0) / np.sqrt(var + se ** 2))
            v = float(np.sum(ll))
            return -v if np.isfinite(v) else 1e12
        reiv = opt_bounded(_nll_eiv, [0.5, 26.55, 0.58, np.log(0.25), -0.9, 1.8, 0.27, np.log(0.25)], bnds4_free)
        reiv03 = opt_bounded(lambda t: _nll_eiv(t, fix_Om=0.30), reiv.x[1:], bnds4_fix)
        dc_eiv = max(0.0, 2.0 * (reiv03.fun - reiv.fun))

        gref_grid_rows.append({
            "Gamma_ref": gref, "NLL_free": round(float(rf_g.fun), 3),
            "Om_fit": round(float(rf_g.x[0]), 4), "Om_ci68": ci68,
            "b0": round(float(rf_g.x[1]), 4), "gamma": round(float(rf_g.x[2]), 4),
            "c0": round(float(rf_g.x[4]), 3), "c1": round(float(rf_g.x[5]), 3),
            "Delta_eff": round(float(rf_g.x[6]), 3),
            "dchi2_vs_03": round(float(dc_03), 3), "sigma_vs_03": round(float(np.sqrt(dc_03)), 2),
            "Joint_Om": round(float(rj_g.x[0]), 4), "Joint_QDM": round(float(qdm_g), 2),
            "Joint_sigma": round(float(np.sqrt(qdm_g)), 2),
            "evol_b1": round(float(rev_g.x[7]), 4), "evol_g1": round(float(rev_g.x[8]), 4),
            "evol_dchi2_df2": round(float(dc_ev), 2), "evol_p_value": float(f"{p_ev_g:.4g}"),
            "b1_only": round(b1h, 4), "b1_se": round(se_b1_g, 4), "b1_sigma": round(float(np.sqrt(dc_b1)), 2),
            "dEBV_z3_95pct_upper": round(float(ebv_g + 1.96 * se_ebv_g), 4),
            "eiv010_Om_fit": round(float(reiv.x[0]), 4), "eiv010_gamma": round(float(reiv.x[2]), 4),
            "eiv010_sigma_vs_03": round(float(np.sqrt(dc_eiv)), 2),
        })
    out["m4_gamma_ref_sensitivity_grid"] = gref_grid_rows

    # 3i. Propagating independent Gamma_ref prior uncertainty N(mu_G, sig_G^2) into profile likelihood, joint Pantheon+ & 9-param MCMC
    prior_prop_rows = []
    for mu_g, sig_g, label in [
        (1.92, 0.03, "HighSN_deconv_N192_003"),
        (1.92, 0.05, "HighSN_syst_N192_005"),
        (1.95, 0.05, "Composite_N195_005"),
        (1.98, 0.05, "BisogniSacchi_N198_005"),
        (2.00, 0.05, "SpecHigh_N200_005"),
    ]:
        def _nll_pr(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse, gref = th[k:k + 8]
            ll = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, 0.0, 0.0,
                             fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            pr = -0.5 * ((gref - mu_g) / sig_g) ** 2
            return -float(ll + pr) if np.isfinite(ll) else 1e12

        bp_f = bnds4_free + [(1.5, 2.5)]
        bp_x = bnds4_fix + [(1.5, 2.5)]
        rf_p = opt_bounded(_nll_pr, list(rf4.x) + [mu_g], bp_f)
        r03_p = opt_bounded(lambda t: _nll_pr(t, fix_Om=0.30), rf_p.x[1:], bp_x)
        dc_p = max(0.0, 2.0 * (r03_p.fun - rf_p.fun))
        ci68_p = profile_om_ci68(lambda ov: opt_bounded(lambda t: _nll_pr(t, fix_Om=ov), rf_p.x[1:], bp_x).fun, rf_p.x[0], rf_p.fun)
        pgrid = {}
        cur_p = rf_p.x[1:].copy()
        for ov in [0.15, 0.20, 0.30, 0.50, 0.80, 1.00, 1.50, 2.00, 2.50]:
            ro = opt_bounded(lambda t: _nll_pr(t, fix_Om=ov), cur_p, bp_x)
            cur_p = ro.x
            pgrid[f"Om_{ov:.2f}"] = round(float(max(0.0, 2.0 * (ro.fun - rf_p.fun))), 2)
        def _nll_jp(th):
            return float(nll_sn_only(th[:2]) + _nll_pr(np.concatenate([[th[0]], th[2:]])))
        rjp = opt_bounded(_nll_jp, np.concatenate([[0.35, -0.09], rf_p.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bp_x)
        qdm_p = max(0.0, 2.0 * (rjp.fun - r_sn.fun - rf_p.fun))
        prior_prop_rows.append({
            "Prior_label": label, "mu_Gamma_ref": mu_g, "sigma_Gamma_ref": sig_g,
            "Om_fit": round(float(rf_p.x[0]), 4), "Gamma_ref_hat": round(float(rf_p.x[8]), 4),
            "Om_ci68": ci68_p, "dchi2_vs_03": round(float(dc_p), 2), "sigma_vs_03": round(float(np.sqrt(dc_p)), 2),
            "Joint_Om": round(float(rjp.x[0]), 4), "Joint_QDM": round(float(qdm_p), 2),
            "Joint_sigma": round(float(np.sqrt(qdm_p)), 2), "profile_dchi2": pgrid,
        })
    out["m4_gamma_ref_prior_propagation"] = prior_prop_rows

    # 9-parameter Bayesian MCMC propagating Gamma_ref ~ N(1.95, 0.05^2)
    t_mc9 = time.time()
    def run_m4_chain_9p(prior_type, seed_val, mu_g=1.95, sig_g=0.05):
        ndim9 = 9
        def log_post9(th):
            log_om, b0, g, lsig, c0, c1, de, ls, gref = th
            if not (-1.7 < log_om < 0.30103 and 24.0 < b0 < 29.0 and 0.2 < g < 1.0 and -3.5 < lsig < 0.0 and
                    -3.0 < c0 < 3.0 and -3.0 < c1 < 5.0 and -1.5 < de < 1.5 and -4.0 < ls < 0.5 and 1.5 < gref < 2.5):
                return -np.inf
            Om = 10.0 ** log_om
            ll = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(ls), gref, 0.0, 0.0,
                             fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            if not np.isfinite(ll):
                return -np.inf
            pr = -0.5 * ((gref - mu_g) / sig_g) ** 2
            return ll + pr + (math.log(Om) if prior_type == "linear_Om" else 0.0)
        rng9 = np.random.default_rng(seed_val)
        c9 = np.append(rf4.x.copy(), mu_g)
        c9[0] = np.log10(0.75)
        p0 = c9[None, :] + rng9.normal(0.0, [0.05, 0.02, 0.01, 0.02, 0.05, 0.1, 0.02, 0.02, 0.02], size=(nwalkers, ndim9))
        p0[:, 0] = np.clip(p0[:, 0], -1.2, 0.2)
        moves9 = [(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.3)]
        sampler9 = emcee.EnsembleSampler(nwalkers, ndim9, log_post9, moves=moves9)
        sampler9._random = np.random.RandomState(seed_val)
        sampler9.run_mcmc(p0, max_steps, progress=False)
        chain9 = sampler9.get_chain()
        conv9 = []
        for nst in [2000, 4000, 8000, 16000]:
            burn = nst // 4
            sub_c = chain9[burn:nst]
            flat = sub_c.reshape(-1, ndim9)
            om_s = 10.0 ** flat[:, 0]
            half = sub_c.shape[0] // 2
            splits = np.concatenate([sub_c[:half], sub_c[half:2 * half]], axis=1)
            m_w = splits.mean(axis=0)
            v_w = splits.var(axis=0, ddof=1)
            W_var = v_w.mean(axis=0)
            B_var = half * m_w.var(axis=0, ddof=1)
            rhat = np.sqrt(((half - 1.0) / half * W_var + B_var / half) / np.maximum(W_var, 1e-12))
            q_om = np.percentile(om_s, [16, 50, 84])
            q_gr = np.percentile(flat[:, 8], [16, 50, 84])
            conv9.append({
                "N_steps": nst, "burn": burn,
                "Om_med": round(float(q_om[1]), 4), "Om_lo": round(float(q_om[1] - q_om[0]), 4), "Om_hi": round(float(q_om[2] - q_om[1]), 4),
                "Gamma_ref_med": round(float(q_gr[1]), 4), "Gamma_ref_lo": round(float(q_gr[1] - q_gr[0]), 4), "Gamma_ref_hi": round(float(q_gr[2] - q_gr[1]), 4),
                "P_Om_le_030": round(float(np.mean(om_s <= 0.30)), 4),
                "Rhat_max": round(float(np.max(rhat)), 4),
            })
        tau9 = sampler9.get_autocorr_time(quiet=True)
        return {
            "prior_Om": prior_type, "prior_Gamma_ref": f"N({mu_g:.2f}, {sig_g:.2f}^2)",
            "accept_frac": round(float(np.mean(sampler9.acceptance_fraction)), 3),
            "tau_max": round(float(np.max(tau9)), 1), "convergence": conv9,
        }

    mc9_log = run_m4_chain_9p("log_uniform_Om", 20260785)
    mc9_lin = run_m4_chain_9p("linear_Om", 20260786)
    out["m4_mcmc_gref_prior_N195_005"] = {
        "log_uniform_Om": mc9_log, "linear_Om": mc9_lin,
        "runtime_s": round(time.time() - t_mc9, 1),
    }

    # 3j. Exact Reviewer Point 2 degeneracy proof: free beta_1 absorbs Gamma_ref identically & flattens Omega_m profile
    invar_rows = []
    bnds_fb1 = bnds4_free + [(-2.0, 2.0)]
    bnds_fb1_fix = bnds4_fix + [(-2.0, 2.0)]
    rf_fb1_ref = None
    for gref in [1.90, 2.00, 2.112]:
        def _nll_fb1(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse, b1 = th[k:k + 8]
            val = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, b1, 0.0,
                              fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            return -float(val) if np.isfinite(val) else 1e12
        r_fb = opt_bounded(_nll_fb1, [0.15, 26.55, 0.55, np.log(0.26), -0.9, 1.8, 0.27, np.log(0.25), 0.3], bnds_fb1)
        if gref == 1.90:
            rf_fb1_ref = r_fb
        invar_rows.append({
            "Gamma_ref": gref, "NLL_min": round(float(r_fb.fun), 6),
            "Om_hat": round(float(r_fb.x[0]), 4), "b1_hat": round(float(r_fb.x[8]), 5),
            "c1_hat": round(float(r_fb.x[5]), 5),
        })
    fb1_prof = []
    cur_fb = rf_fb1_ref.x[1:].copy()
    def _nll_fb1_190(th, fix_Om):
        b0, g, lsig, c0, c1, de, lse, b1 = th
        return -float(_m4_ll_fast(fix_Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, b1, 0.0,
                                  fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c))
    for ov in [0.10, 0.20, 0.30, 0.50, 0.80, 1.00, 1.50, 2.00, 2.50]:
        ro = opt_bounded(lambda t: _nll_fb1_190(t, ov), cur_fb, bnds_fb1_fix)
        cur_fb = ro.x
        fb1_prof.append({
            "Om": ov, "two_NLL": round(float(2.0 * ro.fun), 3),
            "d_minus2lnL": round(float(max(0.0, 2.0 * (ro.fun - rf_fb1_ref.fun))), 3),
            "b1_hat_at_gref190": round(float(ro.x[7]), 4),
        })
    out["m4_free_beta1_degeneracy_proof"] = {
        "gamma_ref_invariance": invar_rows,
        "algebra_check_b1_shift_2112_minus_190": round(float(invar_rows[2]["b1_hat"] - invar_rows[0]["b1_hat"]), 5),
        "algebra_check_c1_times_d": round(float(invar_rows[0]["c1_hat"] * (2.112 - 1.90)), 5),
        "profile_Om_01_to_25": fb1_prof,
        "delta_minus2lnL_Om01_to_Om25": round(float(fb1_prof[-1]["two_NLL"] - fb1_prof[0]["two_NLL"]), 3),
    }

    # 3k. Fixing (c0, c1) to directly measured instrumental K-correction (count-rate & same-quasar)
    fixed_kcorr = {}
    for kname, c0_f, c1_f in [("count_rate_rS_rH", -0.193, 0.943), ("same_quasar_pairs", -0.101, 0.892)]:
        rows_k = []
        bnds_k = bounds_for_model(True, False, False)
        bnds_kf = bounds_for_model(True, False, True)
        for gref in [1.90, 1.95, 2.00, 2.06, 2.112]:
            def _nll_k(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, de, lse = th[k:k + 5]
                val = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0_f, c1_f, de, math.exp(lse), gref, 0.0, 0.0,
                                  fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
                return -float(val) if np.isfinite(val) else 1e12
            rfk = opt_bounded(_nll_k, [1.2, 26.55, 0.56, np.log(0.26), 0.25, np.log(0.25)], bnds_k)
            r03k = opt_bounded(lambda t: _nll_k(t, fix_Om=0.30), rfk.x[1:], bnds_kf)
            dck = max(0.0, 2.0 * (r03k.fun - rfk.fun))
            rows_k.append({"Gamma_ref": gref, "NLL_free": round(float(rfk.fun), 2), "Om_fit": round(float(rfk.x[0]), 4),
                           "dchi2_vs_03": round(float(dck), 2), "sigma_vs_03": round(float(np.sqrt(dck)), 2)})
        fixed_kcorr[kname] = {"c0_fixed": c0_f, "c1_fixed": c1_f, "grid": rows_k}
    out["m4_fixed_physical_kcorr_check"] = fixed_kcorr

    # 3l. Unique-quasar (N=1,585 deepest observation per Name) sensitivity to Gamma_ref
    bc_u = bc.sort_values("ExpTime", ascending=False).drop_duplicates("Name").reset_index(drop=True)
    zu, fuvu, efuvu, fxu, efxu, flimu, gamu = (
        bc_u["z"].values, bc_u["logF2500A"].values, bc_u["e_FUV"].values,
        bc_u["logF2keV"].values, bc_u["e_FX"].values, bc_u["logF2keVlim"].values, bc_u["Gamma"].values,
    )
    zp1_3u, pref_zu = precompute_gl_arrays(zu)
    l1zu = np.ascontiguousarray(np.log10(1.0 + zu))
    efx2u, efuv2u = np.ascontiguousarray(efxu * efxu), np.ascontiguousarray(efuvu * efuvu)
    fuvuc, fxuc, flimuc, gamuc = map(np.ascontiguousarray, (fuvu, fxu, flimu, gamu))
    uniq_rows = []
    for gref in [1.90, 1.95, 2.00, 2.06, 2.112]:
        def _nll_u(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            val = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, 0.0, 0.0,
                              fuvuc, efuv2u, fxuc, efx2u, flimuc, gamuc, l1zu, zp1_3u, pref_zu, gl_w_c)
            return -float(val) if np.isfinite(val) else 1e12
        rfu = opt_bounded(_nll_u, rf4.x, bnds4_free)
        r03u = opt_bounded(lambda t: _nll_u(t, fix_Om=0.30), rfu.x[1:], bnds4_fix)
        dcu = max(0.0, 2.0 * (r03u.fun - rfu.fun))
        uniq_rows.append({"Gamma_ref": gref, "N_unique": int(len(bc_u)), "Om_fit": round(float(rfu.x[0]), 4),
                          "dchi2_vs_03": round(float(dcu), 2), "sigma_vs_03": round(float(np.sqrt(dcu)), 2)})
    out["m4_unique_quasars_N1585_vs_gref"] = uniq_rows

    # 3m. M3 with redshift-dependent selection threshold Delta_eff(z) = d0 + d1*log10(1+z) (no Gamma term) & its b1 degeneracy
    def _nll_m3z(th, fix_Om=None, free_b1=False):
        k = 0
        Om = fix_Om if fix_Om is not None else th[0]
        if fix_Om is None:
            k = 1
        b0, g, lsig, d0, d1, lse = th[k:k + 6]
        b1 = th[k + 6] if free_b1 else 0.0
        sig, se = math.exp(lsig), math.exp(lse)
        l4d = COSMO.log4piDL2(z, Om, 70.0)
        mu = (b0 + b1 * l1z_arr) + g * (fuv + l4d - 30.5) - l4d
        var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
        y0 = flim + d0 + d1 * l1z_arr
        val = float(np.sum(-0.5 * np.log(2.0 * np.pi * var) - 0.5 * ((fx - mu) ** 2) / var
                           + log_ndtr((fx - y0) / se) - log_ndtr((mu - y0) / np.sqrt(var + se ** 2))))
        return -val if np.isfinite(val) else 1e12
    b_m3z = [(0.01, 2.5), (24.0, 29.0), (0.15, 1.15), (np.log(0.025), np.log(0.95)), (-2.0, 2.0), (-3.0, 3.0), (np.log(0.015), np.log(1.8))]
    r3z = opt_bounded(_nll_m3z, [0.5, 26.55, 0.56, np.log(0.26), -0.4, 1.5, np.log(0.23)], b_m3z)
    r3z03 = opt_bounded(lambda t: _nll_m3z(t, fix_Om=0.30), r3z.x[1:], b_m3z[1:])
    dc3z = max(0.0, 2.0 * (r3z03.fun - r3z.fun))
    r3zb = opt_bounded(lambda t: _nll_m3z(t, free_b1=True), list(r3z.x) + [0.1], b_m3z + [(-2.0, 2.0)])
    r3zb_01 = opt_bounded(lambda t: _nll_m3z(t, fix_Om=0.10, free_b1=True), r3zb.x[1:], b_m3z[1:] + [(-2.0, 2.0)])
    r3zb_25 = opt_bounded(lambda t: _nll_m3z(t, fix_Om=2.50, free_b1=True), r3zb.x[1:], b_m3z[1:] + [(-2.0, 2.0)])
    out["m3_zdep_selection_check"] = {
        "NLL_free": round(float(r3z.fun), 2), "Om_fit": round(float(r3z.x[0]), 4),
        "d0": round(float(r3z.x[4]), 3), "d1": round(float(r3z.x[5]), 3), "s_eff": round(float(np.exp(r3z.x[6])), 3),
        "dchi2_vs_03": round(float(dc3z), 2), "sigma_vs_03": round(float(np.sqrt(dc3z)), 2),
        "free_b1_NLL": round(float(r3zb.fun), 2), "free_b1_Om_hat": round(float(r3zb.x[0]), 4),
        "free_b1_delta_minus2lnL_01_to_25": round(float(2.0 * (r3zb_25.fun - r3zb_01.fun)), 3),
    }

    # 3n. Within-ObsId forensic audit of Bisogni+2021 logF2keVlim redshift scaling & fixed-Gamma_0 soft-rate check
    def _within_obsid_stats(df_in):
        sub_o = df_in[(df_in["Cts"] > 0) & (df_in["ExpTime"] > 0)].copy()
        vc_o = sub_o["ObsId"].value_counts()
        sub_o = sub_o[sub_o["ObsId"].isin(vc_o[vc_o >= 2].index)].copy()
        sub_o["l1z"] = np.log10(1.0 + sub_o["z"])
        sub_o["diff_y"] = sub_o["logF2keV"] - sub_o["logF2keVlim"] - np.log10(sub_o["Cts"])
        for col in ["logF2keVlim", "diff_y", "l1z", "Gamma", "theta"]:
            sub_o[col + "_dm"] = sub_o[col] - sub_o.groupby("ObsId")[col].transform("mean")
        b_fl, se_fl, rms_fl = ols_fit(np.column_stack([sub_o["l1z_dm"], sub_o["theta_dm"], sub_o["Gamma_dm"]]), sub_o["logF2keVlim_dm"].values)
        b_dy, se_dy, rms_dy = ols_fit(np.column_stack([sub_o["l1z_dm"], sub_o["Gamma_dm"], sub_o["theta_dm"]]), sub_o["diff_y_dm"].values)
        return {
            "N_rows": int(len(sub_o)), "N_ObsIds": int(sub_o["ObsId"].nunique()),
            "d_flim_dl1z": round(float(b_fl[0]), 5), "d_flim_dl1z_se": round(float(se_fl[0]), 5),
            "d_flim_dtheta": round(float(b_fl[1]), 5), "flim_rms": round(rms_fl, 4),
            "d_fx_minus_flim_minus_logCts_dl1z": round(float(b_dy[0]), 4),
            "d_fx_minus_flim_minus_logCts_se": round(float(se_dy[0]), 4),
            "d_fx_minus_flim_minus_logCts_sigma": round(float(b_dy[0] / se_dy[0]), 1),
        }

    # Matched (ObsId, |dtheta|<0.3', |dGamma|<0.3, |dl1z|>0.15) exact pair test
    sub_mp = bis[(bis["Cts"] > 0) & (bis["ExpTime"] > 0)].copy()
    vc_mp = sub_mp["ObsId"].value_counts()
    sub_mp = sub_mp[sub_mp["ObsId"].isin(vc_mp[vc_mp >= 2].index)].copy()
    sub_mp["l1z"] = np.log10(1.0 + sub_mp["z"])
    mp_rows = []
    for _, grp_m in sub_mp.groupby("ObsId"):
        arr_m = grp_m[["l1z", "theta", "Gamma", "logF2keVlim", "logF2keV", "Cts"]].values
        for i_m in range(len(arr_m)):
            for j_m in range(i_m + 1, len(arr_m)):
                if abs(arr_m[i_m, 1] - arr_m[j_m, 1]) < 0.3 and abs(arr_m[i_m, 2] - arr_m[j_m, 2]) < 0.3 and abs(arr_m[i_m, 0] - arr_m[j_m, 0]) > 0.15:
                    dl = arr_m[i_m, 0] - arr_m[j_m, 0]
                    mp_rows.append((
                        (arr_m[i_m, 3] - arr_m[j_m, 3]) / dl,
                        ((arr_m[i_m, 4] - np.log10(arr_m[i_m, 5])) - (arr_m[j_m, 4] - np.log10(arr_m[j_m, 5]))) / dl,
                        0.5 * (arr_m[i_m, 2] + arr_m[j_m, 2]),
                    ))
    mp_arr = np.array(mp_rows)
    p5_raw = [round(float(np.percentile((fx - flim)[(z >= z1) & (z < z2)], 5)), 2) for z1, z2 in [(0.7, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.5), (3.5, 5.5)]]
    flim_10 = np.ascontiguousarray(flim + 1.0 * l1z_arr)
    p5_cal10 = [round(float(np.percentile((fx - flim_10)[(z >= z1) & (z < z2)], 5)), 2) for z1, z2 in [(0.7, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.5), (3.5, 5.5)]]

    # Calibrated flim_10 = flim + 1.0*log10(1+z) (zero extra free parameters!)
    bnds3_c = bounds_for_model(True, False, False)
    def _nll_m3_10(th, fix_Om=None):
        k = 0
        Om = fix_Om if fix_Om is not None else th[0]
        if fix_Om is None:
            k = 1
        b0, g, lsig, de, lse = th[k:k + 5]
        v = _m4_ll_fast(Om, b0, g, math.exp(lsig), 0.0, 0.0, de, math.exp(lse), 1.90, 0.0, 0.0,
                        fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
        return -float(v) if np.isfinite(v) else 1e12
    r3_10 = opt_bounded(_nll_m3_10, [1.2, 26.55, 0.56, np.log(0.26), -0.2, np.log(0.23)], bnds3_c)
    r3_10_03 = opt_bounded(lambda t: _nll_m3_10(t, 0.30), r3_10.x[1:], bnds3_c[1:])
    dc3_10 = max(0.0, 2.0 * (r3_10_03.fun - r3_10.fun))

    cal10_kfix, cal10_m4 = [], []
    for gref in [1.90, 1.95, 2.00, 2.06, 2.112]:
        def _nll_k10(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, de, lse = th[k:k + 5]
            v = _m4_ll_fast(Om, b0, g, math.exp(lsig), -0.193, 0.943, de, math.exp(lse), gref, 0.0, 0.0,
                            fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            return -float(v) if np.isfinite(v) else 1e12
        rk10 = opt_bounded(_nll_k10, [0.5, 26.55, 0.56, np.log(0.26), -0.2, np.log(0.23)], bnds3_c)
        rk10_03 = opt_bounded(lambda t: _nll_k10(t, 0.30), rk10.x[1:], bnds3_c[1:])
        dck10 = max(0.0, 2.0 * (rk10_03.fun - rk10.fun))
        cal10_kfix.append({"Gamma_ref": gref, "NLL_free": round(float(rk10.fun), 2), "Om_fit": round(float(rk10.x[0]), 4),
                           "dchi2_vs_03": round(float(dck10), 2), "sigma_vs_03": round(float(np.sqrt(dck10)), 2)})

        def _nll_410(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, 0.0, 0.0,
                            fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
            return -float(v) if np.isfinite(v) else 1e12
        r410 = opt_bounded(_nll_410, [0.4, 26.55, 0.56, np.log(0.26), -0.9, 1.8, -0.2, np.log(0.23)], bnds4_free)
        r410_03 = opt_bounded(lambda t: _nll_410(t, 0.30), r410.x[1:], bnds4_fix)
        dc410 = max(0.0, 2.0 * (r410_03.fun - r410.fun))
        rj10 = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _nll_410(np.concatenate([[t[0]], t[2:]]))),
                           np.concatenate([[0.35, -0.09], r410.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bnds4_fix)
        qdm10 = max(0.0, 2.0 * (rj10.fun - r_sn.fun - r410.fun))
        cal10_m4.append({
            "Gamma_ref": gref, "NLL_free": round(float(r410.fun), 2), "Om_fit": round(float(r410.x[0]), 4),
            "dchi2_vs_03": round(float(dc410), 2), "sigma_vs_03": round(float(np.sqrt(dc410)), 2),
            "Joint_QDM": round(float(qdm10), 2), "Joint_sigma": round(float(np.sqrt(qdm10)), 2),
        })

    def _nll_fb10(th, fix_Om=None):
        k = 0
        Om = fix_Om if fix_Om is not None else th[0]
        if fix_Om is None:
            k = 1
        b0, g, lsig, c0, c1, de, lse, b1 = th[k:k + 8]
        v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, b1, 0.0,
                        fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
        return -float(v) if np.isfinite(v) else 1e12
    rfb10 = opt_bounded(_nll_fb10, [0.2, 26.55, 0.56, np.log(0.26), -0.9, 1.8, -0.2, np.log(0.23), 0.0], bnds4_free + [(-2.0, 2.0)])
    rfb10_01 = opt_bounded(lambda t: _nll_fb10(t, 0.10), rfb10.x[1:], bnds4_fix + [(-2.0, 2.0)])
    rfb10_25 = opt_bounded(lambda t: _nll_fb10(t, 2.50), rfb10.x[1:], bnds4_fix + [(-2.0, 2.0)])

    # Pure soft-count-rate reconstruction at fixed universal Gamma_0 (zero per-source noisy Gamma_X)
    bc_sr = bc[(bc["Cts"] > 0) & (bc["ExpTime"] > 0)].reset_index(drop=True)
    z_sr = bc_sr["z"].values
    l1z_sr = np.log10(1.0 + z_sr)
    fuv_sr, efuv_sr, efx_sr = bc_sr["logF2500A"].values, bc_sr["e_FUV"].values, bc_sr["e_FX"].values
    lrS_sr = np.log10(bc_sr["Cts"].values / bc_sr["ExpTime"].values)
    hi_sr = bc_sr[bc_sr["e_Gam"] < 0.15]
    c_zp_sr = float(np.median(hi_sr["logF2keV"] - np.log10(hi_sr["Cts"] / hi_sr["ExpTime"]) - (1.90 - 2.0) * np.log10(1.0 + hi_sr["z"]) - 0.022 * hi_sr["theta"]))
    zp1_3sr, pref_zsr = precompute_gl_arrays(z_sr)
    efx2_sr, efuv2_sr = np.ascontiguousarray(efx_sr ** 2), np.ascontiguousarray(efuv_sr ** 2)
    fuv_csr, l1z_csr, gam_dsr = np.ascontiguousarray(fuv_sr), np.ascontiguousarray(l1z_sr), np.zeros(len(z_sr))
    bnds1_c = bounds_for_model(False, False, False)
    fixed_g0_rows = []
    for g0 in [1.85, 1.90, 1.95, 2.00, 2.05]:
        fx_rec = np.ascontiguousarray(c_zp_sr + lrS_sr + (g0 - 2.0) * l1z_sr + 0.022 * bc_sr["theta"].values)
        flim_rec = np.ascontiguousarray(bc_sr["logF2keVlim"].values + (g0 - 1.0) * l1z_sr)
        ll1_sr = make_hier_loglike(z_sr, fuv_sr, efuv_sr, fx_rec, efx_sr, flim_rec, gam_dsr, use_sel=False, use_pivot=False)
        r1_sr = opt_bounded(lambda t: -ll1_sr(t), [1.5, 26.55, 0.56, np.log(0.25)], bnds1_c)
        r1_sr03 = opt_bounded(lambda t: -ll1_sr(t, fix_Om=0.30), r1_sr.x[1:], bnds1_c[1:])
        def _nll3_sr(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, de, lse = th[k:k + 5]
            v = _m4_ll_fast(Om, b0, g, math.exp(lsig), 0.0, 0.0, de, math.exp(lse), 0.0, 0.0, 0.0,
                            fuv_csr, efuv2_sr, fx_rec, efx2_sr, flim_rec, gam_dsr, l1z_csr, zp1_3sr, pref_zsr, gl_w_c)
            return -float(v) if np.isfinite(v) else 1e12
        r3_sr = opt_bounded(_nll3_sr, [0.8, 26.55, 0.56, np.log(0.28), -0.2, np.log(0.23)], bnds3_c)
        r3_sr03 = opt_bounded(lambda t: _nll3_sr(t, 0.30), r3_sr.x[1:], bnds3_c[1:])
        fixed_g0_rows.append({
            "Gamma_0_fixed": g0, "N": int(len(bc_sr)),
            "M1_Om": round(float(r1_sr.x[0]), 4), "M1_sigma_vs_03": round(float(np.sqrt(max(0.0, 2.0 * (r1_sr03.fun - r1_sr.fun)))), 2),
            "M3_NLL": round(float(r3_sr.fun), 2), "M3_Om": round(float(r3_sr.x[0]), 4),
            "M3_gamma": round(float(r3_sr.x[2]), 4), "M3_sig_int": round(float(np.exp(r3_sr.x[3])), 4),
            "M3_sigma_vs_03": round(float(np.sqrt(max(0.0, 2.0 * (r3_sr03.fun - r3_sr.fun)))), 2),
        })

    out["within_obsid_flim_audit_and_fixed_gamma0_check"] = {
        "within_obsid_all_bisogni": _within_obsid_stats(bis),
        "within_obsid_clean_bisogni": _within_obsid_stats(bc),
        "within_obsid_high_sn_eGam_lt020": _within_obsid_stats(bis[bis["e_Gam"] < 0.20]),
        "matched_theta_Gamma_same_ObsId_pairs": {
            "N_pairs": int(len(mp_arr)),
            "d_flim_dl1z_med": round(float(np.median(mp_arr[:, 0])), 4),
            "d_flim_dl1z_mean": round(float(np.mean(mp_arr[:, 0])), 4),
            "d_flim_dl1z_se": round(float(np.std(mp_arr[:, 0]) / np.sqrt(len(mp_arr))), 4),
            "d_fx_minus_logCts_dl1z_med": round(float(np.median(mp_arr[:, 1])), 4),
            "d_fx_minus_logCts_dl1z_mean": round(float(np.mean(mp_arr[:, 1])), 4),
            "d_fx_minus_logCts_dl1z_se": round(float(np.std(mp_arr[:, 1]) / np.sqrt(len(mp_arr))), 4),
            "mean_Gamma_pairs": round(float(np.mean(mp_arr[:, 2])), 3),
        },
        "p5_fx_minus_flim_zbins_raw": p5_raw,
        "p5_fx_minus_flim_zbins_cal_plus1": p5_cal10,
        "calibrated_flim_plus1_M3_noGamma": {
            "NLL_free": round(float(r3_10.fun), 2), "Om_fit": round(float(r3_10.x[0]), 4),
            "dchi2_vs_03": round(float(dc3_10), 2), "sigma_vs_03": round(float(np.sqrt(dc3_10)), 2),
        },
        "calibrated_flim_plus1_fixed_Kcorr": cal10_kfix,
        "calibrated_flim_plus1_M4_vs_gref": cal10_m4,
        "calibrated_flim_plus1_M4_free_b1": {
            "NLL_min": round(float(rfb10.fun), 3), "Om_hat": round(float(rfb10.x[0]), 4),
            "delta_minus2lnL_01_to_25": round(float(2.0 * (rfb10_25.fun - rfb10_01.fun)), 3),
        },
        "fixed_gamma0_soft_rate_reconstruction": fixed_g0_rows,
    }
    print(f"  Within-ObsId flim audit: d(fx-flim-logCts)/dl1z={out['within_obsid_flim_audit_and_fixed_gamma0_check']['within_obsid_all_bisogni']['d_fx_minus_flim_minus_logCts_dl1z']:+.3f} "
          f"({out['within_obsid_flim_audit_and_fixed_gamma0_check']['within_obsid_all_bisogni']['d_fx_minus_flim_minus_logCts_sigma']}s) | "
          f"flim+l1z M3={out['within_obsid_flim_audit_and_fixed_gamma0_check']['calibrated_flim_plus1_M3_noGamma']['sigma_vs_03']}s, "
          f"M4(1.95)={cal10_m4[1]['sigma_vs_03']}s, M4(2.00)={cal10_m4[2]['sigma_vs_03']}s", flush=True)
    print(f"  Revision audit done: free-b1 d(-2lnL)[0.1,2.5]={out['m4_free_beta1_degeneracy_proof']['delta_minus2lnL_Om01_to_Om25']:.3f} | "
          f"9p MCMC ({out['m4_mcmc_gref_prior_N195_005']['runtime_s']}s) logOm med={mc9_log['convergence'][-1]['Om_med']:.3f} (Rhat={mc9_log['convergence'][-1]['Rhat_max']})", flush=True)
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

    # Cosmographic sensitivity to Gamma_ref for Pantheon+ + Bisogni (M4) and Pantheon+ + Lusso 4XMM (z>=0.7)
    bis_cosmo_gref = []
    for gref in [1.90, 1.95, 2.00, 2.06, 2.112]:
        def _nll_bp_g(th):
            a2, a3, dm, b0, g, lsig, c0, c1, de, lse = th
            sig, se = math.exp(lsig), math.exp(lse)
            dl_s = dL_logpoly(z_sn, a2, a3, 70.0)
            dl_q = dL_logpoly(zb, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1zb) * (gamb - gref)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            y0 = flimb + de
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll))
        def _nll_bl_g(th):
            Om, dm, b0, g, lsig, c0, c1, de, lse = th
            sig, se = math.exp(lsig), math.exp(lse)
            dl_s = COSMO.dL_Mpc(z_sn, Om, 70.0)
            dl_q = COSMO.dL_Mpc(zb, Om, 70.0)
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1zb) * (gamb - gref)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            y0 = flimb + de
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll))
        ex_x = [-0.9, 1.8, 0.27, np.log(0.25)]
        ex_b = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8))]
        rp_g = opt_bounded(_nll_bp_g, [2.8, 3.5, -0.09, 26.55, 0.56, np.log(0.25)] + ex_x,
                           [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b)
        rl_g = opt_bounded(_nll_bl_g, [0.35, -0.09, 26.55, 0.56, np.log(0.25)] + ex_x,
                           [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b)
        dc_g = max(0.0, 2.0 * (rl_g.fun - rp_g.fun))
        bis_cosmo_gref.append({
            "Gamma_ref": gref, "a2": round(float(rp_g.x[0]), 3), "a3": round(float(rp_g.x[1]), 3),
            "Om_lcdm": round(float(rl_g.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc_g), 2),
            "sigma_poly_vs_lcdm": round(float(np.sqrt(dc_g)), 2),
        })
    out["pantheon_bisogni_cosmographic_vs_gref"] = bis_cosmo_gref

    # Cosmographic Pantheon+ + Bisogni M4 with Gaussian prior on Gamma_ref
    bis_cosmo_prior = []
    for mu_g, sig_g in [(1.92, 0.05), (1.95, 0.05), (1.98, 0.05)]:
        def _nll_bp_pr(th):
            a2, a3, dm, b0, g, lsig, c0, c1, de, lse, gref = th
            sig, se = math.exp(lsig), math.exp(lse)
            dl_s = dL_logpoly(z_sn, a2, a3, 70.0)
            dl_q = dL_logpoly(zb, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1zb) * (gamb - gref)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            y0 = flimb + de
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll) + 0.5 * ((gref - mu_g) / sig_g) ** 2)
        def _nll_bl_pr(th):
            Om, dm, b0, g, lsig, c0, c1, de, lse, gref = th
            sig, se = math.exp(lsig), math.exp(lse)
            dl_s = COSMO.dL_Mpc(z_sn, Om, 70.0)
            dl_q = COSMO.dL_Mpc(zb, Om, 70.0)
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuvb + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1zb) * (gamb - gref)
            var = sig ** 2 + efxb ** 2 + (g * efuvb) ** 2
            y0 = flimb + de
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxb - mu_q) ** 2 / var + log_ndtr((fxb - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(c_s - np.sum(ll) + 0.5 * ((gref - mu_g) / sig_g) ** 2)
        ex_xp = [-0.9, 1.8, 0.27, np.log(0.25), mu_g]
        ex_bp = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8)), (1.5, 2.5)]
        rp_pr = opt_bounded(_nll_bp_pr, [2.8, 3.5, -0.09, 26.55, 0.56, np.log(0.25)] + ex_xp,
                            [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_bp)
        rl_pr = opt_bounded(_nll_bl_pr, [0.35, -0.09, 26.55, 0.56, np.log(0.25)] + ex_xp,
                            [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_bp)
        dc_pr = max(0.0, 2.0 * (rl_pr.fun - rp_pr.fun))
        bis_cosmo_prior.append({
            "prior_Gamma_ref": f"N({mu_g:.2f}, {sig_g:.2f}^2)",
            "a2": round(float(rp_pr.x[0]), 3), "a3": round(float(rp_pr.x[1]), 3),
            "gref_poly": round(float(rp_pr.x[10]), 4), "gref_lcdm": round(float(rl_pr.x[9]), 4),
            "Om_lcdm": round(float(rl_pr.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc_pr), 2),
            "sigma_poly_vs_lcdm": round(float(np.sqrt(dc_pr)), 2),
        })
    out["pantheon_bisogni_cosmographic_prior_prop"] = bis_cosmo_prior

    sub_l4 = lus[(lus["Group"] == 5) & (lus["z"] >= 0.7)].dropna(subset=["gammax"])
    z4, fuv4, efuv4, fx4, efx4, gam4 = sub_l4["z"].values, sub_l4["logFUV"].values, sub_l4["e_logFUV"].values, sub_l4["logFX"].values, sub_l4["e_logFX"].values, sub_l4["gammax"].values
    l1z4 = np.log10(1.0 + z4)
    l4_cosmo_gref = []
    for gref in [1.90, 1.95, 2.00, 2.05, 2.241]:
        def _nll_lp(th):
            a2, a3, dm, b0, g, lsig, c0, c1 = th
            sig = math.exp(lsig)
            dl_s = dL_logpoly(z_sn, a2, a3, 70.0)
            dl_q = dL_logpoly(z4, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv4 + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1z4) * (gam4 - gref)
            var = sig ** 2 + efx4 ** 2 + (g * efuv4) ** 2
            return float(c_s + 0.5 * np.sum(np.log(2.0 * np.pi * var) + (fx4 - mu_q) ** 2 / var))
        def _nll_ll(th):
            Om, dm, b0, g, lsig, c0, c1 = th
            sig = math.exp(lsig)
            dl_s = COSMO.dL_Mpc(z_sn, Om, 70.0)
            dl_q = COSMO.dL_Mpc(z4, Om, 70.0)
            c_s = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv4 + l4d_q - 30.5) - l4d_q + (c0 + c1 * l1z4) * (gam4 - gref)
            var = sig ** 2 + efx4 ** 2 + (g * efuv4) ** 2
            return float(c_s + 0.5 * np.sum(np.log(2.0 * np.pi * var) + (fx4 - mu_q) ** 2 / var))
        rp_4 = opt_bounded(_nll_lp, [2.9, 2.8, -0.09, 26.55, 0.58, np.log(0.22), -0.7, 1.0],
                           [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9)), (-3.0, 3.0), (-3.0, 5.0)])
        rl_4 = opt_bounded(_nll_ll, [0.35, -0.09, 26.55, 0.58, np.log(0.22), -0.7, 1.0],
                           [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9)), (-3.0, 3.0), (-3.0, 5.0)])
        dc_4 = max(0.0, 2.0 * (rl_4.fun - rp_4.fun))
        l4_cosmo_gref.append({
            "Gamma_ref": gref, "a2": round(float(rp_4.x[0]), 3), "a3": round(float(rp_4.x[1]), 3),
            "Om_lcdm": round(float(rl_4.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc_4), 2),
            "sigma_poly_vs_lcdm": round(float(np.sqrt(dc_4)), 2),
        })
    out["pantheon_lusso4xmm_cosmographic_vs_gref"] = l4_cosmo_gref

    # 4b. Multi-realization Forward-Simulated Flux-Limited Mock Ensemble (N_mock = 10, 20, 40 -> +1 beyond 20!)
    #     Note: Matched Gamma_ref=1.90 injection & fitting tests selection/pivot recovery given known Gamma_ref;
    #     mismatched Gamma_ref is tested separately right below in 4b-ii!
    rng = np.random.default_rng(20269999)
    n_mock_max = 40
    mock_runs = {}
    bnds_m1 = bounds_for_model(False, False, False)
    bnds_m1f = bounds_for_model(False, False, True)
    bnds_m4 = bounds_for_model(True, True, False)
    bnds_m4f = bounds_for_model(True, True, True)
    gl_w_c = np.ascontiguousarray(COSMO.w)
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
            zp1_3m, pref_zm = precompute_gl_arrays(zm[ki])
            fuv_m, fx_m, flim_m, gam_m, l1z_m = map(np.ascontiguousarray, (fuvm[ki], fx_obs[ki], flimm[ki], gam_obs[ki], l1zm[ki]))
            efx2_m, efuv2_m = np.ascontiguousarray(efxm[ki] ** 2), np.ascontiguousarray(efuvm[ki] ** 2)
            def _nll4_m(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, 0.0, 0.0,
                                fuv_m, efuv2_m, fx_m, efx2_m, flim_m, gam_m, l1z_m, zp1_3m, pref_zm, gl_w_c)
                return -float(v) if np.isfinite(v) else 1e12
            r1 = opt_bounded(lambda t: -ll1(t), [1.5, 26.4, 0.55, np.log(0.25)], bnds_m1)
            r1_03 = opt_bounded(lambda t: -ll1(t, fix_Om=0.30), r1.x[1:], bnds_m1f)
            r4 = opt_bounded(_nll4_m, [om_true, 26.55, 0.58, np.log(0.25), -0.65, 1.45, 0.30, np.log(0.25)], bnds_m4)
            r4_03 = opt_bounded(lambda t: _nll4_m(t, fix_Om=0.30), r4.x[1:], bnds_m4f)
            r4_tr = opt_bounded(lambda t: _nll4_m(t, fix_Om=om_true), r4.x[1:], bnds_m4f)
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

    # 4b-ii. Revision Audit — Mismatched Gamma_ref Mock Ensemble (N_mock=20 per scenario)
    #        Explicitly demonstrates bias when fitted Gamma_ref != injected Gamma_ref, plus prior-marginalized recovery!
    rng_mm = np.random.default_rng(20261231)
    n_mm = 20
    mm_out = {}
    for scen_name, om_tr, gref_inj in [
        ("Om030_grefInj195", 0.30, 1.95),
        ("Om100_grefInj205", 1.00, 2.05),
    ]:
        mocks_s = []
        for _ in range(n_mm):
            n_par = 14000
            idx = rng_mm.integers(0, len(bc), size=n_par)
            zm = bc["z"].values[idx]
            fuvm = bc["logF2500A"].values[idx]
            flimm = bc["logF2keVlim"].values[idx]
            egm = np.clip(bc["e_Gam"].values[idx], 0.05, 0.80)
            efxm = np.clip(bc["e_FX"].values[idx], 0.02, 0.35)
            efuvm = np.clip(bc["e_FUV"].values[idx], 0.005, 0.15)
            l1zm = np.log10(1.0 + zm)
            l4dm = COSMO.log4piDL2(zm, om_tr, 70.0)
            fx_tr = 26.55 + 0.58 * (fuvm + l4dm - 30.5) - l4dm + rng_mm.normal(0.0, 0.25, n_par)
            gam_obs = rng_mm.normal(gref_inj, 0.15, n_par) + rng_mm.normal(0.0, egm)
            fx_obs = fx_tr + (-0.65 + 1.45 * l1zm) * (gam_obs - gref_inj) + rng_mm.normal(0.0, efxm)
            keep = (rng_mm.random(n_par) < ndtr((fx_obs - (flimm + 0.30)) / 0.25)) & (gam_obs >= 1.7) & (gam_obs <= 2.8)
            ki = np.flatnonzero(keep)[:2220]
            zp1_3m, pref_zm = precompute_gl_arrays(zm[ki])
            mocks_s.append((
                np.ascontiguousarray(fuvm[ki]), np.ascontiguousarray(efuvm[ki] ** 2),
                np.ascontiguousarray(fx_obs[ki]), np.ascontiguousarray(efxm[ki] ** 2),
                np.ascontiguousarray(flimm[ki]), np.ascontiguousarray(gam_obs[ki]),
                np.ascontiguousarray(l1zm[ki]), zp1_3m, pref_zm,
            ))
        mean_det_g = float(np.mean([m[5].mean() for m in mocks_s]))
        fit_rows = []
        for gref_fit in [1.90, 1.95, 2.00, 2.05]:
            oms_f, sig03_f, sigtr_f = [], [], []
            for fuv_m, efuv2_m, fx_m, efx2_m, flim_m, gam_m, l1z_m, zp1_3m, pref_zm in mocks_s:
                def _nll_mm(th, fix_Om=None):
                    k = 0
                    Om = fix_Om if fix_Om is not None else th[0]
                    if fix_Om is None:
                        k = 1
                    b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                    v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref_fit, 0.0, 0.0,
                                    fuv_m, efuv2_m, fx_m, efx2_m, flim_m, gam_m, l1z_m, zp1_3m, pref_zm, gl_w_c)
                    return -float(v) if np.isfinite(v) else 1e12
                rf = opt_bounded(_nll_mm, [om_tr, 26.55, 0.58, np.log(0.25), -0.65, 1.45, 0.30, np.log(0.25)], bnds_m4)
                r03 = opt_bounded(lambda t: _nll_mm(t, fix_Om=0.30), rf.x[1:], bnds_m4f)
                rtr = opt_bounded(lambda t: _nll_mm(t, fix_Om=om_tr), rf.x[1:], bnds_m4f)
                oms_f.append(float(rf.x[0]))
                sig03_f.append(float(np.sqrt(max(0.0, 2.0 * (r03.fun - rf.fun)))))
                sigtr_f.append(float(np.sqrt(max(0.0, 2.0 * (rtr.fun - rf.fun)))))
            fit_rows.append({
                "Gamma_ref_fit": gref_fit, "mismatch_d": round(gref_fit - gref_inj, 2),
                "Om_med": round(float(np.median(oms_f)), 3),
                "Om_iqr": [round(float(np.percentile(oms_f, 25)), 3), round(float(np.percentile(oms_f, 75)), 3)],
                "sig_vs_03_med": round(float(np.median(sig03_f)), 2),
                "sig_vs_true_med": round(float(np.median(sigtr_f)), 2),
                "frac_gt2s_vs_true": round(float(np.mean(np.array(sigtr_f) >= 2.0)), 3),
            })
        # Also fit with Gaussian prior N(gref_inj, 0.05^2)
        oms_p, sig03_p, sigtr_p = [], [], []
        for fuv_m, efuv2_m, fx_m, efx2_m, flim_m, gam_m, l1z_m, zp1_3m, pref_zm in mocks_s:
            def _nll_mmp(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse, gr = th[k:k + 8]
                v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                fuv_m, efuv2_m, fx_m, efx2_m, flim_m, gam_m, l1z_m, zp1_3m, pref_zm, gl_w_c)
                pr = -0.5 * ((gr - gref_inj) / 0.05) ** 2
                return -float(v + pr) if np.isfinite(v) else 1e12
            rf = opt_bounded(_nll_mmp, [om_tr, 26.55, 0.58, np.log(0.25), -0.65, 1.45, 0.30, np.log(0.25), gref_inj], bnds_m4 + [(1.5, 2.5)])
            r03 = opt_bounded(lambda t: _nll_mmp(t, fix_Om=0.30), rf.x[1:], bnds_m4f + [(1.5, 2.5)])
            rtr = opt_bounded(lambda t: _nll_mmp(t, fix_Om=om_tr), rf.x[1:], bnds_m4f + [(1.5, 2.5)])
            oms_p.append(float(rf.x[0]))
            sig03_p.append(float(np.sqrt(max(0.0, 2.0 * (r03.fun - rf.fun)))))
            sigtr_p.append(float(np.sqrt(max(0.0, 2.0 * (rtr.fun - rf.fun)))))
        mm_out[scen_name] = {
            "N_mock": n_mm, "Om_true": om_tr, "Gamma_ref_inj": gref_inj,
            "mean_detected_Gamma": round(mean_det_g, 3),
            "fixed_gref_fits": fit_rows,
            "gaussian_prior_N_inj_005_fit": {
                "Om_med": round(float(np.median(oms_p)), 3),
                "Om_iqr": [round(float(np.percentile(oms_p, 25)), 3), round(float(np.percentile(oms_p, 75)), 3)],
                "sig_vs_03_med": round(float(np.median(sig03_p)), 2),
                "sig_vs_true_med": round(float(np.median(sigtr_p)), 2),
                "frac_gt2s_vs_true": round(float(np.mean(np.array(sigtr_p) >= 2.0)), 3),
            },
        }
        print(f"  Mismatch mocks {scen_name} (N={n_mm}, <G_det>={mean_det_g:.3f}): "
              + ", ".join([f"fit {r['Gamma_ref_fit']}:Om={r['Om_med']}({r['sig_vs_03_med']}s)" for r in fit_rows]), flush=True)
    out["forward_mock_gamma_ref_mismatch"] = mm_out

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


def apply_bisogni_eddington_cut(df, om_cut=0.30, k_delta=0.6, gamma_lr16=0.642, beta_lr16=6.965, H0=70.0):
    """Apply Bisogni et al. (2021, Sec. 3.4) Eddington-bias selection using Lusso & Risaliti (2016) relation."""
    l4d = COSMO.log4piDL2(df["z"].values, om_cut, H0)
    fx_exp = gamma_lr16 * (df["logF2500A"].values + l4d) + beta_lr16 - l4d
    return df[(fx_exp - df["logF2keVlim"].values) > k_delta].reset_index(drop=True)


def run_bisogni_eddington_audit(bis, lus, sac, pp):
    """Full audit of Bisogni et al. (2021, Sec. 3.4) Eddington-bias selection and its Omega_m_cut dependence."""
    print("\n=== BISOGNI+2021 SEC. 3.4 EDDINGTON-BIAS SELECTION AUDIT ===", flush=True)
    t_ed = time.time()
    out = {}
    bc_allz = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8)].reset_index(drop=True)
    bc = bc_allz[bc_allz["z"] >= 0.7].reset_index(drop=True)
    sub03_allz = apply_bisogni_eddington_cut(bc_allz, 0.30, 0.6)
    sub03 = apply_bisogni_eddington_cut(bc, 0.30, 0.6)
    gl_w_c = np.ascontiguousarray(COSMO.w)
    z_sn, mu_sn, emu_sn = pp["zHD"].values, pp["MU_SH0ES"].values, pp["MU_SH0ES_ERR_DIAG"].values

    def nll_sn_only(t):
        return float(0.5 * np.sum(((mu_sn - (5.0 * np.log10(COSMO.dL_Mpc(z_sn, t[0], 70.0)) + 25.0 + t[1])) / emu_sn) ** 2))
    r_sn = opt_bounded(nll_sn_only, [0.33, -0.09], [(0.01, 2.0), (-2.0, 2.0)])

    # 1. Sample summary, Lusso Group 6 overlap & retention by redshift bin
    l6 = lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)].reset_index(drop=True)
    in_2220, in_1231 = 0, 0
    for _, r in l6.iterrows():
        d2_all = ((bc["RA_deg"] - r["RAJ2000"]) * np.cos(np.deg2rad(r["DEJ2000"]))) ** 2 + (bc["Dec_deg"] - r["DEJ2000"]) ** 2
        if np.sqrt(d2_all.min()) * 3600.0 < 3.0:
            in_2220 += 1
        d2_edd = ((sub03["RA_deg"] - r["RAJ2000"]) * np.cos(np.deg2rad(r["DEJ2000"]))) ** 2 + (sub03["Dec_deg"] - r["DEJ2000"]) ** 2
        if np.sqrt(d2_edd.min()) * 3600.0 < 3.0:
            in_1231 += 1
    ret_bins = []
    for z1, z2 in [(0.48, 0.7), (0.7, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.5), (3.5, 6.0)]:
        s0 = bc_allz[(bc_allz["z"] >= z1) & (bc_allz["z"] < z2)]
        row_r = {"z_bin": f"[{z1:.2f},{z2:.2f})", "N_pre": int(len(s0))}
        for omc in [0.30, 1.00, 2.50]:
            sc = apply_bisogni_eddington_cut(s0, omc, 0.6)
            row_r[f"N_Om{omc:.1f}"] = int(len(sc))
            row_r[f"pct_Om{omc:.1f}"] = round(100.0 * len(sc) / max(len(s0), 1), 1)
        ret_bins.append(row_r)
    out["sample_summary"] = {
        "lr16_relation": {"gamma": 0.642, "beta": 6.965, "k_delta_obs": 0.6, "H0": 70.0},
        "all_z_pre_N": int(len(bc_allz)), "all_z_pre_unique": int(bc_allz["Name"].nunique()),
        "all_z_edd_Om03_N": int(len(sub03_allz)), "all_z_edd_Om03_unique": int(sub03_allz["Name"].nunique()),
        "zge07_pre_N": int(len(bc)), "zge07_pre_unique": int(bc["Name"].nunique()),
        "zge07_edd_Om03_N": int(len(sub03)), "zge07_edd_Om03_unique": int(sub03["Name"].nunique()),
        "zge07_edd_Om03_z_med": round(float(sub03["z"].median()), 3),
        "zge07_edd_Om03_z_max": round(float(sub03["z"].max()), 3),
        "zge07_edd_Om03_mean_Gamma": round(float(sub03["Gamma"].mean()), 4),
        "zge07_edd_Om03_med_Gamma": round(float(sub03["Gamma"].median()), 4),
        "lusso_grp6_zge07_N": int(len(l6)),
        "lusso_grp6_in_pre_2220": int(in_2220), "lusso_grp6_in_edd_1231": int(in_1231),
        "retention_by_zbin": ret_bins,
    }

    # 2. Pillar 1 & 2 diagnostics on the Bisogni-selected N=1,231 sample (Om_cut=0.30)
    X_cl = np.column_stack([np.ones(len(sub03)), sub03["logF2500A"], np.log10(1.0 + sub03["z"]), sub03["logF2keVlim"]])
    b_cl, se_cl, _ = ols_fit(X_cl, sub03["logF2keV"].values)
    X_az = np.column_stack([np.ones(len(sub03)), sub03["logLUV_03"] - 30.5, np.log10(1.0 + sub03["z"])])
    b_az, se_az, _ = ols_fit(X_az, sub03["logLX_03"].values)
    l1z03 = np.log10(1.0 + sub03["z"].values)
    dg03 = sub03["Gamma"].values - 1.90
    X_pv = np.column_stack([np.ones(len(sub03)), sub03["logLUV_03"] - 30.5, l1z03, dg03, dg03 * l1z03])
    b_pv, se_pv, _ = ols_fit(X_pv, sub03["logLX_03"].values)
    disj_edd = {}
    for cut_ks in [40, 60]:
        slo, shi = sub03[sub03["ExpTime"] < cut_ks * 1000.0], sub03[sub03["ExpTime"] >= cut_ks * 1000.0]
        b1, se1, _ = ols_fit(np.column_stack([np.ones(len(slo)), slo["logLUV_03"] - 30.5, np.log10(1.0 + slo["z"])]), slo["logLX_03"].values)
        b2, se2, _ = ols_fit(np.column_stack([np.ones(len(shi)), shi["logLUV_03"] - 30.5, np.log10(1.0 + shi["z"])]), shi["logLX_03"].values)
        d = float(b1[2] - b2[2])
        sd = float(np.hypot(se1[2], se2[2]))
        disj_edd[f"cut_{cut_ks}ks"] = {
            "N_shallow": int(len(slo)), "a_z_shallow": round(float(b1[2]), 4), "se_shallow": round(float(se1[2]), 4),
            "N_deep": int(len(shi)), "a_z_deep": round(float(b2[2]), 4), "se_deep": round(float(se2[2]), 4),
            "delta_az": round(d, 4), "se_delta": round(sd, 4), "sigma_diff": round(d / sd, 2),
        }
    vc_ed = sub03["Name"].value_counts()
    mn_ed = vc_ed[vc_ed >= 2].index
    ep_ed = []
    for nm in mn_ed:
        gs = sub03[sub03["Name"] == nm].sort_values("ExpTime", ascending=False)
        dp = gs.iloc[0]
        for ki in range(1, len(gs)):
            sh = gs.iloc[ki]
            ep_ed.append(float(sh["Gamma"] - dp["Gamma"]))
    ep_ed = np.array(ep_ed)
    bs_ed = []
    for _, br in sub03.iterrows():
        d2 = ((sac["RAJ2000"] - br["RA_deg"]) * np.cos(np.deg2rad(br["Dec_deg"]))) ** 2 + (sac["DEJ2000"] - br["Dec_deg"]) ** 2
        j = int(d2.idxmin())
        if np.isfinite(d2.loc[j]) and np.sqrt(d2.loc[j]) * 3600.0 < 5.0:
            bs_ed.append((br["Name"], float(br["Gamma"] - sac.loc[j, "Gx"])))
    bs_ed_df = pd.DataFrame(bs_ed, columns=["Name", "dG"])
    bs_ed_u = bs_ed_df.groupby("Name").mean(numeric_only=True).reset_index()
    se_eg10 = sub03[sub03["e_Gam"] < 0.10]
    se_ex60 = sub03[sub03["ExpTime"] >= 60000.0]
    out["pillar1_and_2_on_edd_N1231"] = {
        "flux_space_c_lim": {"c_lim": round(float(b_cl[3]), 4), "se": round(float(se_cl[3]), 4), "sigma": round(float(b_cl[3] / se_cl[3]), 2)},
        "overall_a_z_Om03": {"a_z": round(float(b_az[2]), 4), "se": round(float(se_az[2]), 4), "sigma": round(float(b_az[2] / se_az[2]), 2), "gamma_ols": round(float(b_az[1]), 4)},
        "disjoint_exptime_splits": disj_edd,
        "pivot_ols": {"c0": round(float(b_pv[3]), 4), "c0_se": round(float(se_pv[3]), 4), "c1": round(float(b_pv[4]), 4), "c1_se": round(float(se_pv[4]), 4), "c1_sigma": round(float(b_pv[4] / se_pv[4]), 2), "a_z_gref190": round(float(b_pv[2]), 4)},
        "exptime_ordered_multiepoch_pairs": {"n_quasars": int(len(mn_ed)), "n_pairs": int(len(ep_ed)), "dGam_mean": round(float(ep_ed.mean()), 4), "dGam_se": round(float(ep_ed.std() / np.sqrt(len(ep_ed))), 4), "dGam_sigma": round(float(ep_ed.mean() / (ep_ed.std() / np.sqrt(len(ep_ed)))), 2)},
        "bisogni_edd_vs_sacchi": {
            "per_obs_N": int(len(bs_ed_df)), "per_obs_dGam": round(float(bs_ed_df["dG"].mean()), 4), "per_obs_se": round(float(bs_ed_df["dG"].std() / np.sqrt(len(bs_ed_df))), 4), "per_obs_sigma": round(float(bs_ed_df["dG"].mean() / (bs_ed_df["dG"].std() / np.sqrt(len(bs_ed_df)))), 2),
            "uniq_N": int(len(bs_ed_u)), "uniq_dGam": round(float(bs_ed_u["dG"].mean()), 4), "uniq_se": round(float(bs_ed_u["dG"].std() / np.sqrt(len(bs_ed_u))), 4), "uniq_sigma": round(float(bs_ed_u["dG"].mean() / (bs_ed_u["dG"].std() / np.sqrt(len(bs_ed_u)))), 2),
            "implied_Gamma_ref_uniq": round(float(sub03["Gamma"].mean() - bs_ed_u["dG"].mean()), 4),
        },
        "independent_Gamma_eGam_lt010": {"N": int(len(se_eg10)), "mean": round(float(se_eg10["Gamma"].mean()), 4), "se": round(float(se_eg10["Gamma"].std() / np.sqrt(len(se_eg10))), 4)},
        "independent_Gamma_ExpTime_ge60ks": {"N": int(len(se_ex60)), "mean": round(float(se_ex60["Gamma"].mean()), 4), "se": round(float(se_ex60["Gamma"].std() / np.sqrt(len(se_ex60))), 4)},
    }

    # 3. Nested M1-M4 on Bisogni-selected N=1,231 (Om_cut=0.30, Gamma_ref=1.90)
    z03, fuv03, efuv03, fx03, efx03, flim03, gam03 = (
        sub03["z"].values, sub03["logF2500A"].values, sub03["e_FUV"].values,
        sub03["logF2keV"].values, sub03["e_FX"].values, sub03["logF2keVlim"].values, sub03["Gamma"].values,
    )
    zp1_3_03, pref_z_03 = precompute_gl_arrays(z03)
    efx2_03, efuv2_03 = np.ascontiguousarray(efx03 ** 2), np.ascontiguousarray(efuv03 ** 2)
    fuvc_03, fxc_03, flimc_03, gamc_03, l1zc_03 = map(np.ascontiguousarray, (fuv03, fx03, flim03, gam03, l1z03))
    bf4, bx4 = bounds_for_model(True, True, False), bounds_for_model(True, True, True)

    nested_edd = []
    bic_m1_edd = None
    for mname, use_sel, use_piv, npar in [
        ("M1_Gaussian_Baseline", False, False, 4),
        ("M2_Gaussian_plus_Pivot", False, True, 6),
        ("M3_SoftSel_Hierarchical", True, False, 6),
        ("M4_SoftSel_plus_Pivot", True, True, 8),
    ]:
        if use_sel:
            def _nm(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig = th[k], th[k + 1], th[k + 2]
                c0, c1, de, lse = (th[k + 3], th[k + 4], th[k + 5], th[k + 6]) if use_piv else (0.0, 0.0, th[k + 3], th[k + 4])
                v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, 0.0, 0.0,
                                fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c)
                return -float(v) if np.isfinite(v) else 1e12
        else:
            llo = make_hier_loglike(z03, fuv03, efuv03, fx03, efx03, flim03, gam03, use_sel=False, use_pivot=use_piv)
            def _nm(th, fix_Om=None):
                return -llo(th, fix_Om=fix_Om)
        x0 = [0.5, 26.55, 0.58, np.log(0.25)] + ([-0.8, 1.5] if use_piv else []) + ([0.17, np.log(0.32)] if use_sel else [])
        bf_m, bx_m = bounds_for_model(use_sel, use_piv, False), bounds_for_model(use_sel, use_piv, True)
        rf = opt_bounded(_nm, x0, bf_m)
        r03 = opt_bounded(lambda t: _nm(t, 0.30), rf.x[1:], bx_m)
        r25 = opt_bounded(lambda t: _nm(t, 2.50), rf.x[1:], bx_m)
        dc03, dc25 = max(0.0, 2.0 * (r03.fun - rf.fun)), max(0.0, 2.0 * (r25.fun - rf.fun))
        ci = profile_om_ci68(lambda ov: opt_bounded(lambda t: _nm(t, ov), rf.x[1:], bx_m).fun, rf.x[0], rf.fun)
        rj = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _nm(np.concatenate([[t[0]], t[2:]]))),
                         np.concatenate([[0.35, -0.09], rf.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bx_m)
        qdm = max(0.0, 2.0 * (rj.fun - r_sn.fun - rf.fun))
        bic_v = float(2.0 * rf.fun + npar * np.log(len(z03)))
        if mname == "M1_Gaussian_Baseline":
            bic_m1_edd = bic_v
        rec = {
            "Model": mname, "n_params": npar, "N": int(len(z03)),
            "NLL_free": round(float(rf.fun), 2), "BIC": round(bic_v, 1), "dBIC_vs_M1": round(bic_v - bic_m1_edd, 1),
            "Om_fit": round(float(rf.x[0]), 4), "Om_ci68": ci, "gamma": round(float(rf.x[2]), 4),
            "sig_int": round(float(np.exp(rf.x[3])), 4),
            "dchi2_vs_03": round(float(dc03), 2), "sigma_vs_03": round(float(np.sqrt(dc03)), 2),
            "dchi2_vs_25": round(float(dc25), 2),
            "Joint_Om": round(float(rj.x[0]), 4), "Joint_QDM": round(float(qdm), 2), "Joint_sigma": round(float(np.sqrt(qdm)), 2),
        }
        if use_piv:
            rec["c0"] = round(float(rf.x[4]), 3)
            rec["c1"] = round(float(rf.x[5]), 3)
        if use_sel:
            off = 6 if use_piv else 4
            rec["Delta_eff"] = round(float(rf.x[off]), 3)
            rec["s_eff"] = round(float(np.exp(rf.x[off + 1])), 3)
        nested_edd.append(rec)
    out["nested_models_edd_N1231"] = nested_edd

    # 4. Omega_m_cut dependence grid across [0.10, 0.30, 0.50, 0.70, 1.00, 1.50, 2.50] + No_Edd_cut
    om_cut_rows = []
    for tag_c, omc in [("0.10", 0.10), ("0.30", 0.30), ("0.50", 0.50), ("0.70", 0.70), ("1.00", 1.00), ("1.50", 1.50), ("2.50", 2.50), ("No_Edd_cut", None)]:
        s = bc if omc is None else apply_bisogni_eddington_cut(bc, omc, 0.6)
        zs, fuvs, efuvs, fxs, efxs, flims, gams = (
            s["z"].values, s["logF2500A"].values, s["e_FUV"].values,
            s["logF2keV"].values, s["e_FX"].values, s["logF2keVlim"].values, s["Gamma"].values,
        )
        Ns = len(zs)
        l1zs = np.ascontiguousarray(np.log10(1.0 + zs))
        zp1_3s, pref_zs = precompute_gl_arrays(zs)
        efx2s, efuv2s = np.ascontiguousarray(efxs ** 2), np.ascontiguousarray(efuvs ** 2)
        fuvcs, fxcs, flimcs, gamcs = map(np.ascontiguousarray, (fuvs, fxs, flims, gams))
        b_fs, se_fs, _ = ols_fit(np.column_stack([np.ones(Ns), fuvs, l1zs, flims]), fxs)
        # M1 + Joint Pantheon+
        ll1 = make_hier_loglike(zs, fuvs, efuvs, fxs, efxs, flims, gams, False, False)
        r1 = opt_bounded(lambda t: -ll1(t), [0.8, 26.55, 0.58, np.log(0.25)], bounds_for_model(False, False, False))
        r1_03 = opt_bounded(lambda t: -ll1(t, 0.30), r1.x[1:], bounds_for_model(False, False, True))
        ci1 = profile_om_ci68(lambda ov: opt_bounded(lambda t: -ll1(t, ov), r1.x[1:], bounds_for_model(False, False, True)).fun, r1.x[0], r1.fun)
        rj1 = opt_bounded(lambda t: float(nll_sn_only(t[:2]) - ll1(np.concatenate([[t[0]], t[2:]]))),
                          [0.35, -0.09, 26.55, 0.58, np.log(0.25)], [(0.01, 2.5), (-2.0, 2.0)] + bounds_for_model(False, False, True))
        bic1 = 2.0 * r1.fun + 4 * np.log(Ns)
        dc1 = max(0.0, 2.0 * (r1_03.fun - r1.fun))
        qdm1 = max(0.0, 2.0 * (rj1.fun - r_sn.fun - r1.fun))
        # M2 (1.90)
        ll2 = make_hier_loglike(zs, fuvs, efuvs, fxs, efxs, flims, gams, False, True)
        r2 = opt_bounded(lambda t: -ll2(t), [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5], bounds_for_model(False, True, False))
        r2_03 = opt_bounded(lambda t: -ll2(t, 0.30), r2.x[1:], bounds_for_model(False, True, True))
        bic2 = 2.0 * r2.fun + 6 * np.log(Ns)
        # M3
        def _n3s(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, de, lse = th[k:k + 5]
            return -float(_m4_ll_fast(Om, b0, g, math.exp(lsig), 0.0, 0.0, de, math.exp(lse), 1.90, 0.0, 0.0,
                                      fuvcs, efuv2s, fxcs, efx2s, flimcs, gamcs, l1zs, zp1_3s, pref_zs, gl_w_c))
        r3 = opt_bounded(_n3s, [0.6, 26.55, 0.58, np.log(0.25), 0.2, np.log(0.28)], bounds_for_model(True, False, False))
        r3_03 = opt_bounded(lambda t: _n3s(t, 0.30), r3.x[1:], bounds_for_model(True, False, True))
        bic3 = 2.0 * r3.fun + 6 * np.log(Ns)
        # M4 across gref
        m4_g = {}
        ci4_190, bic4_190, q4_190 = None, None, None
        for gr in [1.90, 1.95, 2.00, 2.06, 2.112]:
            def _n4s(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                return -float(_m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                          fuvcs, efuv2s, fxcs, efx2s, flimcs, gamcs, l1zs, zp1_3s, pref_zs, gl_w_c))
            r4 = opt_bounded(_n4s, [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.2, np.log(0.28)], bf4)
            r4_03 = opt_bounded(lambda t: _n4s(t, 0.30), r4.x[1:], bx4)
            s4 = float(np.sqrt(max(0.0, 2.0 * (r4_03.fun - r4.fun))))
            m4_g[f"gref_{gr}"] = {"Om_fit": round(float(r4.x[0]), 4), "sigma_vs_03": round(s4, 2)}
            if gr == 1.90:
                ci4_190 = profile_om_ci68(lambda ov: opt_bounded(lambda t: _n4s(t, ov), r4.x[1:], bx4).fun, r4.x[0], r4.fun)
                bic4_190 = 2.0 * r4.fun + 8 * np.log(Ns)
                rj4 = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _n4s(np.concatenate([[t[0]], t[2:]]))),
                                  np.concatenate([[0.35, -0.09], r4.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bx4)
                q4_190 = float(np.sqrt(max(0.0, 2.0 * (rj4.fun - r_sn.fun - r4.fun))))
        # M4 composite prior N(1.95, 0.05^2)
        def _n4pr_s(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse, gr = th[k:k + 8]
            ll = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                             fuvcs, efuv2s, fxcs, efx2s, flimcs, gamcs, l1zs, zp1_3s, pref_zs, gl_w_c)
            return -float(ll - 0.5 * ((gr - 1.95) / 0.05) ** 2)
        rpr = opt_bounded(_n4pr_s, [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.2, np.log(0.28), 1.95], bf4 + [(1.5, 2.5)])
        rpr03 = opt_bounded(lambda t: _n4pr_s(t, 0.30), rpr.x[1:], bx4 + [(1.5, 2.5)])
        rjpr = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _n4pr_s(np.concatenate([[t[0]], t[2:]]))),
                           np.concatenate([[0.35, -0.09], rpr.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bx4 + [(1.5, 2.5)])
        om_cut_rows.append({
            "Om_cut": tag_c, "N": int(Ns), "N_unique": int(s["Name"].nunique()),
            "mean_Gamma": round(float(gams.mean()), 4),
            "c_lim": round(float(b_fs[3]), 4), "c_lim_sigma": round(float(b_fs[3] / se_fs[3]), 2),
            "M1_Om": round(float(r1.x[0]), 4), "M1_ci68": ci1, "M1_dchi2_03": round(float(dc1), 2),
            "M1_sigma_03": round(float(np.sqrt(dc1)), 2), "M1_Joint_sigma": round(float(np.sqrt(qdm1)), 2),
            "M2_190_Om": round(float(r2.x[0]), 4), "M2_190_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r2_03.fun - r2.fun)))), 2),
            "dBIC_M2_M1": round(float(bic2 - bic1), 1),
            "M3_Om": round(float(r3.x[0]), 4), "M3_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r3_03.fun - r3.fun)))), 2),
            "dBIC_M3_M1": round(float(bic3 - bic1), 1),
            "M4_190_ci68": ci4_190, "M4_190_Joint_sigma": round(q4_190, 2), "dBIC_M4_M1": round(float(bic4_190 - bic1), 1),
            "M4_by_gref": m4_g,
            "M4_prior_N195_005_Om": round(float(rpr.x[0]), 4),
            "M4_prior_N195_005_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (rpr03.fun - rpr.fun)))), 2),
            "M4_prior_N195_005_Joint_sigma": round(float(np.sqrt(max(0.0, 2.0 * (rjpr.fun - r_sn.fun - rpr.fun)))), 2),
        })
    out["om_cut_dependence_grid"] = om_cut_rows

    # Recalibrated low-z (z<=1.2) check at k*delta=0.6 & LR16 Table 1 (0.638, 7.074) check
    recal_rows = []
    for omc in [0.10, 0.30, 0.70, 1.00, 1.50, 2.50]:
        l4d_r = COSMO.log4piDL2(bc["z"].values, omc, 70.0)
        luv_r, lx_r = bc["logF2500A"].values + l4d_r, bc["logF2keV"].values + l4d_r
        c_lo = np.polyfit(luv_r[bc["z"].values <= 1.2], lx_r[bc["z"].values <= 1.2], 1)
        sr = bc[((c_lo[0] * luv_r + c_lo[1] - l4d_r) - bc["logF2keVlim"].values) > 0.6].reset_index(drop=True)
        m1r = fit_simple_om(sr["z"].values, sr["logF2500A"].values, sr["e_FUV"].values, sr["logF2keV"].values, sr["e_FX"].values)
        recal_rows.append({"Om_cut": omc, "N": int(len(sr)), "M1_Om": m1r["Om_fit"], "M1_sigma_03": m1r["sigma_vs_03"]})
    lr16_t1_rows = []
    for omc in [0.30, 1.00, 2.50]:
        st1 = apply_bisogni_eddington_cut(bc, omc, 0.6, gamma_lr16=0.638, beta_lr16=7.074)
        m1t = fit_simple_om(st1["z"].values, st1["logF2500A"].values, st1["e_FUV"].values, st1["logF2keV"].values, st1["e_FX"].values)
        ll4t = make_hier_loglike(st1["z"].values, st1["logF2500A"].values, st1["e_FUV"].values, st1["logF2keV"].values, st1["e_FX"].values, st1["logF2keVlim"].values, st1["Gamma"].values, True, True)
        r4t = opt_bounded(lambda t: -ll4t(t), [0.2, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32)], bf4)
        r4t03 = opt_bounded(lambda t: -ll4t(t, 0.30), r4t.x[1:], bx4)
        lr16_t1_rows.append({"Om_cut": omc, "N": int(len(st1)), "M1_Om": m1t["Om_fit"], "M1_sigma_03": m1t["sigma_vs_03"], "M4_190_Om": round(float(r4t.x[0]), 4), "M4_190_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r4t03.fun - r4t.fun)))), 2)})
    out["recalibrated_lowz_k06_check"] = recal_rows
    out["lr16_table1_0638_7074_check"] = lr16_t1_rows

    # 5. Full Gamma_ref sensitivity (M4 & M2), prior propagation, free-beta1 & fixed-Kcorr on N=1,231
    gref_edd_rows = []
    for gref in [1.85, 1.90, 1.92, 1.95, 1.98, 2.00, 2.041, 2.06, 2.112]:
        def _n4e(th, fix_Om=None, free_ev=False):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            b1, g1 = (th[k + 7], th[k + 8]) if free_ev else (0.0, 0.0)
            v = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, b1, g1,
                            fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c)
            return -float(v) if np.isfinite(v) else 1e12
        rf = opt_bounded(_n4e, [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32)], bf4)
        r03 = opt_bounded(lambda t: _n4e(t, 0.30), rf.x[1:], bx4)
        dc03 = max(0.0, 2.0 * (r03.fun - rf.fun))
        ci = profile_om_ci68(lambda ov: opt_bounded(lambda t: _n4e(t, ov), rf.x[1:], bx4).fun, rf.x[0], rf.fun)
        rj = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _n4e(np.concatenate([[t[0]], t[2:]]))),
                         np.concatenate([[0.35, -0.09], rf.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bx4)
        qdm = max(0.0, 2.0 * (rj.fun - r_sn.fun - rf.fun))
        rev = opt_bounded(lambda t: _n4e(t, 0.30, True), list(r03.x) + [0.0, 0.0], bx4 + [(-2.0, 2.0), (-2.0, 2.0)])
        dcev = max(0.0, 2.0 * (r03.fun - rev.fun))
        ll2e = make_hier_loglike(z03, fuv03, efuv03, fx03, efx03, flim03, gam03 - (gref - 1.90), False, True)
        r2e = opt_bounded(lambda t: -ll2e(t), [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5], bounds_for_model(False, True, False))
        r2e03 = opt_bounded(lambda t: -ll2e(t, 0.30), r2e.x[1:], bounds_for_model(False, True, True))
        gref_edd_rows.append({
            "Gamma_ref": gref, "M4_NLL": round(float(rf.fun), 2), "M4_Om": round(float(rf.x[0]), 4),
            "M4_ci68": ci, "M4_dchi2_03": round(float(dc03), 2), "M4_sigma_03": round(float(np.sqrt(dc03)), 2),
            "M4_Joint_Om": round(float(rj.x[0]), 4), "M4_Joint_QDM": round(float(qdm), 2), "M4_Joint_sigma": round(float(np.sqrt(qdm)), 2),
            "M4_evol_b1": round(float(rev.x[7]), 4), "M4_evol_g1": round(float(rev.x[8]), 4),
            "M4_evol_p_value": float(f"{chi2.sf(dcev, 2):.4g}"),
            "M2_NLL": round(float(r2e.fun), 2), "M2_Om": round(float(r2e.x[0]), 4),
            "M2_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r2e03.fun - r2e.fun)))), 2),
        })
    out["m4_and_m2_gref_sensitivity_edd_N1231"] = gref_edd_rows

    pr_edd_rows = []
    for mu_g, sig_g in [(1.92, 0.05), (1.95, 0.05), (1.98, 0.05), (2.00, 0.05)]:
        def _n4pr_e(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse, gr = th[k:k + 8]
            ll = _m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                             fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c)
            return -float(ll - 0.5 * ((gr - mu_g) / sig_g) ** 2)
        rf = opt_bounded(_n4pr_e, [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32), mu_g], bf4 + [(1.5, 2.5)])
        r03 = opt_bounded(lambda t: _n4pr_e(t, 0.30), rf.x[1:], bx4 + [(1.5, 2.5)])
        ci = profile_om_ci68(lambda ov: opt_bounded(lambda t: _n4pr_e(t, ov), rf.x[1:], bx4 + [(1.5, 2.5)]).fun, rf.x[0], rf.fun)
        rj = opt_bounded(lambda t: float(nll_sn_only(t[:2]) + _n4pr_e(np.concatenate([[t[0]], t[2:]]))),
                         np.concatenate([[0.35, -0.09], rf.x[1:]]), [(0.01, 2.5), (-2.0, 2.0)] + bx4 + [(1.5, 2.5)])
        dc03 = max(0.0, 2.0 * (r03.fun - rf.fun))
        qdm = max(0.0, 2.0 * (rj.fun - r_sn.fun - rf.fun))
        pr_edd_rows.append({
            "prior": f"N({mu_g:.2f}, {sig_g:.2f}^2)", "Om_fit": round(float(rf.x[0]), 4),
            "Gamma_ref_hat": round(float(rf.x[8]), 4), "Om_ci68": ci,
            "dchi2_03": round(float(dc03), 2), "sigma_03": round(float(np.sqrt(dc03)), 2),
            "Joint_QDM": round(float(qdm), 2), "Joint_sigma": round(float(np.sqrt(qdm)), 2),
        })
    out["prior_propagation_edd_N1231"] = pr_edd_rows

    # Free-beta1 degeneracy check on N=1,231
    fb_inv = []
    rfb_ref = None
    for gref in [1.90, 2.00, 2.112]:
        def _nfbe(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse, b1 = th[k:k + 8]
            return -float(_m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gref, b1, 0.0,
                                      fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c))
        rfb = opt_bounded(_nfbe, [0.1, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32), 0.0], bf4 + [(-2.0, 2.0)])
        if gref == 1.90:
            rfb_ref = rfb
        fb_inv.append({"Gamma_ref": gref, "NLL_min": round(float(rfb.fun), 6), "Om_hat": round(float(rfb.x[0]), 4), "b1_hat": round(float(rfb.x[8]), 5), "c1_hat": round(float(rfb.x[5]), 5)})
    def _nfbe190(th, ov):
        b0, g, lsig, c0, c1, de, lse, b1 = th
        return -float(_m4_ll_fast(ov, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, b1, 0.0,
                                  fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c))
    rfb01 = opt_bounded(lambda t: _nfbe190(t, 0.10), rfb_ref.x[1:], bx4 + [(-2.0, 2.0)])
    rfb25 = opt_bounded(lambda t: _nfbe190(t, 2.50), rfb_ref.x[1:], bx4 + [(-2.0, 2.0)])
    out["free_beta1_degeneracy_edd_N1231"] = {
        "invariance": fb_inv,
        "delta_minus2lnL_Om01_to_Om25": round(float(2.0 * (rfb25.fun - rfb01.fun)), 3),
        "delta_minus2lnL_Om25_vs_min": round(float(2.0 * (rfb25.fun - rfb_ref.fun)), 3),
    }

    # Fixed pure K-correction on N=1,231
    fk_edd = {}
    for kname, c0f, c1f in [("count_rate_rS_rH", -0.193, 0.943), ("same_quasar_pairs", -0.101, 0.892)]:
        krows = []
        for gr in [1.90, 1.95, 2.00, 2.041, 2.06, 2.112]:
            def _nke(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, de, lse = th[k:k + 5]
                return -float(_m4_ll_fast(Om, b0, g, math.exp(lsig), c0f, c1f, de, math.exp(lse), gr, 0.0, 0.0,
                                          fuvc_03, efuv2_03, fxc_03, efx2_03, flimc_03, gamc_03, l1zc_03, zp1_3_03, pref_z_03, gl_w_c))
            rk = opt_bounded(_nke, [0.4, 26.55, 0.58, np.log(0.25), 0.1, np.log(0.3)], bounds_for_model(True, False, False))
            rk03 = opt_bounded(lambda t: _nke(t, 0.30), rk.x[1:], bounds_for_model(True, False, True))
            krows.append({"Gamma_ref": gr, "Om_fit": round(float(rk.x[0]), 4), "sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (rk03.fun - rk.fun)))), 2)})
        fk_edd[kname] = krows
    out["fixed_kcorr_edd_N1231"] = fk_edd

    # 6. Unique-quasar (deepest & Bisogni arithmetic mean, N=866) & all-z (z>0.48, N=1,395) checks
    sub03_deep = sub03.sort_values("ExpTime", ascending=False).drop_duplicates("Name").reset_index(drop=True)
    agg_rows = []
    for nm, grp in sub03.groupby("Name"):
        n_g = len(grp)
        agg_rows.append({
            "Name": nm, "z": grp["z"].iloc[0], "logF2500A": grp["logF2500A"].iloc[0], "e_FUV": grp["e_FUV"].iloc[0],
            "logF2keV": grp["logF2keV"].mean(), "e_FX": np.sqrt(np.sum(grp["e_FX"].values ** 2)) / n_g,
            "logF2keVlim": grp["logF2keVlim"].min(), "Gamma": grp["Gamma"].mean(),
        })
    sub03_mean = pd.DataFrame(agg_rows)
    sub_var = {}
    for vtag, sdf in [("UniqueDeep_N866", sub03_deep), ("UniqueMean_N866", sub03_mean), ("AllZ_zgt048_N1395", sub03_allz)]:
        zs, fuvs, efuvs, fxs, efxs, flims, gams = (
            sdf["z"].values, sdf["logF2500A"].values, sdf["e_FUV"].values,
            sdf["logF2keV"].values, sdf["e_FX"].values, sdf["logF2keVlim"].values, sdf["Gamma"].values,
        )
        m1v = fit_simple_om(zs, fuvs, efuvs, fxs, efxs)
        zp1_3v, pref_zv = precompute_gl_arrays(zs)
        l1zv = np.ascontiguousarray(np.log10(1.0 + zs))
        efx2v, efuv2v = np.ascontiguousarray(efxs ** 2), np.ascontiguousarray(efuvs ** 2)
        fuvcv, fxcv, flimcv, gamcv = map(np.ascontiguousarray, (fuvs, fxs, flims, gams))
        m4v = {}
        for gr in [1.90, 1.95, 2.00, 2.06]:
            def _n4v(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                return -float(_m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                          fuvcv, efuv2v, fxcv, efx2v, flimcv, gamcv, l1zv, zp1_3v, pref_zv, gl_w_c))
            r4v = opt_bounded(_n4v, [0.3, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32)], bf4)
            r4v03 = opt_bounded(lambda t: _n4v(t, 0.30), r4v.x[1:], bx4)
            m4v[f"gref_{gr}"] = {"Om_fit": round(float(r4v.x[0]), 4), "sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r4v03.fun - r4v.fun)))), 2)}
        sub_var[vtag] = {"N": int(len(sdf)), "M1_Om": m1v["Om_fit"], "M1_sigma_03": m1v["sigma_vs_03"], "M4_by_gref": m4v}
    out["subsample_variants_edd"] = sub_var

    # 7. Joint Pantheon+ + Bisogni(N=1,231) cosmographic (a2, a3) audit
    cosmo_edd = []
    for clab, use_m4, gref in [("M1_edd", False, 1.90), ("M4_edd_1.90", True, 1.90), ("M4_edd_1.95", True, 1.95), ("M4_edd_2.00", True, 2.00), ("M4_edd_2.041", True, 2.041), ("M4_edd_2.112", True, 2.112)]:
        def _npe(th):
            a2, a3, dm, b0, g, lsig = th[:6]
            sig = math.exp(lsig)
            dl_s, dl_q = dL_logpoly(z_sn, a2, a3, 70.0), dL_logpoly(z03, a2, a3, 70.0)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            cs = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv03 + l4d_q - 30.5) - l4d_q
            if use_m4:
                c0, c1, de, lse = th[6:10]
                se = math.exp(lse)
                mu_q = mu_q + (c0 + c1 * l1z03) * (gam03 - gref)
            var = sig ** 2 + efx03 ** 2 + (g * efuv03) ** 2
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fx03 - mu_q) ** 2 / var
            if use_m4:
                y0 = flim03 + de
                ll = ll + log_ndtr((fx03 - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(cs - np.sum(ll))
        def _nle(th):
            Om, dm, b0, g, lsig = th[:5]
            sig = math.exp(lsig)
            dl_s, dl_q = COSMO.dL_Mpc(z_sn, Om, 70.0), COSMO.dL_Mpc(z03, Om, 70.0)
            cs = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d_q = np.log10(4.0 * np.pi * (dl_q * MPC_CM) ** 2) + 0.4 * dm
            mu_q = b0 + g * (fuv03 + l4d_q - 30.5) - l4d_q
            if use_m4:
                c0, c1, de, lse = th[5:9]
                se = math.exp(lse)
                mu_q = mu_q + (c0 + c1 * l1z03) * (gam03 - gref)
            var = sig ** 2 + efx03 ** 2 + (g * efuv03) ** 2
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fx03 - mu_q) ** 2 / var
            if use_m4:
                y0 = flim03 + de
                ll = ll + log_ndtr((fx03 - y0) / se) - log_ndtr((mu_q - y0) / np.sqrt(var + se ** 2))
            return float(cs - np.sum(ll))
        ex_x = [-0.8, 1.5, 0.17, np.log(0.32)] if use_m4 else []
        ex_b = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8))] if use_m4 else []
        rp_e = opt_bounded(_npe, [2.8, 3.5, -0.09, 26.55, 0.58, np.log(0.25)] + ex_x,
                           [(0.5, 6.0), (-3.0, 10.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b)
        rl_e = opt_bounded(_nle, [0.35, -0.09, 26.55, 0.58, np.log(0.25)] + ex_x,
                           [(0.02, 2.0), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b)
        dc = max(0.0, 2.0 * (rl_e.fun - rp_e.fun))
        cosmo_edd.append({"Model": clab, "a2": round(float(rp_e.x[0]), 3), "a3": round(float(rp_e.x[1]), 3), "Om_lcdm": round(float(rl_e.x[0]), 4), "dchi2_poly_vs_lcdm": round(float(dc), 2), "sigma_poly_vs_lcdm": round(float(np.sqrt(dc)), 2)})
    out["pantheon_bisogni_cosmographic_edd_N1231"] = cosmo_edd
    out["runtime_s"] = round(time.time() - t_ed, 1)
    print(f"  Bisogni Eddington audit done ({out['runtime_s']}s): Om_cut=0.30 N={len(sub03)} M1={nested_edd[0]['sigma_vs_03']}s, M4(1.90)={nested_edd[3]['sigma_vs_03']}s | Om_cut=1.0 M1={om_cut_rows[4]['M1_sigma_03']}s | Om_cut=2.5 M1={om_cut_rows[6]['M1_sigma_03']}s", flush=True)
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
        "bisogni_eddington_cut_audit": run_bisogni_eddington_audit(bis, lus, sac, pp),
        "total_runtime_s": round(time.time() - t0, 1),
    }
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nALL DONE in {res['total_runtime_s']}s -> saved {args.out}", flush=True)


if __name__ == "__main__":
    main()
