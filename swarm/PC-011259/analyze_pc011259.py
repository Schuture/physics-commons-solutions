#!/usr/bin/env python3
"""Main reproducible analysis for PC-011259:
Model-conditional profile-Delta-chi^2 ranges on the aligned-blazar (BL Lac & FSRQ)
contribution to UHECRs at Earth (E >= 8 EeV) obtained by jointly fitting the
Pierre Auger energy spectrum, Xmax moments, and 19-year 3D dipole using Fermi-LAT
4LAC-DR3, Doppler de-beaming, mixed nuclear propagation, and exact Liouville
backtracking across all 8 UF23 GMF models.

Key design points:
  1. Separates aligned BLL vs FSRQ vs misaligned radio galaxies (RDG: Cen A, M87,
     NGC 1275, ...) and top-4 SBGs, letting BOTH BLL and FSRQ float jointly
     (BLL + FSRQ + RDG + SBG + ISO) in the primary profile-chi^2 analysis.
  2. Sweeps Doppler de-beaming proxies (raw F_gamma, D^-2 F_gamma, D^-4 F_gamma,
     equal_L ~ 1/d_L^2).
  3. Replaces isotropic smearing with exact Liouville backtracking in all 8 UF23
     GMF models + vMF turbulence.
  4. Jointly fits Auger spectrum (2008.06486) + Xmax (1409.4809) + 19-yr 3D dipole
     (2408.05292) using Auger's exact partial-sky exposure omega(delta) weighted
     LSQ dipole estimator.
  5. Reports model-conditional profile-Delta-chi^2 ranges (at Delta-chi^2 = 2.706,
     3.841, and the chi^2_min/ndof-scaled threshold) rather than frequentist 95% CL
     upper limits, and includes an explicit Monte Carlo misspecification-coverage
     diagnostic showing why nominal thresholds do not guarantee 95% coverage when
     the fitted dipole model is strongly rejected.
"""
import csv
import json
import math
import os
import struct
import time
import warnings
import numpy as np
from scipy import optimize
from scipy.stats import chi2 as chi2_dist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import uhecr_prop as up

warnings.filterwarnings("ignore", category=RuntimeWarning, module="scipy.optimize._slsqp_py")

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
TMP_DIR = os.environ.get("UF23_BIN_DIR", os.path.join(ROOT, ".uf23_cache"))
OUT_DIR = os.path.join(ROOT, "outputs")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

UF23_MODELS = ["base", "twistX", "expX", "spur", "neCL", "cre10", "synCG", "nebCor"]


# ---------------------------------------------------------------------------
# Coordinate transforms (IAU J2000 Equatorial <-> Galactic) & Fibonacci sphere
# ---------------------------------------------------------------------------
R_EQ2GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)


def radec_to_vec_eq(ra_deg, dec_deg):
    r = np.radians(ra_deg)
    d = np.radians(dec_deg)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], axis=-1)


def eq_to_gal(v_eq):
    return v_eq @ R_EQ2GAL.T


def gal_to_eq(v_gal):
    return v_gal @ R_EQ2GAL


def vec_to_radec(v):
    vn = v / np.linalg.norm(v)
    dec = math.degrees(math.asin(max(-1.0, min(1.0, float(vn[2])))))
    ra = math.degrees(math.atan2(float(vn[1]), float(vn[0]))) % 360.0
    return ra, dec


def vec_to_lb(v):
    vn = v / np.linalg.norm(v)
    b = math.degrees(math.asin(max(-1.0, min(1.0, float(vn[2])))))
    l = math.degrees(math.atan2(float(vn[1]), float(vn[0]))) % 360.0
    return l, b


def fib_sphere(N):
    ga = math.pi * (3.0 - math.sqrt(5.0))
    idx = np.arange(N, dtype=np.float64)
    z = 1.0 - 2.0 * (idx + 0.5) / N
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = ga * idx
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=-1)


# ---------------------------------------------------------------------------
# Exact Auger directional exposure omega(dec) & weighted 3D dipole estimator
# ---------------------------------------------------------------------------
def auger_exposure(dec_deg, theta_max_deg=80.0, lat_deg=-35.2):
    """Sommers (2001) exact relative directional exposure for a surface detector
    at latitude lat_deg with full-efficiency zenith cutoff theta_max_deg.
    """
    lat = math.radians(lat_deg)
    tmax = math.radians(theta_max_deg)
    dec = np.radians(dec_deg)
    denom = np.cos(lat) * np.cos(dec)
    xi = np.where(
        np.abs(denom) > 1e-12,
        (np.cos(tmax) - np.sin(lat) * np.sin(dec)) / np.where(np.abs(denom) > 1e-12, denom, 1.0),
        np.where(np.cos(tmax) - np.sin(lat) * np.sin(dec) > 0, 2.0, -2.0),
    )
    alpha_m = np.where(xi > 1.0, 0.0, np.where(xi < -1.0, math.pi, np.arccos(np.clip(xi, -1.0, 1.0))))
    w = np.cos(lat) * np.cos(dec) * np.sin(alpha_m) + alpha_m * np.sin(lat) * np.sin(dec)
    return np.maximum(w, 0.0)


def make_dipole_operator(u_eq, weights):
    """Precompute weighted LSQ operator M (4, N_pix) solving I(u) = c0 + c . u
    under partial-sky weights omega(dec), returning exact dipole d = c / c0.
    Also returns normalized exposure weights w_norm (sum=1).
    """
    w_norm = weights / np.sum(weights)
    X = np.concatenate([np.ones((len(u_eq), 1)), u_eq], axis=1)  # (N, 4)
    XT_W = X.T * w_norm[None, :]
    A = XT_W @ X  # (4, 4)
    M = np.linalg.solve(A, XT_W)  # (4, N)
    return M, w_norm


def est_dipole_partial_coeffs(I_map, M, w_norm):
    """Return (mean_obs, c0, c_vec) where I_map / mean_obs ≈ c0 + c_vec . u_hat.
    By linearity of the weighted LSQ operator M, for ANY mixture I_mix = sum_c f_c I_c
    of exposure-normalized maps (sum f_c = 1, f_c = fraction of Auger-observed events):
        d_mix_exact = (sum_c f_c c_vec_c) / (sum_c f_c c0_c).
    """
    mean_obs = float(w_norm @ I_map)
    if mean_obs <= 0.0:
        return 0.0, 1.0, np.zeros(3)
    beta = M @ (I_map / mean_obs)
    return mean_obs, float(beta[0]), beta[1:4].copy()


def est_dipole_partial(I_map, M, w_norm):
    mean_obs, c0, c_vec = est_dipole_partial_coeffs(I_map, M, w_norm)
    return mean_obs, c_vec / c0


def est_dipole_fullsky(I_map, u_eq):
    """Standard full-sky 3 <u_hat> dipole (for direct contrast vs 2608.23107)."""
    s = float(np.sum(I_map))
    if s <= 0.0:
        return np.zeros(3)
    return 3.0 * ((I_map @ u_eq) / s)


def load_uf23_bin(model, n_pix=3072):
    path = os.path.join(TMP_DIR, f"uf23_{model}_{n_pix}.bin")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"Missing UF23 deflection table {path}. Run `bash run_all.sh` or set UF23_BIN_DIR."
        )
    with open(path, "rb") as f:
        n32, nr32 = struct.unpack("<ii", f.read(8))
        R_arr = np.frombuffer(f.read(8 * nr32), dtype=np.float64)
        u_eg = np.frombuffer(f.read(4 * nr32 * n32 * 3), dtype=np.float32).reshape(nr32, n32, 3)
    return n32, R_arr, u_eg.astype(np.float64)


def run_geometry_unit_tests():
    print("=== Geometry, Exposure & Liouville Unit Tests ===")
    l_gc, b_gc = vec_to_lb(eq_to_gal(radec_to_vec_eq(266.4051, -28.936175)))
    l_ngp, b_ngp = vec_to_lb(eq_to_gal(radec_to_vec_eq(192.85948, 27.12825)))
    l_ncp, b_ncp = vec_to_lb(eq_to_gal(radec_to_vec_eq(0.0, 90.0)))
    print(f"  [Geo 1] GC=({l_gc:.4f},{b_gc:+.4f}), NGP=({l_ngp:.2f},{b_ngp:+.4f}), NCP=({l_ncp:.4f},{b_ncp:+.4f})")
    assert abs(((l_gc + 180) % 360) - 180) < 0.01 and abs(b_gc) < 0.01 and abs(b_ngp - 90.0) < 0.01

    u_gal = fib_sphere(3072)
    u_eq = gal_to_eq(u_gal)
    dec_deg = np.degrees(np.arcsin(np.clip(u_eq[:, 2], -1.0, 1.0)))
    d_true = np.array([-0.032, 0.058, -0.045])
    I_inj = 1.0 + u_eq @ d_true
    for tm in (80.0, 60.0):
        w = auger_exposure(dec_deg, theta_max_deg=tm)
        M, wn = make_dipole_operator(u_eq, w)
        _, d_rec = est_dipole_partial(I_inj, M, wn)
        err = float(np.max(np.abs(d_rec - d_true)))
        fsky = float(np.mean(w > 0))
        print(f"  [Geo 2] Auger FoV theta_max={tm:.0f} deg (sky frac={fsky:.3f}): dipole rec max_err = {err:.2e}")
        assert err < 1e-12

    _, R_arr, u_eg = load_uf23_bin("base", 3072)
    iso_map = np.ones(3072)
    w80 = auger_exposure(dec_deg, theta_max_deg=80.0)
    M80, wn80 = make_dipole_operator(u_eq, w80)
    _, d_iso = est_dipole_partial(iso_map, M80, wn80)
    assert np.linalg.norm(d_iso) < 1e-12
    sig_r = math.radians(15.0)
    kap = 1.0 / (sig_r * sig_r)
    s0 = np.array([0.0, 0.0, -1.0])
    dot0 = u_eq @ s0
    vmf = np.exp(kap * (dot0 - 1.0))
    d_vmf_full = est_dipole_fullsky(vmf, u_eq)
    d_ex = 3.0 * (1.0 / math.tanh(kap) - 1.0 / kap)
    print(f"  [Geo 3] vMF sigma=15 deg full-sky |d|={np.linalg.norm(d_vmf_full):.5f}, exact={d_ex:.5f}, rel_err={abs(np.linalg.norm(d_vmf_full)-d_ex)/d_ex:.2e}")
    assert abs(np.linalg.norm(d_vmf_full) - d_ex) / d_ex < 2e-3

    f_t1, f_t2 = 0.05, 0.12
    Im1 = np.exp(8.0 * (u_eq @ np.array([0.0, 0.0, -1.0]) - 1.0))
    Im2 = np.exp(8.0 * (u_eq @ np.array([0.6, 0.8, 0.0]) - 1.0))
    m1, c01, cv1 = est_dipole_partial_coeffs(Im1, M80, wn80)
    m2, c02, cv2 = est_dipole_partial_coeffs(Im2, M80, wn80)
    Im_mix = f_t1 * (Im1 / m1) + f_t2 * (Im2 / m2) + (1.0 - f_t1 - f_t2)
    _, d_direct = est_dipole_partial(Im_mix, M80, wn80)
    d_lin = (f_t1 * cv1 + f_t2 * cv2) / (f_t1 * c01 + f_t2 * c02 + (1.0 - f_t1 - f_t2))
    err_lin = float(np.max(np.abs(d_direct - d_lin)))
    print(f"  [Geo 4] Exact mixture linearity (South Pole c0={c01:.3f}): |d_direct - d_lin| = {err_lin:.2e}")
    assert err_lin < 1e-14
    return u_gal, u_eq, dec_deg


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------
def load_data():
    spec = []
    with open(os.path.join(DATA_DIR, "auger_spectrum_2008_06486.csv")) as f:
        for r in csv.DictReader(f):
            spec.append({k: float(v) for k, v in r.items()})
    xmax = []
    with open(os.path.join(DATA_DIR, "auger_xmax_1409_4809.csv")) as f:
        for r in csv.DictReader(f):
            xmax.append({k: float(v) for k, v in r.items()})
    dipole = []
    with open(os.path.join(DATA_DIR, "auger_dipole_2408_05292.csv")) as f:
        for r in csv.DictReader(f):
            d = {"bin": r["bin"]}
            for k, v in r.items():
                if k != "bin":
                    d[k] = float(v)
            dipole.append(d)
    lac = []
    with open(os.path.join(DATA_DIR, "4lac_dr3_clean.csv")) as f:
        for r in csv.DictReader(f):
            z = float(r["z"])
            if not (math.isfinite(z) and z > 0.0):
                continue
            # Exclude 8 spurious 4LAC-DR3 foreground/LMC redshifts (z < 0.005) on BLL/FSRQ/BCU,
            # while retaining real nearby RDGs (Cen A z=0.00180, M 87 z=0.00428) and Circinus.
            if r["grp"] in ("BLL", "FSRQ", "BCU") and z < 0.005:
                continue
            lac.append({
                "source_name": r["source_name"],
                "assoc1": r["assoc1"],
                "grp": r["grp"],
                "ra_deg": float(r["ra_deg"]),
                "dec_deg": float(r["dec_deg"]),
                "glon_deg": float(r["glon_deg"]),
                "glat_deg": float(r["glat_deg"]),
                "z": z,
                "F": float(r["energy_flux_100"]),
                "D": float(r["doppler"]),
                "D_src": r["doppler_src"],
                "high_lat": int(r["high_lat"]),
            })
    sbg = []
    with open(os.path.join(DATA_DIR, "sbg_top4.csv")) as f:
        for r in csv.DictReader(f):
            sbg.append({
                "name": r["name"],
                "ra_deg": float(r["ra_deg"]),
                "dec_deg": float(r["dec_deg"]),
                "d_Mpc": float(r["dist_Mpc"]),
                "z": up.d_mpc_to_z(float(r["dist_Mpc"])),
                "w_pct": float(r["weight_pct"]),
            })
    return spec, xmax, dipole, lac, sbg


# ---------------------------------------------------------------------------
# PART B: Joint Auger Spectrum + Xmax Fit with Mixed-Nuclear Propagator
# ---------------------------------------------------------------------------
def build_species_kernels(prop, z_shells, gamma_inj, R_cut):
    nz = len(z_shells)
    K = np.zeros((nz, up.N_SP, up.N_SP, prop.n_E))
    for iz, zs in enumerate(z_shells):
        for si, (A, Z, _) in enumerate(up.SPECIES):
            def q_fn(E, a, z, _si=si, _Z=Z):
                if abs(a - up.A_ARR[_si]) > 0.1:
                    return np.zeros_like(E)
                x = E / (_Z * R_cut)
                cut = np.where(x <= 1.0, 1.0, np.exp(1.0 - np.minimum(x, 80.0)))
                return ((E / 1.0e19) ** (-gamma_inj)) * cut
            K[iz, si] = prop.propagate_spectrum(q_fn, float(zs), return_by_species=True)
    return K


def fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, xmax_shift=0.0, e_scale=1.0, z_max_fit=0.8, K_cache=None):
    z_bg = np.geomspace(0.002, z_max_fit, 18)
    edges = np.sqrt(z_bg[:-1] * z_bg[1:])
    edges = np.concatenate(([0.0], edges, [z_max_fit]))
    dz_b = np.diff(edges)
    w_bg = ((1.0 + z_bg) ** (evol_m - 1.0)) * dz_b / (up.H_of_z(z_bg) / up.H0_S)
    w_bg /= np.sum(w_bg)

    if K_cache is None:
        K_cache = {}

    def get_K_bg(gi, lr):
        key = (round(float(gi), 3), round(float(lr), 3))
        if key not in K_cache:
            K_cache[key] = build_species_kernels(prop, z_bg, key[0], 10.0 ** key[1])
        return np.tensordot(w_bg, K_cache[key], axes=([0], [0]))

    sp_fit = [r for r in spec_data if r["log10_E_eV"] >= 18.70 and math.isfinite(r["J"])]
    sp_ul = [r for r in spec_data if not math.isfinite(r["J"]) and math.isfinite(r["upper_limit"])]
    xm_fit = [r for r in xmax_data if r["mean_log10_E"] >= 18.70]

    E_sp = np.array([10.0 ** r["log10_E_eV"] for r in sp_fit]) * e_scale
    J_obs = np.array([r["J"] for r in sp_fit])
    sJ_obs = 0.5 * (np.array([r["sigma_p"] for r in sp_fit]) + np.array([r["sigma_m"] for r in sp_fit]))
    sJ_eff = np.sqrt(sJ_obs**2 + (0.03 * J_obs) ** 2)
    lE_sp = np.log10(E_sp)
    E_ul = np.array([10.0 ** r["log10_E_eV"] for r in sp_ul]) * e_scale
    J_ul = np.array([r["upper_limit"] for r in sp_ul])

    lE_xm = np.array([r["mean_log10_E"] for r in xm_fit]) + math.log10(e_scale)
    xm_obs = np.array([r["Xmax_mean"] for r in xm_fit]) + xmax_shift
    s_xm = np.array([r["Xmax_stat"] for r in xm_fit])
    xs_obs = np.array([r["Xmax_sig"] for r in xm_fit])
    s_xs = np.array([r["sig_stat"] for r in xm_fit])

    mu_sp = np.zeros((up.N_SP, len(lE_xm)))
    sg_sp = np.zeros((up.N_SP, len(lE_xm)))
    for si, (A, _, _) in enumerate(up.SPECIES):
        mu_sp[si], sg_sp[si] = up.xmax_moments_epos_lhc(10.0 ** lE_xm, A)

    def eval_bg(gamma_inj, logR, w_logits):
        K_bg = get_K_bg(gamma_inj, logR)
        ex = np.exp(w_logits - np.max(w_logits))
        f_inj = ex / np.sum(ex)
        N_obs = np.tensordot(f_inj, K_bg, axes=([0], [0]))
        N_tot = np.sum(N_obs, axis=0)
        J_raw = np.interp(lE_sp, prop.logE, N_tot) / E_sp
        if np.max(J_raw) <= 1e-40:
            return 1e9, None
        norm = float(np.sum(J_raw * J_obs / sJ_eff**2) / np.sum((J_raw / sJ_eff) ** 2))
        J_mod = norm * J_raw
        chi2_J = float(np.sum(((J_mod - J_obs) / sJ_eff) ** 2))
        J_ul_mod = norm * np.interp(np.log10(E_ul), prop.logE, N_tot) / E_ul
        chi2_ul = float(np.sum(np.maximum(0.0, J_ul_mod / J_ul - 1.0) ** 2 * 9.0))
        N_xm = np.array([np.interp(lE_xm, prop.logE, N_obs[s]) for s in range(up.N_SP)])
        tot_xm = np.maximum(np.sum(N_xm, axis=0), 1e-40)
        p_s = N_xm / tot_xm[None, :]
        xm_mod = np.sum(p_s * mu_sp, axis=0)
        var_mod = np.sum(p_s * (sg_sp**2 + (mu_sp - xm_mod[None, :]) ** 2), axis=0)
        xs_mod = np.sqrt(np.maximum(var_mod, 1.0))
        chi2_xm = float(np.sum(((xm_mod - xm_obs) / s_xm) ** 2))
        chi2_xs = float(np.sum(((xs_mod - xs_obs) / s_xs) ** 2))
        chi2 = chi2_J + chi2_ul + chi2_xm + chi2_xs
        return chi2, {
            "gamma_inj": float(gamma_inj), "log10_R_cut": float(logR), "evol_m": float(evol_m),
            "f_inj": f_inj.tolist(), "norm": norm,
            "chi2_tot": chi2, "chi2_J": chi2_J, "chi2_xm": chi2_xm, "chi2_xs": chi2_xs,
            "ndof": len(sp_fit) + 2 * len(xm_fit) - 6,
            "J_mod": J_mod.tolist(), "E_sp": E_sp.tolist(),
            "xm_mod": xm_mod.tolist(), "xs_mod": xs_mod.tolist(), "lE_xm": lE_xm.tolist(),
            "p_s_at_bins": {b: np.mean(p_s[:, np.abs(lE_xm - le) < 0.25], axis=1).tolist() for b, le in [("4-8", 18.75), ("8-16", 19.05), ("16-32", 19.35), (">=32", 19.62)]},
            "N_obs": N_obs, "f_inj_arr": f_inj,
        }

    gi_grid = (-1.5, -0.8, 0.0, 0.6, 1.0, 1.3, 1.7)
    lr_grid = (18.2, 18.4, 18.6, 18.8, 19.0)
    best = (1e12, None, None)
    for gi in gi_grid:
        for lr in lr_grid:
            K_bg = get_K_bg(gi, lr)
            J_s = np.array([np.interp(lE_sp, prop.logE, np.sum(K_bg[si], axis=0)) / E_sp for si in range(up.N_SP)])
            J_us = np.array([np.interp(np.log10(E_ul), prop.logE, np.sum(K_bg[si], axis=0)) / E_ul for si in range(up.N_SP)])
            N_xs = np.array([[np.interp(lE_xm, prop.logE, K_bg[si, so]) for so in range(up.N_SP)] for si in range(up.N_SP)])

            def inner_obj(logits):
                ex = np.exp(logits - np.max(logits))
                fi = ex / np.sum(ex)
                Jr = fi @ J_s
                if np.max(Jr) <= 1e-40:
                    return 1e9
                nm = float(np.sum(Jr * J_obs / sJ_eff**2) / np.sum((Jr / sJ_eff) ** 2))
                cJ = float(np.sum(((nm * Jr - J_obs) / sJ_eff) ** 2))
                cU = float(np.sum(np.maximum(0.0, nm * (fi @ J_us) / J_ul - 1.0) ** 2 * 9.0))
                Nx = np.tensordot(fi, N_xs, axes=([0], [0]))
                ps = Nx / np.maximum(np.sum(Nx, axis=0), 1e-40)[None, :]
                xmm = np.sum(ps * mu_sp, axis=0)
                varm = np.sum(ps * (sg_sp**2 + (mu_sp - xmm[None, :]) ** 2), axis=0)
                cX = float(np.sum(((xmm - xm_obs) / s_xm) ** 2) + np.sum(((np.sqrt(np.maximum(varm, 1.0)) - xs_obs) / s_xs) ** 2))
                return cJ + cU + cX

            for l0 in (np.array([-2.0, 1.5, 1.0, -0.5, -2.0]), np.array([0.0, 0.5, 1.0, 0.5, -1.0])):
                res = optimize.minimize(inner_obj, l0, method="Nelder-Mead", options={"maxiter": 250, "xatol": 0.05})
                if res.fun < best[0]:
                    best = (res.fun, (gi, lr), res.x)

    gi0, lr0 = best[1]
    l_best = best[2]
    for dgi in (-0.2, 0.0, 0.2):
        for dlr in (-0.1, 0.0, 0.1):
            gi = gi0 + dgi
            lr = lr0 + dlr
            K_bg = get_K_bg(gi, lr)
            J_s = np.array([np.interp(lE_sp, prop.logE, np.sum(K_bg[si], axis=0)) / E_sp for si in range(up.N_SP)])
            J_us = np.array([np.interp(np.log10(E_ul), prop.logE, np.sum(K_bg[si], axis=0)) / E_ul for si in range(up.N_SP)])
            N_xs = np.array([[np.interp(lE_xm, prop.logE, K_bg[si, so]) for so in range(up.N_SP)] for si in range(up.N_SP)])

            def inner_obj2(logits):
                ex = np.exp(logits - np.max(logits))
                fi = ex / np.sum(ex)
                Jr = fi @ J_s
                if np.max(Jr) <= 1e-40:
                    return 1e9
                nm = float(np.sum(Jr * J_obs / sJ_eff**2) / np.sum((Jr / sJ_eff) ** 2))
                cJ = float(np.sum(((nm * Jr - J_obs) / sJ_eff) ** 2))
                cU = float(np.sum(np.maximum(0.0, nm * (fi @ J_us) / J_ul - 1.0) ** 2 * 9.0))
                Nx = np.tensordot(fi, N_xs, axes=([0], [0]))
                ps = Nx / np.maximum(np.sum(Nx, axis=0), 1e-40)[None, :]
                xmm = np.sum(ps * mu_sp, axis=0)
                varm = np.sum(ps * (sg_sp**2 + (mu_sp - xmm[None, :]) ** 2), axis=0)
                cX = float(np.sum(((xmm - xm_obs) / s_xm) ** 2) + np.sum(((np.sqrt(np.maximum(varm, 1.0)) - xs_obs) / s_xs) ** 2))
                return cJ + cU + cX

            res = optimize.minimize(inner_obj2, l_best, method="Nelder-Mead", options={"maxiter": 400})
            if res.fun < best[0]:
                best = (res.fun, (gi, lr), res.x)

    _, info = eval_bg(best[1][0], best[1][1], best[2])
    return info


# ---------------------------------------------------------------------------
# PART C: Propagated Source-Class Weights & Exact Liouville UF23 Lensing
# ---------------------------------------------------------------------------
def build_source_weights_by_bin(sources, prop, K_z_table, z_tab, f_inj, E_bins, proxy="raw", D_meds=None, is_sbg=False):
    if D_meds is None:
        D_meds = {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}
    n_src = len(sources)
    base_w = np.zeros(n_src)
    z_arr = np.zeros(n_src)
    for i, s in enumerate(sources):
        z_arr[i] = s["z"]
        if is_sbg:
            base_w[i] = s["w_pct"]
        else:
            F = s["F"]
            D = s["D"] if math.isfinite(s["D"]) else D_meds.get(s["grp"], 6.0)
            if proxy == "raw":
                base_w[i] = F
            elif proxy == "D-2":
                base_w[i] = F / (D ** 2)
            elif proxy == "D-4":
                base_w[i] = F / (D ** 4)
            elif proxy == "equal_L":
                dl = (1.0 + s["z"]) * up.z_to_d_mpc(s["z"])
                base_w[i] = 1.0 / (dl * dl)
            else:
                raise ValueError(proxy)

    K_sp = np.tensordot(f_inj, K_z_table, axes=([0], [1]))
    w_bins = []
    for (elo, ehi) in E_bins:
        em = (prop.E >= elo * 1e18) & (prop.E <= ehi * 1e18)
        if not np.any(em):
            em = np.argmin(np.abs(prop.E - 0.5 * (elo + ehi) * 1e18))
            K_bin = K_sp[:, :, em]
        else:
            K_bin = np.sum(K_sp[:, :, em], axis=2) * prop.dlnE
        W = np.zeros((n_src, up.N_SP))
        for sp in range(up.N_SP):
            att = np.interp(z_arr, z_tab, K_bin[:, sp], left=K_bin[0, sp], right=0.0)
            W[:, sp] = base_w * att
        w_bins.append(W)
    return w_bins


def rig_interpolate_u_eg(R_arr, u_eg, R_target):
    lR = np.log10(R_arr)
    lt = math.log10(max(R_arr[0], min(R_arr[-1], R_target)))
    idx = int(np.searchsorted(lR, lt))
    if idx == 0:
        return u_eg[0]
    if idx >= len(lR):
        return u_eg[-1]
    t = (lt - lR[idx - 1]) / (lR[idx] - lR[idx - 1])
    v = (1.0 - t) * u_eg[idx - 1] + t * u_eg[idx]
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.maximum(nrm, 1e-12)


def render_lensing_map(src_vec_gal, W_sp, E_mean_EeV, R_arr, u_eg, u_gal_pix, sigma10_deg=15.0, no_gmf=False):
    n_pix = len(u_gal_pix)
    I_tot = np.zeros(n_pix, dtype=np.float64)
    for sp in range(up.N_SP):
        ws = W_sp[:, sp]
        tot_w = float(np.sum(ws))
        if tot_w <= 1e-35:
            continue
        order = np.argsort(ws)[::-1]
        cs = np.cumsum(ws[order])
        k_keep = int(np.searchsorted(cs, 0.9995 * tot_w)) + 1
        k_keep = min(k_keep, 400, len(ws))
        idx = order[:k_keep]
        wk = ws[idx]
        sk = src_vec_gal[idx]

        Z = up.Z_ARR[sp]
        R_EV = E_mean_EeV / Z
        sig_deg = min(120.0, max(3.5, sigma10_deg * (10.0 / R_EV)))
        sig_rad = math.radians(sig_deg)
        kap = 1.0 / (sig_rad * sig_rad)
        inv_norm = kap / (2.0 * math.pi * (1.0 - math.exp(-2.0 * min(kap, 350.0))))

        u_src_frame = u_gal_pix if no_gmf else rig_interpolate_u_eg(R_arr, u_eg, R_EV)
        dots = u_src_frame @ sk.T
        I_sp = (np.exp(kap * (dots - 1.0)) * inv_norm) @ wk
        I_tot += I_sp
    return I_tot


def dipole_obs_cartesian(dipole_rows):
    out = []
    for r in dipole_rows:
        dp = r["d_perp"] / 100.0
        sdp = 0.5 * (r["d_perp_ep"] + r["d_perp_em"]) / 100.0
        alp = math.radians(r["ra"])
        salp = math.radians(r["ra_e"])
        dz = r["d_z"] / 100.0
        sdz = r["d_z_e"] / 100.0
        ca, sa = math.cos(alp), math.sin(alp)
        dvec = np.array([dp * ca, dp * sa, dz])
        Rot = np.array([[ca, -sa], [sa, ca]])
        S_pt = np.diag([sdp**2, (dp * salp) ** 2])
        S_xy = Rot @ S_pt @ Rot.T
        cov = np.zeros((3, 3))
        cov[:2, :2] = S_xy
        cov[2, 2] = sdz**2
        inv_cov = np.linalg.inv(cov)
        out.append({
            "bin": r["bin"], "E_lo": r["E_lo"], "E_hi": r["E_hi"],
            "d": dvec, "cov": cov, "inv_cov": inv_cov,
            "d_amp": r["d"] / 100.0, "sd_amp": 0.5 * (r["d_ep"] + r["d_em"]) / 100.0,
            "ra": r["ra"], "dec": r["dec"],
        })
    return out


# ---------------------------------------------------------------------------
# PART D: Exact Analytic-Gradient Profile-Delta-chi^2 & Coverage Diagnostics
# ---------------------------------------------------------------------------
def _mix_dipole(dc_dict, bi, fracs_dict):
    f_sum = sum(fracs_dict.values())
    den = 1.0 - f_sum
    num = np.zeros(3)
    for cls, fc in fracs_dict.items():
        if fc == 0.0:
            continue
        c0, cv = dc_dict[cls][bi]
        den += fc * c0
        num += fc * cv
    return num / max(den, 1e-12)


def _prepack_bins(d_class_bins, obs_bins, bin_indices, active_classes):
    nb = len(bin_indices)
    nc = len(active_classes)
    c0 = np.zeros((nb, nc))
    cv = np.zeros((nb, nc, 3))
    d_obs = np.zeros((nb, 3))
    inv_cov = np.zeros((nb, 3, 3))
    for i, bi in enumerate(bin_indices):
        d_obs[i] = obs_bins[bi]["d"]
        inv_cov[i] = obs_bins[bi]["inv_cov"]
        for j, cls in enumerate(active_classes):
            c0[i, j], cv[i, j] = d_class_bins[cls][bi]
    return c0, cv, d_obs, inv_cov


def profile_chi2_const(d_class_bins, obs_bins, bin_indices, target_cls, f_grid, active_classes, return_nuisance=False):
    """Profile chi^2 over nuisance fractions f_c >= 0 (sum_{c in active} f_c <= 1)
    for fixed constant-with-energy f_{target_cls} = f_val across `bin_indices`.
    Uses exact analytic gradients + multi-start SLSQP for speed and global accuracy.
    """
    nuisance = [c for c in active_classes if c != target_cls]
    n_nu = len(nuisance)
    ordered = [target_cls] + nuisance
    c0, cv, d_obs, inv_cov = _prepack_bins(d_class_bins, obs_bins, bin_indices, ordered)
    dc0 = c0 - 1.0

    chi2_vals = np.zeros(len(f_grid))
    best_nu = np.zeros((len(f_grid), n_nu))

    if n_nu == 0:
        for k, ft in enumerate(f_grid):
            den = np.maximum(1.0 + ft * dc0[:, 0], 1e-12)
            r = d_obs - (ft * cv[:, 0, :]) / den[:, None]
            chi2_vals[k] = float(np.einsum("bi,bij,bj->", r, inv_cov, r))
        return (chi2_vals, best_nu) if return_nuisance else chi2_vals

    dc0_t, cv_t = dc0[:, 0], cv[:, 0, :]
    dc0_n, cv_n = dc0[:, 1:], cv[:, 1:, :]
    ones_n = -np.ones(n_nu)

    for k, ft in enumerate(f_grid):
        rem = max(0.0, 1.0 - ft)
        base_den = 1.0 + ft * dc0_t
        base_num = ft * cv_t

        def fun_jac(x):
            den = np.maximum(base_den + dc0_n @ x, 1e-12)
            dm = (base_num + np.einsum("bni,n->bi", cv_n, x)) / den[:, None]
            r = d_obs - dm
            ir = np.einsum("bij,bj->bi", inv_cov, r)
            val = float(np.einsum("bi,bi->", r, ir))
            dmd = (cv_n - dc0_n[:, :, None] * dm[:, None, :]) / den[:, None, None]
            grad = -2.0 * np.einsum("bi,bni->n", ir, dmd)
            return val, grad

        cons = [{"type": "ineq", "fun": lambda x, _r=rem: _r - np.sum(x), "jac": lambda x: ones_n}]
        bounds = [(0.0, rem) for _ in range(n_nu)]
        if k == 0:
            starts = [np.zeros(n_nu), np.full(n_nu, 0.15 * rem)]
            for j in range(n_nu):
                s = np.zeros(n_nu)
                s[j] = 0.25 * rem
                starts.append(s)
        else:
            prev = np.clip(best_nu[k - 1], 0.0, rem)
            s = np.sum(prev)
            if s > rem and s > 0:
                prev = prev * (rem / s)
            starts = [prev, np.zeros(n_nu)]
        best_f = 1e18
        best_x = np.zeros(n_nu)
        for x0 in starts:
            res = optimize.minimize(
                fun_jac, x0, method="SLSQP", jac=True, bounds=bounds,
                constraints=cons, options={"ftol": 1e-11, "maxiter": 100},
            )
            if res.fun < best_f:
                best_f = float(res.fun)
                best_x = res.x.copy()
        chi2_vals[k] = best_f
        best_nu[k] = best_x
    return (chi2_vals, best_nu) if return_nuisance else chi2_vals


def profile_sum_bll_fsrq(d_class_bins, obs_bins, bin_indices, f_grid):
    """Profile chi^2 over independent combined aligned-blazar fraction f_tot = f_BLL + f_FSRQ
    with f_BLL, f_FSRQ, f_RDG, f_SBG >= 0 and sum <= 1.
    """
    ordered = ["BLL", "FSRQ", "RDG", "SBG"]
    c0, cv, d_obs, inv_cov = _prepack_bins(d_class_bins, obs_bins, bin_indices, ordered)
    dc0 = c0 - 1.0
    chi2_vals = np.zeros(len(f_grid))
    best_x_arr = np.zeros((len(f_grid), 3))

    for k, ftot in enumerate(f_grid):
        rem = max(0.0, 1.0 - ftot)

        def fun_jac(x):
            fvec = np.array([x[0], ftot - x[0], x[1], x[2]])
            den = np.maximum(1.0 + dc0 @ fvec, 1e-12)
            dm = np.einsum("bci,c->bi", cv, fvec) / den[:, None]
            r = d_obs - dm
            ir = np.einsum("bij,bj->bi", inv_cov, r)
            val = float(np.einsum("bi,bi->", r, ir))
            dmd = (cv - dc0[:, :, None] * dm[:, None, :]) / den[:, None, None]
            g4 = -2.0 * np.einsum("bi,bci->c", ir, dmd)
            grad = np.array([g4[0] - g4[1], g4[2], g4[3]])
            return val, grad

        cons = [{"type": "ineq", "fun": lambda x, _r=rem: _r - (x[1] + x[2]),
                 "jac": lambda x: np.array([0.0, -1.0, -1.0])}]
        bounds = [(0.0, ftot), (0.0, rem), (0.0, rem)]
        starts = [np.array([0.0, 0.05 * rem, 0.0]), np.array([ftot, 0.05 * rem, 0.0])]
        if k == 0:
            starts.append(np.array([0.5 * ftot, 0.05 * rem, 0.05 * rem]))
        else:
            p = best_x_arr[k - 1].copy()
            p[0] = min(p[0], ftot)
            rs = p[1] + p[2]
            if rs > rem and rs > 0:
                p[1] *= rem / rs
                p[2] *= rem / rs
            starts.insert(0, p)
        best_f = 1e18
        best_x = np.zeros(3)
        for x0 in starts:
            res = optimize.minimize(
                fun_jac, x0, method="SLSQP", jac=True, bounds=bounds,
                constraints=cons, options={"ftol": 1e-11, "maxiter": 100},
            )
            if res.fun < best_f:
                best_f = float(res.fun)
                best_x = res.x.copy()
        chi2_vals[k] = best_f
        best_x_arr[k] = best_x
    return chi2_vals


def range_from_profile(f_grid, chi2_vals, dchi2_thr=2.706):
    """Return (f_best, chi2_min, f_lo, f_hi) for the model-conditional profile range
    {f : chi2(f) - chi2_min <= dchi2_thr} around the minimum.
    """
    imin = int(np.argmin(chi2_vals))
    cmin = float(chi2_vals[imin])
    dc2 = chi2_vals - cmin
    f_lo = float(f_grid[0])
    for j in range(imin, 0, -1):
        if dc2[j] <= dchi2_thr and dc2[j - 1] > dchi2_thr:
            t = (dchi2_thr - dc2[j]) / (dc2[j - 1] - dc2[j])
            f_lo = float(f_grid[j] + t * (f_grid[j - 1] - f_grid[j]))
            break
    f_hi = float(f_grid[-1])
    for j in range(imin, len(f_grid) - 1):
        if dc2[j] <= dchi2_thr and dc2[j + 1] > dchi2_thr:
            t = (dchi2_thr - dc2[j]) / (dc2[j + 1] - dc2[j])
            f_hi = float(f_grid[j] + t * (f_grid[j + 1] - f_grid[j]))
            break
    return float(f_grid[imin]), cmin, f_lo, f_hi


def run_coverage_diagnostic(dc_by_proxy, obs_bins, f_grid, n_toy=500, seed=42):
    """Monte Carlo coverage diagnostic comparing well-specified vs misspecified skies
    under the joint 4-component (BLL + FSRQ + RDG + SBG + ISO) model for UF23::base.
    Demonstrates quantitatively why nominal Delta-chi^2 = 2.706 / 3.841 ranges cannot
    be interpreted as frequentist 95% CL upper limits when chi^2_min >> ndof.
    """
    rng = np.random.default_rng(seed)
    Ls = [np.linalg.cholesky(obs_bins[bi]["cov"]) for bi in (1, 2, 3)]
    ordered = ["BLL", "FSRQ", "RDG", "SBG"]
    out = []

    for proxy, f_true_bll in [("D-4", 0.005), ("equal_L", 0.020)]:
        dc = dc_by_proxy[proxy]
        cb0, nu0 = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ordered, return_nuisance=True)
        imin0 = int(np.argmin(cb0))
        f_fsrq0, f_rdg0, f_sbg0 = nu0[imin0]
        d_mod_true = [
            _mix_dipole(dc, bi, {"BLL": f_true_bll, "FSRQ": f_fsrq0, "RDG": f_rdg0, "SBG": f_sbg0})
            for bi in (1, 2, 3)
        ]
        res_obs = [
            obs_bins[bi]["d"] - _mix_dipole(dc, bi, {"BLL": 0.0, "FSRQ": f_fsrq0, "RDG": f_rdg0, "SBG": f_sbg0})
            for bi in (1, 2, 3)
        ]
        c_bll_vecs = [dc["BLL"][bi][1] for bi in (1, 2, 3)]
        c2_bll_unit = sum(float(v @ obs_bins[bi]["inv_cov"] @ v) for v, bi in zip(c_bll_vecs, (1, 2, 3)))
        alpha_opp = math.sqrt(45.0 / c2_bll_unit)
        res_opp = [-alpha_opp * v for v in c_bll_vecs]

        c0_a, cv_a, _, inv_cov_a = _prepack_bins(dc, obs_bins, [1, 2, 3], ordered)
        dc0_a = c0_a - 1.0
        rem = 1.0 - f_true_bll

        for scen_name, delta_vec in [
            ("well_specified", [np.zeros(3)] * 3),
            ("misspec_auger_residual", res_obs),
            ("misspec_anti_BLL_chi2_45", res_opp),
        ]:
            cov_27, cov_38, cov_sc, cmins_t = 0, 0, 0, []
            for _ in range(n_toy):
                d_syn = np.array([d_mod_true[i] + delta_vec[i] + Ls[i] @ rng.standard_normal(3) for i in range(3)])

                def fj4(x):
                    den = np.maximum(1.0 + dc0_a @ x, 1e-12)
                    dm = np.einsum("bci,c->bi", cv_a, x) / den[:, None]
                    r = d_syn - dm
                    ir = np.einsum("bij,bj->bi", inv_cov_a, r)
                    val = float(np.einsum("bi,bi->", r, ir))
                    dmd = (cv_a - dc0_a[:, :, None] * dm[:, None, :]) / den[:, None, None]
                    grad = -2.0 * np.einsum("bi,bci->c", ir, dmd)
                    return val, grad

                cons4 = [{"type": "ineq", "fun": lambda x: 1.0 - np.sum(x), "jac": lambda x: -np.ones(4)}]
                r4 = optimize.minimize(
                    fj4, [f_true_bll, f_fsrq0, f_rdg0, f_sbg0], method="SLSQP", jac=True,
                    bounds=[(0.0, 1.0)] * 4, constraints=cons4, options={"ftol": 1e-11, "maxiter": 80},
                )
                cmin_t = float(r4.fun)
                f_hat = float(r4.x[0])

                def fj3(x):
                    fv = np.array([f_true_bll, x[0], x[1], x[2]])
                    den = np.maximum(1.0 + dc0_a @ fv, 1e-12)
                    dm = np.einsum("bci,c->bi", cv_a, fv) / den[:, None]
                    r = d_syn - dm
                    ir = np.einsum("bij,bj->bi", inv_cov_a, r)
                    val = float(np.einsum("bi,bi->", r, ir))
                    dmd = (cv_a[:, 1:, :] - dc0_a[:, 1:, None] * dm[:, None, :]) / den[:, None, None]
                    grad = -2.0 * np.einsum("bi,bni->n", ir, dmd)
                    return val, grad

                cons3 = [{"type": "ineq", "fun": lambda x: rem - np.sum(x), "jac": lambda x: -np.ones(3)}]
                r3 = optimize.minimize(
                    fj3, [f_fsrq0, f_rdg0, f_sbg0], method="SLSQP", jac=True,
                    bounds=[(0.0, rem)] * 3, constraints=cons3, options={"ftol": 1e-11, "maxiter": 80},
                )
                dc2_u = 0.0 if f_hat >= f_true_bll else max(0.0, float(r3.fun) - cmin_t)
                cmins_t.append(cmin_t)
                if dc2_u <= 2.706:
                    cov_27 += 1
                if dc2_u <= 3.841:
                    cov_38 += 1
                if dc2_u <= 2.706 * max(1.0, cmin_t / 5.0):
                    cov_sc += 1
            rec = {
                "proxy": proxy,
                "f_BLL_true": f_true_bll,
                "scenario": scen_name,
                "n_toy": n_toy,
                "mean_chi2_min": round(float(np.mean(cmins_t)), 2),
                "cov_dchi2_2p71": round(cov_27 / n_toy, 4),
                "cov_dchi2_3p84": round(cov_38 / n_toy, 4),
                "cov_dchi2_scaled": round(cov_sc / n_toy, 4),
            }
            out.append(rec)
            print(
                f"    [Cov] {proxy:7s} f_BLL={f_true_bll:.3f} | {scen_name:24s}: "
                f"mean_cmin={rec['mean_chi2_min']:5.1f} | cov(2.71)={100*rec['cov_dchi2_2p71']:5.1f}%, "
                f"cov(3.84)={100*rec['cov_dchi2_3p84']:5.1f}%, cov(scaled)={100*rec['cov_dchi2_scaled']:5.1f}%"
            )
    return out


def run_background_extension_diagnostic(
    prop, f_inj_m0, gamma_inj, logR_cut, E_bins, E_means,
    uf23_data, dc_base_by_proxy, obs_bins, u_gal, M80, wn80,
):
    """Test two extragalactic background extensions on top of the rejected 4-catalog fit:
      (a) Pure smooth UF23-deflected extragalactic dipole d_EG (3 params, ndof=6) across all 8 UF23 models.
      (b) Fixed physical 2MRS LSS dipole (l=255 deg, b=+50 deg, Auger 2408.05292 Sec. V) added to
          BLL+FSRQ+RDG+SBG+ISO (ndof=4) on UF23::base (both horizon-weighted and flat).
      (c) Acceptable-fit smooth d_EG background (BLL+FSRQ+d_EG, ndof=4) on UF23::base across
          prior caps |d_EG| <= 0.25, 0.35, 1.00, quantifying dipole-cancellation degeneracy.
    """
    z_bg = np.geomspace(0.001, 0.8, 30)
    edges = np.concatenate(([0.0], np.sqrt(z_bg[:-1] * z_bg[1:]), [0.8]))
    w_bg = ((1.0 + z_bg) ** (-1.0)) * np.diff(edges) / (up.H_of_z(z_bg) / up.H0_S)
    K_sp_bg = np.tensordot(f_inj_m0, build_species_kernels(prop, z_bg, gamma_inj, 10.0 ** logR_cut), axes=([0], [1]))
    loc_mask = z_bg <= up.d_mpc_to_z(120.0)
    w_tot_bin = np.zeros((4, up.N_SP))
    w_loc_bin = np.zeros((4, up.N_SP))
    for bi, (elo, ehi) in enumerate(E_bins):
        em = (prop.E >= elo * 1e18) & (prop.E <= ehi * 1e18)
        K_b = np.sum(K_sp_bg[:, :, em], axis=2) * prop.dlnE
        w_tot_bin[bi] = w_bg @ K_b
        w_loc_bin[bi] = (w_bg * loc_mask) @ K_b

    def build_transfer(Rm, um, sig_lss=15.0, mode="flat"):
        m0 = np.zeros((4, 3))
        t0 = np.zeros((4, 3))
        Tcv = np.zeros((4, 3, 3))
        g_norm = np.max(w_loc_bin[3] / np.maximum(w_tot_bin[3], 1e-40))
        for bi in range(4):
            wt = w_tot_bin[bi] / np.sum(w_tot_bin[bi])
            gloc = (w_loc_bin[bi] / np.maximum(w_tot_bin[bi], 1e-40)) / g_norm
            for k in range(3):
                ek = np.zeros(3)
                ek[k] = 1.0
                dI = np.zeros(len(u_gal))
                for sp in range(up.N_SP):
                    if wt[sp] <= 1e-12:
                        continue
                    R_EV = E_means[bi] / up.Z_ARR[sp]
                    if sig_lss > 0.0:
                        sig_deg = min(120.0, max(3.5, sig_lss * (10.0 / R_EV)))
                        kap = 1.0 / (math.radians(sig_deg) ** 2)
                        D1 = 1.0 / math.tanh(kap) - 1.0 / kap if kap < 350 else 1.0 - 1.0 / kap
                    else:
                        D1 = 1.0
                    amp = gloc[sp] if mode == "horizon" else 1.0
                    dI += wt[sp] * amp * D1 * (rig_interpolate_u_eg(Rm, um, R_EV) @ ek)
                m0[bi, k] = float(wn80 @ dI)
                b_dI = M80 @ dI
                t0[bi, k] = float(b_dI[0])
                Tcv[bi, :, k] = b_dI[1:4]
        return m0, t0, Tcv

    d_obs_3 = np.array([obs_bins[bi]["d"] for bi in (1, 2, 3)])
    inv_3 = np.array([obs_bins[bi]["inv_cov"] for bi in (1, 2, 3)])

    # (a) Pure smooth EG dipole across all 8 UF23 models (ndof = 6)
    eg_only_8uf23 = []
    base_xfer = None
    for m in UF23_MODELS:
        _, Rm, um = uf23_data[m]
        m0, t0, Tcv = build_transfer(Rm, um, sig_lss=15.0, mode="flat")
        if m == "base":
            base_xfer = (m0, t0, Tcv)
        m0_3, t0_3, Tcv_3 = m0[1:4], t0[1:4], Tcv[1:4]

        def obj_eg(deg):
            mb = np.maximum(1.0 + m0_3 @ deg, 1e-6)
            c0g = (1.0 + t0_3 @ deg) / mb
            cvg = np.einsum("bij,j->bi", Tcv_3, deg) / mb[:, None]
            r = d_obs_3 - cvg / np.maximum(c0g[:, None], 1e-12)
            return float(np.einsum("bi,bij,bj->", r, inv_3, r))

        cons = [{"type": "ineq", "fun": lambda x: 1.0 - float(np.dot(x, x))}]
        res = optimize.minimize(obj_eg, np.zeros(3), method="SLSQP", bounds=[(-1.0, 1.0)] * 3, constraints=cons, options={"ftol": 1e-12})
        l_eg, b_eg = vec_to_lb(res.x) if np.linalg.norm(res.x) > 1e-9 else (0.0, 0.0)
        rec = {
            "gmf": m, "cmin_ndof6": round(float(res.fun), 2),
            "pval_ndof6": float(f"{chi2_dist.sf(float(res.fun), 6):.4f}"),
            "d_eg_amp": round(float(np.linalg.norm(res.x)), 3),
            "d_eg_l": round(l_eg, 1), "d_eg_b": round(b_eg, 1),
        }
        eg_only_8uf23.append(rec)
        print(f"    [EG-only {m:6s}] cmin={rec['cmin_ndof6']:5.2f}/6 (p={rec['pval_ndof6']:.4f}), |d_EG|={rec['d_eg_amp']:.3f}, Gal=({rec['d_eg_l']:.1f},{rec['d_eg_b']:+.1f})")

    # (b) Fixed 2MRS (l=255, b=+50) added to BLL+FSRQ+RDG+SBG+ISO on UF23::base (ndof = 4)
    _, Rb, ub = uf23_data["base"]
    f_bg_grid = np.unique(np.concatenate([np.linspace(0.0, 0.05, 26), np.linspace(0.05, 0.35, 31), np.linspace(0.35, 1.0, 27)]))
    lr255, br50 = math.radians(255.0), math.radians(50.0)
    n255 = np.array([math.cos(br50) * math.cos(lr255), math.cos(br50) * math.sin(lr255), math.sin(br50)])
    fixed_2mrs_base = []
    for mode in ("horizon", "flat"):
        m0_h, t0_h, Tcv_h = build_transfer(Rb, ub, sig_lss=0.0, mode=mode)
        lss_bins = []
        for bi in range(4):
            mb = max(1.0 + float(m0_h[bi] @ n255), 1e-6)
            lss_bins.append(((1.0 + float(t0_h[bi] @ n255)) / mb, (Tcv_h[bi] @ n255) / mb))
        for pxy in ("raw", "D-2", "D-4", "equal_L"):
            dc_ext = {**dc_base_by_proxy[pxy], "LSS_2MRS": lss_bins}
            cb = profile_chi2_const(dc_ext, obs_bins, [1, 2, 3], "BLL", f_bg_grid, ["BLL", "FSRQ", "RDG", "SBG", "LSS_2MRS"])
            cf = profile_chi2_const(dc_ext, obs_bins, [1, 2, 3], "FSRQ", f_bg_grid, ["FSRQ", "BLL", "RDG", "SBG", "LSS_2MRS"])
            fb, cm, blo, bhi = range_from_profile(f_bg_grid, cb, 2.706)
            ff, _, flo, fhi = range_from_profile(f_bg_grid, cf, 2.706)
            rec = {
                "mode": mode, "proxy": pxy, "cmin_ndof4": round(cm, 2),
                "pval_ndof4": float(f"{chi2_dist.sf(cm, 4):.4e}"),
                "BLL_best": round(fb, 4), "BLL_2p71_hi": round(bhi, 4),
                "FSRQ_best": round(ff, 4), "FSRQ_2p71_lo": round(flo, 4), "FSRQ_2p71_hi": round(fhi, 4),
            }
            fixed_2mrs_base.append(rec)
            print(f"    [+2MRS {mode:7s} {pxy:7s}] cmin={rec['cmin_ndof4']:5.2f}/4 (p={rec['pval_ndof4']:.3e}) | BLL [0,{rec['BLL_2p71_hi']:.4f}] | FSRQ [{rec['FSRQ_2p71_lo']:.3f},{rec['FSRQ_2p71_hi']:.3f}]")

    # (c) Acceptable-fit smooth d_EG background (BLL+FSRQ+d_EG, ndof=4) on UF23::base for |d_EG| <= 0.25, 0.35, 1.00
    m0_3, t0_3, Tcv_3 = base_xfer[0][1:4], base_xfer[1][1:4], base_xfer[2][1:4]
    smooth_eg_base = []
    for pxy in ("raw", "D-2", "D-4", "equal_L"):
        dc = dc_base_by_proxy[pxy]
        c0_b = np.array([dc["BLL"][bi][0] for bi in (1, 2, 3)])
        cv_b = np.array([dc["BLL"][bi][1] for bi in (1, 2, 3)])
        c0_f = np.array([dc["FSRQ"][bi][0] for bi in (1, 2, 3)])
        cv_f = np.array([dc["FSRQ"][bi][1] for bi in (1, 2, 3)])
        for dmax in (0.25, 0.35, 1.00):
            def scan_tgt(c0_t, cv_t, c0_o, cv_o):
                c2_arr = np.zeros(len(f_bg_grid))
                dnorm_arr = np.zeros(len(f_bg_grid))
                px = np.zeros(4)
                for k, ft in enumerate(f_bg_grid):
                    rem = 1.0 - ft
                    def obj(x):
                        fo = x[0]; deg = x[1:4]; fbg = max(0.0, rem - fo)
                        mb = np.maximum(1.0 + m0_3 @ deg, 1e-6)
                        c0g = (1.0 + t0_3 @ deg) / mb
                        cvg = np.einsum("bij,j->bi", Tcv_3, deg) / mb[:, None]
                        den = np.maximum(ft * c0_t + fo * c0_o + fbg * c0g, 1e-12)
                        dm = (ft * cv_t + fo * cv_o + fbg * cvg) / den[:, None]
                        r = d_obs_3 - dm
                        return float(np.einsum("bi,bij,bj->", r, inv_3, r))
                    cons = [{"type": "ineq", "fun": lambda x, _d=dmax: _d * _d - float(np.dot(x[1:4], x[1:4]))}]
                    bnds = [(0.0, rem)] + [(-dmax, dmax)] * 3
                    p0 = px.copy(); p0[0] = min(p0[0], rem)
                    nrm = np.linalg.norm(p0[1:4])
                    if nrm > dmax and nrm > 0:
                        p0[1:4] *= dmax / nrm
                    best = (1e18, p0)
                    for x0 in (p0, np.zeros(4)):
                        res = optimize.minimize(obj, x0, method="SLSQP", bounds=bnds, constraints=cons, options={"ftol": 1e-10, "maxiter": 120})
                        if res.fun < best[0]:
                            best = (float(res.fun), res.x.copy())
                    c2_arr[k] = best[0]
                    px = best[1]
                    dnorm_arr[k] = float(np.linalg.norm(px[1:4]))
                return c2_arr, dnorm_arr

            cb_eg, dn_b = scan_tgt(c0_b, cv_b, c0_f, cv_f)
            cf_eg, _ = scan_tgt(c0_f, cv_f, c0_b, cv_b)
            fb, cm, blo, bhi = range_from_profile(f_bg_grid, cb_eg, 2.706)
            ff, _, flo, fhi = range_from_profile(f_bg_grid, cf_eg, 2.706)
            im = int(np.argmin(cb_eg))
            rec = {
                "proxy": pxy, "d_eg_max": dmax, "cmin_ndof4": round(cm, 2),
                "pval_ndof4": float(f"{chi2_dist.sf(cm, 4):.4f}"),
                "BLL_best": round(fb, 4), "BLL_2p71_lo": round(blo, 4), "BLL_2p71_hi": round(bhi, 4),
                "FSRQ_best": round(ff, 4), "FSRQ_2p71_lo": round(flo, 4), "FSRQ_2p71_hi": round(fhi, 4),
                "d_eg_norm_at_best": round(float(dn_b[im]), 3),
            }
            smooth_eg_base.append(rec)
            print(f"    [+d_EG<={dmax:.2f} {pxy:7s}] cmin={rec['cmin_ndof4']:5.2f}/4 (p={rec['pval_ndof4']:.3f}) | BLL={rec['BLL_best']:.3f}[{rec['BLL_2p71_lo']:.4f},{rec['BLL_2p71_hi']:.4f}] | FSRQ={rec['FSRQ_best']:.3f}[{rec['FSRQ_2p71_lo']:.3f},{rec['FSRQ_2p71_hi']:.3f}] | |d_EG|={rec['d_eg_norm_at_best']:.2f}")

    return {"eg_only_8uf23": eg_only_8uf23, "fixed_2mrs_base": fixed_2mrs_base, "smooth_eg_base": smooth_eg_base}


def compute_class_dipoles(classes_src, src_vecs_gal, prop, K_z_table, z_tab, f_inj, E_bins, E_means,
                          R_arr, u_eg, u_gal_pix, u_eq_pix, M_op, w_norm,
                          proxy="D-4", sigma10_deg=15.0, no_gmf=False, D_meds=None, use_fullsky=False):
    d_out = {}
    for cls, srcs in classes_src.items():
        if len(srcs) == 0:
            d_out[cls] = [(1.0, np.zeros(3)) for _ in E_bins]
            continue
        wb = build_source_weights_by_bin(srcs, prop, K_z_table, z_tab, f_inj, E_bins, proxy=proxy, D_meds=D_meds, is_sbg=(cls == "SBG"))
        vecs = src_vecs_gal[cls]
        d_bins = []
        for bi in range(len(E_bins)):
            Im = render_lensing_map(vecs, wb[bi], E_means[bi], R_arr, u_eg, u_gal_pix, sigma10_deg=sigma10_deg, no_gmf=no_gmf)
            if use_fullsky:
                d_bins.append((1.0, est_dipole_fullsky(Im, u_eq_pix)))
            else:
                _, c0, cv = est_dipole_partial_coeffs(Im, M_op, w_norm)
                d_bins.append((c0, cv))
        d_out[cls] = d_bins
    return d_out


def infill_plane_catalog(base_lac, rng):
    hl = [s for s in base_lac if s["high_lat"]]
    out = list(hl)
    s10 = math.sin(math.radians(10.0))
    f_plane = s10 / (1.0 - s10)
    for grp in ("BLL", "FSRQ", "RDG"):
        g_hl = [s for s in hl if s["grp"] == grp]
        n_add = int(rng.poisson(len(g_hl) * f_plane))
        if n_add == 0 or len(g_hl) == 0:
            continue
        idxs = rng.integers(0, len(g_hl), size=n_add)
        for ii in idxs:
            src = g_hl[ii]
            gl = float(rng.uniform(0.0, 360.0))
            gb = math.degrees(math.asin(float(rng.uniform(-s10, s10))))
            veq = gal_to_eq(np.array([
                math.cos(math.radians(gb)) * math.cos(math.radians(gl)),
                math.cos(math.radians(gb)) * math.sin(math.radians(gl)),
                math.sin(math.radians(gb)),
            ]))
            ra, dec = vec_to_radec(veq)
            out.append({**src, "ra_deg": ra, "dec_deg": dec, "glon_deg": gl, "glat_deg": gb, "high_lat": 0})
    return out


# ---------------------------------------------------------------------------
# Main driver & figures
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    u_gal, u_eq, dec_deg = run_geometry_unit_tests()
    spec_data, xmax_data, dipole_rows, lac, sbg = load_data()
    obs_bins = dipole_obs_cartesian(dipole_rows)  # 0:4-8, 1:8-16, 2:16-32, 3:>=32, 4:>=8
    E_bins = [(4.0, 8.0), (8.0, 16.0), (16.0, 32.0), (32.0, 100.0)]
    E_means = [5.6, 11.2, 22.0, 44.0]

    M80, wn80 = make_dipole_operator(u_eq, auger_exposure(dec_deg, 80.0))
    M60, wn60 = make_dipole_operator(u_eq, auger_exposure(dec_deg, 60.0))

    # --- PART B: Joint Spectrum + Xmax Fit ---
    print("\n=== PART B: Joint Auger Spectrum + Xmax Fit (EPOS-LHC De Domenico+ 2013 Gumbel) ===")
    prop = up.UHECRPropagator(n_E=120, logE_min=17.8, logE_max=21.2, z_max=1.0, n_z=80, include_ebl=True)
    K_cache = {}
    fit_m0 = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, K_cache=K_cache)
    fit_m3 = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=3.0, K_cache=K_cache)
    fit_xp = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, xmax_shift=+8.0, K_cache=K_cache)
    fit_xm = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, xmax_shift=-8.0, K_cache=K_cache)
    fit_ep = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, e_scale=1.14, K_cache=K_cache)
    fit_em = fit_spectrum_xmax(spec_data, xmax_data, prop, evol_m=0.0, e_scale=0.86, K_cache=K_cache)
    for tag, ft in [("m=0 (fid)", fit_m0), ("m=3 (SFR)", fit_m3), ("Xmax+8", fit_xp), ("Xmax-8", fit_xm), ("E+14%", fit_ep), ("E-14%", fit_em)]:
        print(f"  [{tag:10s}] gamma={ft['gamma_inj']:.2f}, logR={ft['log10_R_cut']:.2f}, f_inj={[round(x,3) for x in ft['f_inj']]}, chi2={ft['chi2_tot']:.1f}/{ft['ndof']} (J={ft['chi2_J']:.1f}, Xm={ft['chi2_xm']:.1f}, Xs={ft['chi2_xs']:.1f})")
    print("  Arriving species mix (H, He, N, Si, Fe) [m=0 fid]:", {b: [round(x, 3) for x in v] for b, v in fit_m0["p_s_at_bins"].items()})

    def strip_fit(ft):
        return {k: v for k, v in ft.items() if k not in ("N_obs", "f_inj_arr")}
    with open(os.path.join(OUT_DIR, "spectrum_xmax_fit.json"), "w") as f:
        json.dump({"m0_fid": strip_fit(fit_m0), "m3_sfr": strip_fit(fit_m3), "xmax_p8": strip_fit(fit_xp), "xmax_m8": strip_fit(fit_xm), "e_p14": strip_fit(fit_ep), "e_m14": strip_fit(fit_em)}, f, indent=2)

    z_tab = np.concatenate(([0.0005, 0.001, 0.002, 0.004, 0.007], np.geomspace(0.01, 0.9, 25)))
    K_z_m0 = build_species_kernels(prop, z_tab, fit_m0["gamma_inj"], 10.0 ** fit_m0["log10_R_cut"])
    f_inj_m0 = fit_m0["f_inj_arr"]
    K_z_m3 = build_species_kernels(prop, z_tab, fit_m3["gamma_inj"], 10.0 ** fit_m3["log10_R_cut"])
    f_inj_m3 = fit_m3["f_inj_arr"]

    def split_classes(lac_list):
        cs = {
            "BLL": [s for s in lac_list if s["grp"] == "BLL"],
            "FSRQ": [s for s in lac_list if s["grp"] == "FSRQ"],
            "BLZ": [s for s in lac_list if s["grp"] in ("BLL", "FSRQ")],
            "RDG": [s for s in lac_list if s["grp"] == "RDG"],
            "ALL_AGN": [s for s in lac_list if s["grp"] in ("BLL", "FSRQ", "RDG", "BCU", "OTHER")],
            "SBG": sbg,
        }
        sv = {
            k: eq_to_gal(radec_to_vec_eq(np.array([s["ra_deg"] for s in v]), np.array([s["dec_deg"] for s in v])))
            if v else np.zeros((0, 3))
            for k, v in cs.items()
        }
        return cs, sv

    cls_raw, sv_raw = split_classes(lac)
    for g in ("BLL", "FSRQ", "RDG"):
        ds = [s["D"] for s in cls_raw[g] if math.isfinite(s["D"])]
        print(f"  Class {g:4s}: N_tot={len(cls_raw[g])}, N_dop={len(ds)}, D_med={np.median(ds):.2f} (IQR {np.percentile(ds,25):.2f}--{np.percentile(ds,75):.2f})")

    # --- PART C: Benchmark vs 2608.23107 & Class Dipole Trajectories ---
    print("\n=== PART C: Class-Specific Dipole Directions & 2608.23107 Reproduction Check ===")
    _, R_base, ueg_base = load_uf23_bin("base", 3072)
    d_2608_check = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                         R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                         proxy="raw", sigma10_deg=15.0, no_gmf=True, use_fullsky=True)
    for bi, bname in enumerate(("4-8", "8-16", "16-32", ">=32")):
        ra_a, dec_a = vec_to_radec(d_2608_check["ALL_AGN"][bi][1])
        ra_b, dec_b = vec_to_radec(d_2608_check["BLL"][bi][1])
        ra_r, dec_r = vec_to_radec(d_2608_check["RDG"][bi][1])
        print(f"  NoGMF raw full-sky [{bname:5s}]: ALL_AGN={100*np.linalg.norm(d_2608_check['ALL_AGN'][bi][1]):5.1f}% ({ra_a:5.1f},{dec_a:+5.1f}) | BLL={100*np.linalg.norm(d_2608_check['BLL'][bi][1]):5.1f}% ({ra_b:5.1f},{dec_b:+5.1f}) | RDG={100*np.linalg.norm(d_2608_check['RDG'][bi][1]):5.1f}% ({ra_r:5.1f},{dec_r:+5.1f})")

    uf23_data = {mod: load_uf23_bin(mod, 3072) for mod in UF23_MODELS}

    for px in ("raw", "D-4", "equal_L"):
        dcb = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                    R_base, ueg_base, u_gal, u_eq, M80, wn80, proxy=px, sigma10_deg=15.0)
        for bi in (1, 2, 3):
            bname = ("4-8", "8-16", "16-32", ">=32")[bi]
            parts = []
            for c in ("BLL", "FSRQ", "BLZ", "RDG", "SBG"):
                c0, cv = dcb[c][bi]
                ra_c, dec_c = vec_to_radec(cv)
                parts.append(f"{c}={100*np.linalg.norm(cv):5.1f}%(c0={c0:.2f},{ra_c:3.0f},{dec_c:+3.0f})")
            print(f"  UF23::base {px:7s} [{bname:5s}]: " + " | ".join(parts))

    c2_iso = sum(float(o["d"] @ o["inv_cov"] @ o["d"]) for o in obs_bins[1:4])
    print(f"\n  Dipole isotropic null chi2 = {c2_iso:.2f}/9 (p = {chi2_dist.sf(c2_iso, 9):.2e})")
    print(f"  Spectrum+Xmax m=0 p = {chi2_dist.sf(fit_m0['chi2_tot'], fit_m0['ndof']):.4f}, m=3 p = {chi2_dist.sf(fit_m3['chi2_tot'], fit_m3['ndof']):.4f}")

    D_meds_fid = {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}
    for cls_a in ("BLL", "FSRQ", "RDG"):
        for pxy in ("raw", "D-4"):
            wb = build_source_weights_by_bin(cls_raw[cls_a], prop, K_z_m0, z_tab, f_inj_m0, E_bins, proxy=pxy, D_meds=D_meds_fid)[1].sum(axis=1)
            ord_i = np.argsort(wb)[::-1][:4]
            tot = float(np.sum(wb))
            s_top = ", ".join(f"{cls_raw[cls_a][ii]['assoc1']}({100*wb[ii]/tot:.1f}%,D={cls_raw[cls_a][ii]['D']})" for ii in ord_i)
            print(f"  Top 8-16 EeV {cls_a:4s} {pxy:3s}: {s_top}")

    # --- PART D: Joint BLL+FSRQ+RDG+SBG+ISO Model-Conditional Delta-chi^2 Ranges ---
    print("\n=== PART D: Joint 3D Dipole Model-Conditional Profile-Delta-chi^2 Ranges ===")
    # Refined grid: 0.0005 spacing on [0, 0.02], 0.002 on [0.02, 0.10], 0.01 on [0.10, 1.0]
    f_grid = np.unique(np.concatenate([
        np.linspace(0.0, 0.02, 41),
        np.linspace(0.02, 0.10, 41),
        np.linspace(0.10, 1.0, 91),
    ]))
    sweep_rows = []
    dc_base_by_proxy = {}
    residuals_base = {}
    gmf_configs = [("no_GMF", True)] + [(m, False) for m in UF23_MODELS]

    for gname, nogmf in gmf_configs:
        R_g, u_g = (R_base, ueg_base) if nogmf else (uf23_data[gname][1], uf23_data[gname][2])
        for proxy in ("raw", "D-2", "D-4", "equal_L"):
            dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                       R_g, u_g, u_gal, u_eq, M80, wn80,
                                       proxy=proxy, sigma10_deg=15.0, no_gmf=nogmf)
            if gname == "base":
                dc_base_by_proxy[proxy] = dc

            row = {"gmf": gname, "proxy": proxy, "sigma10_deg": 15.0}

            # 1) Primary joint 4-component model: BLL + FSRQ + RDG + SBG + ISO (ndof = 9 - 4 = 5)
            cb_j, nu_j = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"], return_nuisance=True)
            cf_j = profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"])
            csum_j = profile_sum_bll_fsrq(dc, obs_bins, [1, 2, 3], f_grid)

            imin_j = int(np.argmin(cb_j))
            cmin_j = float(cb_j[imin_j])
            ndof_j = 5  # 9 Cartesian dipole components - 4 free class fractions
            pval_j = float(chi2_dist.sf(cmin_j, ndof_j))
            scale_j = max(1.0, cmin_j / ndof_j)
            row["joint_cmin"] = round(cmin_j, 2)
            row["joint_ndof"] = ndof_j
            row["joint_pval"] = float(f"{pval_j:.3e}")
            row["joint_scale_factor"] = round(scale_j, 3)
            row["joint_best_BLL"] = round(float(f_grid[imin_j]), 4)
            row["joint_best_FSRQ"] = round(float(nu_j[imin_j, 0]), 4)
            row["joint_best_RDG"] = round(float(nu_j[imin_j, 1]), 4)
            row["joint_best_SBG"] = round(float(nu_j[imin_j, 2]), 4)

            if gname == "base":
                fd_b = {"BLL": float(f_grid[imin_j]), "FSRQ": float(nu_j[imin_j, 0]),
                        "RDG": float(nu_j[imin_j, 1]), "SBG": float(nu_j[imin_j, 2])}
                res_list = []
                for bi in (1, 2, 3):
                    dm = _mix_dipole(dc, bi, fd_b)
                    rv = obs_bins[bi]["d"] - dm
                    c2b = float(rv @ obs_bins[bi]["inv_cov"] @ rv)
                    ra_r, dec_r = vec_to_radec(rv) if np.linalg.norm(rv) > 1e-12 else (0.0, 0.0)
                    res_list.append({
                        "bin": obs_bins[bi]["bin"],
                        "obs_pct": [round(100 * x, 2) for x in obs_bins[bi]["d"]],
                        "mod_pct": [round(100 * x, 2) for x in dm],
                        "res_pct": [round(100 * x, 2) for x in rv],
                        "res_amp_pct": round(100 * float(np.linalg.norm(rv)), 2),
                        "res_ra": round(ra_r, 1),
                        "res_dec": round(dec_r, 1),
                        "bin_chi2": round(c2b, 2),
                    })
                residuals_base[proxy] = res_list

            for lbl, prof in [("BLL_joint", cb_j), ("FSRQ_joint", cf_j), ("BLZ_free", csum_j)]:
                fb, cm, lo27, hi27 = range_from_profile(f_grid, prof, 2.706)
                _, _, lo38, hi38 = range_from_profile(f_grid, prof, 3.841)
                _, _, losc, hisc = range_from_profile(f_grid, prof, 2.706 * max(1.0, cm / ndof_j))
                row[f"{lbl}_best"] = round(fb, 4)
                row[f"{lbl}_dchi2_2p71_lo"] = round(lo27, 4)
                row[f"{lbl}_dchi2_2p71_hi"] = round(hi27, 4)
                row[f"{lbl}_dchi2_3p84_lo"] = round(lo38, 4)
                row[f"{lbl}_dchi2_3p84_hi"] = round(hi38, 4)
                row[f"{lbl}_dchi2_scaled_lo"] = round(losc, 4)
                row[f"{lbl}_dchi2_scaled_hi"] = round(hisc, 4)

            # 2) Comparison models: other blazar fixed to 0 (BLL_no_fsrq, FSRQ_no_bll), pooled BLZ, and iso-only
            for lbl, tgt, acts in [
                ("BLL_no_fsrq", "BLL", ["BLL", "RDG", "SBG"]),
                ("FSRQ_no_bll", "FSRQ", ["FSRQ", "RDG", "SBG"]),
                ("BLZ_pooled", "BLZ", ["BLZ", "RDG", "SBG"]),
                ("BLL_iso", "BLL", ["BLL"]),
                ("FSRQ_iso", "FSRQ", ["FSRQ"]),
            ]:
                c2 = profile_chi2_const(dc, obs_bins, [1, 2, 3], tgt, f_grid, acts)
                nd_m = 9 - len(acts)
                fb, cm, lo27, hi27 = range_from_profile(f_grid, c2, 2.706)
                _, _, _, hi38 = range_from_profile(f_grid, c2, 3.841)
                _, _, _, hisc = range_from_profile(f_grid, c2, 2.706 * max(1.0, cm / nd_m))
                row[f"{lbl}_best"] = round(fb, 4)
                row[f"{lbl}_cmin"] = round(cm, 2)
                row[f"{lbl}_ndof"] = nd_m
                row[f"{lbl}_pval"] = float(f"{chi2_dist.sf(cm, nd_m):.3e}")
                row[f"{lbl}_dchi2_2p71_lo"] = round(lo27, 4)
                row[f"{lbl}_dchi2_2p71_hi"] = round(hi27, 4)
                row[f"{lbl}_dchi2_3p84_hi"] = round(hi38, 4)
                row[f"{lbl}_dchi2_scaled_hi"] = round(hisc, 4)

            # 3) All-4-bin (4-100 EeV, ndof = 12 - 4 = 8) joint cross-check
            cb4 = profile_chi2_const(dc, obs_bins, [0, 1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"])
            cf4 = profile_chi2_const(dc, obs_bins, [0, 1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"])
            _, cm4, lo_b4, hi_b4 = range_from_profile(f_grid, cb4, 2.706)
            fb_f4, _, lo_f4, hi_f4 = range_from_profile(f_grid, cf4, 2.706)
            row["joint_4bin_cmin"] = round(cm4, 2)
            row["joint_4bin_ndof"] = 8
            row["joint_4bin_pval"] = float(f"{chi2_dist.sf(cm4, 8):.3e}")
            row["BLL_4bin_joint_2p71_hi"] = round(hi_b4, 4)
            row["FSRQ_4bin_joint_2p71_lo"] = round(lo_f4, 4)
            row["FSRQ_4bin_joint_2p71_hi"] = round(hi_f4, 4)

            # 4) Pure RDG+SBG+ISO baseline chi2 (f_BLL = f_FSRQ = 0)
            c2_0 = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", np.array([0.0]), ["BLL", "RDG", "SBG"])
            row["no_blazar_chi2_ge8"] = round(float(c2_0[0]), 2)
            sweep_rows.append(row)

    print("  --- Primary Joint Model (BLL+FSRQ+RDG+SBG+ISO, sigma10=15 deg, E>=8 EeV, ndof=5) ---")
    for proxy in ("raw", "D-2", "D-4", "equal_L"):
        sub = [r for r in sweep_rows if r["proxy"] == proxy and r["gmf"] != "no_GMF"]
        ng = [r for r in sweep_rows if r["proxy"] == proxy and r["gmf"] == "no_GMF"][0]
        bs = [r for r in sub if r["gmf"] == "base"][0]
        bll_hi = (min(r["BLL_joint_dchi2_2p71_hi"] for r in sub), max(r["BLL_joint_dchi2_2p71_hi"] for r in sub))
        bll_38 = (min(r["BLL_joint_dchi2_3p84_hi"] for r in sub), max(r["BLL_joint_dchi2_3p84_hi"] for r in sub))
        bll_sc = (min(r["BLL_joint_dchi2_scaled_hi"] for r in sub), max(r["BLL_joint_dchi2_scaled_hi"] for r in sub))
        bll_nf = (min(r["BLL_no_fsrq_dchi2_2p71_hi"] for r in sub), max(r["BLL_no_fsrq_dchi2_2p71_hi"] for r in sub))
        fsr_lo = (min(r["FSRQ_joint_dchi2_2p71_lo"] for r in sub), max(r["FSRQ_joint_dchi2_2p71_lo"] for r in sub))
        fsr_hi = (min(r["FSRQ_joint_dchi2_2p71_hi"] for r in sub), max(r["FSRQ_joint_dchi2_2p71_hi"] for r in sub))
        fsr_sc = (min(r["FSRQ_joint_dchi2_scaled_hi"] for r in sub), max(r["FSRQ_joint_dchi2_scaled_hi"] for r in sub))
        sum_hi = (min(r["BLZ_free_dchi2_2p71_hi"] for r in sub), max(r["BLZ_free_dchi2_2p71_hi"] for r in sub))
        blz_hi = (min(r["BLZ_pooled_dchi2_2p71_hi"] for r in sub), max(r["BLZ_pooled_dchi2_2p71_hi"] for r in sub))
        cm_rng = (min(r["joint_cmin"] for r in sub), max(r["joint_cmin"] for r in sub))
        pv_rng = (min(r["joint_pval"] for r in sub), max(r["joint_pval"] for r in sub))
        print(f"  {proxy:7s} | UF23 joint cmin=[{cm_rng[0]:.2f},{cm_rng[1]:.2f}]/5 (p=[{pv_rng[0]:.2e},{pv_rng[1]:.2e}])")
        print(f"    BLL  (FSRQ free): 2.71 hi=[{bll_hi[0]:.4f},{bll_hi[1]:.4f}] (base {bs['BLL_joint_dchi2_2p71_hi']:.4f}, noGMF {ng['BLL_joint_dchi2_2p71_hi']:.4f}) | 3.84=[{bll_38[0]:.4f},{bll_38[1]:.4f}] | scaled=[{bll_sc[0]:.4f},{bll_sc[1]:.4f}] | (FSRQ=0: [{bll_nf[0]:.4f},{bll_nf[1]:.4f}])")
        print(f"    FSRQ (BLL  free): 2.71 lo=[{fsr_lo[0]:.4f},{fsr_lo[1]:.4f}] hi=[{fsr_hi[0]:.4f},{fsr_hi[1]:.4f}] (base [{bs['FSRQ_joint_dchi2_2p71_lo']:.4f},{bs['FSRQ_joint_dchi2_2p71_hi']:.4f}]) | scaled hi=[{fsr_sc[0]:.4f},{fsr_sc[1]:.4f}]")
        print(f"    BLZ_free(B+F) hi=[{sum_hi[0]:.4f},{sum_hi[1]:.4f}] vs pooled BLZ hi=[{blz_hi[0]:.4f},{blz_hi[1]:.4f}] | base 4-bin: BLL<={bs['BLL_4bin_joint_2p71_hi']:.4f}, FSRQ=[{bs['FSRQ_4bin_joint_2p71_lo']:.4f},{bs['FSRQ_4bin_joint_2p71_hi']:.4f}] (cmin={bs['joint_4bin_cmin']:.2f}/8)")

    with open(os.path.join(OUT_DIR, "uf23_doppler_sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sweep_rows[0].keys()))
        w.writeheader()
        w.writerows(sweep_rows)

    # --- Sensitivity Sweeps (all using joint BLL+FSRQ+RDG+SBG+ISO) ---
    print("\n  --- Sensitivity Sweeps (joint BLL+FSRQ+RDG+SBG+ISO on UF23::base) ---")
    sens = {"residuals_base_sig15": residuals_base}

    sig_rows = []
    for sig10 in (5.0, 15.0, 25.0, 40.0, 60.0):
        for proxy in ("raw", "D-2", "D-4", "equal_L"):
            dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                       R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                       proxy=proxy, sigma10_deg=sig10, no_gmf=False)
            cb = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"])
            cf = profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"])
            fb, cm, blo, bhi = range_from_profile(f_grid, cb, 2.706)
            ff, _, flo, fhi = range_from_profile(f_grid, cf, 2.706)
            sig_rows.append({
                "sigma10_deg": sig10, "proxy": proxy,
                "BLL_best": round(fb, 4), "BLL_dchi2_2p71_lo": round(blo, 4), "BLL_dchi2_2p71_hi": round(bhi, 4),
                "FSRQ_best": round(ff, 4), "FSRQ_dchi2_2p71_lo": round(flo, 4), "FSRQ_dchi2_2p71_hi": round(fhi, 4),
                "joint_cmin": round(cm, 2), "joint_pval_ndof5": float(f"{chi2_dist.sf(cm, 5):.3e}"),
            })
            if proxy in ("raw", "D-4", "equal_L"):
                print(f"    sig10={sig10:4.0f} deg, {proxy:7s}: BLL [{blo:.4f},{bhi:.4f}] (best {fb:.3f}), FSRQ [{flo:.3f},{fhi:.3f}] (best {ff:.3f}), cmin={cm:.2f}/5 (p={chi2_dist.sf(cm,5):.2e})")
    sens["sigma10_sweep"] = sig_rows

    # Check best chi2 across ALL 8 UF23 at sig10=40, 60 (to document goodness-of-fit even at large turbulence)
    sig_all_uf23 = []
    for sig10 in (40.0, 60.0):
        for proxy in ("raw", "D-4", "equal_L"):
            cmins_m = {}
            for m in UF23_MODELS:
                dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                           uf23_data[m][1], uf23_data[m][2], u_gal, u_eq, M80, wn80,
                                           proxy=proxy, sigma10_deg=sig10, no_gmf=False)
                cb = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", np.linspace(0.0, 1.0, 21), ["BLL", "FSRQ", "RDG", "SBG"])
                cmins_m[m] = round(float(np.min(cb)), 2)
            cmin_best = min(cmins_m.values())
            sig_all_uf23.append({
                "sigma10_deg": sig10, "proxy": proxy,
                "min_cmin_8uf23": cmin_best,
                "pval_ndof5": float(f"{chi2_dist.sf(cmin_best, 5):.3e}"),
                "pval_ndof4_if_sig_tuned": float(f"{chi2_dist.sf(cmin_best, 4):.3e}"),
                "by_model": cmins_m,
            })
    sens["sigma10_large_gof_8uf23"] = sig_all_uf23

    # Class-median Doppler factor sweep (unmatched faint sources, joint model)
    dmed_rows = []
    for lbl, dm in [
        ("low(4,10,1.0)", {"BLL": 4.0, "FSRQ": 10.0, "RDG": 1.0, "BCU": 5.0, "OTHER": 3.0}),
        ("mid(6,15,1.5)", {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}),
        ("hi(10,20,2.5)", {"BLL": 10.0, "FSRQ": 20.0, "RDG": 2.5, "BCU": 12.0, "OTHER": 7.0}),
    ]:
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                   proxy="D-4", sigma10_deg=15.0, D_meds=dm)
        _, cm, _, bhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"]), 2.706)
        _, _, flo, fhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"]), 2.706)
        dmed_rows.append({"preset": lbl, "BLL_dchi2_2p71_hi": round(bhi, 4), "FSRQ_dchi2_2p71_lo": round(flo, 4), "FSRQ_dchi2_2p71_hi": round(fhi, 4), "joint_cmin": round(cm, 2)})
        print(f"    D_med {lbl:14s}: BLL [0,{bhi:.4f}], FSRQ [{flo:.3f},{fhi:.3f}] (cmin={cm:.2f})")
    sens["d_med_sweep"] = dmed_rows

    # Composition (m=3 SFR) + Auger vertical-only theta_max=60 deg + Source ablations (joint model)
    abl_rows = []
    for tag, l_sub, kz, fi, Mop, wop, pxy in [
        ("baseline(base,D-4)", lac, K_z_m0, f_inj_m0, M80, wn80, "D-4"),
        ("m=3_SFR_comp", lac, K_z_m3, f_inj_m3, M80, wn80, "D-4"),
        ("Auger_60deg_vert", lac, K_z_m0, f_inj_m0, M60, wn60, "D-4"),
        ("no_Mkn421(D-4)", [s for s in lac if "421" not in s["assoc1"]], K_z_m0, f_inj_m0, M80, wn80, "D-4"),
        ("no_Mkn421(raw)", [s for s in lac if "421" not in s["assoc1"]], K_z_m0, f_inj_m0, M80, wn80, "raw"),
        ("no_CenA(D-4)", [s for s in lac if s["assoc1"] not in ("Cen A", "CenA", "NGC 5128")], K_z_m0, f_inj_m0, M80, wn80, "D-4"),
        ("no_AT20G_J0710(D-4)", [s for s in lac if "071043" not in s["assoc1"]], K_z_m0, f_inj_m0, M80, wn80, "D-4"),
        ("no_AT20G_J0710(raw)", [s for s in lac if "071043" not in s["assoc1"]], K_z_m0, f_inj_m0, M80, wn80, "raw"),
        ("no_Mkn421_no_CenA", [s for s in lac if "421" not in s["assoc1"] and s["assoc1"] not in ("Cen A", "CenA", "NGC 5128")], K_z_m0, f_inj_m0, M80, wn80, "D-4"),
    ]:
        cs, sv = split_classes(l_sub)
        dc = compute_class_dipoles(cs, sv, prop, kz, z_tab, fi, E_bins, E_means,
                                   R_base, ueg_base, u_gal, u_eq, Mop, wop, proxy=pxy, sigma10_deg=15.0)
        fb, cm, blo, bhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"]), 2.706)
        ff, _, flo, fhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"]), 2.706)
        _, cm_nf, _, bhi_nf = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
        abl_rows.append({
            "case": tag, "BLL_best": round(fb, 4), "BLL_dchi2_2p71_hi": round(bhi, 4),
            "FSRQ_best": round(ff, 4), "FSRQ_dchi2_2p71_lo": round(flo, 4), "FSRQ_dchi2_2p71_hi": round(fhi, 4),
            "joint_cmin": round(cm, 2), "no_fsrq_cmin": round(cm_nf, 2), "BLL_no_fsrq_2p71_hi": round(bhi_nf, 4),
        })
        print(f"    [{tag:20s}]: BLL [0,{bhi:.4f}], FSRQ {ff:.3f}[{flo:.3f},{fhi:.3f}], joint_cmin={cm:.2f} (FSRQ=0 cmin={cm_nf:.2f})")
    sens["ablations"] = abl_rows

    # Per-bin model-conditional Delta-chi^2 ranges (joint BLL+FSRQ+RDG+SBG+ISO)
    print("\n  --- Per-bin Delta-chi^2 <= 2.71 ranges (base, sigma10=15 deg, joint BLL+FSRQ+RDG+SBG+ISO) ---")
    per_bin_rows = []
    for proxy in ("raw", "D-2", "D-4", "equal_L"):
        dc = dc_base_by_proxy[proxy]
        for bi, bname in enumerate(("4-8", "8-16", "16-32", ">=32")):
            fb, cm, blo, bhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"]), 2.706)
            ff, _, flo, fhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"]), 2.706)
            fr, _, rlo, rhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "RDG", f_grid, ["RDG", "BLL", "FSRQ", "SBG"]), 2.706)
            fa, cma, alo, ahi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "ALL_AGN", f_grid, ["ALL_AGN", "SBG"]), 2.706)
            per_bin_rows.append({
                "proxy": proxy, "bin": bname, "joint_bin_cmin": round(cm, 2),
                "BLL_best": round(fb, 4), "BLL_2p71_lo": round(blo, 4), "BLL_2p71_hi": round(bhi, 4),
                "FSRQ_best": round(ff, 4), "FSRQ_2p71_lo": round(flo, 4), "FSRQ_2p71_hi": round(fhi, 4),
                "RDG_best": round(fr, 4), "RDG_2p71_lo": round(rlo, 4), "RDG_2p71_hi": round(rhi, 4),
                "ALL_AGN_best": round(fa, 4), "ALL_AGN_2p71_hi": round(ahi, 4),
            })
            if proxy in ("raw", "D-4", "equal_L"):
                print(f"    {proxy:7s} [{bname:5s}] cmin={cm:5.2f}: BLL={fb:.3f}[{blo:.3f},{bhi:.3f}] | FSRQ={ff:.3f}[{flo:.3f},{fhi:.3f}] | RDG={fr:.3f}[{rlo:.3f},{rhi:.3f}]")
    sens["per_bin"] = per_bin_rows

    # Galactic-plane infilling MC convergence (10, 50, 200 trials; base, D-4, joint model)
    print("\n  --- Galactic-Plane |b|<10 deg Infilling MC Convergence (base, D-4, sig10=15, joint) ---")
    infill_conv = []
    for nmc in (10, 50, 200):
        rng = np.random.default_rng(1000 + nmc)
        ulb_l, ulf_l = [], []
        for _ in range(nmc):
            linf = infill_plane_catalog(lac, rng)
            cs, sv = split_classes(linf)
            dc = compute_class_dipoles(cs, sv, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                       R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                       proxy="D-4", sigma10_deg=15.0)
            _, _, _, bhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"]), 2.706)
            _, _, _, fhi = range_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"]), 2.706)
            ulb_l.append(bhi)
            ulf_l.append(fhi)
        rec = {
            "N_mc": nmc,
            "BLL_2p71_hi_med": round(float(np.median(ulb_l)), 4),
            "BLL_2p71_hi_p16": round(float(np.percentile(ulb_l, 16)), 4),
            "BLL_2p71_hi_p84": round(float(np.percentile(ulb_l, 84)), 4),
            "FSRQ_2p71_hi_med": round(float(np.median(ulf_l)), 4),
            "FSRQ_2p71_hi_p16": round(float(np.percentile(ulf_l, 16)), 4),
            "FSRQ_2p71_hi_p84": round(float(np.percentile(ulf_l, 84)), 4),
        }
        infill_conv.append(rec)
        print(f"    N_mc={nmc:3d}: BLL hi={rec['BLL_2p71_hi_med']:.4f} [{rec['BLL_2p71_hi_p16']:.4f},{rec['BLL_2p71_hi_p84']:.4f}] | FSRQ hi={rec['FSRQ_2p71_hi_med']:.4f} [{rec['FSRQ_2p71_hi_p16']:.4f},{rec['FSRQ_2p71_hi_p84']:.4f}]")
    sens["infill_mc_convergence"] = infill_conv

    # Angular resolution convergence check (N_pix = 768, 3072, 12288 on UF23::base, joint)
    print("\n  --- Angular-Resolution Convergence (N_pix = 768, 3072, 12288; base, D-4, joint) ---")
    npix_conv = []
    for npix in (768, 3072, 12288):
        bp = os.path.join(TMP_DIR, f"uf23_base_{npix}.bin")
        if not os.path.exists(bp):
            continue
        ug_p = fib_sphere(npix)
        ue_p = gal_to_eq(ug_p)
        dc_p = np.degrees(np.arcsin(np.clip(ue_p[:, 2], -1.0, 1.0)))
        Mp, wp = make_dipole_operator(ue_p, auger_exposure(dc_p, 80.0))
        _, Rp, uegp = load_uf23_bin("base", npix)
        dcp = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                    Rp, uegp, ug_p, ue_p, Mp, wp, proxy="D-4", sigma10_deg=15.0)
        _, _, _, bhi = range_from_profile(f_grid, profile_chi2_const(dcp, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"]), 2.706)
        _, _, _, fhi = range_from_profile(f_grid, profile_chi2_const(dcp, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"]), 2.706)
        npix_conv.append({
            "N_pix": npix, "BLL_dchi2_2p71_hi": round(bhi, 4), "FSRQ_dchi2_2p71_hi": round(fhi, 4),
            "c0_BLL_16_32": float(dcp["BLL"][2][0]), "c_BLL_16_32": [float(x) for x in dcp["BLL"][2][1]],
            "c0_RDG_16_32": float(dcp["RDG"][2][0]), "c_RDG_16_32": [float(x) for x in dcp["RDG"][2][1]],
        })
        print(f"    N_pix={npix:5d}: BLL hi={bhi:.4f}, FSRQ hi={fhi:.4f}, |c_BLL|(16-32)={100*np.linalg.norm(dcp['BLL'][2][1]):.2f}%(c0={dcp['BLL'][2][0]:.3f}), |c_RDG|(16-32)={100*np.linalg.norm(dcp['RDG'][2][1]):.2f}%(c0={dcp['RDG'][2][0]:.3f})")
    sens["npix_convergence"] = npix_conv

    # Monte Carlo coverage under misspecification (quantitative justification for Delta-chi^2 framing)
    print("\n  --- Monte Carlo Coverage Diagnostic Under Misspecification (UF23::base, N_toy=500) ---")
    sens["coverage_under_misspecification"] = run_coverage_diagnostic(dc_base_by_proxy, obs_bins, f_grid, n_toy=500, seed=42)

    # Background-extension diagnostic: fixed 2MRS vs smooth UF23-deflected extragalactic dipole d_EG
    print("\n  --- Extragalactic Background Extension Diagnostic (2MRS & smooth UF23-deflected d_EG) ---")
    sens["background_extension_diagnostic"] = run_background_extension_diagnostic(
        prop, f_inj_m0, fit_m0["gamma_inj"], fit_m0["log10_R_cut"], E_bins, E_means,
        uf23_data, dc_base_by_proxy, obs_bins, u_gal, M80, wn80,
    )

    # Store dipole directions across all 8 UF23 models at D-4, sig10=15 for fig2
    fig_dipoles = {
        "auger": [{"bin": o["bin"], "ra": o["ra"], "dec": o["dec"], "amp_pct": 100 * o["d_amp"], "d": (100 * o["d"]).tolist()} for o in obs_bins[:4]],
        "models": {},
    }
    for gname, nogmf in gmf_configs:
        R_g, u_g = (R_base, ueg_base) if nogmf else (uf23_data[gname][1], uf23_data[gname][2])
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_g, u_g, u_gal, u_eq, M80, wn80,
                                   proxy="D-4", sigma10_deg=15.0, no_gmf=nogmf)
        fig_dipoles["models"][gname] = {
            c: [{"ra": vec_to_radec(cv)[0], "dec": vec_to_radec(cv)[1], "c0": float(c0), "c_amp_pct": 100 * float(np.linalg.norm(cv))} for c0, cv in vl]
            for c, vl in dc.items() if c in ("BLL", "FSRQ", "RDG", "SBG")
        }

    with open(os.path.join(OUT_DIR, "sensitivities_and_bounds.json"), "w") as f:
        json.dump(sens, f, indent=2)
    with open(os.path.join(OUT_DIR, "dipole_trajectories.json"), "w") as f:
        json.dump(fig_dipoles, f, indent=2)

    # --- PART E: Generate 4 Publication Figures ---
    plt.rcParams.update({"font.size": 10, "figure.dpi": 160, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Joint Auger Spectrum + Xmax Moments Fit
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.2))
    E_d = np.array([10.0 ** r["log10_E_eV"] for r in spec_data if math.isfinite(r["J"])])
    J_d = np.array([r["J"] for r in spec_data if math.isfinite(r["J"])])
    sJ_d = 0.5 * (np.array([r["sigma_p"] for r in spec_data if math.isfinite(r["J"])]) + np.array([r["sigma_m"] for r in spec_data if math.isfinite(r["J"])]))
    sc_d = E_d ** 3
    ax1.errorbar(E_d / 1e18, J_d * sc_d / 1e37, yerr=sJ_d * sc_d / 1e37, fmt="ko", ms=4, capsize=2, label="Auger (2008.06486)")
    ax1.plot(np.array(fit_m0["E_sp"]) / 1e18, np.array(fit_m0["J_mod"]) * (np.array(fit_m0["E_sp"]) ** 3) / 1e37, "C0-", lw=2, label=f"m=0: γ={fit_m0['gamma_inj']:.2f}, logR={fit_m0['log10_R_cut']:.2f}")
    ax1.plot(np.array(fit_m3["E_sp"]) / 1e18, np.array(fit_m3["J_mod"]) * (np.array(fit_m3["E_sp"]) ** 3) / 1e37, "C1--", lw=1.6, label=f"m=3: γ={fit_m3['gamma_inj']:.2f}, logR={fit_m3['log10_R_cut']:.2f}")
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlabel("Energy $E$ [EeV]")
    ax1.set_ylabel(r"$E^3 J(E)$ [$10^{37}$ eV$^2$ km$^{-2}$ sr$^{-1}$ yr$^{-1}$]")
    ax1.set_title("Auger Spectrum Fit")
    ax1.legend(fontsize=7.5)

    lx_d = np.array([r["mean_log10_E"] for r in xmax_data if r["mean_log10_E"] >= 18.4])
    xm_d = np.array([r["Xmax_mean"] for r in xmax_data if r["mean_log10_E"] >= 18.4])
    sxm = np.array([r["Xmax_stat"] for r in xmax_data if r["mean_log10_E"] >= 18.4])
    xs_d = np.array([r["Xmax_sig"] for r in xmax_data if r["mean_log10_E"] >= 18.4])
    sxs = np.array([r["sig_stat"] for r in xmax_data if r["mean_log10_E"] >= 18.4])
    ax2.errorbar(lx_d, xm_d, yerr=sxm, fmt="ko", ms=4, capsize=2, label="Auger (1409.4809)")
    ax2.plot(fit_m0["lE_xm"], fit_m0["xm_mod"], "C0-o", ms=3, lw=1.8, label="m=0 fit (EPOS-LHC)")
    ax2.plot(fit_m3["lE_xm"], fit_m3["xm_mod"], "C1--", lw=1.5, label="m=3 fit (EPOS-LHC)")
    le_ref = np.linspace(18.4, 19.7, 30)
    ax2.plot(le_ref, up.xmax_moments_epos_lhc(10**le_ref, 1)[0], "r:", lw=1, label="pure p")
    ax2.plot(le_ref, up.xmax_moments_epos_lhc(10**le_ref, 56)[0], "b:", lw=1, label="pure Fe")
    ax2.set_xlabel(r"$\log_{10}(E/\mathrm{eV})$")
    ax2.set_ylabel(r"$\langle X_{\max}\rangle$ [g cm$^{-2}$]")
    ax2.set_title(r"Mean Depth $\langle X_{\max}\rangle$")
    ax2.legend(fontsize=7.5)

    ax3.errorbar(lx_d, xs_d, yerr=sxs, fmt="ko", ms=4, capsize=2, label="Auger (1409.4809)")
    ax3.plot(fit_m0["lE_xm"], fit_m0["xs_mod"], "C0-o", ms=3, lw=1.8, label="m=0 fit")
    ax3.plot(fit_m3["lE_xm"], fit_m3["xs_mod"], "C1--", lw=1.5, label="m=3 fit")
    ax3.plot(le_ref, up.xmax_moments_epos_lhc(10**le_ref, 1)[1], "r:", lw=1)
    ax3.plot(le_ref, up.xmax_moments_epos_lhc(10**le_ref, 56)[1], "b:", lw=1)
    ax3.set_xlabel(r"$\log_{10}(E/\mathrm{eV})$")
    ax3.set_ylabel(r"$\sigma(X_{\max})$ [g cm$^{-2}$]")
    ax3.set_title(r"Shower-to-Shower $\sigma(X_{\max})$")
    ax3.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_spectrum_xmax_fit.png"))
    plt.close(fig)

    # Fig 2: Equatorial dipole sky projection (16-32 EeV) across 8 UF23 models vs Auger 19-yr
    fig = plt.figure(figsize=(11.0, 5.2))
    ax = fig.add_subplot(111, projection="aitoff")
    def wrap_ra(ra_deg):
        return -np.radians((ra_deg + 180.0) % 360.0 - 180.0)
    for bi, (lbl, col, dx, dy) in enumerate([("4–8", "0.5", -0.05, -0.10), ("8–16", "k", 0.05, 0.06), ("16–32", "k", 0.06, 0.05), ("≥32", "k", -0.10, 0.06)]):
        o = obs_bins[bi]
        ax.scatter(wrap_ra(o["ra"]), math.radians(o["dec"]), s=60 + 25 * bi, marker="*", c=col, zorder=10,
                   label="Auger 19-yr (8–16, 16–32, ≥32 EeV)" if bi == 1 else None)
        ax.text(wrap_ra(o["ra"]) + dx, math.radians(o["dec"]) + dy, lbl, fontsize=7.5, color=col)
    for cls, col, mk in [("BLL", "C0", "o"), ("FSRQ", "C3", "s"), ("RDG", "C2", "^"), ("SBG", "C4", "D")]:
        ras_u = [fig_dipoles["models"][m][cls][2]["ra"] for m in UF23_MODELS]
        decs_u = [fig_dipoles["models"][m][cls][2]["dec"] for m in UF23_MODELS]
        ax.scatter([wrap_ra(r) for r in ras_u], [math.radians(d) for d in decs_u], s=28, c=col, marker=mk, alpha=0.85, label=f"{cls} (8 UF23, 16–32 EeV)")
        rn = fig_dipoles["models"]["no_GMF"][cls][2]["ra"]
        dn = fig_dipoles["models"]["no_GMF"][cls][2]["dec"]
        ax.scatter(wrap_ra(rn), math.radians(dn), s=55, facecolors="none", edgecolors=col, linewidths=1.5, marker=mk)
    for nm, ra_s, dec_s in [("Mkn 421", 166.1, 38.2), ("Cen A", 201.4, -43.0), ("NGC 253", 11.9, -25.3)]:
        ax.scatter(wrap_ra(ra_s), math.radians(dec_s), s=35, marker="x", c="gray", alpha=0.8)
        ax.text(wrap_ra(ra_s) - 0.05, math.radians(dec_s) - 0.08, nm, fontsize=7, color="0.35")
    ax.grid(True, alpha=0.35)
    ax.set_title(r"Predicted Dipole Directions Across All 8 UF23 Models ($\mathcal{D}^{-4}F_\gamma$, $\sigma_{10}=15^\circ$; open = no GMF)", pad=12)
    ax.legend(fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, -0.18), ncol=3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_dipole_sky_uf23.png"), bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Joint Profile-Delta-chi^2 curves for f_BLL & f_FSRQ (UF23::base, E>=8 EeV, BOTH free)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for proxy, ls, col in [("raw", ":", "C3"), ("D-2", "--", "C1"), ("D-4", "-", "C0"), ("equal_L", "-.", "C2")]:
        dc = dc_base_by_proxy[proxy]
        cb = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "FSRQ", "RDG", "SBG"])
        cf = profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "BLL", "RDG", "SBG"])
        ax1.plot(f_grid, cb - np.min(cb), ls=ls, color=col, lw=1.9, label=f"{proxy} (χ²_min={np.min(cb):.1f}/5)")
        ax2.plot(f_grid, cf - np.min(cf), ls=ls, color=col, lw=1.9, label=f"{proxy} (χ²_min={np.min(cf):.1f}/5)")
    for ax, ttl in [
        (ax1, r"Aligned BL Lac Fraction $f_{\rm BLL}$ (FSRQ+RDG+SBG free)"),
        (ax2, r"Aligned FSRQ Fraction $f_{\rm FSRQ}$ (BLL+RDG+SBG free)"),
    ]:
        ax.axhline(2.706, color="k", ls="--", lw=1.0, label=r"Model-cond. $\Delta\chi^2=2.71$")
        ax.axhline(3.841, color="gray", ls=":", lw=1.0, label=r"Model-cond. $\Delta\chi^2=3.84$")
        ax.set_xlim(0, 1.0); ax.set_ylim(0, 18)
        ax.set_xlabel("Observed Auger event fraction ($E\\geq 8$ EeV)")
        ax.set_ylabel(r"Profile $\Delta\chi^2$ (rejected fit; not CL)")
        ax.set_title(ttl)
        ax.legend(fontsize=7.2, loc="upper right")
    ax1.set_xlim(0, 0.15)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_profile_likelihood_bounds.png"))
    plt.close(fig)

    # Fig 4: Model-conditional Delta-chi^2=2.71 & scaled ranges across 8 UF23 models + per-bin
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7))
    proxies = ["raw", "D-2", "D-4", "equal_L"]
    xp = np.arange(len(proxies))
    for off, tgt, col, lbl in [(-0.18, "BLL_joint", "C0", "BL Lac (FSRQ free)"), (+0.18, "FSRQ_joint", "C3", "FSRQ (BLL free)")]:
        lo_u, hi_u, bs_u, ng_u, hi_sc = [], [], [], [], []
        for p in proxies:
            sub = [r for r in sweep_rows if r["proxy"] == p and r["gmf"] != "no_GMF"]
            ng_u.append([r for r in sweep_rows if r["proxy"] == p and r["gmf"] == "no_GMF"][0][f"{tgt}_dchi2_2p71_hi"])
            bs_u.append([r for r in sub if r["gmf"] == "base"][0][f"{tgt}_dchi2_2p71_hi"])
            lo_u.append(min(r[f"{tgt}_dchi2_2p71_hi"] for r in sub))
            hi_u.append(max(r[f"{tgt}_dchi2_2p71_hi"] for r in sub))
            hi_sc.append(max(r[f"{tgt}_dchi2_scaled_hi"] for r in sub))
        ax1.vlines(xp + off, lo_u, hi_u, color=col, lw=6, alpha=0.35, label=f"{lbl} $\\Delta\\chi^2=2.71$ (8 UF23)")
        ax1.scatter(xp + off, bs_u, color=col, s=42, zorder=5)
        ax1.scatter(xp + off, ng_u, facecolors="none", edgecolors=col, s=42, marker="s", lw=1.3, zorder=6)
        ax1.scatter(xp + off, hi_sc, color=col, s=36, marker="^", alpha=0.8, zorder=5, label=f"{lbl} max scaled $\\Delta\\chi^2$")
    ax1.axhline(0.20, color="purple", ls="-.", lw=1.2, label="2608.23107v2 $f_{\\rm AGN}$ (15–23%)")
    ax1.set_xticks(xp); ax1.set_xticklabels([r"raw $F_\gamma$", r"$\mathcal{D}^{-2}F_\gamma$", r"$\mathcal{D}^{-4}F_\gamma$", r"equal $L$"])
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel(r"Upper edge of profile $\Delta\chi^2$ range")
    ax1.set_title(r"8-UF23 Model-Conditional Ranges ($E\geq 8$ EeV, joint fit)")
    ax1.legend(fontsize=6.8, loc="upper right", title="dot=base, square=no GMF", title_fontsize=6.5)

    bins_lbl = ["4-8", "8-16", "16-32", ">=32"]
    xb = np.arange(len(bins_lbl))
    pb_d4 = [r for r in per_bin_rows if r["proxy"] == "D-4"]
    ax2.plot(xb, [r["BLL_2p71_hi"] for r in pb_d4], "C0-o", lw=1.8, label=r"BL Lac $\Delta\chi^2=2.71$ hi ($\mathcal{D}^{-4}$, joint)")
    ax2.plot(xb, [r["FSRQ_2p71_hi"] for r in pb_d4], "C3-s", lw=1.8, label=r"FSRQ $\Delta\chi^2=2.71$ hi ($\mathcal{D}^{-4}$, joint)")
    ax2.plot(xb, [r["RDG_2p71_hi"] for r in pb_d4], "C2-^", lw=1.8, label=r"RDG $\Delta\chi^2=2.71$ hi ($\mathcal{D}^{-4}$, joint)")
    ax2.plot(xb, [0.00, 0.23, 0.15, 0.20], "k--d", lw=1.5, label=r"2608.23107v2 best-fit $f_{\rm AGN}$")
    ax2.set_xticks(xb); ax2.set_xticklabels(["4–8", "8–16", "16–32", "≥32 EeV"])
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("Fraction of Auger-observed UHECRs")
    ax2.set_title(r"Per-Bin $\Delta\chi^2=2.71$ Upper Edges (UF23::base)")
    ax2.legend(fontsize=7.2, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_bounds_envelope_and_perbin.png"))
    plt.close(fig)

    print(f"\nSaved 4 figures to {FIG_DIR}. TOTAL RUNTIME: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
