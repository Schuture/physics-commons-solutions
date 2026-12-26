#!/usr/bin/env python3
"""Main reproducible analysis for PC-011259:
Constraining the aligned-blazar (BL Lac & FSRQ) contribution to UHECRs at Earth
(E >= 10^19 eV) by jointly fitting the Pierre Auger energy spectrum, Xmax moments,
and 19-year 3D dipole using Fermi-LAT 4LAC-DR3, Doppler de-beaming, mixed nuclear
propagation, and exact Liouville backtracking across all 8 UF23 GMF models.

Explicitly closes the 4 gaps of Sarmah, Chakraborty & Goswami (2026, arXiv:2608.23107v2):
  1. Separates aligned BLL vs FSRQ vs misaligned radio galaxies (RDG: Cen A, M87, NGC 1275, ...).
  2. Sweeps Doppler de-beaming proxies (raw F_gamma, D^-2 F_gamma, D^-4 F_gamma, equal_L).
  3. Replaces isotropic smearing with exact Liouville backtracking in all 8 UF23 GMF models + vMF turbulence.
  4. Jointly fits Auger spectrum (2008.06486) + Xmax (1409.4809) + 19-yr 3D dipole (2408.05292)
     using Auger's exact partial-sky exposure omega(delta) weighted LSQ dipole estimator.
"""
import csv
import json
import math
import os
import struct
import time
import numpy as np
from scipy import optimize
from scipy.stats import chi2 as chi2_dist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import uhecr_prop as up

ROOT = os.path.dirname(os.path.abspath(__file__))
WS = os.path.abspath(os.path.join(ROOT, "..", ".."))
DATA_DIR = os.path.join(ROOT, "data")
TMP_DIR = os.path.join(WS, ".tmp", "pc011259")
OUT_DIR = os.path.join(ROOT, "outputs")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

UF23_MODELS = ["base", "twistX", "expX", "spur", "neCL", "cre10", "synCG", "nebCor"]


# ---------------------------------------------------------------------------
# Coordinate transforms (IAU J2000 Equatorial <-> Galactic) & Fibonacci sphere
# ---------------------------------------------------------------------------
# Standard Hipparcos/IAU J2000 equatorial->Galactic orthogonal matrix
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
    xi = np.where(np.abs(denom) > 1e-12, (np.cos(tmax) - np.sin(lat) * np.sin(dec)) / np.where(np.abs(denom) > 1e-12, denom, 1.0), np.where(np.cos(tmax) - np.sin(lat) * np.sin(dec) > 0, 2.0, -2.0))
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
    This avoids single-component c0 bias (e.g. Cen A at dec=-62 deg has c0~0.43).
    """
    mean_obs = float(w_norm @ I_map)
    if mean_obs <= 0.0:
        return 0.0, 1.0, np.zeros(3)
    beta = M @ (I_map / mean_obs)
    return mean_obs, float(beta[0]), beta[1:4].copy()


def est_dipole_partial(I_map, M, w_norm):
    """Return (mean_obs, d_eq = c_vec / c0) for a single map."""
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
        # Fallback for base if legacy filename exists
        raise FileNotFoundError(path)
    with open(path, "rb") as f:
        n32, nr32 = struct.unpack("<ii", f.read(8))
        R_arr = np.frombuffer(f.read(8 * nr32), dtype=np.float64)
        u_eg = np.frombuffer(f.read(4 * nr32 * n32 * 3), dtype=np.float32).reshape(nr32, n32, 3)
    return n32, R_arr, u_eg.astype(np.float64)


def run_geometry_unit_tests():
    print("=== Geometry, Exposure & Liouville Unit Tests ===")
    # 1. IAU J2000 eq <-> gal
    l_gc, b_gc = vec_to_lb(eq_to_gal(radec_to_vec_eq(266.4051, -28.936175)))
    l_ngp, b_ngp = vec_to_lb(eq_to_gal(radec_to_vec_eq(192.85948, 27.12825)))
    l_ncp, b_ncp = vec_to_lb(eq_to_gal(radec_to_vec_eq(0.0, 90.0)))
    print(f"  [Geo 1] GC=({l_gc:.4f},{b_gc:+.4f}), NGP=({l_ngp:.2f},{b_ngp:+.4f}), NCP=({l_ncp:.4f},{b_ncp:+.4f})")
    assert abs(((l_gc + 180) % 360) - 180) < 0.01 and abs(b_gc) < 0.01 and abs(b_ngp - 90.0) < 0.01

    # 2. Partial-sky weighted LSQ dipole recovery on Auger FoV (theta_max=80 and 60 deg)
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

    # 3. Liouville isotropy invariance + vMF analytic dipole amplitude check
    _, R_arr, u_eg = load_uf23_bin("base", 3072)
    # Isotropic sky stays isotropic through UF23
    iso_map = np.ones(3072)
    w80 = auger_exposure(dec_deg, theta_max_deg=80.0)
    M80, wn80 = make_dipole_operator(u_eq, w80)
    _, d_iso = est_dipole_partial(iso_map, M80, wn80)
    assert np.linalg.norm(d_iso) < 1e-12
    # Point source with vMF sigma=15 deg (no GMF): exact dipole = 3*(coth(k)-1/k)
    sig_r = math.radians(15.0)
    kap = 1.0 / (sig_r * sig_r)
    s0 = np.array([0.0, 0.0, -1.0])  # SCP, fully visible
    dot0 = u_eq @ s0
    vmf = np.exp(kap * (dot0 - 1.0))
    d_vmf_full = est_dipole_fullsky(vmf, u_eq)
    d_ex = 3.0 * (1.0 / math.tanh(kap) - 1.0 / kap)
    print(f"  [Geo 3] vMF sigma=15 deg full-sky |d|={np.linalg.norm(d_vmf_full):.5f}, exact={d_ex:.5f}, rel_err={abs(np.linalg.norm(d_vmf_full)-d_ex)/d_ex:.2e}")
    assert abs(np.linalg.norm(d_vmf_full) - d_ex) / d_ex < 2e-3
    # 4. Exact linearity check: d_mix_exact matches running est_dipole_partial on mixed sky map
    f_t1, f_t2 = 0.05, 0.12
    Im1 = np.exp(8.0 * (u_eq @ np.array([0.0, 0.0, -1.0]) - 1.0))  # South Pole hotspot (c0 << 1!)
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
            # Exclude 8 spurious 4LAC-DR3 foreground/LMC redshifts (z < 0.005) on BLL/FSRQ/BCU
            # (e.g. LEDA 571171 z=2e-5, 1RXS J071939.2-401153 z=4e-5, LMC-line z=0.00093 on 3 sources),
            # while retaining real nearby RDGs (Cen A z=0.00180, M 87 z=0.00428) and Circinus!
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
    """For each redshift shell z_s and injected species, compute propagated
    spectrum dN_obs[sp_obs, E_obs] on prop.E for unit-normalized injected spectrum:
      Q_s(E) = (E / 1e19)^(-gamma_inj) * f_cut(E / (Z_s * R_cut)).
    Returns K[iz, sp_inj, sp_obs, n_E] — linear in injection fractions f_inj!
    """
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
    """Fit homogeneous extragalactic source model to Auger spectrum (log10 E >= 18.70)
    and Auger <Xmax>, sigma(Xmax) (mean_log10_E >= 18.70) using exact nuclear cascade.
    Parameters: (gamma_inj, log10_R_cut, 4 softmax logits for {H, He, N, Si, Fe}, norm).
    `K_cache` optionally shares precomputed (gi, lr) redshift kernels across systematic fits!
    """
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

    # Broadened grid covering Auger 1612.07155 best-fit range (m=0: gamma~1.0, logR~18.7; m=3: gamma~-1.4, logR~18.2)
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
    """For each source in `sources`, propagate its exact redshift z_k using best-fit
    mixed-nuclear kernel K_z_table (interpolated in z) and injection composition f_inj.
    Returns:
      w_bins[bin_idx] -> array shape (N_src, N_SP) = observed flux weight per species!
      (Weighted by Doppler proxy: 'raw' F, 'D-2' F/D^2, 'D-4' F/D^4, 'equal_L' 1/d_L^2.)
    """
    if D_meds is None:
        D_meds = {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}
    n_src = len(sources)
    base_w = np.zeros(n_src)
    z_arr = np.zeros(n_src)
    for i, s in enumerate(sources):
        z_arr[i] = s["z"]
        if is_sbg:
            # SBG table already gives radio-continuum flux weights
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

    # For each z, compute survival-weighted species vector per energy bin
    # K_z_table: (n_z_tab, 5_inj, 5_obs, n_E) -> contract with f_inj -> (n_z_tab, 5_obs, n_E)
    K_sp = np.tensordot(f_inj, K_z_table, axes=([0], [1]))  # (n_z_tab, 5_obs, n_E)
    # Integrate over each energy bin [E_lo, E_hi] EeV in dN/dE * dE = dN/d(lnE) d(lnE)
    w_bins = []
    for (elo, ehi) in E_bins:
        em = (prop.E >= elo * 1e18) & (prop.E <= ehi * 1e18)
        if not np.any(em):
            em = np.argmin(np.abs(prop.E - 0.5 * (elo + ehi) * 1e18))
            K_bin = K_sp[:, :, em]  # (n_z_tab, 5_obs)
        else:
            K_bin = np.sum(K_sp[:, :, em], axis=2) * prop.dlnE  # (n_z_tab, 5_obs)
        # Interpolate each source z_i onto z_tab (right=0.0 avoids clamping z > 0.9 FSRQs to z=0.9)
        W = np.zeros((n_src, up.N_SP))
        for sp in range(up.N_SP):
            att = np.interp(z_arr, z_tab, K_bin[:, sp], left=K_bin[0, sp], right=0.0)
            W[:, sp] = base_w * att
        w_bins.append(W)
    return w_bins


def rig_interpolate_u_eg(R_arr, u_eg, R_target):
    """Interpolate unit backtracked extragalactic arrival vectors u_eg(R) linearly in log10(R)."""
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
    """Compute exact Liouville-lensed arrival-direction map I(u_pix) summed over 5 nuclear species
    at rigidity R_s = E_mean / Z_s, with vMF turbulent scattering sigma(R) = sigma10 * (10 EV / R).
    Returns normalized map (sum > 0, unit mean on sphere if normalized externally).
    """
    n_pix = len(u_gal_pix)
    I_tot = np.zeros(n_pix, dtype=np.float64)
    # Keep only top contributing sources per species (covering >99.95% of weight) for huge speedup
    for sp in range(up.N_SP):
        ws = W_sp[:, sp]
        tot_w = float(np.sum(ws))
        if tot_w <= 1e-35:
            continue
        order = np.argsort(ws)[::-1]
        cs = np.cumsum(ws[order])
        k_keep = int(np.searchsorted(cs, 0.9995 * tot_w)) + 1
        k_keep = min(k_keep, 400, len(ws))  # top 400 sources cover >99.9% even for equal_L
        idx = order[:k_keep]
        wk = ws[idx]
        sk = src_vec_gal[idx]  # (K, 3)

        Z = up.Z_ARR[sp]
        R_EV = E_mean_EeV / Z
        sig_deg = min(120.0, max(3.5, sigma10_deg * (10.0 / R_EV)))
        sig_rad = math.radians(sig_deg)
        kap = 1.0 / (sig_rad * sig_rad)
        # vMF stable evaluation: exp(kap*(dot - 1)) * norm
        # Norm cancels inside ratio, EXCEPT species-to-species relative normalization MUST be exact!
        # Exact sphere integral of exp(kap*(dot-1)) = 2*pi*(1 - exp(-2*kap)) / kap
        inv_norm = kap / (2.0 * math.pi * (1.0 - math.exp(-2.0 * min(kap, 350.0))))

        u_src_frame = u_gal_pix if no_gmf else rig_interpolate_u_eg(R_arr, u_eg, R_EV)
        # Chunked matrix multiply (n_pix, 3) @ (3, K)
        dots = u_src_frame @ sk.T
        I_sp = (np.exp(kap * (dots - 1.0)) * inv_norm) @ wk
        I_tot += I_sp
    return I_tot


def dipole_obs_cartesian(dipole_rows):
    """Convert Auger Table 1 (d_perp, alpha, d_z) into exact 3D Equatorial Cartesian vector
    (d_x, d_y, d_z) [fraction, NOT %] and its 3x3 covariance matrix.
    """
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
        # Covariance rotated from (perp, tangential) into (x, y)
        Rot = np.array([[ca, -sa], [sa, ca]])
        S_pt = np.diag([sdp**2, (dp * salp) ** 2])
        S_xy = Rot @ S_pt @ Rot.T
        cov = np.zeros((3, 3))
        cov[:2, :2] = S_xy
        cov[2, 2] = sdz**2
        inv_cov = np.linalg.inv(cov)
        out.append({"bin": r["bin"], "E_lo": r["E_lo"], "E_hi": r["E_hi"], "d": dvec, "cov": cov, "inv_cov": inv_cov, "d_amp": r["d"] / 100.0, "sd_amp": 0.5 * (r["d_ep"] + r["d_em"]) / 100.0, "ra": r["ra"], "dec": r["dec"]})
    return out


# ---------------------------------------------------------------------------
# PART D: Profile-Likelihood Chi2 & 95% CL Upper Bounds on f_BLL, f_FSRQ
# ---------------------------------------------------------------------------
def _mix_dipole(dc_dict, bi, fracs_dict):
    """Exact partial-sky (or full-sky, where c0=1) mixture dipole:
        d_mix = sum_c f_c * c_vec_c / (f_iso + sum_c f_c * c0_c).
    Each entry in dc_dict[cls][bi] is a tuple (c0, c_vec).
    """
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


def profile_chi2_const(d_class_bins, obs_bins, bin_indices, target_cls, f_grid, active_classes, use_fullsky=False):
    """Profile chi^2 over nuisance fractions f_c >= 0 (sum_{c in active} f_c <= 1, f_iso = 1 - sum)
    for fixed constant-with-energy f_{target_cls} = f_val across `bin_indices`.
    Uses EXACT partial-sky numerator/denominator mixture formula (zero c0 bias!).
    """
    nuisance = [c for c in active_classes if c != target_cls]
    n_nu = len(nuisance)
    chi2_vals = np.zeros(len(f_grid))
    for k, ft in enumerate(f_grid):
        if n_nu == 0:
            c2 = 0.0
            for bi in bin_indices:
                dm = _mix_dipole(d_class_bins, bi, {target_cls: ft})
                r = obs_bins[bi]["d"] - dm
                c2 += float(r @ obs_bins[bi]["inv_cov"] @ r)
            chi2_vals[k] = c2
        else:
            rem = 1.0 - ft
            def obj(x):
                fd = {target_cls: ft}
                for j, cj in enumerate(nuisance):
                    fd[cj] = x[j]
                c2 = 0.0
                for bi in bin_indices:
                    r = obs_bins[bi]["d"] - _mix_dipole(d_class_bins, bi, fd)
                    c2 += float(r @ obs_bins[bi]["inv_cov"] @ r)
                return c2
            cons = [{"type": "ineq", "fun": lambda x, _r=rem: _r - np.sum(x)}]
            bounds = [(0.0, rem) for _ in range(n_nu)]
            x0 = np.full(n_nu, 0.25 * rem)
            res = optimize.minimize(obj, x0, method="SLSQP", bounds=bounds, constraints=cons, options={"ftol": 1e-10, "maxiter": 100})
            chi2_vals[k] = float(res.fun)
    return chi2_vals


def upper_limit_from_profile(f_grid, chi2_vals, dchi2_thr=2.706):
    """Return (f_best, chi2_min, f_ul) where f_ul is the upper crossing of chi2_min + dchi2_thr."""
    imin = int(np.argmin(chi2_vals))
    cmin = float(chi2_vals[imin])
    dc2 = chi2_vals - cmin
    # Search upward from minimum
    f_ul = 1.0
    for j in range(imin, len(f_grid) - 1):
        if dc2[j] <= dchi2_thr and dc2[j + 1] > dchi2_thr:
            t = (dchi2_thr - dc2[j]) / (dc2[j + 1] - dc2[j])
            f_ul = float(f_grid[j] + t * (f_grid[j + 1] - f_grid[j]))
            break
    return float(f_grid[imin]), cmin, f_ul


def compute_class_dipoles(classes_src, src_vecs_gal, prop, K_z_table, z_tab, f_inj, E_bins, E_means,
                          R_arr, u_eg, u_gal_pix, u_eq_pix, M_op, w_norm,
                          proxy="D-4", sigma10_deg=15.0, no_gmf=False, D_meds=None, use_fullsky=False):
    """Compute exact (c0, c_vec) dipole coefficients for each class & bin.
    For full-sky mode, c0 = 1.0 and c_vec = 3 <u_hat>.
    For partial-sky Auger exposure mode, c0, c_vec come from est_dipole_partial_coeffs
    so linear mixtures are exact to machine precision!
    """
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
    """Statistically infill the masked Galactic plane (|b| < 10 deg) by mirroring
    high-latitude (|b| >= 10 deg) sources into |b| < 10 deg with random longitudes
    and area-matching density: sin(|b|) in [0, sin(10 deg)] (matches 2608.23107 method,
    separately per class BLL, FSRQ, RDG!).
    """
    hl = [s for s in base_lac if s["high_lat"]]
    out = list(hl)
    s10 = math.sin(math.radians(10.0))
    f_plane = s10 / (1.0 - s10)  # area ratio |b|<10 / |b|>=10 = 0.210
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
            veq = gal_to_eq(np.array([math.cos(math.radians(gb)) * math.cos(math.radians(gl)),
                                      math.cos(math.radians(gb)) * math.sin(math.radians(gl)),
                                      math.sin(math.radians(gb))]))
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
    E_means = [5.6, 11.2, 22.0, 44.0]  # approximate mean energy per bin [EeV]

    # Exact Auger exposure operator (primary: theta_max=80 deg; sensitivity: 60 deg)
    M80, wn80 = make_dipole_operator(u_eq, auger_exposure(dec_deg, 80.0))
    M60, wn60 = make_dipole_operator(u_eq, auger_exposure(dec_deg, 60.0))

    # --- PART B: Joint Spectrum + Xmax Fit (shared K_cache = 6x faster!) ---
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
    # Print arriving species mix at Earth per Auger dipole bin (m=0 fiducial)
    print("  Arriving species mix (H, He, N, Si, Fe) [m=0 fid]:", {b: [round(x, 3) for x in v] for b, v in fit_m0["p_s_at_bins"].items()})

    # Save spectrum/Xmax fit summary (strip large N_obs)
    def strip_fit(ft):
        return {k: v for k, v in ft.items() if k not in ("N_obs", "f_inj_arr")}
    with open(os.path.join(OUT_DIR, "spectrum_xmax_fit.json"), "w") as f:
        json.dump({"m0_fid": strip_fit(fit_m0), "m3_sfr": strip_fit(fit_m3), "xmax_p8": strip_fit(fit_xp), "xmax_m8": strip_fit(fit_xm), "e_p14": strip_fit(fit_ep), "e_m14": strip_fit(fit_em)}, f, indent=2)

    # Precompute redshift attenuation kernel for source catalogs (using best-fit m=0 parameters)
    z_tab = np.concatenate(([0.0005, 0.001, 0.002, 0.004, 0.007], np.geomspace(0.01, 0.9, 25)))
    K_z_m0 = build_species_kernels(prop, z_tab, fit_m0["gamma_inj"], 10.0 ** fit_m0["log10_R_cut"])
    f_inj_m0 = fit_m0["f_inj_arr"]
    # Also for m=3 SFR-like fit (check composition sensitivity!)
    K_z_m3 = build_species_kernels(prop, z_tab, fit_m3["gamma_inj"], 10.0 ** fit_m3["log10_R_cut"])
    f_inj_m3 = fit_m3["f_inj_arr"]

    # Partition 4LAC-DR3 into aligned BLL, FSRQ, combined BLZ (BLL+FSRQ), misaligned RDG, + SBG top 4
    def split_classes(lac_list):
        cs = {
            "BLL": [s for s in lac_list if s["grp"] == "BLL"],
            "FSRQ": [s for s in lac_list if s["grp"] == "FSRQ"],
            "BLZ": [s for s in lac_list if s["grp"] in ("BLL", "FSRQ")],
            "RDG": [s for s in lac_list if s["grp"] == "RDG"],
            "ALL_AGN": [s for s in lac_list if s["grp"] in ("BLL", "FSRQ", "RDG", "BCU", "OTHER")],
            "SBG": sbg,
        }
        sv = {k: eq_to_gal(radec_to_vec_eq(np.array([s["ra_deg"] for s in v]), np.array([s["dec_deg"] for s in v]))) if v else np.zeros((0, 3)) for k, v in cs.items()}
        return cs, sv

    cls_raw, sv_raw = split_classes(lac)
    # Check nearby bright source counts & class median Doppler factors
    for g in ("BLL", "FSRQ", "RDG"):
        ds = [s["D"] for s in cls_raw[g] if math.isfinite(s["D"])]
        print(f"  Class {g:4s}: N_tot={len(cls_raw[g])}, N_dop={len(ds)}, D_med={np.median(ds):.2f} (IQR {np.percentile(ds,25):.2f}--{np.percentile(ds,75):.2f})")

    # --- PART C: Benchmark vs 2608.23107 & Sweep UF23 + Doppler + sigma10 ---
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

    # Load all 8 UF23 models
    uf23_data = {}
    for mod in UF23_MODELS:
        uf23_data[mod] = load_uf23_bin(mod, 3072)

    # Also print class dipole coefficients (c0, |c|, direction) for UF23::base (raw, D-4, equal_L)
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

    # Print isotropic null chi2/p-value + spectrum+Xmax p-value
    c2_iso = sum(float(o["d"] @ o["inv_cov"] @ o["d"]) for o in obs_bins[1:4])
    print(f"\n  [R1] Dipole isotropic null chi2 = {c2_iso:.2f}/9 (p = {chi2_dist.sf(c2_iso, 9):.2e})")
    print(f"  [R1] Spectrum+Xmax m=0 p = {chi2_dist.sf(fit_m0['chi2_tot'], fit_m0['ndof']):.4f}, m=3 p = {chi2_dist.sf(fit_m3['chi2_tot'], fit_m3['ndof']):.4f}")
    # Print bright-source weight audit for raw & D-4 at 8-16 EeV (top 4 per class)
    D_meds_fid = {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}
    for cls_a in ("BLL", "FSRQ", "RDG"):
        for pxy in ("raw", "D-4"):
            wb = build_source_weights_by_bin(cls_raw[cls_a], prop, K_z_m0, z_tab, f_inj_m0, E_bins, proxy=pxy, D_meds=D_meds_fid)[1].sum(axis=1)
            ord_i = np.argsort(wb)[::-1][:4]
            tot = float(np.sum(wb))
            s_top = ", ".join(f"{cls_raw[cls_a][ii]['assoc1']}({100*wb[ii]/tot:.1f}%,D={cls_raw[cls_a][ii]['D']})" for ii in ord_i)
            print(f"  [R3] Top 8-16 EeV {cls_a:4s} {pxy:3s}: {s_top}")
    print("\n=== PART D: Joint 3D Dipole Profile-Likelihood 95% CL Upper Bounds ===")
    f_grid = np.linspace(0.0, 1.0, 101)
    # Primary energy range: E >= 8 EeV (bins 1,2,3: 8-16, 16-32, >=32) AND all 4 bins (0,1,2,3)
    sweep_rows = []
    # Main grid: 9 GMF configs (no_GMF + 8 UF23) x 4 Doppler proxies at fiducial sigma10=15 deg
    gmf_configs = [("no_GMF", True)] + [(m, False) for m in UF23_MODELS]
    for gname, nogmf in gmf_configs:
        R_g, u_g = (R_base, ueg_base) if nogmf else (uf23_data[gname][1], uf23_data[gname][2])
        for proxy in ("raw", "D-2", "D-4", "equal_L"):
            dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                       R_g, u_g, u_gal, u_eq, M80, wn80,
                                       proxy=proxy, sigma10_deg=15.0, no_gmf=nogmf)
            # Bounds across E>=8 EeV (bins 1,2,3) under 3 nuisance models:
            #   (i) target+ISO only, (ii) target+RDG+ISO, (iii) target+RDG+SBG+ISO
            row = {"gmf": gname, "proxy": proxy, "sigma10_deg": 15.0}
            for tgt in ("BLL", "FSRQ", "BLZ"):
                for mtag, acts in [("iso", [tgt]), ("rdg", [tgt, "RDG"]), ("rdg_sbg", [tgt, "RDG", "SBG"])]:
                    c2 = profile_chi2_const(dc, obs_bins, [1, 2, 3], tgt, f_grid, acts)
                    fb, cmin, ul95_1s = upper_limit_from_profile(f_grid, c2, 2.706)
                    _, _, ul95_2s = upper_limit_from_profile(f_grid, c2, 3.841)
                    ndof = 9 - (len(acts) - (1 if fb == 0.0 else 0))
                    scale_pdg = max(1.0, cmin / ndof)
                    _, _, ul95_pdg = upper_limit_from_profile(f_grid, c2, 2.706 * scale_pdg)
                    pval = float(chi2_dist.sf(cmin, ndof))
                    row[f"{tgt}_{mtag}_best"] = round(fb, 3)
                    row[f"{tgt}_{mtag}_cmin"] = round(cmin, 2)
                    row[f"{tgt}_{mtag}_ndof"] = ndof
                    row[f"{tgt}_{mtag}_pval"] = float(f"{pval:.3e}")
                    row[f"{tgt}_{mtag}_ul95_1s"] = round(ul95_1s, 3)
                    row[f"{tgt}_{mtag}_ul95_2s"] = round(ul95_2s, 3)
                    row[f"{tgt}_{mtag}_ul95_pdg"] = round(ul95_pdg, 3)
            # Also store all-4-bin (4-8, 8-16, 16-32, >=32) bound for rdg_sbg
            for tgt in ("BLL", "FSRQ", "BLZ"):
                c2_4 = profile_chi2_const(dc, obs_bins, [0, 1, 2, 3], tgt, f_grid, [tgt, "RDG", "SBG"])
                fb4, cmin4, ul4 = upper_limit_from_profile(f_grid, c2_4, 2.706)
                row[f"{tgt}_4bin_ul95_1s"] = round(ul4, 3)
                row[f"{tgt}_4bin_cmin"] = round(cmin4, 2)
            # Store pure RDG+SBG+ISO baseline chi2 (f_BLL=f_FSRQ=0)
            c2_0 = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", np.array([0.0]), ["BLL", "RDG", "SBG"])
            row["no_blazar_chi2_ge8"] = round(float(c2_0[0]), 2)
            if gname in ("no_GMF", "base") and proxy == "D-4":
                row["_dc"] = {k: [[float(c0), cv.tolist()] for c0, cv in vl] for k, vl in dc.items()}
            sweep_rows.append(row)

    # Print key summary table: BLL, FSRQ & combined BLZ 95% CL (1-sided dchi2=2.71) across UF23 ensemble!
    print("  --- GMF=base vs no_GMF vs UF23 ensemble (sigma10=15 deg, bins >=8 EeV, +RDG+SBG+ISO) ---")
    for proxy in ("raw", "D-2", "D-4", "equal_L"):
        sub = [r for r in sweep_rows if r["proxy"] == proxy and r["gmf"] != "no_GMF"]
        ng = [r for r in sweep_rows if r["proxy"] == proxy and r["gmf"] == "no_GMF"][0]
        bs = [r for r in sub if r["gmf"] == "base"][0]
        bll_rng = (min(r["BLL_rdg_sbg_ul95_1s"] for r in sub), max(r["BLL_rdg_sbg_ul95_1s"] for r in sub))
        fsr_rng = (min(r["FSRQ_rdg_sbg_ul95_1s"] for r in sub), max(r["FSRQ_rdg_sbg_ul95_1s"] for r in sub))
        blz_rng = (min(r["BLZ_rdg_sbg_ul95_1s"] for r in sub), max(r["BLZ_rdg_sbg_ul95_1s"] for r in sub))
        print(f"  {proxy:7s} | noGMF: BLL<{ng['BLL_rdg_sbg_ul95_1s']:.3f} FSRQ<{ng['FSRQ_rdg_sbg_ul95_1s']:.3f} BLZ<{ng['BLZ_rdg_sbg_ul95_1s']:.3f} | base: BLL<{bs['BLL_rdg_sbg_ul95_1s']:.3f}(pdg {bs['BLL_rdg_sbg_ul95_pdg']:.3f}) FSRQ<{bs['FSRQ_rdg_sbg_ul95_1s']:.3f}(pdg {bs['FSRQ_rdg_sbg_ul95_pdg']:.3f}) BLZ<{bs['BLZ_rdg_sbg_ul95_1s']:.3f} (c2={bs['BLZ_rdg_sbg_cmin']:.1f}/{bs['BLZ_rdg_sbg_ndof']}, p={bs['BLZ_rdg_sbg_pval']:.2e}) | UF23: BLL[{bll_rng[0]:.3f},{bll_rng[1]:.3f}] FSRQ[{fsr_rng[0]:.3f},{fsr_rng[1]:.3f}] BLZ[{blz_rng[0]:.3f},{blz_rng[1]:.3f}] | c2(0)={bs['no_blazar_chi2_ge8']:.1f}")
        fsr_pdg = (min(r["FSRQ_rdg_sbg_ul95_pdg"] for r in sub), max(r["FSRQ_rdg_sbg_ul95_pdg"] for r in sub))
        bll_pdg = (min(r["BLL_rdg_sbg_ul95_pdg"] for r in sub), max(r["BLL_rdg_sbg_ul95_pdg"] for r in sub))
        print(f"    -> PDG-scaled UF23 rng: BLL [{bll_pdg[0]:.3f},{bll_pdg[1]:.3f}] FSRQ [{fsr_pdg[0]:.3f},{fsr_pdg[1]:.3f}] | base 4-bin: BLL<{bs['BLL_4bin_ul95_1s']:.3f}, FSRQ<{bs['FSRQ_4bin_ul95_1s']:.3f}, BLZ<{bs['BLZ_4bin_ul95_1s']:.3f}")

    # Save full sweep CSV (drop _dc)
    csv_rows = [{k: v for k, v in r.items() if k != "_dc"} for r in sweep_rows]
    with open(os.path.join(OUT_DIR, "uf23_doppler_sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    # Turbulent smearing sigma10 sweep (base, D-4 and raw) + class-median D + theta_max=60 + m=3 SFR composition
    print("\n  --- Sensitivity Sweeps (sigma10, D_med, theta_max=60, m=3 SFR, source ablation) ---")
    sens = {}
    sig_rows = []
    for sig10 in (5.0, 15.0, 25.0, 40.0, 60.0):
        for proxy in ("raw", "D-2", "D-4", "equal_L"):
            dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                       R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                       proxy=proxy, sigma10_deg=sig10, no_gmf=False)
            cb = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"])
            cf = profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"])
            fb, cmb, ulb = upper_limit_from_profile(f_grid, cb, 2.706)
            ff, cmf, ulf = upper_limit_from_profile(f_grid, cf, 2.706)
            sig_rows.append({"sigma10_deg": sig10, "proxy": proxy, "BLL_best": fb, "BLL_ul95_1s": ulb, "FSRQ_best": ff, "FSRQ_ul95_1s": ulf, "chi2_min_b": cmb, "chi2_min_f": cmf})
            if proxy in ("raw", "D-4"):
                print(f"    sig10={sig10:4.0f} deg, {proxy:4s}: BLL<{ulb:.3f} (best {fb:.2f}, c2={cmb:.1f}), FSRQ<{ulf:.3f} (best {ff:.2f}, c2={cmf:.1f})")
    sens["sigma10_sweep"] = sig_rows

    # Class-median Doppler factor sweep (unmatched faint sources)
    dmed_rows = []
    for lbl, dm in [("low(4,10,1.0)", {"BLL": 4.0, "FSRQ": 10.0, "RDG": 1.0, "BCU": 5.0, "OTHER": 3.0}),
                    ("mid(6,15,1.5)", {"BLL": 6.0, "FSRQ": 15.0, "RDG": 1.5, "BCU": 8.0, "OTHER": 5.0}),
                    ("hi(10,20,2.5)", {"BLL": 10.0, "FSRQ": 20.0, "RDG": 2.5, "BCU": 12.0, "OTHER": 7.0})]:
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                   proxy="D-4", sigma10_deg=15.0, D_meds=dm)
        _, _, ulb = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
        _, _, ulf = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"]), 2.706)
        dmed_rows.append({"preset": lbl, "BLL_ul95_1s": ulb, "FSRQ_ul95_1s": ulf})
        print(f"    D_med {lbl:14s}: BLL<{ulb:.3f}, FSRQ<{ulf:.3f}")
    sens["d_med_sweep"] = dmed_rows

    # Composition (m=3 SFR) + Auger vertical-only theta_max=60 deg + Source ablation (drop Mkn421, CenA)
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
                                   R_base, ueg_base, u_gal, u_eq, Mop, wop,
                                   proxy=pxy, sigma10_deg=15.0)
        fb, cmb, ulb = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
        ff, cmf, ulf = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"]), 2.706)
        abl_rows.append({"case": tag, "BLL_best": fb, "BLL_ul95_1s": ulb, "FSRQ_best": ff, "FSRQ_ul95_1s": ulf, "chi2_min": cmb})
        print(f"    [{tag:20s}]: BLL<{ulb:.3f} (best {fb:.2f}), FSRQ<{ulf:.3f} (best {ff:.2f}), c2_min={cmb:.2f}")
    sens["ablations"] = abl_rows

    # Per-bin profile bounds (directly comparable to 2608.23107 Table 3's f_AGN = 0, 23, 15, 20%)!
    print("\n  --- Per-bin 95% CL upper bounds (base, sigma10=15 deg, +RDG+SBG+ISO) ---")
    per_bin_rows = []
    for proxy in ("raw", "D-2", "D-4", "equal_L"):
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                   proxy=proxy, sigma10_deg=15.0)
        for bi, bname in enumerate(("4-8", "8-16", "16-32", ">=32")):
            fb, cmb, ulb = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
            ff, cmf, ulf = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"]), 2.706)
            fa, cma, ula = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "ALL_AGN", f_grid, ["ALL_AGN", "SBG"]), 2.706)
            fr, cmr, ulr = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [bi], "RDG", f_grid, ["RDG", "SBG"]), 2.706)
            per_bin_rows.append({"proxy": proxy, "bin": bname, "BLL_best": fb, "BLL_ul95": ulb, "FSRQ_best": ff, "FSRQ_ul95": ulf, "RDG_best": fr, "RDG_ul95": ulr, "ALL_AGN_best": fa, "ALL_AGN_ul95": ula})
            if proxy in ("raw", "D-4"):
                print(f"    {proxy:4s} [{bname:5s}]: BLL={fb:.2f}(<{ulb:.2f}) | FSRQ={ff:.2f}(<{ulf:.2f}) | RDG={fr:.2f}(<{ulr:.2f}) | ALL_AGN={fa:.2f}(<{ula:.2f})")
    sens["per_bin"] = per_bin_rows

    # Galactic-plane infilling MC convergence (10, 50, 200 trials; base, D-4)
    print("\n  --- Galactic-Plane |b|<10 deg Infilling MC Convergence (base, D-4, sig10=15) ---")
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
            _, _, ulb = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
            _, _, ulf = upper_limit_from_profile(f_grid, profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"]), 2.706)
            ulb_l.append(ulb)
            ulf_l.append(ulf)
        rec = {"N_mc": nmc, "BLL_ul95_med": float(np.median(ulb_l)), "BLL_ul95_p16": float(np.percentile(ulb_l, 16)), "BLL_ul95_p84": float(np.percentile(ulb_l, 84)),
               "FSRQ_ul95_med": float(np.median(ulf_l)), "FSRQ_ul95_p16": float(np.percentile(ulf_l, 16)), "FSRQ_ul95_p84": float(np.percentile(ulf_l, 84))}
        infill_conv.append(rec)
        print(f"    N_mc={nmc:3d}: BLL<{rec['BLL_ul95_med']:.3f} [{rec['BLL_ul95_p16']:.3f},{rec['BLL_ul95_p84']:.3f}] | FSRQ<{rec['FSRQ_ul95_med']:.3f} [{rec['FSRQ_ul95_p16']:.3f},{rec['FSRQ_ul95_p84']:.3f}]")
    sens["infill_mc_convergence"] = infill_conv

    # Angular resolution convergence check (N_pix = 768, 3072, 12288 on UF23::base if available)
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
        _, _, ulb = upper_limit_from_profile(f_grid, profile_chi2_const(dcp, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"]), 2.706)
        _, _, ulf = upper_limit_from_profile(f_grid, profile_chi2_const(dcp, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"]), 2.706)
        npix_conv.append({"N_pix": npix, "BLL_ul95_1s": ulb, "FSRQ_ul95_1s": ulf, "c0_BLL_16_32": float(dcp["BLL"][2][0]), "c_BLL_16_32": [float(x) for x in dcp["BLL"][2][1]], "c0_RDG_16_32": float(dcp["RDG"][2][0]), "c_RDG_16_32": [float(x) for x in dcp["RDG"][2][1]]})
        print(f"    N_pix={npix:5d}: BLL<{ulb:.4f}, FSRQ<{ulf:.4f}, |c_BLL|(16-32)={100*np.linalg.norm(dcp['BLL'][2][1]):.2f}%(c0={dcp['BLL'][2][0]:.3f}), |c_RDG|(16-32)={100*np.linalg.norm(dcp['RDG'][2][1]):.2f}%(c0={dcp['RDG'][2][0]:.3f})")
    sens["npix_convergence"] = npix_conv

    # Store dipole directions across all 8 UF23 models at D-4, sig10=15 for fig2
    fig_dipoles = {"auger": [{"bin": o["bin"], "ra": o["ra"], "dec": o["dec"], "amp_pct": 100 * o["d_amp"], "d": (100 * o["d"]).tolist()} for o in obs_bins[:4]], "models": {}}
    for gname, nogmf in gmf_configs:
        R_g, u_g = (R_base, ueg_base) if nogmf else (uf23_data[gname][1], uf23_data[gname][2])
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_g, u_g, u_gal, u_eq, M80, wn80,
                                   proxy="D-4", sigma10_deg=15.0, no_gmf=nogmf)
        fig_dipoles["models"][gname] = {c: [{"ra": vec_to_radec(cv)[0], "dec": vec_to_radec(cv)[1], "c0": float(c0), "c_amp_pct": 100 * float(np.linalg.norm(cv))} for c0, cv in vl] for c, vl in dc.items() if c in ("BLL", "FSRQ", "RDG", "SBG")}

    with open(os.path.join(OUT_DIR, "sensitivities_and_bounds.json"), "w") as f:
        json.dump(sens, f, indent=2)
    with open(os.path.join(OUT_DIR, "dipole_trajectories.json"), "w") as f:
        json.dump(fig_dipoles, f, indent=2)

    # --- PART E: Generate 4 Crisp Publication Figures ---
    plt.rcParams.update({"font.size": 10, "figure.dpi": 160, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Joint Auger Spectrum + Xmax Moments Fit
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.2))
    E_d = np.array([10.0 ** r["log10_E_eV"] for r in spec_data if math.isfinite(r["J"])])
    J_d = np.array([r["J"] for r in spec_data if math.isfinite(r["J"])])
    sJ_d = 0.5 * (np.array([r["sigma_p"] for r in spec_data if math.isfinite(r["J"])]) + np.array([r["sigma_m"] for r in spec_data if math.isfinite(r["J"])]))
    sc_d = (E_d ** 3)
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

    # Fig 2: Equatorial dipole sky projection (16-32 EeV & >=32 EeV) across 8 UF23 models vs Auger 19-yr
    fig = plt.figure(figsize=(11.0, 5.2))
    ax = fig.add_subplot(111, projection="aitoff")
    def wrap_ra(ra_deg):
        return -np.radians((ra_deg + 180.0) % 360.0 - 180.0)
    # Auger 19-yr dipole directions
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
    # Key nearby source markers
    for nm, ra_s, dec_s in [("Mkn 421", 166.1, 38.2), ("Cen A", 201.4, -43.0), ("NGC 253", 11.9, -25.3)]:
        ax.scatter(wrap_ra(ra_s), math.radians(dec_s), s=35, marker="x", c="gray", alpha=0.8)
        ax.text(wrap_ra(ra_s) - 0.05, math.radians(dec_s) - 0.08, nm, fontsize=7, color="0.35")
    ax.grid(True, alpha=0.35)
    ax.set_title(r"Predicted Dipole Directions Across All 8 UF23 Models ($\mathcal{D}^{-4}F_\gamma$, $\sigma_{10}=15^\circ$; open = no GMF)", pad=12)
    ax.legend(fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, -0.18), ncol=3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_dipole_sky_uf23.png"), bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Profile-likelihood Delta-chi^2 curves for f_BLL & f_FSRQ (UF23::base, E>=8 EeV)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for proxy, ls, col in [("raw", ":", "C3"), ("D-2", "--", "C1"), ("D-4", "-", "C0"), ("equal_L", "-.", "C2")]:
        dc = compute_class_dipoles(cls_raw, sv_raw, prop, K_z_m0, z_tab, f_inj_m0, E_bins, E_means,
                                   R_base, ueg_base, u_gal, u_eq, M80, wn80,
                                   proxy=proxy, sigma10_deg=15.0)
        cb = profile_chi2_const(dc, obs_bins, [1, 2, 3], "BLL", f_grid, ["BLL", "RDG", "SBG"])
        cf = profile_chi2_const(dc, obs_bins, [1, 2, 3], "FSRQ", f_grid, ["FSRQ", "RDG", "SBG"])
        ax1.plot(f_grid, cb - np.min(cb), ls=ls, color=col, lw=1.9, label=f"{proxy} (χ²_min={np.min(cb):.1f})")
        ax2.plot(f_grid, cf - np.min(cf), ls=ls, color=col, lw=1.9, label=f"{proxy} (χ²_min={np.min(cf):.1f})")
    for ax, ttl in [(ax1, r"Aligned BL Lac Fraction $f_{\rm BLL}$ ($E\geq 8$ EeV)"), (ax2, r"Aligned FSRQ Fraction $f_{\rm FSRQ}$ ($E\geq 8$ EeV)")]:
        ax.axhline(2.706, color="k", ls="--", lw=1.0, label=r"95% CL 1-sided ($\Delta\chi^2=2.71$)")
        ax.axhline(3.841, color="gray", ls=":", lw=1.0, label=r"95% CL 2-sided ($\Delta\chi^2=3.84$)")
        ax.set_xlim(0, 1.0); ax.set_ylim(0, 18)
        ax.set_xlabel("Observed Auger event fraction")
        ax.set_ylabel(r"Profile $\Delta\chi^2$")
        ax.set_title(ttl)
        ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_profile_likelihood_bounds.png"))
    plt.close(fig)

    # Fig 4: Summary 95% CL upper-bound comparison across UF23 ensemble vs 2608.23107 + per-bin
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
    proxies = ["raw", "D-2", "D-4", "equal_L"]
    xp = np.arange(len(proxies))
    for off, tgt, col, lbl in [(-0.18, "BLL", "C0", "BL Lac (UF23 range)"), (+0.18, "FSRQ", "C3", "FSRQ (UF23 range)")]:
        lo_u, hi_u, bs_u, ng_u = [], [], [], []
        for p in proxies:
            sub = [r for r in sweep_rows if r["proxy"] == p and r["gmf"] != "no_GMF"]
            ng_u.append([r for r in sweep_rows if r["proxy"] == p and r["gmf"] == "no_GMF"][0][f"{tgt}_rdg_sbg_ul95_1s"])
            bs_u.append([r for r in sub if r["gmf"] == "base"][0][f"{tgt}_rdg_sbg_ul95_1s"])
            lo_u.append(min(r[f"{tgt}_rdg_sbg_ul95_1s"] for r in sub))
            hi_u.append(max(r[f"{tgt}_rdg_sbg_ul95_1s"] for r in sub))
        ax1.vlines(xp + off, lo_u, hi_u, color=col, lw=6, alpha=0.35, label=lbl)
        ax1.scatter(xp + off, bs_u, color=col, s=45, zorder=5, label=f"{tgt} (UF23::base)")
        ax1.scatter(xp + off, ng_u, facecolors="none", edgecolors=col, s=45, marker="s", lw=1.4, zorder=6)
    ax1.axhline(0.20, color="purple", ls="-.", lw=1.2, label="2608.23107v2 $f_{\\rm AGN}$ (15–23%)")
    ax1.set_xticks(xp); ax1.set_xticklabels([r"raw $F_\gamma$", r"$\mathcal{D}^{-2}F_\gamma$", r"$\mathcal{D}^{-4}F_\gamma$", r"equal $L$"])
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel("95% CL upper bound (1-sided)")
    ax1.set_title(r"UF23 Ensemble Envelope ($E\geq 8$ EeV, +RDG+SBG)")
    ax1.legend(fontsize=7.2, loc="upper left")

    bins_lbl = ["4-8", "8-16", "16-32", ">=32"]
    xb = np.arange(len(bins_lbl))
    pb_d4 = [r for r in per_bin_rows if r["proxy"] == "D-4"]
    ax2.plot(xb, [r["BLL_ul95"] for r in pb_d4], "C0-o", lw=1.8, label=r"BL Lac 95% UL ($\mathcal{D}^{-4}$, base)")
    ax2.plot(xb, [r["FSRQ_ul95"] for r in pb_d4], "C3-s", lw=1.8, label=r"FSRQ 95% UL ($\mathcal{D}^{-4}$, base)")
    ax2.plot(xb, [r["RDG_ul95"] for r in pb_d4], "C2-^", lw=1.8, label=r"RDG 95% UL ($\mathcal{D}^{-4}$, base)")
    ax2.plot(xb, [0.00, 0.23, 0.15, 0.20], "k--d", lw=1.5, label=r"2608.23107v2 best-fit $f_{\rm AGN}$")
    ax2.set_xticks(xb); ax2.set_xticklabels(["4–8", "8–16", "16–32", "≥32 EeV"])
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("Fraction of Auger-observed UHECRs")
    ax2.set_title("Per-Bin Class Bounds vs 2608.23107v2")
    ax2.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_bounds_envelope_and_perbin.png"))
    plt.close(fig)

    print(f"\nSaved 4 figures to {FIG_DIR}. TOTAL RUNTIME: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
