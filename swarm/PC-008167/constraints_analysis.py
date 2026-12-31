#!/usr/bin/env python3
"""
Multi-Observable Exclusion & Likelihood Analysis for PC-008167:
"Can photon-axion conversion brighten supernovae enough to violate optical
distance duality?"

Computes:
  1. Target CDDR/flux-enhancement requirement from real DESI DR2 BAO (13 pts,
     full cov) + Pantheon+ SN Ia (30-bin exact GLS compression, or full 1580
     via --full-pantheon) with Planck r_d and SH0ES M_B priors.
  2. Real Pantheon+ color (c) redshift test, Galactic latitude |b| test, and
     Hubble residual scatter budget.
  3. Exact unitarity bounds and Case I (source photon->ALP conversion) vs
     Case II (non-photon primary ALP emission, energy budget & thermal
     Primakoff optical luminosity) production limits across WD, SN Ia ejecta,
     CSM, host ISM, and host CGM environments.
  4. Exact non-linearized, evolving-density optimal-domain-size scan across
     (m_a, g_{a gamma}) in [1e-18, 1e-4] eV x [1e-16, 1e-8] GeV^-1 for voids,
     sheets, and expanding/collapsed cosmic filaments resolving every plasma
     resonance band [omega_p(0), omega_p(0.05)], compared against conservative
     (ICM-independent) and stringent (cluster X-ray) astrophysical bounds,
     COBE/FIRAS 43-channel CMB monopole residuals (primordial + dark ages +
     neutral H + late-time seeded z_B), quasar/cosmic opacity, direct
     Pantheon+ + DESI DR2 likelihood, SN Ia color (with SALT2 beta*c feedback)
     & NIR H0 (Galbany et al. 2023), sightline scatter, and linear polarization.
  5. Dedicated deep-dive quantitative tests of all 6 subtle loopholes:
       (L1) IGM MSW Landau-Zener resonance at m_a ~ omega_p^{IGM}(z_*)
       (L2) Super-coherent plasma cancellation m_a ~ omega_p^{void}
       (L3) Cosmic-web filaments/sheets (Carretti et al. 2023 + extreme test)
       (L4) Late-time seeded IGM B-fields (B(z)=0 for z > z_B = 2, 5, 10)
       (L5) Milky Way / host-galaxy reconversion
       (L6) Extended photon-ALP-dark-photon 3/4-state system (Choi et al. 2018)
  6. Full numerical convergence suite (one resolution beyond what we rely on):
       - Cell sub-stepping N_sub = 1, 2, 4, 8
       - MC realizations N_mc = 100, 400, 1600, 6400
       - Continuum integral vs discrete product vs 3x3 unitary MC
       - Landau-Zener DOP853 ODE vs analytic (half_span = 10, 20, 40, 80)
       - Kolmogorov turbulent GRF modes N_k = 64, 128, 256, 512, 1024
       - Redshift grid refinement for FIRAS integral n_z = 200, 400, 800, 1600
       - Compressed 30-bin vs full 1580 Pantheon+ likelihood verification

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 constraints_analysis.py
"""

import argparse
import csv
import json
import math
import os
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve, expm
from scipy.optimize import minimize, brentq
from scipy.special import i0e, logsumexp
from scipy.stats import spearmanr, mannwhitneyu, ks_2samp

from alp_propagation import (
    ALPHA_EM, CM_TO_EV_INV, C_KM_S, GEV_INV_TO_EV_INV, G_TO_EV2,
    H0_EV_PER_KMS_MPC, H0_FID, KPC_TO_EV_INV, K_TO_EV, MPC_TO_EV_INV,
    M_E_EV, N_E_IGM_AVG_CM3, N_E_SHEET_CM3, N_E_VOID_CM3, N_H0_CM3,
    OM_FID, P0_single_domain, P_ag_cell_integral, P_ag_evolving_multidomain,
    T_CMB0_EV, comoving_distance_mpc, dark_photon_4state_max_conv, delta_ag_ev,
    delta_hi_ev, delta_cmb_ev, E_lcdm, exact_static_max_P_over_s,
    landau_zener_exact_check, max_P_ag_over_s_evolving, omega_p_ev,
    optimal_s_La_inv, P_ag_firas_exact, propagate_3state_mc,
    propagate_broadband_mc, single_domain_ode_check, solve_recombination_xe,
)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

# ---------------------------------------------------------------------------
# Published ALP-photon bounds g_{a gamma}(m_a) [GeV^-1] (only opened papers!)
# ---------------------------------------------------------------------------
def g_limit_conservative(m_a_eV):
    """
    Conservative ICM-independent envelope of 95% C.L. upper limits from papers
    opened and verified directly in this study:
      - CAST (2024, arXiv:2406.16840): 5.8e-11 GeV^-1 for m_a <= 0.02 eV
      - Globular clusters R2 (Dolan et al. 2022, arXiv:2207.03102):
        4.7e-11 GeV^-1 across broad mass range (m_a << keV)
      - MWD polarization (Dessert et al. 2022, arXiv:2203.04319):
        5.4e-12 GeV^-1 for m_a <= 3e-7 eV
      - SN1987A SMM gamma rays (Payez et al. 2015, arXiv:1410.3747):
        5.3e-12 GeV^-1 for m_a <= 4.4e-10 eV
      - NuSTAR Super Star Clusters (Dessert et al. 2020, arXiv:2008.03305):
        3.6e-12 GeV^-1 for m_a <= 5e-11 eV
      - Fermi-LAT NGC 1275 (Ajello et al. 2016, arXiv:1603.06978):
        5.0e-12 GeV^-1 for 5e-10 <= m_a <= 5e-9 eV (note: cluster B-field;
        not used as primary ICM-independent floor since MWD 5.4e-12 covers it)
    """
    g = np.full_like(np.asarray(m_a_eV, dtype=float), 4.7e-11)
    m = np.asarray(m_a_eV, dtype=float)
    g = np.where(m <= 3.0e-7, np.minimum(g, 5.4e-12), g)
    g = np.where(m <= 4.4e-10, np.minimum(g, 5.3e-12), g)
    g = np.where(m <= 5.0e-11, np.minimum(g, 3.6e-12), g)
    return g


def g_limit_stringent_icm(m_a_eV):
    """
    Adds cluster X-ray bounds (note Libanov & Troitsky 2020, arXiv:1908.03084
    turbulence caveat):
      - Chandra M87 (Marsh et al. 2017, arXiv:1703.07354):
        2.6e-12 GeV^-1 conservative for m_a <= 1e-13 eV (95% C.L.)
      - Chandra NGC 1275 (Reynolds et al. 2020, arXiv:1907.05475):
        8.0e-13 GeV^-1 conservative upper end (6-8e-13) for m_a <= 1e-12 eV (99.7%)
      - Chandra H1821+643 (Sisk-Reynes et al. 2022, arXiv:2109.03261):
        6.3e-13 GeV^-1 (beta=100) for m_a <= 1e-12 eV (99.7%)
    """
    g = g_limit_conservative(m_a_eV).copy()
    m = np.asarray(m_a_eV, dtype=float)
    g = np.where(m <= 1.0e-12, np.minimum(g, 6.3e-13), g)
    return g


# ---------------------------------------------------------------------------
# Data loaders: DESI DR2, Pantheon+, COBE/FIRAS
# ---------------------------------------------------------------------------
def load_desi_dr2():
    z, val, typ = [], [], []
    with open(os.path.join(DATA_DIR, "desi_dr2_mean.txt")) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                p = line.split()
                z.append(float(p[0])); val.append(float(p[1])); typ.append(p[2])
    cov = np.loadtxt(os.path.join(DATA_DIR, "desi_dr2_cov.txt"))
    return np.array(z), np.array(val), typ, cov, cho_factor(cov)


def load_pantheon_compressed():
    d = np.load(os.path.join(DATA_DIR, "pantheon_plus_compressed.npz"))
    zHD, zHEL, mb, cov = d["zHD"], d["zHEL"], d["m_b"], d["cov"]
    return zHD, zHEL, mb, cov, cho_factor(cov), d["n_sn_per_bin"]


def load_firas():
    arr = np.loadtxt(os.path.join(DATA_DIR, "firas_monopole_spec_v1.txt"), comments="#")
    nu_cm = arr[:, 0]       # cm^-1 (2.27..21.33 -> 68..640 GHz)
    I_MJy = arr[:, 1]
    res_kJy = arr[:, 2]
    sig_kJy = arr[:, 3]
    gal_kJy = arr[:, 4]
    T0 = 2.725
    x = 1.43877688 * nu_cm / T0
    omega_eV = nu_cm * 1.239841984e-4  # 1 cm^-1 = hc/(1 cm) = 1.239842e-4 eV
    B_kJy = (2.0 * 6.62607015e-27 * 2.99792458e10 * nu_cm**3 / np.expm1(x)) / 1.0e-20
    dBdT = B_kJy * (x * np.exp(x) / np.expm1(x)) / T0
    return {
        "nu_cm": nu_cm,
        "omega_eV": omega_eV,
        "B_kJy": B_kJy,
        "dBdT": dBdT,
        "res_kJy": res_kJy,
        "sig_kJy": sig_kJy,
        "gal_kJy": gal_kJy,
    }


def firas_dchi2(firas, P_loss_nu, marg_gal=True, sigma_inflate=1.0):
    """
    Compute Delta chi^2 on the 43 COBE/FIRAS channels (Fixsen et al. 1996 Table 4)
    for fractional intensity loss P_loss_nu(nu) (so dI_mod = -P_loss_nu * B_nu),
    profiling over a blackbody temperature shift delta_T (and optionally the
    Galactic dust template column 5). Returns (dchi2, chi2_model, chi2_null,
    best_dT_K, max_frac_resid_after_dT).
    """
    sig = firas["sig_kJy"] * sigma_inflate
    r = firas["res_kJy"]
    dI = -np.asarray(P_loss_nu, dtype=float) * firas["B_kJy"]
    if marg_gal:
        X = np.vstack([firas["dBdT"], firas["gal_kJy"]]).T / sig[:, None]
    else:
        X = (firas["dBdT"] / sig)[:, None]
    # Null fit
    th0 = np.linalg.lstsq(X, r / sig, rcond=None)[0]
    res0 = r / sig - X @ th0
    chi2_0 = float(np.dot(res0, res0))
    # Model fit
    th1 = np.linalg.lstsq(X, (r - dI) / sig, rcond=None)[0]
    res1 = (r - dI) / sig - X @ th1
    chi2_1 = float(np.dot(res1, res1))
    # Pure model residual after subtracting best dT (without data noise)
    th_m = np.linalg.lstsq(X, dI / sig, rcond=None)[0]
    dI_net = dI - (X * sig[:, None]) @ th_m
    max_frac = float(np.max(np.abs(dI_net) / firas["B_kJy"]))
    return chi2_1 - chi2_0, chi2_1, chi2_0, float(th_m[0]), max_frac


# ---------------------------------------------------------------------------
# Joint DESI DR2 + Pantheon+ likelihood engine
# ---------------------------------------------------------------------------
class JointCosmoLikelihood:
    def __init__(self, use_full_pantheon=False, full_data_dir=None):
        self.dz, self.dval, self.dtyp, self.dcov, self.dcho = load_desi_dr2()
        if use_full_pantheon and full_data_dir is not None:
            with open(os.path.join(full_data_dir, "Pantheon+SH0ES.dat")) as f:
                hdr = f.readline().split()
                rows = [line.split() for line in f if line.strip()]
            col = {k: i for i, k in enumerate(hdr)}
            zHD = np.array([float(r[col["zHD"]]) for r in rows])
            zHEL = np.array([float(r[col["zHEL"]]) for r in rows])
            mb = np.array([float(r[col["m_b_corr"]]) for r in rows])
            is_cal = np.array([int(r[col["IS_CALIBRATOR"]]) for r in rows])
            mask = (is_cal == 0) & (zHD > 0.01)
            idx = np.where(mask)[0]
            self.zHD, self.zHEL, self.mb = zHD[idx], zHEL[idx], mb[idx]
            cov_raw = np.loadtxt(os.path.join(full_data_dir, "Pantheon+SH0ES_STAT+SYS.cov"), skiprows=1)
            self.scov = cov_raw.reshape((1701, 1701))[np.ix_(idx, idx)]
            self.scho = cho_factor(self.scov)
            self.mode = "full_1580"
        else:
            self.zHD, self.zHEL, self.mb, self.scov, self.scho, _ = load_pantheon_compressed()
            self.mode = "compressed_30bin"
        z_top = max(float(self.zHD.max()), float(self.dz.max())) * 1.05
        self.zg = np.linspace(0.0, z_top, 1000)

    def _bao_pred(self, om, h0, rd):
        invE = 1.0 / E_lcdm(self.zg, om=om, o_r=0.0)
        Iz = np.zeros_like(self.zg)
        Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(self.zg))
        out = np.empty_like(self.dval)
        c_h0 = C_KM_S / h0
        for i, (z, tp) in enumerate(zip(self.dz, self.dtyp)):
            dm = c_h0 * np.interp(z, self.zg, Iz)
            dh = c_h0 / float(E_lcdm(z, om=om, o_r=0.0))
            if tp == "DM_over_rs":
                out[i] = dm / rd
            elif tp == "DH_over_rs":
                out[i] = dh / rd
            elif tp == "DV_over_rs":
                out[i] = (z * dm * dm * dh)**(1.0 / 3.0) / rd
        return out

    def chi2_with_eta_fn(self, eta_fn, use_priors=True, rd_prior=(147.09, 0.26),
                         mb_prior=(-19.253, 0.027)):
        """Minimize chi^2 over (om, H0, r_d, M_B) for a fixed function eta(z)."""
        eta_vec = np.asarray(eta_fn(self.zHD), dtype=float)
        if np.any(eta_vec <= 0.0):
            return 1e12, None

        def obj(p):
            om, h0, rd, mb0 = p
            if not (0.10 < om < 0.55 and 50.0 < h0 < 95.0 and 100.0 < rd < 200.0):
                return 1e12
            rb = self.dval - self._bao_pred(om, h0, rd)
            c2 = float(rb @ cho_solve(self.dcho, rb))
            invE = 1.0 / E_lcdm(self.zg, om=om, o_r=0.0)
            Iz = np.zeros_like(self.zg)
            Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(self.zg))
            dl = (C_KM_S / h0) * (1.0 + self.zHEL) * eta_vec * np.interp(self.zHD, self.zg, Iz)
            rs = self.mb - (25.0 + 5.0 * np.log10(dl) + mb0)
            c2 += float(rs @ cho_solve(self.scho, rs))
            if use_priors:
                c2 += ((rd - rd_prior[0]) / rd_prior[1])**2 + ((mb0 - mb_prior[0]) / mb_prior[1])**2
            return c2

        res = minimize(obj, [0.30, 68.5, rd_prior[0], mb_prior[0]],
                       method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-5, "fatol": 1e-5})
        return float(res.fun), [float(x) for x in res.x]

    def fit_alpha_eps(self, fix_alpha=None, fix_eps=None, use_priors=True):
        """Fit LCDM + eta(z)=alpha*(1+z)^eps with optional fixed alpha or eps."""
        def obj(x):
            idx = 0
            om, h0, rd, mb0 = x[0], x[1], x[2], x[3]
            idx = 4
            alpha = fix_alpha if fix_alpha is not None else x[idx]; idx += (0 if fix_alpha is not None else 1)
            eps = fix_eps if fix_eps is not None else x[idx]
            if not (0.10 < om < 0.55 and 50.0 < h0 < 95.0 and 100.0 < rd < 200.0 and 0.5 < alpha < 1.5 and -0.6 < eps < 0.6):
                return 1e12
            rb = self.dval - self._bao_pred(om, h0, rd)
            c2 = float(rb @ cho_solve(self.dcho, rb))
            invE = 1.0 / E_lcdm(self.zg, om=om, o_r=0.0)
            Iz = np.zeros_like(self.zg)
            Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(self.zg))
            dl = (alpha * C_KM_S / h0) * (1.0 + self.zHEL) * ((1.0 + self.zHD)**eps) * np.interp(self.zHD, self.zg, Iz)
            rs = self.mb - (25.0 + 5.0 * np.log10(dl) + mb0)
            c2 += float(rs @ cho_solve(self.scho, rs))
            if use_priors:
                c2 += ((rd - 147.09) / 0.26)**2 + ((mb0 - (-19.253)) / 0.027)**2
            return c2

        x0 = [0.30, 69.0, 147.09, -19.253]
        if fix_alpha is None: x0.append(0.94)
        if fix_eps is None: x0.append(-0.03)
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-6})
        # Estimate covariance from numerical Hessian
        p = res.x.copy()
        n = len(p)
        H = np.zeros((n, n))
        h = np.array([1e-3, 0.05, 0.02, 0.002] + [0.002] * (n - 4))
        f0 = obj(p)
        for i in range(n):
            ei = np.zeros(n); ei[i] = h[i]
            H[i, i] = (obj(p + ei) - 2.0 * f0 + obj(p - ei)) / h[i]**2
            for j in range(i + 1, n):
                ej = np.zeros(n); ej[j] = h[j]
                val = (obj(p + ei + ej) - obj(p + ei - ej) - obj(p - ei + ej) + obj(p - ei - ej)) / (4.0 * h[i] * h[j])
                H[i, j] = H[j, i] = val
        cov = 2.0 * np.linalg.inv(H)
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
        return {"chi2": float(res.fun), "params": [float(v) for v in p], "se": [float(v) for v in se]}


# ---------------------------------------------------------------------------
# Case I & Case II Production Calculations
# ---------------------------------------------------------------------------
def compute_production_table():
    """
    Exact upper bounds on single-crossing resonant conversion P_LZ and
    non-resonant conversion P_nonres across all SN Ia / progenitor / CSM /
    host environments (Case I: photon->ALP conversion), plus exact thermal
    Primakoff optical (1-5 eV) luminosity (Case II).
    """
    # Environments: (name, n_e [cm^-3], B_max [G], L_or_Hn [cm], note)
    envs = [
        ("WD magnetosphere (extreme MWD)", 1e15, 1e9, 1e9, "B_WD=1e9 G, R~1e9 cm; normal WDs <1e6 G"),
        ("SN Ia ejecta (t~18d, dynamo cap)", 1e10, 1.0, 1e15, "B_ph~B_WD(R_WD/R_ph)^2<=2.5e-4 G; dynamo<=1 G"),
        ("SN Ia ejecta (unphysical B=1e3 G)", 1e10, 1e3, 1e15, "stress test: 1e6x dipole field"),
        ("SN Ia ejecta (unphysical B=1e6 G)", 1e10, 1e6, 1e15, "stress test: magnetar-strength ejecta"),
        ("SN Ia CSM (SN 2011fe upper limit)", 6.0, 0.03, 1e16, "Chomiuk+12 n_CSM<=6 cm^-3; B_eq(eps_B=0.01)"),
        ("SN Ia outer CSM (B=1G stress test)", 1e-2, 1.0, 1e16, "stress test: violates 2011fe dipole B"),
        ("Host galaxy ISM (spiral disk)", 0.03, 1e-5, 1e3 * 3.0857e18, "B=10 uG, H_n=1 kpc"),
        ("Host CGM (10 kpc halo)", 1e-5, 1e-6, 10e3 * 3.0857e18, "B=1 uG, H_n=10 kpc"),
        ("Host outer CGM (50 kpc)", 1e-6, 1e-7, 50e3 * 3.0857e18, "B=0.1 uG, H_n=50 kpc"),
        ("Host outskirts (200 kpc)", 1e-7, 1e-8, 200e3 * 3.0857e18, "B=10 nG, H_n=200 kpc"),
    ]
    rows = []
    omega = 2.5  # eV (rest-frame B/V optical)
    for name, ne, B_G, Hn_cm, note in envs:
        ma_res = float(omega_p_ev(ne))
        g_cons = float(g_limit_conservative(ma_res))
        g_str = float(g_limit_stringent_icm(ma_res))
        Hn_eVinv = Hn_cm * CM_TO_EV_INV

        def lz_p(g):
            dag = delta_ag_ev(g, B_G)
            dD = ma_res**2 / (2.0 * omega * Hn_eVinv)
            gam = 2.0 * np.pi * dag**2 / dD
            return float(1.0 - np.exp(-min(gam, 700.0))), float(gam)

        p_res_cons, gam_cons = lz_p(g_cons)
        p_res_str, gam_str = lz_p(g_str)

        # Max IGM P_0 at m_a = ma_res, B_IGM = 1 nG, g = g_cons (oscillation-averaged)
        dag_igm = delta_ag_ev(g_cons, 1e-9)
        da_res = ma_res**2 / (2.0 * omega)
        dg_igm = omega_p_ev(N_E_VOID_CM3)**2 / (2.0 * omega)
        P0_igm = float(2.0 * (dag_igm / max(abs(da_res - dg_igm), 2.0 * dag_igm))**2)
        P_ag_igm_z05 = float((2.0 / 3.0) * (1.0 - np.exp(-min(1.5 * 1900.0 * P0_igm, 700.0))))

        # Non-resonant production at m_a = 0 (light axion that CAN convert in IGM)
        g_light_c = float(g_limit_conservative(0.0))
        g_light_s = float(g_limit_stringent_icm(0.0))
        dag_lc = delta_ag_ev(g_light_c, B_G)
        dag_ls = delta_ag_ev(g_light_s, B_G)
        dg_env = ma_res**2 / (2.0 * omega)
        P_nr_cons = float(min(1.0, 2.0 * (dag_lc / max(dg_env, 1e-50))**2))
        P_nr_str = float(min(1.0, 2.0 * (dag_ls / max(dg_env, 1e-50))**2))

        rows.append({
            "environment": name,
            "n_e_cm3": ne,
            "B_G": B_G,
            "Hn_cm": Hn_cm,
            "m_a_res_eV": ma_res,
            "g_cons_GeVinv": g_cons,
            "g_str_GeVinv": g_str,
            "gamma_lz_cons": gam_cons,
            "P_res_cons": p_res_cons,
            "P_res_str": p_res_str,
            "P0_igm_at_ma_res_1nG": P0_igm,
            "P_ag_igm_z05_at_ma_res_1nG": P_ag_igm_z05,
            "P_nonres_light_cons": P_nr_cons,
            "P_nonres_light_str": P_nr_str,
            "note": note,
        })

    # Thermal Primakoff optical-band (1-5 eV) luminosity in SN Ia
    def primakoff_opt(g_GeVinv, T_eV, R_cm, ne_cm3, Z_ion=6.0):
        wp = float(omega_p_ev(ne_cm3))
        if wp >= 5.0:
            return 0.0, wp
        ne_eV3 = ne_cm3 / CM_TO_EV_INV**3
        kD2 = 4.0 * np.pi * ALPHA_EM * (Z_ion + 1.0) * ne_eV3 / T_eV
        g_eV = g_GeVinv * GEV_INV_TO_EV_INV
        om = np.linspace(max(1.0, wp * 1.001), 5.0, 1000)
        x = 4.0 * om**2 / kD2
        F = (1.0 + 1.0 / x) * np.log1p(x) - 1.0
        Gamma = (g_eV**2 * T_eV * kD2 / (32.0 * np.pi)) * F
        du_dom = (om**3 / np.pi**2) / np.expm1(om / T_eV)
        rate_eV5 = float(np.trapezoid(du_dom * Gamma, om))
        conv = 1.602176634e-12 * (CM_TO_EV_INV**3) / 6.582119569e-16
        V = (4.0 / 3.0) * np.pi * R_cm**3
        return float(rate_eV5 * conv * V), wp

    primakoff = []
    for nm, g, T, R, ne, Zi in [
        ("SN Ia core (burning, T=100 keV)", 4.7e-11, 1e5, 1e8, 1e31, 6.0),
        ("SN Ia photosphere (T=1 eV, n_e=1e10)", 3.6e-12, 1.0, 1e15, 1e10, 6.0),
        ("SN Ia photosphere (CAST bound g=5.8e-11, Z=6)", 5.8e-11, 1.0, 1e15, 1e10, 6.0),
        ("SN Ia photosphere (CAST bound g=5.8e-11, Z=26 Fe/Ni)", 5.8e-11, 1.0, 1e15, 1e10, 26.0),
        ("SN Ia outer atm (T=1 eV, n_e=1e6)", 3.6e-12, 1.0, 2e15, 1e6, 6.0),
        ("SN Ia outer atm (g=6.3e-13)", 6.3e-13, 1.0, 2e15, 1e6, 6.0),
    ]:
        L, wp = primakoff_opt(g, T, R, ne, Z_ion=Zi)
        primakoff.append({"label": nm, "g_GeVinv": g, "T_eV": T, "R_cm": R, "n_e_cm3": ne,
                          "Z_ion": Zi, "omega_p_eV": wp, "L_opt_erg_s": L, "ratio_to_LSN": L / 1.5e43})

    # Exact SN Ia energy budget
    M_sun_g = 1.98847e33
    m_u_g = 1.660539e-24
    MeV_erg = 1.602176634e-6
    # 56Ni -> 56Co (1.72 MeV gamma) -> 56Fe (3.695 MeV gamma+e+) = 5.415 MeV EM energy
    E_decay_06 = (0.6 * M_sun_g / (56.0 * m_u_g)) * 5.415 * MeV_erg
    # Max thermonuclear fusion of 1.4 Msun C/O -> 56Ni (~0.78 MeV/nucleon)
    E_nuc_max = (1.4 * M_sun_g / m_u_g) * 0.78 * MeV_erg
    E_bind = 0.5e51
    E_kin = 1.0e51
    E_rad = 1.5e49
    # Realistic free energy budget above E_kin + E_bind: ~0.5 * E_nuc - ... actually quote both
    budget = {
        "E_rad_erg": E_rad,
        "E_decay_06Ni_erg": float(E_decay_06),
        "E_nuc_14Msun_max_erg": float(E_nuc_max),
        "E_bind_approx_erg": E_bind,
        "E_kin_typical_erg": E_kin,
        "r0_max_decay": float(E_decay_06 / E_rad),
        "r0_max_nuc_minus_bind_kin": float(max(0.0, E_nuc_max - E_bind - E_kin) / E_rad),
        "r0_max_nuc_unphysical_total": float(E_nuc_max / E_rad),
    }
    return {"environments": rows, "primakoff_optical": primakoff, "energy_budget": budget}


# ---------------------------------------------------------------------------
# Exact evolving-density, non-linearized optimal-s parameter-space scan
# ---------------------------------------------------------------------------
def scan_parameter_space(firas, recomb_data, n_ma=90, n_g=80):
    """
    Scan (m_a, g_{a gamma}) in [1e-18, 1e-4] eV x [1e-16, 1e-8] GeV^-1 using the
    EXACT, non-linearized, evolving-density multi-domain propagator
    (max_P_ag_over_s_evolving) over all physical domain sizes s in (0, D_c(z)]
    on a dense mass grid resolving every environment's plasma resonance band
    [omega_p(0), omega_p(0)*(1+z)^1.5]:
      - Voids (n_e0 = 1.6e-8 cm^-3):    [4.70, 5.05]e-15 eV
      - Sheets (n_e0 = 3.0e-8 cm^-3):   [6.43, 6.92]e-15 eV
      - Filaments (n_e0 = 1e-5 cm^-3):  [1.17, 1.26]e-13 eV
      - Filaments (n_e0 = 2e-6 cm^-3):  [5.25, 5.65]e-14 eV
    Also computes:
      - Constant-density (collapsed/virialized) exact non-linearized filament test
      - Sensitivity checks for 3D-isotropic B (iso_3d) and B-band (rest 2.686 eV, obs 2.82 eV)
      - Diagnostic comparison at m_a = omega_p(0) between old static linearized,
        exact static non-linearized (s <= D_c), and exact evolving-density propagation
      - Exact 43-channel COBE/FIRAS 95% C.L. limits for primordial B-fields.
    """
    z_tgt = 0.05
    dc_005 = float(comoving_distance_mpc(z_tgt))

    # Build resonance-resolving mass grid spanning [1e-18, 1e-4] eV (61 pts per resonance band)
    pts = [np.geomspace(1e-18, 1e-4, 75)]
    for ne_ref in (N_E_VOID_CM3, N_E_SHEET_CM3, 2e-6, 1e-5):
        wp0 = float(omega_p_ev(ne_ref))
        wp1 = wp0 * (1.0 + z_tgt)**1.5
        pts.append(np.geomspace(0.5 * wp0, 2.0 * wp1, 21))
        pts.append(np.linspace(0.95 * wp0, 1.05 * wp1, 61))
    ma_grid = np.unique(np.concatenate(pts))

    # Legacy static weak-mixing linearized formula (retained ONLY for far-off-resonance
    # g > 1e-6 high-mass extrapolation and for explicit diagnostic comparison at m_a = wp)
    def min_g_static_linearized(ma_arr, target_rate_Mpcinv, B0_G, ne0_cm3, f_fill=1.0, omega_eV=2.5):
        u_star = 1.1655611852072114
        f_star = np.sin(u_star)**2 / u_star
        dg = -omega_p_ev(ne0_cm3)**2 / (2.0 * omega_eV)
        ma_a = np.atleast_1d(np.asarray(ma_arr, dtype=float))
        out = np.empty_like(ma_a)
        for i, ma in enumerate(ma_a):
            da = -ma**2 / (2.0 * omega_eV)
            d_mis = abs(dg - da)
            c = 3.0 * f_fill * f_star * MPC_TO_EV_INV / target_rate_Mpcinv
            x2 = (4.0 + np.sqrt(16.0 + 4.0 * c**2 * d_mis**2)) / (2.0 * c**2)
            out[i] = 2.0 * np.sqrt(x2) / (GEV_INV_TO_EV_INV * B0_G * G_TO_EV2)
        return out

    # Exact non-linearized, evolving-density optimal-s solver across ma_arr for multiple P_req targets
    def solve_exact_curves(ma_arr, B0_G, ne0_cm3, f_fill, P_targets, omega0=2.5,
                           iso_3d=False, evolve_density=True, n_sub_total=160):
        g_coarse = np.geomspace(1e-14, 1e-6, 33)  # 0.25 dex grid, covers all plotted/relevant g
        P_mat = np.zeros((len(g_coarse), len(ma_arr)))
        S_mat = np.zeros((len(g_coarse), len(ma_arr)))
        for ig, gv in enumerate(g_coarse):
            P_mat[ig], S_mat[ig] = max_P_ag_over_s_evolving(
                z_tgt, gv, ma_arr, omega0_eV=omega0, B0_G=B0_G, ne0_cm3=ne0_cm3,
                f_fill=f_fill, n_sub_total=n_sub_total, iso_3d=iso_3d,
                evolve_density=evolve_density
            )
        results = {}
        for key, P_req in P_targets.items():
            # Fallback rate for far-off-resonance high-m_a points where g_req > 1e-6 GeV^-1
            rate_fb = (-np.log(max(1.0 - 1.5 * P_req, 1e-6)) / dc_005) if P_req < 0.66 else (2.30 / dc_005)
            g_fb = min_g_static_linearized(ma_arr, rate_fb, B0_G, ne0_cm3, f_fill=f_fill, omega_eV=omega0)
            g_lo = np.full(len(ma_arr), g_coarse[0])
            g_hi = np.full(len(ma_arr), g_coarse[-1])
            valid = np.zeros(len(ma_arr), dtype=bool)
            for im in range(len(ma_arr)):
                idx = np.where(P_mat[:, im] >= P_req)[0]
                if len(idx) > 0:
                    i0 = idx[0]
                    valid[im] = True
                    g_hi[im] = g_coarse[i0]
                    g_lo[im] = g_coarse[i0 - 1] if i0 > 0 else g_coarse[0] * 0.1
            idx_v = np.where(valid)[0]
            g_req = g_fb.copy()
            s_opt = np.full(len(ma_arr), 1.0)
            if len(idx_v) > 0:
                lo_v = g_lo[idx_v].copy()
                hi_v = g_hi[idx_v].copy()
                ma_v = ma_arr[idx_v]
                s_v = S_mat[np.clip(np.searchsorted(g_coarse, hi_v), 0, len(g_coarse) - 1), idx_v]
                for _ in range(12):
                    mid = np.sqrt(lo_v * hi_v)
                    pm, sm = max_P_ag_over_s_evolving(
                        z_tgt, mid, ma_v, omega0_eV=omega0, B0_G=B0_G, ne0_cm3=ne0_cm3,
                        f_fill=f_fill, n_sub_total=n_sub_total, iso_3d=iso_3d,
                        evolve_density=evolve_density
                    )
                    hit = pm >= P_req
                    hi_v = np.where(hit, mid, hi_v)
                    lo_v = np.where(hit, lo_v, mid)
                    s_v = np.where(hit, sm, s_v)
                g_req[idx_v] = hi_v
                s_opt[idx_v] = s_v
            results[key] = (g_req, s_opt)
        return results

    # Target conversion probabilities at z=0.05:
    # - Case I benchmark (P >= 0.60, matching r0 = 0.833 for R=1.20)
    # - Case I U(3) coherent source-conversion ceiling (f <= 1/2 => r0 <= 1.0 => P >= 0.40 for R=1.20)
    # - Case II 56Ni EM decay budget (r0 = 7.4208 => P >= 0.20 / 6.9208 = 0.028898)
    # - Case II total C/O fusion ceiling (r0 = 139.67 => P >= 0.20 / 139.17 = 0.001437)
    r0_ni = 7.420800943112463
    r0_fus = 139.67276678153692
    P_c1 = 0.60
    P_c1_ceil = 0.40
    P_r7 = 0.20 / (r0_ni - 0.5)
    P_r140 = 0.20 / (r0_fus - 0.5)

    void_1nG = solve_exact_curves(
        ma_grid, 1e-9, N_E_VOID_CM3, 1.0,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7, "r140": P_r140},
        omega0=2.5, iso_3d=False, evolve_density=True
    )
    void_47pG = solve_exact_curves(
        ma_grid, 4.7e-11, N_E_VOID_CM3, 1.0,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.5, iso_3d=False, evolve_density=True
    )
    fil_50nG = solve_exact_curves(
        ma_grid, 5e-8, 1e-5, 0.05,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.5, iso_3d=False, evolve_density=True
    )
    sheet_10nG = solve_exact_curves(
        ma_grid, 1e-8, N_E_SHEET_CM3, 0.40,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.5, iso_3d=False, evolve_density=True
    )

    # Resonance-band sensitivity checks for voids (3D-isotropic B, rest-frame B-band 2.686 eV, obs B-band 2.82 eV)
    wp_v = float(omega_p_ev(N_E_VOID_CM3))
    ma_void_band = np.unique(np.concatenate([
        np.geomspace(1e-18, 0.8 * wp_v, 15),
        np.linspace(0.95 * wp_v, 1.05 * wp_v * (1.0 + z_tgt)**1.5, 61),
        np.geomspace(1.25 * wp_v * (1.0 + z_tgt)**1.5, 1e-12, 15),
    ]))
    void_1nG_iso3d = solve_exact_curves(
        ma_void_band, 1e-9, N_E_VOID_CM3, 1.0,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.5, iso_3d=True, evolve_density=True
    )
    void_1nG_restB = solve_exact_curves(
        ma_void_band, 1e-9, N_E_VOID_CM3, 1.0,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.82 / (1.0 + z_tgt), iso_3d=False, evolve_density=True
    )
    void_1nG_obsB = solve_exact_curves(
        ma_void_band, 1e-9, N_E_VOID_CM3, 1.0,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.82, iso_3d=False, evolve_density=True
    )

    # Constant-density (collapsed/virialized, non-expanding) 50 nG filament exact non-linearized check
    wp_fil = float(omega_p_ev(1e-5))
    ma_fil_band = np.unique(np.concatenate([
        np.geomspace(1e-16, 0.8 * wp_fil, 15),
        np.linspace(0.96 * wp_fil, 1.04 * wp_fil, 25),
        wp_fil * (1.0 + np.linspace(-0.004, 0.004, 33)),
        np.geomspace(1.25 * wp_fil, 1e-11, 15),
    ]))
    fil_50nG_const = solve_exact_curves(
        ma_fil_band, 5e-8, 1e-5, 0.05,
        {"caseI": P_c1, "caseI_ceil": P_c1_ceil, "r7p42": P_r7},
        omega0=2.5, iso_3d=False, evolve_density=False
    )

    curves = {
        "ma_eV": ma_grid.tolist(),
        "g_cons_limit": g_limit_conservative(ma_grid).tolist(),
        "g_str_limit": g_limit_stringent_icm(ma_grid).tolist(),
        "void_1nG_caseI_z005": void_1nG["caseI"][0].tolist(),
        "void_1nG_caseI_ceil_z005": void_1nG["caseI_ceil"][0].tolist(),
        "void_1nG_r7p42_z005": void_1nG["r7p42"][0].tolist(),
        "void_1nG_r140_z005": void_1nG["r140"][0].tolist(),
        "void_47pG_caseI_z005": void_47pG["caseI"][0].tolist(),
        "void_47pG_caseI_ceil_z005": void_47pG["caseI_ceil"][0].tolist(),
        "void_47pG_r7p42_z005": void_47pG["r7p42"][0].tolist(),
        "fil_50nG_caseI_z005": fil_50nG["caseI"][0].tolist(),
        "fil_50nG_caseI_ceil_z005": fil_50nG["caseI_ceil"][0].tolist(),
        "fil_50nG_r7p42_z005": fil_50nG["r7p42"][0].tolist(),
        "sheet_10nG_caseI_z005": sheet_10nG["caseI"][0].tolist(),
        "sheet_10nG_caseI_ceil_z005": sheet_10nG["caseI_ceil"][0].tolist(),
        "sheet_10nG_r7p42_z005": sheet_10nG["r7p42"][0].tolist(),
    }

    # Compute exact grid-convergent COBE/FIRAS 95% C.L. upper limit on g_{a gamma}(m_a)
    # for primordial B0=1 nG, s=1 Mpc (analytic Landau-Zener crossings + smooth non-resonant tail).
    # Report BOTH with neutral H polarizability (Mirizzi, Redondo & Sigl 2009) and pure-plasma (no HI).
    ma_firas = np.geomspace(1e-18, 1e-8, 41)
    g_firas_95 = []
    g_firas_95_2x = []
    g_firas_nohi_95 = []
    g_firas_47pG_95 = []
    for ma in ma_firas:
        def firas_val(log10_g, sig_inf=1.0, inc_hi=True, B0=1e-9):
            g = 10.0**log10_g
            ploss = np.array([
                0.5 * P_ag_firas_exact(
                    g, ma, om_ev, recomb_data, B0_G=B0, s_Mpc=1.0,
                    z_max=1100.0, n_grid=2000, include_hi=inc_hi, include_cmb=True, M_cut=10.0
                )
                for om_ev in firas["omega_eV"]
            ])
            dc2, _, _, _, _ = firas_dchi2(firas, ploss, marg_gal=True, sigma_inflate=sig_inf)
            return dc2

        for target_list, si, ih, b0 in [
            (g_firas_95, 1.0, True, 1e-9),
            (g_firas_95_2x, 2.0, True, 1e-9),
            (g_firas_nohi_95, 1.0, False, 1e-9),
            (g_firas_47pG_95, 1.0, True, 4.7e-11),
        ]:
            lo, hi = -16.0, -7.0
            if firas_val(hi, si, ih, b0) < 2.71:
                target_list.append(1e-7)
                continue
            if firas_val(lo, si, ih, b0) >= 2.71:
                target_list.append(1e-16)
                continue
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                if firas_val(mid, si, ih, b0) < 2.71:
                    lo = mid
                else:
                    hi = mid
            target_list.append(10.0**hi)

    curves["ma_firas_eV"] = ma_firas.tolist()
    curves["g_firas_1nG_1Mpc_95"] = g_firas_95
    curves["g_firas_1nG_1Mpc_95_2xsig"] = g_firas_95_2x
    curves["g_firas_nohi_1nG_1Mpc_95"] = g_firas_nohi_95
    curves["g_firas_47pG_1Mpc_95"] = g_firas_47pG_95

    # Build detailed closure certificates including exact off-resonance bounds, open mass
    # intervals (where g_req < g_lim), and max P_{a->gamma} / R / min r0 at the bound itself.
    def make_cert(ma_arr, g_req, s_opt, lim_name, B0_G, ne0_cm3, f_fill, r0_ref,
                  omega0=2.5, iso_3d=False, evolve_density=True):
        g_lim = g_limit_conservative(ma_arr) if lim_name == "cons" else g_limit_stringent_icm(ma_arr)
        ratio = g_req / g_lim
        im_min = int(np.argmin(ratio))
        wp0 = float(omega_p_ev(ne0_cm3))
        wp1 = wp0 * ((1.0 + z_tgt)**1.5 if evolve_density else 1.0)
        m_lo = ma_arr <= 0.8 * wp0
        m_hi = ma_arr >= 1.25 * wp1
        open_idx = np.where(ratio < 1.0)[0]
        open_interval = [float(ma_arr[open_idx[0]]), float(ma_arr[open_idx[-1]])] if len(open_idx) > 0 else None
        # Compute max P_ag achieved right at g_lim across the resonance band
        res_mask = (ma_arr >= 0.8 * wp0) & (ma_arr <= 1.25 * wp1)
        g_bnd = float(g_lim[im_min])
        p_bnd, s_bnd = max_P_ag_over_s_evolving(
            z_tgt, g_bnd, ma_arr[res_mask], omega0_eV=omega0, B0_G=B0_G,
            ne0_cm3=ne0_cm3, f_fill=f_fill, iso_3d=iso_3d, evolve_density=evolve_density
        )
        ib = int(np.argmax(p_bnd))
        p_max_bnd = float(p_bnd[ib])
        return {
            "min_ratio_all": float(ratio[im_min]),
            "ma_at_min_all": float(ma_arr[im_min]),
            "s_opt_at_min_Mpc": float(s_opt[im_min]),
            "min_ratio_offres_low": float(np.min(ratio[m_lo])) if np.any(m_lo) else None,
            "min_ratio_offres_high": float(np.min(ratio[m_hi])) if np.any(m_hi) else None,
            "open_ma_interval_eV": open_interval,
            "g_bound_GeVinv": g_bnd,
            "max_P_at_bound": p_max_bnd,
            "ma_at_max_P_bound": float(ma_arr[res_mask][ib]),
            "s_at_max_P_bound_Mpc": float(s_bnd[ib]),
            "max_R_at_bound_for_r0": float(1.0 + p_max_bnd * (r0_ref - 0.5)),
            "min_r0_for_20pct_at_bound": float(0.5 + 0.20 / max(p_max_bnd, 1e-30)),
        }

    closure = {
        "void_1nG_caseI_z005_vs_cons": make_cert(ma_grid, *void_1nG["caseI"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 0.833333),
        "void_1nG_caseI_z005_vs_str": make_cert(ma_grid, *void_1nG["caseI"], "str", 1e-9, N_E_VOID_CM3, 1.0, 0.833333),
        "void_1nG_caseI_ceil_z005_vs_cons": make_cert(ma_grid, *void_1nG["caseI_ceil"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 1.0),
        "void_1nG_caseI_ceil_z005_vs_str": make_cert(ma_grid, *void_1nG["caseI_ceil"], "str", 1e-9, N_E_VOID_CM3, 1.0, 1.0),
        "void_1nG_r7p42_z005_vs_cons": make_cert(ma_grid, *void_1nG["r7p42"], "cons", 1e-9, N_E_VOID_CM3, 1.0, r0_ni),
        "void_1nG_r7p42_z005_vs_str": make_cert(ma_grid, *void_1nG["r7p42"], "str", 1e-9, N_E_VOID_CM3, 1.0, r0_ni),
        "void_1nG_r140_z005_vs_str": make_cert(ma_grid, *void_1nG["r140"], "str", 1e-9, N_E_VOID_CM3, 1.0, r0_fus),
        "void_1nG_iso3d_caseI_vs_cons": make_cert(ma_void_band, *void_1nG_iso3d["caseI"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 0.833333, iso_3d=True),
        "void_1nG_iso3d_caseI_ceil_vs_cons": make_cert(ma_void_band, *void_1nG_iso3d["caseI_ceil"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 1.0, iso_3d=True),
        "void_1nG_iso3d_r7p42_vs_str": make_cert(ma_void_band, *void_1nG_iso3d["r7p42"], "str", 1e-9, N_E_VOID_CM3, 1.0, r0_ni, iso_3d=True),
        "void_1nG_restB_caseI_vs_cons": make_cert(ma_void_band, *void_1nG_restB["caseI"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 0.833333, omega0=2.82 / (1.0 + z_tgt)),
        "void_1nG_restB_caseI_ceil_vs_cons": make_cert(ma_void_band, *void_1nG_restB["caseI_ceil"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 1.0, omega0=2.82 / (1.0 + z_tgt)),
        "void_1nG_restB_r7p42_vs_str": make_cert(ma_void_band, *void_1nG_restB["r7p42"], "str", 1e-9, N_E_VOID_CM3, 1.0, r0_ni, omega0=2.82 / (1.0 + z_tgt)),
        "void_1nG_obsB_caseI_vs_cons": make_cert(ma_void_band, *void_1nG_obsB["caseI"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 0.833333, omega0=2.82),
        "void_1nG_obsB_caseI_ceil_vs_cons": make_cert(ma_void_band, *void_1nG_obsB["caseI_ceil"], "cons", 1e-9, N_E_VOID_CM3, 1.0, 1.0, omega0=2.82),
        "void_1nG_obsB_r7p42_vs_str": make_cert(ma_void_band, *void_1nG_obsB["r7p42"], "str", 1e-9, N_E_VOID_CM3, 1.0, r0_ni, omega0=2.82),
        "void_47pG_caseI_z005_vs_cons": make_cert(ma_grid, *void_47pG["caseI"], "cons", 4.7e-11, N_E_VOID_CM3, 1.0, 0.833333),
        "void_47pG_caseI_ceil_z005_vs_cons": make_cert(ma_grid, *void_47pG["caseI_ceil"], "cons", 4.7e-11, N_E_VOID_CM3, 1.0, 1.0),
        "void_47pG_r7p42_z005_vs_cons": make_cert(ma_grid, *void_47pG["r7p42"], "cons", 4.7e-11, N_E_VOID_CM3, 1.0, r0_ni),
        "fil_50nG_evolving_caseI_vs_cons": make_cert(ma_grid, *fil_50nG["caseI"], "cons", 5e-8, 1e-5, 0.05, 0.833333),
        "fil_50nG_evolving_caseI_ceil_vs_cons": make_cert(ma_grid, *fil_50nG["caseI_ceil"], "cons", 5e-8, 1e-5, 0.05, 1.0),
        "fil_50nG_evolving_r7p42_vs_cons": make_cert(ma_grid, *fil_50nG["r7p42"], "cons", 5e-8, 1e-5, 0.05, r0_ni),
        "fil_50nG_evolving_r7p42_vs_str": make_cert(ma_grid, *fil_50nG["r7p42"], "str", 5e-8, 1e-5, 0.05, r0_ni),
        "fil_50nG_const_caseI_vs_cons": make_cert(ma_fil_band, *fil_50nG_const["caseI"], "cons", 5e-8, 1e-5, 0.05, 0.833333, evolve_density=False),
        "fil_50nG_const_caseI_ceil_vs_cons": make_cert(ma_fil_band, *fil_50nG_const["caseI_ceil"], "cons", 5e-8, 1e-5, 0.05, 1.0, evolve_density=False),
        "fil_50nG_const_r7p42_vs_str": make_cert(ma_fil_band, *fil_50nG_const["r7p42"], "str", 5e-8, 1e-5, 0.05, r0_ni, evolve_density=False),
        "sheet_10nG_caseI_z005_vs_cons": make_cert(ma_grid, *sheet_10nG["caseI"], "cons", 1e-8, N_E_SHEET_CM3, 0.40, 0.833333),
        "sheet_10nG_caseI_ceil_z005_vs_cons": make_cert(ma_grid, *sheet_10nG["caseI_ceil"], "cons", 1e-8, N_E_SHEET_CM3, 0.40, 1.0),
        "sheet_10nG_caseI_z005_vs_str": make_cert(ma_grid, *sheet_10nG["caseI"], "str", 1e-8, N_E_SHEET_CM3, 0.40, 0.833333),
        "sheet_10nG_r7p42_z005_vs_str": make_cert(ma_grid, *sheet_10nG["r7p42"], "str", 1e-8, N_E_SHEET_CM3, 0.40, r0_ni),
    }

    # Diagnostic comparison at exact m_a = omega_p(0): old static linearized vs exact static non-linearized (s <= D_c)
    def solve_static_exact_g(P_req, ma, B0_G, ne0_cm3, f_fill):
        gs = np.geomspace(1e-15, 1e-7, 161)
        for i, gv in enumerate(gs):
            p, s = exact_static_max_P_over_s(dc_005, gv, ma, omega0_eV=2.5, B0_G=B0_G, ne0_cm3=ne0_cm3, f_fill=f_fill)
            if p >= P_req:
                lo = gs[i - 1] if i > 0 else gv * 0.1
                hi = gv; s_best = s
                for _ in range(20):
                    mid = np.sqrt(lo * hi)
                    pm, sm = exact_static_max_P_over_s(dc_005, mid, ma, omega0_eV=2.5, B0_G=B0_G, ne0_cm3=ne0_cm3, f_fill=f_fill)
                    if pm >= P_req:
                        hi = mid; s_best = sm
                    else:
                        lo = mid
                return float(hi), float(s_best)
        return 1e-7, dc_005

    rate_c1 = 2.30 / dc_005
    rate_r7 = -np.log(1.0 - 1.5 * P_r7) / dc_005
    wp_s = float(omega_p_ev(N_E_SHEET_CM3))
    diag_rows = []
    for lbl, rate_l, P_req, ma0, B0, ne0, ff, glim, cert_key in [
        ("Void 1 nG, Case I (P>=0.60) vs cons", rate_c1, P_c1, wp_v, 1e-9, N_E_VOID_CM3, 1.0, 3.6e-12, "void_1nG_caseI_z005_vs_cons"),
        ("Void 1 nG, Case I (P>=0.60) vs str", rate_c1, P_c1, wp_v, 1e-9, N_E_VOID_CM3, 1.0, 6.3e-13, "void_1nG_caseI_z005_vs_str"),
        ("Void 47 pG, Case I (P>=0.60) vs cons", rate_c1, P_c1, wp_v, 4.7e-11, N_E_VOID_CM3, 1.0, 3.6e-12, "void_47pG_caseI_z005_vs_cons"),
        ("Void 1 nG, Case II (r0=7.42) vs str", rate_r7, P_r7, wp_v, 1e-9, N_E_VOID_CM3, 1.0, 6.3e-13, "void_1nG_r7p42_z005_vs_str"),
        ("Filament 50 nG, f=0.05, Case I vs cons", rate_c1, P_c1, wp_fil, 5e-8, 1e-5, 0.05, 3.6e-12, "fil_50nG_evolving_caseI_vs_cons"),
        ("Sheet 10 nG, f=0.40, Case I vs cons", rate_c1, P_c1, wp_s, 1e-8, N_E_SHEET_CM3, 0.40, 3.6e-12, "sheet_10nG_caseI_z005_vs_cons"),
    ]:
        g_sl = float(min_g_static_linearized(np.array([ma0]), rate_l, B0, ne0, f_fill=ff)[0])
        g_se, s_se = solve_static_exact_g(P_req, ma0, B0, ne0, ff)
        diag_rows.append({
            "case": lbl,
            "omega_p0_eV": ma0,
            "ratio_static_linearized_at_wp0": float(g_sl / glim),
            "ratio_static_exact_nonlin_at_wp0": float(g_se / glim),
            "s_static_exact_Mpc": s_se,
            "ratio_evolving_exact_min": float(closure[cert_key]["min_ratio_all"]),
        })

    return {"curves": curves, "closure_certificates": closure, "resonance_method_comparison": diag_rows}


# ---------------------------------------------------------------------------
# Deep-dive analysis of all 6 subtle loopholes
# ---------------------------------------------------------------------------
def analyze_loopholes(cosmo, firas, recomb_data):
    out = {}
    chi2_ae = cosmo.fit_alpha_eps()["chi2"]
    chi2_lcdm = cosmo.fit_alpha_eps(fix_alpha=1.0, fix_eps=0.0)["chi2"]

    # --- Loophole 1: IGM MSW Landau-Zener Resonance ---
    # Tune m_a = omega_p_void * (1 + z_*)^1.5 with z_* = 0.02 (just below SH0ES HF z>=0.023,
    # above calibrators z<=0.01!).
    # Exact density scale height along physical path l: |d ln n_e / dl| = 3 * H(z_*),
    # so H_n = c / (3 * H_0 * E(z_*)), and B(z_*) = B_0 * (1 + z_*)^2.
    z_star = 0.02
    ne0 = N_E_VOID_CM3
    ma_lz = float(omega_p_ev(ne0) * (1.0 + z_star)**1.5)
    Hn_Mpc = (C_KM_S / H0_FID) / (3.0 * float(E_lcdm(z_star)))
    Hn_eVinv = Hn_Mpc * MPC_TO_EV_INV
    l1_cases = []
    for label, g, B_G, r0 in [
        ("g=6.3e-13, B=1 nG (H1821+643 limit)", 6.3e-13, 1e-9, 25.0),
        ("g=3.6e-12, B=1 nG (NuSTAR SSC limit)", 3.6e-12, 1e-9, 1.3),
        ("g=5.0e-13, B=10 nG (enhanced sheet B)", 5.0e-13, 1e-8, 0.90),
        ("g=3.6e-12, B=0.047 nG (Jedamzik+19 PMF)", 3.6e-12, 4.7e-11, 1.0e4),
    ]:
        dag = delta_ag_ev(g, B_G * (1.0 + z_star)**2)
        def p_lz(omega_eV):
            dD = ma_lz**2 / (2.0 * omega_eV * Hn_eVinv)
            gam = 2.0 * np.pi * dag**2 / dD
            return float(1.0 - np.exp(-min(gam, 700.0)))

        # Rest-frame B-band (2.82 eV), V-band (2.25 eV), J-band (1.02 eV), H-band (0.75 eV)
        om_B, om_V, om_J, om_H = 2.82, 2.25, 1.02, 0.75
        pB = p_lz(om_B)
        # Set r0 to match raw B-band brightening R=1.20
        r0_eff = 0.5 + 0.20 / max(pB, 1e-12)
        R_B = 1.0 + pB * (r0_eff - 0.5)
        R_V = 1.0 + p_lz(om_V) * (r0_eff - 0.5)
        R_J = 1.0 + p_lz(om_J) * (r0_eff - 0.5)
        R_H = 1.0 + p_lz(om_H) * (r0_eff - 0.5)
        dm_B = -2.5 * np.log10(R_B)
        dm_V = -2.5 * np.log10(R_V)
        dm_J = -2.5 * np.log10(R_J)
        dm_H = -2.5 * np.log10(R_H)
        dc_BV = dm_B - dm_V
        # SALT2 color correction cancels -beta * dc_BV (beta = 3.1)!
        dm_SALT2 = dm_B - 3.1 * dc_BV
        # If instead tuned so dm_SALT2 = -0.20 mag: solve 1D for r0_salt
        def salt_res(r_try):
            db = -2.5 * np.log10(1.0 + pB * (r_try - 0.5))
            dv = -2.5 * np.log10(1.0 + p_lz(om_V) * (r_try - 0.5))
            return (db - 3.1 * (db - dv)) - (-0.20)
        r0_salt = None; dc_BV_salt = None; H0_H_salt = None; H0_J_salt = None
        if salt_res(1000.0) < 0.0 and salt_res(0.5) > 0.0:
            r0_salt = float(brentq(salt_res, 0.5, 1000.0))
            db_s = -2.5 * np.log10(1.0 + pB * (r0_salt - 0.5))
            dv_s = -2.5 * np.log10(1.0 + p_lz(om_V) * (r0_salt - 0.5))
            dj_s = -2.5 * np.log10(1.0 + p_lz(om_J) * (r0_salt - 0.5))
            dh_s = -2.5 * np.log10(1.0 + p_lz(om_H) * (r0_salt - 0.5))
            dc_BV_salt = float(db_s - dv_s)
            H0_J_salt = float(67.36 * 10.0**(-dj_s / 5.0))
            H0_H_salt = float(67.36 * 10.0**(-dh_s / 5.0))
        # Rest-frame B-band photon arrives at z_* with omega = om_B * (1+z_*)/(1+z)!
        def eta_lz(z_arr):
            z_a = np.asarray(z_arr, dtype=float)
            om_at_z = om_B * (1.0 + z_star) / (1.0 + z_a)
            p_arr = np.array([p_lz(o) if zz > z_star else 0.0 for o, zz in zip(om_at_z, z_a)])
            return 1.0 / np.sqrt(1.0 + p_arr * (r0_eff - 0.5))
        c2_lz, best_lz = cosmo.chi2_with_eta_fn(eta_lz, use_priors=True)

        # Also test FIRAS CMB distortion at z_* (exact 43 channels, single resonance crossing!)
        p_cmb_loss = np.array([0.5 * p_lz(om_ev * (1.0 + z_star)) for om_ev in firas["omega_eV"]])
        dc2_f, _, _, _, max_frac_f = firas_dchi2(firas, p_cmb_loss, marg_gal=True, sigma_inflate=1.0)
        dc2_f2, _, _, _, _ = firas_dchi2(firas, p_cmb_loss, marg_gal=True, sigma_inflate=2.0)
        # Inferred H0 in J and H bands for raw R_B = 1.20
        H0_J = 67.36 * 10.0**(-dm_J / 5.0)
        H0_H = 67.36 * 10.0**(-dm_H / 5.0)
        # Resonance width
        width_Mpc = (2.0 * dag / (ma_lz**2 / (2.0 * om_B * Hn_eVinv))) / MPC_TO_EV_INV
        # Also check actual L1 model at z_* = 0.010 (just below Pantheon+ zHD>0.01 cut!) and z_* = 0.10
        if "NuSTAR SSC" in label:
            for z_s_tag, z_s_val in [("L1_zstar_0p010_SSC", 0.010), ("L1_zstar_0p100_SSC", 0.100)]:
                ma_s = float(omega_p_ev(ne0) * (1.0 + z_s_val)**1.5)
                Hn_s = ((C_KM_S / H0_FID) / (3.0 * float(E_lcdm(z_s_val)))) * MPC_TO_EV_INV
                dag_s = delta_ag_ev(g, B_G * (1.0 + z_s_val)**2)
                def p_lz_s(omega_eV):
                    dD = ma_s**2 / (2.0 * omega_eV * Hn_s)
                    return float(1.0 - np.exp(-min(2.0 * np.pi * dag_s**2 / dD, 700.0)))
                pB_s = p_lz_s(om_B)
                r0_s_raw = 0.5 + 0.20 / max(pB_s, 1e-12)
                def eta_s_raw(za):
                    za_a = np.asarray(za, dtype=float)
                    oa = om_B * (1.0 + z_s_val) / (1.0 + za_a)
                    pa = np.array([p_lz_s(o) if zz > z_s_val else 0.0 for o, zz in zip(oa, za_a)])
                    return 1.0 / np.sqrt(1.0 + pa * (r0_s_raw - 0.5))
                def sr_s(rt):
                    db = -2.5 * np.log10(1.0 + pB_s * (rt - 0.5))
                    dv = -2.5 * np.log10(1.0 + p_lz_s(om_V) * (rt - 0.5))
                    return (db - 3.1 * (db - dv)) - (-0.20)
                r0_s_salt = float(brentq(sr_s, 0.5, 1000.0))
                def eta_s_salt(za):
                    za_a = np.asarray(za, dtype=float)
                    oa = om_B * (1.0 + z_s_val) / (1.0 + za_a)
                    ov = om_V * (1.0 + z_s_val) / (1.0 + za_a)
                    pb = np.array([p_lz_s(o) if zz > z_s_val else 0.0 for o, zz in zip(oa, za_a)])
                    pv = np.array([p_lz_s(o) if zz > z_s_val else 0.0 for o, zz in zip(ov, za_a)])
                    db = -2.5 * np.log10(1.0 + pb * (r0_s_salt - 0.5))
                    dv = -2.5 * np.log10(1.0 + pv * (r0_s_salt - 0.5))
                    return 10.0**((db - 3.1 * (db - dv)) / 5.0)
                c2_s_raw, _ = cosmo.chi2_with_eta_fn(eta_s_raw, use_priors=True)
                c2_s_salt, _ = cosmo.chi2_with_eta_fn(eta_s_salt, use_priors=True)
                out[z_s_tag] = {
                    "z_star": z_s_val, "m_a_eV": ma_s, "P_LZ_B": pB_s,
                    "r0_raw": r0_s_raw, "r0_salt": r0_s_salt,
                    "dchi2_raw_vs_alpha_eps": float(c2_s_raw - chi2_ae),
                    "dchi2_salt_vs_alpha_eps": float(c2_s_salt - chi2_ae),
                }
        l1_cases.append({
            "label": label,
            "g_GeVinv": g, "B_G": B_G, "m_a_eV": ma_lz,
            "P_LZ_B": pB,
            "width_Mpc": float(width_Mpc),
            "r0_for_RB_1p20": float(r0_eff),
            "E_a_erg_for_RB_1p20": float(r0_eff * 1.5e49),
            "dm_B": float(dm_B), "dm_V": float(dm_V), "dm_J": float(dm_J), "dm_H": float(dm_H),
            "delta_c_BV": float(dc_BV),
            "dm_SALT2_after_beta_c": float(dm_SALT2),
            "r0_for_SALT2_dm_m020": r0_salt,
            "delta_c_BV_for_SALT2_m020": dc_BV_salt,
            "H0_J_raw": float(H0_J), "H0_H_raw": float(H0_H),
            "H0_J_salt": H0_J_salt, "H0_H_salt": H0_H_salt,
            "chi2_DESI_Pantheon": float(c2_lz),
            "dchi2_vs_alpha_eps": float(c2_lz - chi2_ae),
            "firas_dchi2": float(dc2_f),
            "firas_dchi2_2xsig": float(dc2_f2),
            "firas_max_frac_after_dT": float(max_frac_f),
            "firas_P_loss_640GHz": float(p_cmb_loss[-1]),
            "QSO_dimming_mag_B": float(-2.5 * np.log10(1.0 - 0.5 * pB)),
        })
    out["L1_IGM_MSW_resonance"] = l1_cases

    # Exact coherent single-domain evolving-density transfer-matrix check at the optimal
    # void resonance peak m_a = 4.872e-15 eV (z_* = 0.0247) and at z_* = 0.010
    # (m_a = 4.768e-15 eV, just below the Pantheon+ zHD > 0.01 cut), directly linking
    # Section 5's open/thin-margin resonance band to color, redshift shape, and polarization.
    ma_peak = 4.872e-15
    ma_z010 = float(omega_p_ev(N_E_VOID_CM3) * (1.01**1.5))
    l1_exact = []
    for lbl, g_ex, ma_ex, r0_ex in [
        ("Void 1 nG g=3.6e-12 (SSC bound), z*=0.025, r0=0.88 (R_2.5=1.20)", 3.6e-12, ma_peak, 0.88),
        ("Void 1 nG g=3.6e-12 (SSC bound), z*=0.025, r0=1.05 (L1 LZ)", 3.6e-12, ma_peak, 1.05),
        ("Void 1 nG g=6.3e-13 (Cluster X-ray bound), z*=0.025, r0=7.42 (56Ni)", 6.3e-13, ma_peak, 7.420800943112463),
        ("Void 1 nG g=3.6e-12 (SSC bound), z*=0.010, r0=1.27 (R_B=1.20)", 3.6e-12, ma_z010, 1.2707),
    ]:
        def p_exact_rest(z_vec, om_emit):
            out_p = np.zeros(len(z_vec))
            for idx_z, zv in enumerate(z_vec):
                ns_z = max(400, min(2000, int(zv * 6000)))
                out_p[idx_z] = P_ag_evolving_multidomain(
                    float(zv), g_ex, ma_ex, omega0_eV=om_emit / (1.0 + float(zv)),
                    B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, f_fill=1.0,
                    n_sub_total=ns_z, evolve_density=True
                )
            return out_p

        pB_005 = float(p_exact_rest([0.05], 2.82)[0])
        pV_005 = float(p_exact_rest([0.05], 2.25)[0])
        p25_005 = float(P_ag_evolving_multidomain(0.05, g_ex, ma_ex, omega0_eV=2.5, s_Mpc=1e5, n_sub_total=800))
        RB = 1.0 + pB_005 * (r0_ex - 0.5)
        RV = 1.0 + pV_005 * (r0_ex - 0.5)
        dmB = -2.5 * np.log10(RB)
        dmV = -2.5 * np.log10(RV)
        dc_ex = dmB - dmV
        dm_salt = dmB - 3.1 * dc_ex
        Pi_005 = abs(pB_005 * (r0_ex - 0.5)) / RB
        pB_sn = p_exact_rest(cosmo.zHD, 2.82)
        pV_sn = p_exact_rest(cosmo.zHD, 2.25)
        eta_raw = 1.0 / np.sqrt(1.0 + pB_sn * (r0_ex - 0.5))
        db_sn = -2.5 * np.log10(1.0 + pB_sn * (r0_ex - 0.5))
        dv_sn = -2.5 * np.log10(1.0 + pV_sn * (r0_ex - 0.5))
        eta_salt = 10.0**((db_sn - 3.1 * (db_sn - dv_sn)) / 5.0)
        c2_raw, _ = cosmo.chi2_with_eta_fn(lambda z: eta_raw, use_priors=True)
        c2_salt, _ = cosmo.chi2_with_eta_fn(lambda z: eta_salt, use_priors=True)
        l1_exact.append({
            "label": lbl, "g_GeVinv": g_ex, "m_a_eV": ma_ex, "r0": r0_ex,
            "P_z005_2p5eV": p25_005, "P_z005_restB": pB_005, "R_z005_restB": float(RB),
            "dm_B_z005": float(dmB), "dc_BV_z005": float(dc_ex),
            "dm_SALT2_z005": float(dm_salt), "Pi_single_dom_z005": float(Pi_005),
            "dchi2_raw_vs_alpha_eps": float(c2_raw - chi2_ae),
            "dchi2_salt_vs_alpha_eps": float(c2_salt - chi2_ae),
        })
    out["L1_exact_coherent_crossing"] = l1_exact

    # Full 2D profile-likelihood scan over (m_a, r_0) across the ENTIRE void resonance
    # band [4.65, 5.42]e-15 eV (using actual Pantheon+ calibrator redshifts z_cal from
    # pantheon_catalog_stats.npz), minimizing jointly over (Omega_m, H_0, r_d, M_B, r_0)
    # for both flat-r_0 SALT2 and arbitrary colour-cancelling r_0(omega) ("raw") modes.
    cat_d = np.load(os.path.join(DATA_DIR, "pantheon_catalog_stats.npz"), allow_pickle=False)
    z_cal_rows = cat_d["zHD"][cat_d["is_cal"] == 1]
    wp0_v = float(omega_p_ev(N_E_VOID_CM3))
    ma_prof = np.linspace(0.99 * wp0_v, wp0_v * (1.10**1.5), 45)
    m_hf08 = (cosmo.zHD > 0.023) & (cosmo.zHD < 0.08)
    m_hf15 = (cosmo.zHD > 0.023) & (cosmo.zHD < 0.15)
    ones_sn = np.ones_like(cosmo.mb)
    Cinv_1 = cho_solve(cosmo.scho, ones_sn)
    sum_Cinv = float(ones_sn @ Cinv_1)
    sig_mb2, mb_pr = 0.027**2, -19.253
    rd_pr, sig_rd2 = 147.09, 0.26**2
    invE_f = 1.0 / E_lcdm(cosmo.zg, om=0.295, o_r=0.0)
    Iz_f = np.zeros_like(cosmo.zg)
    Iz_f[1:] = np.cumsum(0.5 * (invE_f[:-1] + invE_f[1:]) * np.diff(cosmo.zg))
    mu_fid = 25.0 + 5.0 * np.log10((C_KM_S / 69.2) * (1.0 + cosmo.zHEL) * np.interp(cosmo.zHD, cosmo.zg, Iz_f))

    def sn_chi2_fid(log_eta):
        r = cosmo.mb - (mu_fid + log_eta)
        Cinv_r = cho_solve(cosmo.scho, r)
        mb_b = (float(ones_sn @ Cinv_r) + mb_pr / sig_mb2) / (sum_Cinv + 1.0 / sig_mb2)
        dr = r - mb_b
        return float(dr @ (Cinv_r - mb_b * Cinv_1)) + (mb_b - mb_pr)**2 / sig_mb2

    def exact_chi2_eta_fast(eta_vec):
        if np.any(eta_vec <= 0.0):
            return 1e12
        log_eta = 5.0 * np.log10(eta_vec)
        def obj(p):
            om, h0, rd = p
            if not (0.15 < om < 0.45 and 55.0 < h0 < 85.0 and 130.0 < rd < 165.0):
                return 1e12
            rb = cosmo.dval - cosmo._bao_pred(om, h0, rd)
            c2 = float(rb @ cho_solve(cosmo.dcho, rb)) + (rd - rd_pr)**2 / sig_rd2
            invE = 1.0 / E_lcdm(cosmo.zg, om=om, o_r=0.0)
            Iz = np.zeros_like(cosmo.zg)
            Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(cosmo.zg))
            mu0 = 25.0 + 5.0 * np.log10((C_KM_S / h0) * (1.0 + cosmo.zHEL) * np.interp(cosmo.zHD, cosmo.zg, Iz)) + log_eta
            r = cosmo.mb - mu0
            Cinv_r = cho_solve(cosmo.scho, r)
            mb_b = (float(ones_sn @ Cinv_r) + mb_pr / sig_mb2) / (sum_Cinv + 1.0 / sig_mb2)
            dr = r - mb_b
            return c2 + float(dr @ (Cinv_r - mb_b * Cinv_1)) + (mb_b - mb_pr)**2 / sig_mb2
        res = minimize(obj, [0.295, 69.2, 147.09], method="Nelder-Mead",
                       options={"xatol": 1e-4, "fatol": 1e-3, "maxiter": 400})
        return float(res.fun)

    def p_mat_rest(z_vec, g_val, om_emit):
        P = np.zeros((len(z_vec), len(ma_prof)))
        for idx_z, zv in enumerate(z_vec):
            zf = float(zv)
            if zf <= 0.0:
                continue
            ns = max(200, min(1200, int(zf * 4000)))
            P[idx_z, :] = P_ag_evolving_multidomain(
                zf, g_val, ma_prof, omega0_eV=om_emit / (1.0 + zf),
                B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, f_fill=1.0,
                n_sub_total=ns, evolve_density=True
            )
        return P

    l1_prof = []
    for g_pr, glbl, r0_cap in [
        (3.6e-12, "Void 1 nG g=3.6e-12 (SSC bound), r0<=7.42", 7.420800943112463),
        (6.3e-13, "Void 1 nG g=6.3e-13 (Cluster X-ray bound), r0<=7.42", 7.420800943112463),
        (6.3e-13, "Void 1 nG g=6.3e-13 (Cluster X-ray bound), r0<=140", 139.67276678153692),
    ]:
        PBs = p_mat_rest(cosmo.zHD, g_pr, 2.82)
        PVs = p_mat_rest(cosmo.zHD, g_pr, 2.25)
        PBc = p_mat_rest(z_cal_rows, g_pr, 2.82)
        PVc = p_mat_rest(z_cal_rows, g_pr, 2.25)
        avg_rel_PB = np.mean(PBs[m_hf15, :], axis=0) - np.mean(PBc, axis=0)
        ia = int(np.argmax(avg_rel_PB))
        entry = {
            "label": glbl, "g_GeVinv": g_pr, "r0_cap": r0_cap,
            "max_HF_rel_P_B": float(avg_rel_PB[ia]),
            "ma_at_max_HF_rel_P_B": float(ma_prof[ia]),
            "max_HF_R_at_r0_cap": float(1.0 + avg_rel_PB[ia] * (r0_cap - 0.5)),
            "modes": {},
        }
        r0_grid = np.concatenate([[0.5], 0.5 + np.geomspace(0.05, r0_cap - 0.5, 36)])
        for mode in ("raw", "salt2"):
            for tag, rmin in (("unconstrained", None), ("R_HF_ge_1p18", 1.18)):
                cands = []
                for j in range(len(ma_prof)):
                    pBs, pVs, pBc, pVc = PBs[:, j], PVs[:, j], PBc[:, j], PVc[:, j]
                    def eval_dm(r0_v):
                        RBs = np.maximum(1.0 + pBs * (r0_v - 0.5), 1e-10)
                        RVs = np.maximum(1.0 + pVs * (r0_v - 0.5), 1e-10)
                        RBc = np.maximum(1.0 + pBc * (r0_v - 0.5), 1e-10)
                        RVc = np.maximum(1.0 + pVc * (r0_v - 0.5), 1e-10)
                        dmBs, dmVs = -2.5 * np.log10(RBs), -2.5 * np.log10(RVs)
                        dmBc, dmVc = -2.5 * np.log10(RBc), -2.5 * np.log10(RVc)
                        dm_rel = (dmBs - np.mean(dmBc)) if mode == "raw" else ((dmBs - 3.1 * (dmBs - dmVs)) - np.mean(dmBc - 3.1 * (dmBc - dmVc)))
                        R_hf = float(np.mean(10.0**(-dm_rel[m_hf15] / 2.5)))
                        return dm_rel, R_hf, dmBs, dmVs, dmBc, dmVc, RBs
                    r0_try_list = list(r0_grid)
                    if rmin is not None:
                        _, r_hi = eval_dm(r0_cap)[:2]
                        if r_hi < rmin:
                            continue
                        # Find exact threshold r0 where R_hf == rmin using brentq
                        for idx_r in range(1, len(r0_grid)):
                            if eval_dm(r0_grid[idx_r])[1] >= rmin and eval_dm(r0_grid[idx_r - 1])[1] < rmin:
                                r_thr = float(brentq(lambda rv: eval_dm(rv)[1] - rmin, r0_grid[idx_r - 1], r0_grid[idx_r], xtol=1e-4))
                                r0_try_list.append(r_thr)
                                break
                    best_j = (1e12, None)
                    for r0_v in r0_try_list:
                        dm_rel, R_hf = eval_dm(r0_v)[:2]
                        if rmin is not None and R_hf < rmin - 1e-4:
                            continue
                        c2_f = sn_chi2_fid(dm_rel)
                        if c2_f < best_j[0]:
                            best_j = (c2_f, r0_v)
                    if best_j[1] is not None:
                        cands.append((best_j[0], j, best_j[1]))
                if not cands:
                    entry["modes"][f"{mode}_{tag}"] = {"feasible": False}
                    continue
                cands.sort(key=lambda x: x[0])
                best_m = (1e12, None)
                for _, j, r0_c in cands[:6]:
                    pBs, pVs, pBc, pVc = PBs[:, j], PVs[:, j], PBc[:, j], PVc[:, j]
                    lo = max(0.5, r0_c * 0.85 if r0_c > 0.55 else 0.5)
                    hi = min(r0_cap, r0_c * 1.15 if r0_c > 0.5 else 0.65)
                    r_ref_pts = np.unique(np.concatenate([[r0_c], np.linspace(lo, hi, 5)]))
                    for r0_t in r_ref_pts:
                        RBs = np.maximum(1.0 + pBs * (r0_t - 0.5), 1e-10)
                        RVs = np.maximum(1.0 + pVs * (r0_t - 0.5), 1e-10)
                        RBc = np.maximum(1.0 + pBc * (r0_t - 0.5), 1e-10)
                        RVc = np.maximum(1.0 + pVc * (r0_t - 0.5), 1e-10)
                        dmBs, dmVs = -2.5 * np.log10(RBs), -2.5 * np.log10(RVs)
                        dmBc, dmVc = -2.5 * np.log10(RBc), -2.5 * np.log10(RVc)
                        dm_rel = (dmBs - np.mean(dmBc)) if mode == "raw" else ((dmBs - 3.1 * (dmBs - dmVs)) - np.mean(dmBc - 3.1 * (dmBc - dmVc)))
                        R_hf = float(np.mean(10.0**(-dm_rel[m_hf15] / 2.5)))
                        if rmin is not None and R_hf < rmin - 1e-4:
                            continue
                        c2_t = exact_chi2_eta_fast(10.0**(dm_rel / 5.0))
                        if c2_t < best_m[0]:
                            dc_rel = float(np.mean(dmBs[m_hf08] - dmVs[m_hf08]) - np.mean(dmBc - dmVc))
                            Pi_hf = float(np.mean(np.abs(pBs[m_hf15] * (r0_t - 0.5)) / RBs[m_hf15]))
                            best_m = (c2_t, float(ma_prof[j]), float(r0_t), R_hf, dc_rel, Pi_hf)
                c2b, mab, r0b, Rhfb, dcb, Pib = best_m
                entry["modes"][f"{mode}_{tag}"] = {
                    "feasible": True,
                    "min_chi2": float(c2b),
                    "dchi2_vs_alpha_eps": float(c2b - chi2_ae),
                    "dchi2_vs_lcdm": float(c2b - chi2_lcdm),
                    "m_a_eV": mab,
                    "r0": r0b,
                    "R_HF_mean": Rhfb,
                    "dc_BV_HF_minus_cal": dcb,
                    "Pi_HF_mean": Pib,
                }
        l1_prof.append(entry)
    out["L1_void_resonance_profile_likelihood"] = l1_prof

    # --- Loophole 2: Super-coherent void plasma cancellation (m_a = omega_p_void) ---
    ma_vc = float(omega_p_ev(N_E_VOID_CM3))
    l2_cases = []
    for label, g, s_Mpc, r0 in [
        ("g=6.3e-13, B=1 nG, s=1211 Mpc (opt)", 6.3e-13, 1211.3, 0.85),
        ("g=3.6e-12, B=1 nG, s=212 Mpc (opt)", 3.6e-12, 212.0, 0.85),
        ("g=3.6e-12, B=1 nG, s=212 Mpc (r0=7.42 56Ni)", 3.6e-12, 212.0, 7.420800943112463),
        ("g=3.6e-12, B=1 nG, s=10 Mpc (multi-dom)", 3.6e-12, 10.0, 0.85),
    ]:
        # MC at z=0.05 and z=0.5 (with full 3D cell_3d random B orientation => exact scatter!)
        mc005 = propagate_3state_mc(0.05, g, ma_vc, 2.5, B0_G=1e-9, s_Mpc=s_Mpc,
                                    n_e0_cm3=N_E_VOID_CM3, n_mc=1600, n_sub=4, seed=101,
                                    field_mode="cell_3d", r0_init=r0)
        mc050 = propagate_3state_mc(0.50, g, ma_vc, 2.5, B0_G=1e-9, s_Mpc=s_Mpc,
                                    n_e0_cm3=N_E_VOID_CM3, n_mc=1600, n_sub=4, seed=102,
                                    field_mode="cell_3d", r0_init=r0)
        # Also evaluate chromatic shift B (2.82 eV) vs V (2.25 eV) at z=0.5
        mc050_B = propagate_3state_mc(0.50, g, ma_vc, 2.82, B0_G=1e-9, s_Mpc=s_Mpc,
                                      n_e0_cm3=N_E_VOID_CM3, n_mc=1600, n_sub=4, seed=102,
                                      field_mode="cell_3d", r0_init=r0)
        mc050_V = propagate_3state_mc(0.50, g, ma_vc, 2.25, B0_G=1e-9, s_Mpc=s_Mpc,
                                      n_e0_cm3=N_E_VOID_CM3, n_mc=1600, n_sub=4, seed=102,
                                      field_mode="cell_3d", r0_init=r0)
        # Sheet mismatch test: if real sightline passes through sheets (3.0e-8 cm^-3) instead of pure void!
        mc050_sh = propagate_3state_mc(0.50, g, ma_vc, 2.5, B0_G=1e-9, s_Mpc=s_Mpc,
                                       n_e0_cm3=N_E_SHEET_CM3, n_mc=800, n_sub=4, seed=103,
                                       field_mode="cell_3d", r0_init=r0)
        l2_cases.append({
            "label": label, "g_GeVinv": g, "m_a_eV": ma_vc, "s_Mpc": s_Mpc, "r0": r0,
            "z005_dm_mean": mc005["dm_mean"], "z005_dm_std": mc005["dm_std"], "z005_Pi": mc005["Pi_mean"],
            "z050_dm_mean": mc050["dm_mean"], "z050_dm_std": mc050["dm_std"], "z050_Pi": mc050["Pi_mean"],
            "z050_dc_BV": mc050_B["dm_mean"] - mc050_V["dm_mean"],
            "z050_sheet_dm_mean": mc050_sh["dm_mean"],
            "z005_n_dom": mc005["n_dom"],
        })
    out["L2_void_plasma_cancellation"] = l2_cases

    # Broadband B-band (2.5-3.1 eV) polarization check across small s = 0.5..50 Mpc at m_a = omega_p_void
    om_B_band = np.linspace(2.5, 3.1, 5)
    l2_small_s = []
    for s_sm in [0.5, 2.0, 10.0, 50.0]:
        bb = propagate_broadband_mc(0.50, 3.6e-12, ma_vc, om_B_band, B0_G=1e-9,
                                    s_Mpc=s_sm, n_e0_cm3=N_E_VOID_CM3, f_fill=1.0,
                                    n_mc=200, seed=55, r0_init=3.5)
        l2_small_s.append({"s_Mpc": s_sm, "r0": 3.5, **bb})
    out["L2_small_s_broadband_pol"] = l2_small_s

    # --- Loophole 3: Cosmic-web filaments / sheets (smooth rising eta(z) fit to Pantheon+ + DESI DR2) ---
    l3_cases = []
    for label, g, B_G, ne0, s_Mpc, f_fill, r0, ma in [
        ("Sheet B=10nG, g=3.6e-12, f=0.4, m=0", 3.6e-12, 1e-8, N_E_SHEET_CM3, 1.8, 0.4, 0.85, 0.0),
        ("Filament B=50nG, ne=1e-5, g=3.6e-12, f=0.05, m=0", 3.6e-12, 5e-8, 1e-5, 0.01, 0.05, 0.85, 0.0),
        ("Filament B=20nG, ne=2e-6, g=3.6e-12, f=0.05, m=0", 3.6e-12, 2e-8, 2e-6, 0.03, 0.05, 0.85, 0.0),
        ("Filament B=100nG, ne=1e-6, g=3.6e-12, f=0.1, m=0 (extreme)", 3.6e-12, 1e-7, 1e-6, 0.05, 0.1, 0.85, 0.0),
        ("Filament B=100nG, ne=1e-6, g=3.6e-12, f=0.1, r0=3.0 (extreme)", 3.6e-12, 1e-7, 1e-6, 0.05, 0.1, 3.0, 0.0),
        ("Resonant sheet B=10nG, ne=3e-8, f=0.4, s=10 Mpc, m=wp_sheet", 3.6e-12, 1e-8, N_E_SHEET_CM3, 10.0, 0.4, 0.85, float(omega_p_ev(N_E_SHEET_CM3))),
    ]:
        # Evaluate eta(z) on a grid and interpolate
        zg_e = np.unique(np.concatenate([[0.0], np.geomspace(1e-3, 2.4, 40)]))
        p_e = np.array([
            P_ag_cell_integral(zz, g, ma, 2.5, B0_G=B_G, s_Mpc=s_Mpc,
                               n_e0_cm3=ne0, f_fill=f_fill, n_steps=200)
            for zz in zg_e
        ])
        eta_e = 1.0 / np.sqrt(1.0 + p_e * (r0 - 0.5))
        c2, bp = cosmo.chi2_with_eta_fn(lambda z: np.interp(z, zg_e, eta_e), use_priors=True)
        # QSO opacity <dtau/dz> in z in [0.3, 2.3] (for photon-only QSO: P_gg = 1 - 0.5 * P_ag)
        p_03 = P_ag_cell_integral(0.3, g, ma, 2.5, B0_G=B_G, s_Mpc=s_Mpc, n_e0_cm3=ne0, f_fill=f_fill, n_steps=200)
        p_23 = P_ag_cell_integral(2.3, g, ma, 2.5, B0_G=B_G, s_Mpc=s_Mpc, n_e0_cm3=ne0, f_fill=f_fill, n_steps=200)
        tau_03 = -np.log(1.0 - 0.5 * p_03)
        tau_23 = -np.log(1.0 - 0.5 * p_23)
        l3_entry = {
            "label": label, "r0": r0,
            "P_ag_z005": float(np.interp(0.05, zg_e, p_e)),
            "P_ag_z050": float(np.interp(0.50, zg_e, p_e)),
            "P_ag_z100": float(np.interp(1.00, zg_e, p_e)),
            "eta_z005": float(np.interp(0.05, zg_e, eta_e)),
            "eta_z050": float(np.interp(0.50, zg_e, eta_e)),
            "eta_z100": float(np.interp(1.00, zg_e, eta_e)),
            "chi2_DESI_Pantheon": float(c2),
            "dchi2_vs_alpha_eps": float(c2 - chi2_ae),
            "dchi2_vs_lcdm": float(c2 - chi2_lcdm),
            "QSO_avg_dtau_dz_03_23": float((tau_23 - tau_03) / 2.0),
        }
        if "Resonant sheet" in label:
            bb_sh = propagate_broadband_mc(0.50, g, ma, om_B_band, B0_G=B_G,
                                           s_Mpc=s_Mpc, n_e0_cm3=ne0, f_fill=f_fill,
                                           n_mc=400, seed=88, r0_init=r0)
            l3_entry["broadband_pol_z050"] = bb_sh
        l3_cases.append(l3_entry)
    out["L3_filaments_and_sheets"] = l3_cases

    # Dedicated resonant sheet & filament broadband polarization / scatter / zero-hit MC checks
    # directly closing the open resonance bands identified in Section 5.
    wp_fil50 = float(omega_p_ev(1e-5))
    l3_res_mc = []
    for lbl, z_m, g_m, ma_m, B_m, s_m, ne_m, ff_m, r0_m, ev_m, nsub_m in [
        ("Evolving sheet 10nG, g=3.6e-12, s=20 Mpc, z=0.05", 0.05, 3.6e-12, 6.671e-15, 1e-8, 20.0, N_E_SHEET_CM3, 0.40, 0.85, True, 16),
        ("Evolving sheet 10nG, g=3.6e-12, s=20 Mpc, z=0.50", 0.50, 3.6e-12, 6.671e-15, 1e-8, 20.0, N_E_SHEET_CM3, 0.40, 0.85, True, 4),
        ("Evolving sheet 10nG, g=6.3e-13, s=110 Mpc, z=0.05", 0.05, 6.3e-13, 6.790e-15, 1e-8, 110.0, N_E_SHEET_CM3, 0.40, 1.20, True, 64),
        ("Collapsed const-ne filament 50nG, g=3.6e-12, s=6.3 Mpc, z=0.05", 0.05, 3.6e-12, wp_fil50, 5e-8, 6.28, 1e-5, 0.05, 0.85, False, 1),
        ("Collapsed const-ne filament 50nG, g=3.6e-12, s=6.3 Mpc, z=0.50", 0.50, 3.6e-12, wp_fil50, 5e-8, 6.28, 1e-5, 0.05, 0.85, False, 1),
        ("Collapsed const-ne filament 50nG, g=6.3e-13, s=36 Mpc, z=0.05", 0.05, 6.3e-13, wp_fil50, 5e-8, 36.0, 1e-5, 0.05, 1.20, False, 1),
        ("Evolving filament 50nG, g=3.6e-12, s=1.0 Mpc, z=0.05 (r0=3.1)", 0.05, 3.6e-12, 1.240e-13, 5e-8, 1.0, 1e-5, 0.05, 3.10, True, 4),
    ]:
        bb = propagate_broadband_mc(
            z_m, g_m, ma_m, om_B_band, B0_G=B_m, s_Mpc=s_m, n_e0_cm3=ne_m,
            f_fill=ff_m, n_mc=400, seed=99, r0_init=r0_m, evolve_density=ev_m, n_sub=nsub_m
        )
        l3_res_mc.append({"label": lbl, "z": z_m, "g_GeVinv": g_m, "m_a_eV": ma_m,
                          "s_Mpc": s_m, "r0": r0_m, "evolve_density": ev_m, **bb})
    out["L3_resonant_structures_mc"] = l3_res_mc

    # --- Loophole 4: Late-time seeded B-fields (z_B = 2, 5, 10) ---
    l4_cases = []
    for z_B in [2.0, 5.0, 10.0, 1100.0]:
        for g in [3.6e-12, 3.78e-11]:
            ploss = np.array([
                0.5 * P_ag_firas_exact(
                    g, 0.0, om_ev, recomb_data, B0_G=1e-9, s_Mpc=1.0,
                    z_max=1100.0, z_B=z_B, n_grid=2000,
                    include_hi=True, include_cmb=True
                )
                for om_ev in firas["omega_eV"]
            ])
            dc2, _, _, _, mf = firas_dchi2(firas, ploss, marg_gal=True, sigma_inflate=1.0)
            l4_cases.append({
                "z_B": z_B, "g_GeVinv": g,
                "firas_dchi2": float(dc2),
                "firas_max_frac_after_dT": float(mf),
                "firas_P_loss_640GHz": float(ploss[-1]),
            })
    out["L4_late_time_seeded_B_firas"] = l4_cases

    # --- Loophole 5: Milky Way reconversion ---
    l5_cases = []
    for g in [6.3e-13, 3.6e-12, 5.3e-12, 5.8e-11]:
        p_mw_avg = float(2.0 * (delta_ag_ev(g, 3e-6) / (omega_p_ev(0.03)**2 / (2.0 * 2.5)))**2)
        r0_mw = 0.5 + 0.20 / p_mw_avg
        l5_cases.append({
            "g_GeVinv": g,
            "P_ag_MW_avg": p_mw_avg,
            "r0_needed_for_20pct": float(r0_mw),
            "induced_linear_pol_if_20pct": 0.20 / 1.20,
            "relative_shift_far_vs_cal": "NEGATIVE (dimming): (1+z)^-2 omega^2 scaling",
        })
    out["L5_Milky_Way"] = l5_cases

    # --- Loophole 6: Photon-ALP-Dark-Photon 3-state (Choi et al. 2018) ---
    l6_cases = []
    for ma, chi, Bp_G, m_gp in [
        (1e-11, 0.0, 1e-5, 1e-11),
        (1e-11, 1e-6, 1e-5, 1e-11),
        (1e-11, 1e-6, 1e-5, 1e-14),
        (1e-6, 1e-6, 1e-5, 1e-6),
        (1e-14, 1e-6, 1e-5, 1e-14),
    ]:
        dp = dark_photon_4state_max_conv(
            g_ag_GeVinv=3.6e-12, g_agp_GeVinv=1e-9, chi_mix=chi,
            B_G=1e-9, Bp_G=Bp_G, omega_eV=2.5,
            m_a_eV=ma, m_gp_eV=m_gp, n_e_cm3=N_E_VOID_CM3, L_Mpc=1.0
        )
        l6_cases.append({
            "m_a_eV": ma, "chi": chi, "Bp_G": Bp_G, "m_gp_eV": m_gp,
            "P_a_to_gamma_1Mpc": dp["P_a_to_gamma"],
            "P_a_to_gammap_1Mpc": dp["P_a_to_gammap"],
            "P_a_to_gamma_sup_all_L": dp["P_a_to_gamma_sup_over_L"],
            "N1000_bound": float(min(1.0, 1000.0 * dp["P_a_to_gamma_sup_over_L"])),
        })
    out["L6_dark_photon_extension"] = l6_cases

    # Also test a pure weak-mixing rising curve P_ag(z) = 0.02 * z (r0=10.5 => R(1)=1.20)
    # and an exact constant eta=0.91 benchmark on real Pantheon+ + DESI DR2
    c2_const, bp_const = cosmo.chi2_with_eta_fn(lambda z: np.full_like(z, 0.91), use_priors=True)
    c2_const_92, _ = cosmo.chi2_with_eta_fn(lambda z: np.full_like(z, 0.92), use_priors=True)
    c2_rise_z, _ = cosmo.chi2_with_eta_fn(lambda z: 1.0 / np.sqrt(1.0 + 0.20 * z / 0.5), use_priors=True)
    c2_rise_z2, _ = cosmo.chi2_with_eta_fn(lambda z: 1.0 / np.sqrt(1.0 + 0.20 * (z / 0.5)**2), use_priors=True)
    c2_drop, _ = cosmo.chi2_with_eta_fn(lambda z: 1.0 / np.sqrt(1.0 + 0.20 / (1.0 + z)), use_priors=True)
    c2_drop2, _ = cosmo.chi2_with_eta_fn(lambda z: 1.0 / np.sqrt(1.0 + 0.20 / (1.0 + z)**2), use_priors=True)
    out["template_chi2_DESI_Pantheon"] = {
        "LCDM_eta_1": float(chi2_lcdm),
        "LCDM_alpha_eps_best": float(chi2_ae),
        "const_eta_0p91": float(c2_const),
        "const_eta_0p92": float(c2_const_92),
        "weak_mix_linear_z_R1p2_at_0p5": float(c2_rise_z),
        "weak_mix_quad_z2_R1p2_at_0p5": float(c2_rise_z2),
        "res_restframe_1_over_1pz": float(c2_drop),
        "fast_osc_1_over_1pz2": float(c2_drop2),
    }
    return out


# ---------------------------------------------------------------------------
# Full numerical convergence suite (one resolution beyond what we rely on)
# ---------------------------------------------------------------------------
def run_convergence_suite(firas, recomb_data):
    conv = {}
    # 1. Sub-step convergence N_sub = 1, 2, 4, 8 (cell_3d at z=0.5, g=5e-12, m=0)
    sub_rows = []
    for n_sub in [1, 2, 4, 8]:
        r = propagate_3state_mc(0.5, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=1.0,
                                n_mc=400, n_sub=n_sub, seed=2026, field_mode="cell")
        sub_rows.append({"N_sub": n_sub, "n_seg": r["n_seg"], "P_ag": r["P_ag_mean"],
                         "P_ag_se": r["P_ag_se"], "unit_err": r["unitarity_matrix_err"],
                         "id_err": r["unitarity_identity_err"]})
    conv["cell_N_sub"] = sub_rows

    # 2. MC sample convergence N_mc = 100, 400, 1600, 6400 vs exact analytic discrete
    p_an = P_ag_cell_integral(0.5, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=1.0, exact_discrete=True)
    mc_rows = []
    for n_mc in [100, 400, 1600, 6400]:
        r = propagate_3state_mc(0.5, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=1.0,
                                n_mc=n_mc, n_sub=1, seed=77, field_mode="cell")
        mc_rows.append({"N_mc": n_mc, "P_ag": r["P_ag_mean"], "P_ag_se": r["P_ag_se"],
                        "P_analytic": p_an, "diff": r["P_ag_mean"] - p_an,
                        "z_score": (r["P_ag_mean"] - p_an) / r["P_ag_se"]})
    conv["cell_N_mc"] = mc_rows

    # 3. Kolmogorov continuous GRF convergence N_modes = 64, 128, 256, 512, 1024 (at z=0.2, s=5 Mpc, n_sub=4)
    kolm_rows = []
    for nk in [64, 128, 256, 512, 1024]:
        r = propagate_3state_mc(0.2, 5e-12, 0.0, 2.5, B0_G=1e-9, s_Mpc=5.0,
                                n_mc=400, n_sub=4, seed=314, field_mode="kolmogorov",
                                kolm_n_modes=nk)
        kolm_rows.append({"N_modes": nk, "n_seg": r["n_seg"], "P_ag": r["P_ag_mean"],
                          "P_ag_se": r["P_ag_se"], "P_ag_std": r["P_ag_std"]})
    conv["kolmogorov_N_modes"] = kolm_rows

    # 4. Landau-Zener DOP853 vs analytic across half_span_widths = 10, 20, 40, 80
    lz_rows = []
    for hs in [10.0, 20.0, 40.0, 80.0]:
        r = landau_zener_exact_check(3e-12, 1e-9, 2.5, 5.05e-15, 1482.7,
                                     half_span_widths=hs, profile="linear")
        lz_rows.append({"half_span": hs, "P_analytic": r["P_analytic"],
                        "P_ode": r["P_ode"], "abs_err": r["abs_err"]})
    conv["landau_zener_span"] = lz_rows

    # 5. FIRAS exact LZ+smooth z-integral refinement n_grid = 1000..16000 & M_cut sensitivity
    firas_rows = []
    for ns in [1000, 2000, 4000, 8000, 16000]:
        p, tr, tn = P_ag_firas_exact(
            1e-13, 0.0, firas["omega_eV"][16], recomb_data, B0_G=1e-9, s_Mpc=1.0,
            z_max=1100.0, n_grid=ns, include_hi=True, include_cmb=True, M_cut=10.0,
            return_parts=True
        )
        firas_rows.append({"n_steps": ns, "tau_res": float(tr), "tau_nr": float(tn),
                           "P_loss_300GHz_g1e13": float(0.5 * p)})
    conv["firas_n_steps"] = firas_rows
    mcut_rows = []
    for mc in [2.0, 5.0, 10.0, 20.0]:
        p, tr, tn = P_ag_firas_exact(
            1e-13, 0.0, firas["omega_eV"][16], recomb_data, B0_G=1e-9, s_Mpc=1.0,
            z_max=1100.0, n_grid=2000, include_hi=True, include_cmb=True, M_cut=mc,
            return_parts=True
        )
        mcut_rows.append({"M_cut": mc, "tau_res": float(tr), "tau_nr": float(tn),
                          "P_loss_300GHz_g1e13": float(0.5 * p)})
    conv["firas_M_cut"] = mcut_rows

    # 6. Analytic continuum integral vs exact discrete product (non-resonant & strong overshoot)
    disc_rows = []
    for name, z, g, ma, s in [
        ("weak z=0.5 g=5e-12 m=0", 0.5, 5e-12, 0.0, 1.0),
        ("strong z=0.5 g=5e-11 m=0", 0.5, 5e-11, 0.0, 1.0),
        ("resonant-tuned z=0.5 g=3.6e-12 m=wp", 0.5, 3.6e-12, float(omega_p_ev(N_E_VOID_CM3)), 212.0),
    ]:
        pc = P_ag_cell_integral(z, g, ma, 2.5, B0_G=1e-9, s_Mpc=s, n_steps=800, exact_discrete=False)
        pd = P_ag_cell_integral(z, g, ma, 2.5, B0_G=1e-9, s_Mpc=s, n_steps=800, exact_discrete=True)
        disc_rows.append({"case": name, "P_continuum": pc, "P_discrete": pd, "abs_diff": abs(pc - pd)})
    conv["continuum_vs_discrete"] = disc_rows

    # 7. Exact evolving-density propagator convergence (N_sub vs DOP853, 5-dom vs 3x3 MC, grid refinement)
    ma_pk = 4.872e-15
    p_ode_ref = single_domain_ode_check(0.05, 3.6e-12, ma_pk, omega0_eV=2.5, B0_G=1e-9, ne0_cm3=N_E_VOID_CM3)
    ev_sub_rows = []
    for nsub in [80, 160, 400, 800, 1600]:
        ptm = P_ag_evolving_multidomain(0.05, 3.6e-12, ma_pk, omega0_eV=2.5, B0_G=1e-9,
                                        ne0_cm3=N_E_VOID_CM3, s_Mpc=300.0, n_sub_total=nsub)
        ev_sub_rows.append({"n_sub_total": nsub, "P_tm": float(ptm), "P_ode": float(p_ode_ref),
                            "abs_diff": float(abs(ptm - p_ode_ref))})
    conv["evolving_N_sub_vs_DOP853"] = ev_sub_rows

    p_5d_exact = P_ag_evolving_multidomain(0.05, 3.6e-12, ma_pk, omega0_eV=2.5, B0_G=1e-9,
                                           ne0_cm3=N_E_VOID_CM3, s_Mpc=44.0, n_sub_total=400)
    mc_5d = propagate_3state_mc(0.05, 3.6e-12, ma_pk, 2.5, B0_G=1e-9, s_Mpc=44.0,
                                n_e0_cm3=N_E_VOID_CM3, n_mc=4000, n_sub=80, seed=1, field_mode="cell")
    conv["evolving_5dom_vs_MC"] = {
        "P_exact": float(p_5d_exact),
        "P_mc": float(mc_5d["P_ag_mean"]),
        "P_mc_se": float(mc_5d["P_ag_se"]),
        "z_score": float((mc_5d["P_ag_mean"] - p_5d_exact) / mc_5d["P_ag_se"]),
    }

    wp_v = float(omega_p_ev(N_E_VOID_CM3))
    ma_base = np.linspace(0.95 * wp_v, 1.05 * wp_v * (1.05**1.5), 61)
    ma_fine = np.linspace(0.95 * wp_v, 1.05 * wp_v * (1.05**1.5), 241)
    N_fine = [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 22, 28, 36, 45, 60, 75, 100, 125, 170, 220,
              300, 400, 600, 800, 1400, 2000, 4000, 6000, 12000, 20000, 50000, 100000]
    grid_ref = []
    for g_chk in [3.6e-12, 6.3e-13]:
        p_b, _ = max_P_ag_over_s_evolving(0.05, g_chk, ma_base, n_sub_total=160)
        p_f, _ = max_P_ag_over_s_evolving(0.05, g_chk, ma_fine, N_list=N_fine, n_sub_total=320)
        grid_ref.append({
            "g_GeVinv": g_chk,
            "P_max_base": float(np.max(p_b)),
            "P_max_fine": float(np.max(p_f)),
            "rel_diff": float(abs(np.max(p_f) - np.max(p_b)) / max(np.max(p_f), 1e-30)),
        })
    conv["evolving_ma_s_grid_refinement"] = grid_ref

    # Continuous Kolmogorov turbulent field check at void resonance peak (confirms coherent
    # single-domain cell bound is a conservative upper envelope on continuous turbulence)
    kolm_res = []
    for g_k, r0_k in [(3.6e-12, 0.88), (6.3e-13, 7.420800943112463)]:
        mc_k = propagate_3state_mc(0.05, g_k, ma_pk, 2.5, B0_G=1e-9, s_Mpc=200.0,
                                   n_e0_cm3=N_E_VOID_CM3, n_mc=300, n_sub=8, seed=7,
                                   field_mode="kolmogorov", kolm_n_modes=128, r0_init=r0_k)
        kolm_res.append({
            "g_GeVinv": g_k, "s_Mpc": 200.0, "r0": r0_k,
            "P_ag_mean": mc_k["P_ag_mean"], "P_ag_se": mc_k["P_ag_se"],
            "dm_mean": mc_k["dm_mean"], "Pi_mean": mc_k["Pi_mean"],
        })
    conv["evolving_kolmogorov_resonance_check"] = kolm_res

    # Independent scipy.linalg.expm 3x3 cross-check across void, sheet, and filament peaks
    dc005 = float(comoving_distance_mpc(0.05))
    zg_ex = np.linspace(0.0, 0.05, 2000)
    dcg_ex = comoving_distance_mpc(zg_ex)
    expm_rows = []
    for lbl, g_e, ma_e, B0_e, ne0_e in [
        ("Void 1 nG peak", 3.6e-12, 4.872e-15, 1e-9, N_E_VOID_CM3),
        ("Sheet 10 nG peak", 6.3e-13, 6.75e-15, 1e-8, N_E_SHEET_CM3),
        ("Filament 50 nG peak", 3.6e-12, 1.24e-13, 5e-8, 1e-5),
    ]:
        ns_e = 400
        ys_e = np.linspace(0.0, dc005, ns_e + 1)
        ym_e = 0.5 * (ys_e[:-1] + ys_e[1:])
        zm_e = np.interp(ym_e, dcg_ex, zg_ex)
        dl_e = ((dc005 / ns_e) / (1.0 + zm_e)) * MPC_TO_EV_INV
        U = np.eye(3, dtype=np.complex128)
        c_p, s_p = np.cos(0.73), np.sin(0.73)
        for j in range(ns_e):
            om_j = 2.5 * (1.0 + zm_e[j])
            dg_j = -float(omega_p_ev(ne0_e * (1.0 + zm_e[j])**3))**2 / (2.0 * om_j)
            da_j = -ma_e**2 / (2.0 * om_j)
            dag_j = float(delta_ag_ev(g_e, B0_e * (1.0 + zm_e[j])**2))
            M = np.array([[dg_j, 0.0, dag_j * s_p], [0.0, dg_j, dag_j * c_p],
                          [dag_j * s_p, dag_j * c_p, da_j]], dtype=float)
            U = expm(1j * M * dl_e[j]) @ U
        p_ex = float(abs(U[0, 2])**2 + abs(U[1, 2])**2)
        p_tm = float(P_ag_evolving_multidomain(0.05, g_e, ma_e, omega0_eV=2.5, B0_G=B0_e,
                                               ne0_cm3=ne0_e, s_Mpc=1e5, f_fill=1.0, n_sub_total=ns_e))
        expm_rows.append({"case": lbl, "P_expm3x3": p_ex, "P_tm": p_tm, "abs_diff": float(abs(p_ex - p_tm))})
    conv["evolving_expm3x3_crosscheck"] = expm_rows

    # Broadband B-band (4000-4800 A) quadrature & FORS2 b_HIGH Gaussian filter-weighting check
    pol_quad_rows = []
    for n_om, n_sub in [(7, 160), (11, 240), (21, 400), (41, 800)]:
        oms = np.linspace(2.583, 3.100, n_om)
        ps = [P_ag_evolving_multidomain(0.05, 3.6e-12, ma_pk, omega0_eV=float(om),
                                        B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5,
                                        n_sub_total=n_sub) for om in oms]
        dR = float(np.mean(ps)) * (0.88 - 0.5)
        pol_quad_rows.append({"n_omega": n_om, "n_sub_total": n_sub,
                              "Pi_B_z005": float(abs(dR) / (1.0 + dR))})
    conv["polarization_Bband_quadrature"] = pol_quad_rows

    lam_nm = np.linspace(370.0, 510.0, 41)
    w_bhigh = np.exp(-0.5 * ((lam_nm - 440.0) / 43.95)**2)
    w_bhigh /= np.sum(w_bhigh)
    om_bhigh = 1239.841984 / lam_nm
    bhigh_rows = []
    for zv in [0.005, 0.010, 0.040, 0.050, 0.073]:
        ps_g = np.array([P_ag_evolving_multidomain(zv, 3.6e-12, ma_pk, omega0_eV=float(om),
                                                   B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5,
                                                   n_sub_total=320) for om in om_bhigh])
        dR_g = float(np.sum(w_bhigh * ps_g)) * (0.88 - 0.5)
        bhigh_rows.append({"z": zv, "Pi_bHIGH_gauss_pct": float(100.0 * abs(dR_g) / (1.0 + dR_g))})
    conv["polarization_FORS2_bHIGH_filter_check"] = bhigh_rows

    # 3D-isotropic orientation quadrature convergence N_t = 16, 32, 64, 128 (t = sqrt(1 - cos theta))
    pol_cat_cv = load_sn_pol_catalog()
    q_cv = np.array([x["q_corr"] / 100.0 for x in pol_cat_cv])
    u_cv = np.array([x["u_corr"] / 100.0 for x in pol_cat_cv])
    eq_cv = np.array([x["eq_corr"] / 100.0 for x in pol_cat_cv])
    eu_cv = np.array([x["eu_corr"] / 100.0 for x in pol_cat_cv])
    r_cv = np.hypot(q_cv, u_cv)
    em2_cv = 0.5 * (eq_cv**2 + eu_cv**2)
    zs_cv = np.array([x["z"] for x in pol_cat_cv])
    def _nll0_cv(th):
        s1, ds, lf = th
        if s1 < 1e-5 or ds < 1e-5 or abs(lf) > 10.0:
            return 1e12
        s2 = s1 + ds; f = 1.0 / (1.0 + math.exp(-lf))
        v1, v2 = em2_cv + s1**2, em2_cv + s2**2
        return float(-np.sum(np.logaddexp(math.log(1.0 - f) - np.log(2.0 * np.pi * v1) - 0.5 * r_cv**2 / v1,
                                          math.log(f) - np.log(2.0 * np.pi * v2) - 0.5 * r_cv**2 / v2)))
    res_cv = minimize(_nll0_cv, [0.002, 0.012, -1.5], method="Nelder-Mead", options={"maxiter": 2000})
    s1_cv, s2_cv = float(res_cv.x[0]), float(res_cv.x[0] + res_cv.x[1])
    f_cv = float(1.0 / (1.0 + math.exp(-res_cv.x[2])))
    nll0_cv = float(res_cv.fun)
    zt_cv = np.linspace(0.003, 0.075, 25)
    om_cv = np.linspace(2.583, 3.100, 7)
    orient_rows = []
    for n_t in [16, 32, 64, 128]:
        _, w_cv, b_cv = _gl_orientation_grid(n_t)
        P_t = np.zeros((len(zt_cv), n_t))
        for iz, zv in enumerate(zt_cv):
            ps = np.zeros(n_t)
            for om in om_cv:
                ps += P_ag_evolving_multidomain(float(zv), 3.6e-12 * b_cv, np.full(n_t, ma_pk),
                                                omega0_eV=float(om), B0_G=1e-9, ne0_cm3=N_E_VOID_CM3,
                                                s_Mpc=1e5, n_sub_total=160)
            P_t[iz] = ps / len(om_cv)
        P_sn = np.column_stack([np.interp(zs_cv, zt_cv, P_t[:, k]) for k in range(n_t)])
        dR = P_sn * (0.88 - 0.5)
        pi_sn = np.abs(dR) / (1.0 + dR)
        v1, v2 = (em2_cv + s1_cv**2)[:, None], (em2_cv + s2_cv**2)[:, None]
        lp1 = -np.log(2.0 * np.pi * v1) - (r_cv[:, None] - pi_sn)**2 / (2.0 * v1) + np.log(np.maximum(i0e(r_cv[:, None] * pi_sn / v1), 1e-300))
        lp2 = -np.log(2.0 * np.pi * v2) - (r_cv[:, None] - pi_sn)**2 / (2.0 * v2) + np.log(np.maximum(i0e(r_cv[:, None] * pi_sn / v2), 1e-300))
        lm = np.logaddexp(math.log(1.0 - f_cv) + lp1, math.log(f_cv) + lp2) + np.log(w_cv)[None, :]
        d2_cv = float(2.0 * (-np.sum(logsumexp(lm, axis=1)) - nll0_cv))
        orient_rows.append({"N_t": n_t, "d2lnL_103_corr_SSC": d2_cv})
    conv["polarization_3D_orientation_GL_convergence"] = orient_rows

    return conv


def load_sn_pol_catalog():
    """Load the bundled 103-SN VLT/FORS B-band linear polarimetry catalog
    (68 Chu et al. 2022 imaging-polarimetry SNe Ia + 35 Cikota et al. 2019 archival SNe Ia),
    including published 2D Stokes parameters (q, u) and J2000 sky coordinates."""
    path = os.path.join(DATA_DIR, "sn_ia_pol_chu2022_cikota2019.csv")
    rows = []
    with open(path) as f:
        lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]
    for r in csv.DictReader(lines):
        rows.append({
            "name": r["name"],
            "sample": r["sample"],
            "z": float(r["z"]),
            "ra_deg": float(r["ra_deg"]) if r["ra_deg"] else None,
            "dec_deg": float(r["dec_deg"]) if r["dec_deg"] else None,
            "host": r["host"],
            "morph": r["morph"],
            "q_raw": float(r["q_B_raw_pct"]),
            "eq_raw": float(r["q_B_raw_err_pct"]),
            "u_raw": float(r["u_B_raw_pct"]),
            "eu_raw": float(r["u_B_raw_err_pct"]),
            "p_raw": float(r["p_B_raw_pct"]),
            "e_raw": float(r["p_B_raw_err_pct"]),
            "isp_corr": r["isp_corr"],
            "q_corr": float(r["q_B_corr_pct"]),
            "eq_corr": float(r["q_B_corr_err_pct"]),
            "u_corr": float(r["u_B_corr_pct"]),
            "eu_corr": float(r["u_B_corr_err_pct"]),
            "p_corr": float(r["p_B_corr_pct"]),
            "e_corr": float(r["p_B_corr_err_pct"]),
            "z_source": r["z_source"],
        })
    return rows


def _gl_orientation_grid(n_t=64):
    """Gauss-Legendre quadrature over isotropic 3D orientation mu = cos(theta) in [0, 1]
    via smooth pole-resolving substitution u = 1 - mu = t^2, d(mu) = -2*t*dt,
    resolving the B_perp -> 0 (cos(theta) -> 1) tail smoothly."""
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_t)
    t_q = 0.5 * (gl_x + 1.0)
    w_q = 2.0 * t_q * (0.5 * gl_w)
    cos_q = 1.0 - t_q**2
    b_q = np.sqrt(1.5 * (1.0 - cos_q**2))
    return t_q, w_q, b_q


def _weighted_quantile(vals, weights, qs):
    order = np.argsort(vals)
    v = np.asarray(vals)[order]
    w = np.asarray(weights)[order]
    cdf = np.cumsum(w) - 0.5 * w
    cdf /= np.sum(w)
    return np.interp(qs, cdf, v)


def _prob_le_threshold_smooth(pi_vals, t_q, w_q, thr):
    """Exact 3D-isotropic probability Prob(Pi(cos theta) <= thr) on the t = sqrt(1 - cos theta)
    quadrature grid, with smooth linear-interpolation boundary refinement."""
    mask = pi_vals <= thr
    if np.all(mask):
        return 1.0
    if not np.any(mask):
        # Extrapolate quadratically toward t=0 (Pi ~ c * t^2)
        if pi_vals[0] > 0.0 and thr > 0.0:
            t_est = t_q[0] * math.sqrt(thr / pi_vals[0])
            return float(min(1.0, t_est**2))
        return 0.0
    # Find last contiguous index below thr if monotonic near t=0, else fall back to GL sum
    p_gl = float(np.sum(w_q[mask]))
    idx_cross = np.where(mask[:-1] & (~mask[1:]))[0]
    if len(idx_cross) == 1 and mask[0]:
        k = int(idx_cross[0])
        p0, p1 = float(pi_vals[k]), float(pi_vals[k + 1])
        frac = (thr - p0) / max(p1 - p0, 1e-30)
        t_c = float(t_q[k] + frac * (t_q[k + 1] - t_q[k]))
        return float(min(1.0, max(0.0, t_c**2)))
    return p_gl


def analyze_redshift_matched_polarization(pol_cat, cosmo=None, chi2_ae=None):
    """
    Redshift-matched comparison of void-resonance (and multi-domain/turbulent)
    broadband B-band (4000-4800 A, obs frame 2.583-3.100 eV) polarization
    predictions against the 103-SN VLT/FORS catalog (Chu et al. 2022 + Cikota et al. 2019),
    including:
      1. Redshift-bin observed statistics & reviewer low-z diagnostic;
      2. Exact matched-redshift tests on z >= 0.040 (N=18) and elliptical z >= 0.025 (N=7);
      3. Crossing-redshift scan z_* in [0.005, 0.070];
      4. Multi-domain small-s check at fixed R_B = 1.20;
      5. Cutoff-free full-103-SN 2D Stokes (q, u) likelihood (3D-iso Rice mixture, exact
         anisotropic cross-check, celestial-tangent-plane uniform global B0, profiled dust
         nuisance, and direct 95% C.L. limits g_95(z_*), dR_95(z_*) across z_* in [0.005, 0.065]);
      6. Void sightline density-dispersion stress test (sigma_{log10 n_e} = 0..0.20 dex);
      7. Photon-only QSO/galaxy optical linear polarization check (r0 = 0).
    """
    # 1. Sample & redshift-bin observed statistics
    bin_defs = [
        ("Cikota19_SPEC_all", [x for x in pol_cat if x["sample"] == "Cikota19_SPEC"]),
        ("Chu22_IPOL_all", [x for x in pol_cat if x["sample"] == "Chu22_IPOL"]),
        ("Combined_all", pol_cat),
        ("z_lt_0p015", [x for x in pol_cat if x["z"] < 0.015]),
        ("z_0p015_0p025", [x for x in pol_cat if 0.015 <= x["z"] < 0.025]),
        ("z_0p025_0p040", [x for x in pol_cat if 0.025 <= x["z"] < 0.040]),
        ("z_0p040_0p050", [x for x in pol_cat if 0.040 <= x["z"] < 0.050]),
        ("z_ge_0p050", [x for x in pol_cat if x["z"] >= 0.050]),
        ("z_ge_0p040", [x for x in pol_cat if x["z"] >= 0.040]),
        ("z_ge_0p025", [x for x in pol_cat if x["z"] >= 0.025]),
        ("Ellipticals_z_ge_0p025", [x for x in pol_cat if x["z"] >= 0.025 and x["morph"] == "E"]),
    ]
    bin_stats = {}
    for lbl, sub in bin_defs:
        zs = [x["z"] for x in sub]
        pr = [x["p_raw"] for x in sub]
        pc = [x["p_corr"] for x in sub]
        bin_stats[lbl] = {
            "N": len(sub),
            "z_min": float(min(zs)),
            "z_med": float(np.median(zs)),
            "z_max": float(max(zs)),
            "p_raw_med_pct": float(np.median(pr)),
            "p_raw_max_pct": float(max(pr)),
            "p_corr_med_pct": float(np.median(pc)),
            "p_corr_max_pct": float(max(pc)),
        }

    om_B_obs = np.linspace(2.583, 3.100, 11)
    t_q, w_q, b_q = _gl_orientation_grid(64)
    order_b = np.argsort(b_q)
    b_q_sorted = b_q[order_b]

    def pi_B_vec_Bscale(z, g, ma, r0, b_scales, n_sub=240):
        g_arr = g * np.asarray(b_scales, dtype=float)
        ma_arr = np.full_like(g_arr, ma)
        P_sum = np.zeros_like(g_arr)
        for om in om_B_obs:
            P_sum += P_ag_evolving_multidomain(
                float(z), g_arr, ma_arr, omega0_eV=float(om), B0_G=1e-9,
                ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=n_sub
            )
        P_avg = P_sum / len(om_B_obs)
        dR = P_avg * (r0 - 0.5)
        return np.abs(dR) / (1.0 + dR), 1.0 + dR

    # 2. Reviewer low-z diagnostic & full z-curve for void-resonance peak (ma = 4.872e-15 eV, z* = 0.0247)
    ma_peak = 4.872e-15
    ma_z010 = float(omega_p_ev(N_E_VOID_CM3) * (1.01**1.5))
    z_diag = [0.005, 0.010, 0.020, 0.025, 0.030, 0.040, 0.050, 0.060, 0.073]
    z_curve = np.linspace(0.003, 0.075, 37)
    benchmarks = [
        ("SSC_r0_0p88", "Void 1 nG g=3.6e-12, z*=0.025, r0=0.88", 3.6e-12, ma_peak, 0.88),
        ("SSC_r0_1p05", "Void 1 nG g=3.6e-12, z*=0.025, r0=1.05", 3.6e-12, ma_peak, 1.05),
        ("Cluster_r0_7p42", "Void 1 nG g=6.3e-13, z*=0.025, r0=7.42 (56Ni)", 6.3e-13, ma_peak, 7.420800943112463),
        ("SSC_z010_r0_1p27", "Void 1 nG g=3.6e-12, z*=0.010, r0=1.27", 3.6e-12, ma_z010, 1.2707),
    ]

    # Build sky-direction Fibonacci sphere (1000 unit vectors) for all 18 SNe at z >= 0.040
    sub18 = [x for x in pol_cat if x["z"] >= 0.040]
    rhats18 = np.array([
        [math.cos(math.radians(x["dec_deg"])) * math.cos(math.radians(x["ra_deg"])),
         math.cos(math.radians(x["dec_deg"])) * math.sin(math.radians(x["ra_deg"])),
         math.sin(math.radians(x["dec_deg"]))]
        for x in sub18
    ])
    idx_f = np.arange(1000) + 0.5
    phi_f = np.arccos(1.0 - 2.0 * idx_f / 1000.0)
    th_f = np.pi * (1.0 + 5.0**0.5) * idx_f
    nhats = np.column_stack([np.sin(phi_f) * np.cos(th_f), np.sin(phi_f) * np.sin(th_f), np.cos(phi_f)])
    sin_mat18 = np.sqrt(np.maximum(0.0, 1.0 - (rhats18 @ nhats.T)**2))

    ells7 = [x for x in pol_cat if x["z"] >= 0.025 and x["morph"] == "E"]

    bench_out = {}
    for key, lbl, g_b, ma_b, r0_b in benchmarks:
        diag = []
        for zv in z_diag:
            pi_f, R_f = pi_B_vec_Bscale(zv, g_b, ma_b, r0_b, [1.0], n_sub=320)
            p25 = P_ag_evolving_multidomain(zv, g_b, ma_b, omega0_eV=2.5, B0_G=1e-9,
                                            ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=320)
            pi_25 = abs(p25 * (r0_b - 0.5)) / (1.0 + p25 * (r0_b - 0.5))
            pi_3d, _ = pi_B_vec_Bscale(zv, g_b, ma_b, r0_b, b_q, n_sub=200)
            q10, q50 = _weighted_quantile(pi_3d, w_q, [0.10, 0.50])
            diag.append({
                "z": float(zv),
                "Pi_2p5_pct": float(100.0 * pi_25),
                "Pi_B_obs_pct": float(100.0 * pi_f[0]),
                "R_B_obs": float(R_f[0]),
                "Pi_3D_med_pct": float(100.0 * q50),
                "Pi_3D_p10_pct": float(100.0 * q10),
            })

        curve_fix, curve_p10, curve_med, curve_p90 = [], [], [], []
        if key in ("SSC_r0_0p88", "Cluster_r0_7p42"):
            for zv in z_curve:
                pf, _ = pi_B_vec_Bscale(float(zv), g_b, ma_b, r0_b, [1.0], n_sub=200)
                p3, _ = pi_B_vec_Bscale(float(zv), g_b, ma_b, r0_b, b_q, n_sub=160)
                q10, q50, q90 = _weighted_quantile(p3, w_q, [0.10, 0.50, 0.90])
                curve_fix.append(float(100.0 * pf[0]))
                curve_p10.append(float(100.0 * q10))
                curve_med.append(float(100.0 * q50))
                curve_p90.append(float(100.0 * q90))

        # Exact matched-redshift tests on all 18 SNe Ia at z >= 0.040
        pi18_fix = []
        lp18_2pct = 0.0
        lp18_raw3 = 0.0
        pi_mat18 = np.zeros((len(sub18), len(nhats)))
        for i, x in enumerate(sub18):
            pf, _ = pi_B_vec_Bscale(x["z"], g_b, ma_b, r0_b, [1.0], n_sub=240)
            p3, _ = pi_B_vec_Bscale(x["z"], g_b, ma_b, r0_b, b_q, n_sub=200)
            pi18_fix.append(float(100.0 * pf[0]))
            lp18_2pct += math.log10(max(_prob_le_threshold_smooth(p3, t_q, w_q, 0.02), 1e-12))
            thr_r = (x["p_raw"] + 3.0 * x["e_raw"]) / 100.0
            lp18_raw3 += math.log10(max(_prob_le_threshold_smooth(p3, t_q, w_q, thr_r), 1e-12))
            pi_mat18[i, :] = np.interp(np.sqrt(1.5) * sin_mat18[i, :], b_q_sorted, p3[order_b])

        # Exact matched test on 7 dust-poor elliptical-host SNe Ia at z >= 0.025 (all p_corr <= 0.28%)
        ell_rows = []
        lp_ell_1pct = 0.0
        for e in ells7:
            pf, _ = pi_B_vec_Bscale(e["z"], g_b, ma_b, r0_b, [1.0], n_sub=240)
            p3, _ = pi_B_vec_Bscale(e["z"], g_b, ma_b, r0_b, b_q, n_sub=200)
            lp_ell_1pct += math.log10(max(_prob_le_threshold_smooth(p3, t_q, w_q, 0.01), 1e-12))
            ell_rows.append({
                "name": e["name"], "z": e["z"],
                "p_raw_pct": e["p_raw"], "p_corr_pct": e["p_corr"],
                "pred_Pi_B_pct": float(100.0 * pf[0]),
            })

        bench_out[key] = {
            "label": lbl, "g_GeVinv": g_b, "m_a_eV": ma_b, "r0": r0_b,
            "z_diagnostics": diag,
            "matched_18_z_ge_0p04": {
                "N": len(sub18),
                "pred_fixed_Bperp_med_pct": float(np.median(pi18_fix)),
                "pred_fixed_Bperp_min_pct": float(min(pi18_fix)),
                "pred_fixed_Bperp_max_pct": float(max(pi18_fix)),
                "log10_P_3Diso_all_le_2pct": float(lp18_2pct),
                "log10_P_3Diso_all_le_raw3sig": float(lp18_raw3),
                "uniform_B_worst_nhat_min_med_pct": float(100.0 * np.min(np.median(pi_mat18, axis=0))),
                "uniform_B_worst_nhat_min_max_pct": float(100.0 * np.min(np.max(pi_mat18, axis=0))),
                "uniform_B_worst_nhat_min_N_gt_2pct": int(np.min(np.sum(pi_mat18 > 0.02, axis=0))),
                "uniform_B_worst_nhat_min_N_gt_5pct": int(np.min(np.sum(pi_mat18 > 0.05, axis=0))),
            },
            "matched_7_ellipticals_z_ge_0p025": {
                "N": len(ells7),
                "log10_P_3Diso_all_le_1pct": float(lp_ell_1pct),
                "objects": ell_rows,
            },
            "plot_curve": {
                "z": z_curve.tolist(),
                "Pi_fix_pct": curve_fix,
                "Pi_3D_p10_pct": curve_p10,
                "Pi_3D_med_pct": curve_med,
                "Pi_3D_p90_pct": curve_p90,
            } if curve_fix else None,
        }

    # 3. Full crossing-redshift scan z_* in [0.005, 0.070] (vectorized!)
    wp0 = float(omega_p_ev(N_E_VOID_CM3))
    z_stars = np.array([0.005, 0.010, 0.015, 0.020, 0.0247, 0.030, 0.035, 0.040, 0.045, 0.050, 0.055, 0.060, 0.065, 0.070])
    ma_stars = wp0 * (1.0 + z_stars)**1.5
    t_s, w_s, b_s = _gl_orientation_grid(48)
    b_all = np.concatenate([[1.0], b_s])
    MA_g, B_g = np.meshgrid(ma_stars, b_all, indexing="ij")
    ma_fl = MA_g.ravel()
    g_fl_ssc = 3.6e-12 * B_g.ravel()
    g_fl_clu = 6.3e-13 * B_g.ravel()
    om_B_scan = np.linspace(2.583, 3.100, 7)
    z_tab = np.linspace(0.003, 0.074, 30)
    P_ssc = np.zeros((len(z_tab), len(z_stars), len(b_all)))
    P_clu = np.zeros((len(z_tab), len(z_stars), len(b_all)))
    for iz, zv in enumerate(z_tab):
        ps = np.zeros_like(ma_fl); pc = np.zeros_like(ma_fl)
        for om in om_B_scan:
            ps += P_ag_evolving_multidomain(float(zv), g_fl_ssc, ma_fl, omega0_eV=float(om),
                                            B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=160)
            pc += P_ag_evolving_multidomain(float(zv), g_fl_clu, ma_fl, omega0_eV=float(om),
                                            B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=160)
        P_ssc[iz] = (ps / len(om_B_scan)).reshape(len(z_stars), len(b_all))
        P_clu[iz] = (pc / len(om_B_scan)).reshape(len(z_stars), len(b_all))

    zstar_scan = []
    for is_, zs in enumerate(z_stars):
        z_ref = max(float(zs) + 0.025, 0.05)
        p_ref = float(np.mean([
            P_ag_evolving_multidomain(z_ref, 3.6e-12, float(ma_stars[is_]), omega0_eV=float(om),
                                      B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=240)
            for om in om_B_scan
        ]))
        r0_ssc = 0.5 + 0.20 / max(p_ref, 1e-6)
        post = [x for x in pol_cat if x["z"] > float(zs) + 0.005]
        if not post:
            zstar_scan.append({"z_star": float(zs), "m_a_eV": float(ma_stars[is_]), "N_post": 0})
            continue
        def eval_scan(P_arr, r0_v):
            pis_f = []
            lp2, lpr = 0.0, 0.0
            for x in post:
                pf = float(np.interp(x["z"], z_tab, P_arr[:, is_, 0]))
                dRf = pf * (r0_v - 0.5)
                pis_f.append(100.0 * abs(dRf) / (1.0 + dRf))
                p3 = np.array([np.interp(x["z"], z_tab, P_arr[:, is_, k]) for k in range(1, len(b_all))])
                dR3 = p3 * (r0_v - 0.5)
                pi3 = np.abs(dR3) / (1.0 + dR3)
                lp2 += math.log10(max(_prob_le_threshold_smooth(pi3, t_s, w_s, 0.02), 1e-12))
                thr = (x["p_raw"] + 3.0 * x["e_raw"]) / 100.0
                lpr += math.log10(max(_prob_le_threshold_smooth(pi3, t_s, w_s, thr), 1e-12))
            return {
                "r0": float(r0_v),
                "Pi_fix_med_pct": float(np.median(pis_f)),
                "Pi_fix_max_pct": float(max(pis_f)),
                "log10_P_3Diso_le_2pct": float(lp2),
                "log10_P_3Diso_le_raw3sig": float(lpr),
            }
        zstar_scan.append({
            "z_star": float(zs), "m_a_eV": float(ma_stars[is_]),
            "N_post": len(post),
            "obs_post_raw_max_pct": float(max(x["p_raw"] for x in post)),
            "obs_post_corr_max_pct": float(max(x["p_corr"] for x in post)),
            "SSC_R1p20": eval_scan(P_ssc, r0_ssc),
            "Cluster_56Ni_r0_7p42": eval_scan(P_clu, 7.420800943112463),
        })

    # 4. Multi-domain small-s void-resonance check at fixed R_B = 1.20 (z = 0.05)
    om_B5 = np.linspace(2.583, 3.100, 5)
    multidom_rows = []
    for s_m in [110.0, 55.0, 22.0, 10.0, 2.0]:
        pB = P_ag_evolving_multidomain(0.05, 3.6e-12, ma_peak, omega0_eV=2.82,
                                       B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=s_m, n_sub_total=400)
        r0_req = 0.5 + 0.20 / max(pB, 1e-12)
        bb = propagate_broadband_mc(
            0.05, 3.6e-12, ma_peak, om_B5, B0_G=1e-9, s_Mpc=s_m, n_e0_cm3=N_E_VOID_CM3,
            f_fill=1.0, n_mc=300, seed=42, r0_init=r0_req, evolve_density=True,
            n_sub=max(4, int(round(160.0 / (220.0 / s_m))))
        )
        multidom_rows.append({"s_Mpc": s_m, "P_B": float(pB), "r0_for_RB_1p20": float(r0_req), **bb})

    # 5. Cutoff-free full-sample 2D Stokes (q, u) likelihood (ZERO redshift cuts, ZERO outlier drops)
    log_wq = np.log(w_q)

    def fit_null_iso_mix(r_amp, em2):
        def nll(th):
            s1, ds, lf = th
            if s1 < 1e-5 or ds < 1e-5 or abs(lf) > 10.0:
                return 1e12
            s2 = s1 + ds
            f = 1.0 / (1.0 + math.exp(-lf))
            v1, v2 = em2 + s1**2, em2 + s2**2
            lp1 = -np.log(2.0 * np.pi * v1) - 0.5 * r_amp**2 / v1
            lp2 = -np.log(2.0 * np.pi * v2) - 0.5 * r_amp**2 / v2
            return float(-np.sum(np.logaddexp(math.log(1.0 - f) + lp1, math.log(f) + lp2)))
        res = minimize(nll, [0.002, 0.012, -1.5], method="Nelder-Mead", options={"maxiter": 2000})
        s1, ds, lf = res.x
        return float(s1), float(s1 + ds), float(1.0 / (1.0 + math.exp(-lf))), float(res.fun)

    def fit_null_iso_single(r_amp, em2):
        def nll(th):
            s1 = th[0]
            if s1 < 1e-5 or s1 > 0.5:
                return 1e12
            v1 = em2 + s1**2
            return float(-np.sum(-np.log(2.0 * np.pi * v1) - 0.5 * r_amp**2 / v1))
        res = minimize(nll, [0.002], method="Nelder-Mead", options={"maxiter": 1000})
        return float(res.x[0]), float(res.fun)

    def fit_null_aniso_mix(q, u, eq, eu):
        def nll(th):
            s1, ds, lf = th
            if s1 < 1e-5 or ds < 1e-5 or abs(lf) > 10.0:
                return 1e12
            s2 = s1 + ds
            f = 1.0 / (1.0 + math.exp(-lf))
            vq1, vu1 = eq**2 + s1**2, eu**2 + s1**2
            vq2, vu2 = eq**2 + s2**2, eu**2 + s2**2
            lp1 = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq1) + np.log(vu1)) - 0.5 * (q**2 / vq1 + u**2 / vu1)
            lp2 = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq2) + np.log(vu2)) - 0.5 * (q**2 / vq2 + u**2 / vu2)
            return float(-np.sum(np.logaddexp(math.log(1.0 - f) + lp1, math.log(f) + lp2)))
        res = minimize(nll, [0.002, 0.012, -1.5], method="Nelder-Mead", options={"maxiter": 2000})
        s1, ds, lf = res.x
        return float(s1), float(s1 + ds), float(1.0 / (1.0 + math.exp(-lf))), float(res.fun)

    def fit_null_aniso_single(q, u, eq, eu):
        def nll(th):
            s1 = th[0]
            if s1 < 1e-5 or s1 > 0.5:
                return 1e12
            vq, vu = eq**2 + s1**2, eu**2 + s1**2
            return float(-np.sum(-np.log(2.0 * np.pi) - 0.5 * (np.log(vq) + np.log(vu)) - 0.5 * (q**2 / vq + u**2 / vu)))
        res = minimize(nll, [0.002], method="Nelder-Mead", options={"maxiter": 1000})
        return float(res.x[0]), float(res.fun)

    def nll_rice_3d(r_amp, em2, pi_mat, s1, s2, f, single=False):
        r = r_amp[:, None]
        v1 = (em2 + s1**2)[:, None]
        lp1 = -np.log(2.0 * np.pi * v1) - (r - pi_mat)**2 / (2.0 * v1) + np.log(np.maximum(i0e(r * pi_mat / v1), 1e-300))
        if single:
            return float(-np.sum(logsumexp(lp1 + log_wq[None, :], axis=1)))
        v2 = (em2 + s2**2)[:, None]
        lp2 = -np.log(2.0 * np.pi * v2) - (r - pi_mat)**2 / (2.0 * v2) + np.log(np.maximum(i0e(r * pi_mat / v2), 1e-300))
        lm = np.logaddexp(math.log(1.0 - f) + lp1, math.log(f) + lp2) + log_wq[None, :]
        return float(-np.sum(logsumexp(lm, axis=1)))

    def nll_rice_3d_prof(r_amp, em2, pi_mat, init_th, single=False):
        if single:
            def obj(th):
                if th[0] < 1e-5 or th[0] > 0.5:
                    return 1e12
                return nll_rice_3d(r_amp, em2, pi_mat, th[0], th[0], 0.0, single=True)
            return float(minimize(obj, [init_th[0]], method="Nelder-Mead", options={"maxiter": 400}).fun)
        def obj(th):
            s1, ds, lf = th
            if s1 < 1e-5 or ds < 1e-5 or abs(lf) > 10.0:
                return 1e12
            return nll_rice_3d(r_amp, em2, pi_mat, s1, s1 + ds, 1.0 / (1.0 + math.exp(-lf)), single=False)
        return float(minimize(obj, init_th, method="Nelder-Mead", options={"maxiter": 500}).fun)

    # Precompute 64-pt GL tables for SSC and Cluster benchmarks at ma_peak
    z_tab_lk = np.linspace(0.003, 0.075, 25)
    def build_pi_tab_64(g_val, ma_val, r0_val):
        P_t = np.zeros((len(z_tab_lk), len(b_q)))
        for iz, zv in enumerate(z_tab_lk):
            ps = np.zeros_like(b_q)
            for om in om_B_scan:
                ps += P_ag_evolving_multidomain(float(zv), g_val * b_q, np.full_like(b_q, ma_val),
                                                omega0_eV=float(om), B0_G=1e-9, ne0_cm3=N_E_VOID_CM3,
                                                s_Mpc=1e5, n_sub_total=160)
            P_t[iz] = ps / len(om_B_scan)
        dR = P_t * (r0_val - 0.5)
        return np.abs(dR) / (1.0 + dR)

    pi_tab_ssc = build_pi_tab_64(3.6e-12, ma_peak, 0.88)
    pi_tab_clu = build_pi_tab_64(6.3e-13, ma_peak, 7.420800943112463)

    stokes_subsets = {}
    for skey, sub, mode, single in [
        ("all_103_corr", pol_cat, "corr", False),
        ("all_103_raw", pol_cat, "raw", False),
        ("chu22_68_corr", [x for x in pol_cat if x["sample"] == "Chu22_IPOL"], "corr", False),
        ("ellipticals_13_corr", [x for x in pol_cat if x["morph"] == "E"], "corr", True),
    ]:
        q = np.array([x[f"q_{mode}"] / 100.0 for x in sub])
        u = np.array([x[f"u_{mode}"] / 100.0 for x in sub])
        eq = np.array([x[f"eq_{mode}"] / 100.0 for x in sub])
        eu = np.array([x[f"eu_{mode}"] / 100.0 for x in sub])
        zs_s = np.array([x["z"] for x in sub])
        r_amp = np.hypot(q, u)
        em2 = 0.5 * (eq**2 + eu**2)
        ra_r = np.radians([x["ra_deg"] for x in sub])
        dec_r = np.radians([x["dec_deg"] for x in sub])
        eN = np.column_stack([-np.sin(dec_r) * np.cos(ra_r), -np.sin(dec_r) * np.sin(ra_r), np.cos(dec_r)])
        eE = np.column_stack([-np.sin(ra_r), np.cos(ra_r), np.zeros_like(ra_r)])
        nN, nE = eN @ nhats.T, eE @ nhats.T
        nperp = np.hypot(nN, nE)
        c2chi = np.where(nperp > 1e-12, (nN**2 - nE**2) / np.maximum(nperp**2, 1e-24), 0.0)
        s2chi = np.where(nperp > 1e-12, 2.0 * nN * nE / np.maximum(nperp**2, 1e-24), 0.0)

        if single:
            s1i, nll0i = fit_null_iso_single(r_amp, em2)
            s2i, fi = s1i, 0.0
            init_i = [s1i]
            s1a, nll0a = fit_null_aniso_single(q, u, eq, eu)
            s2a, fa = s1a, 0.0
            null_info = {"model": "single_gaussian", "sigma_core_iso_pct": 100.0 * s1i, "sigma_core_aniso_pct": 100.0 * s1a}
        else:
            s1i, s2i, fi, nll0i = fit_null_iso_mix(r_amp, em2)
            init_i = [s1i, s2i - s1i, math.log(fi / (1.0 - fi))]
            s1a, s2a, fa, nll0a = fit_null_aniso_mix(q, u, eq, eu)
            null_info = {
                "model": "2comp_mixture",
                "sigma_core_iso_pct": 100.0 * s1i, "sigma_out_iso_pct": 100.0 * s2i, "f_out_iso": fi,
                "sigma_core_aniso_pct": 100.0 * s1a, "sigma_out_aniso_pct": 100.0 * s2a, "f_out_aniso": fa,
            }

        bench_lk = {}
        for bkey, ptab in [("SSC_r0_0p88", pi_tab_ssc), ("Cluster_r0_7p42", pi_tab_clu)]:
            pi_sn = np.column_stack([np.interp(zs_s, z_tab_lk, ptab[:, k]) for k in range(len(b_q))])
            d2_iso_fix = 2.0 * (nll_rice_3d(r_amp, em2, pi_sn, s1i, s2i, fi, single=single) - nll0i)
            d2_iso_prf = 2.0 * (nll_rice_3d_prof(r_amp, em2, pi_sn, init_i, single=single) - nll0i)
            # Exact celestial-tangent-plane global uniform B0 (anisotropic eq, eu; min over 1000 sky axes & both signs +-1)
            pi_sky = np.zeros_like(nperp)
            for i in range(len(sub)):
                pi_sky[i] = np.interp(np.sqrt(1.5) * nperp[i], b_q_sorted, pi_sn[i, order_b])
            best_sky_fix, best_sky_prf = 1e18, 1e18
            for sgn in (+1.0, -1.0):
                dq = q[:, None] - sgn * pi_sky * c2chi
                du = u[:, None] - sgn * pi_sky * s2chi
                if single:
                    vq, vu = (eq**2 + s1a**2)[:, None], (eu**2 + s1a**2)[:, None]
                    nll_s = -np.sum(-np.log(2.0 * np.pi) - 0.5 * (np.log(vq) + np.log(vu)) - 0.5 * (dq**2 / vq + du**2 / vu), axis=0)
                    ib = int(np.argmin(nll_s))
                    best_sky_fix = min(best_sky_fix, float(nll_s[ib]))
                    _, npf = fit_null_aniso_single(dq[:, ib], du[:, ib], eq, eu)
                    best_sky_prf = min(best_sky_prf, npf)
                else:
                    vq1, vu1 = (eq**2 + s1a**2)[:, None], (eu**2 + s1a**2)[:, None]
                    vq2, vu2 = (eq**2 + s2a**2)[:, None], (eu**2 + s2a**2)[:, None]
                    lp1 = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq1) + np.log(vu1)) - 0.5 * (dq**2 / vq1 + du**2 / vu1)
                    lp2 = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq2) + np.log(vu2)) - 0.5 * (dq**2 / vq2 + du**2 / vu2)
                    nll_s = -np.sum(np.logaddexp(math.log(1.0 - fa) + lp1, math.log(fa) + lp2), axis=0)
                    ib = int(np.argmin(nll_s))
                    best_sky_fix = min(best_sky_fix, float(nll_s[ib]))
                    _, _, _, npf = fit_null_aniso_mix(dq[:, ib], du[:, ib], eq, eu)
                    best_sky_prf = min(best_sky_prf, npf)
            bench_lk[bkey] = {
                "d2lnL_3Diso_fixed_nuis": float(d2_iso_fix),
                "d2lnL_3Diso_profiled_nuis": float(d2_iso_prf),
                "d2lnL_uniform_B0_sky_fixed_nuis": float(2.0 * (best_sky_fix - nll0a)),
                "d2lnL_uniform_B0_sky_profiled_nuis": float(2.0 * (best_sky_prf - nll0a)),
            }
        stokes_subsets[skey] = {"N": len(sub), "null_dust": null_info, "benchmarks": bench_lk}

    # Exact 16-angle anisotropic (eq, eu) cross-check on all 103 SNe (corr) at ma_peak
    q_c = np.array([x["q_corr"] / 100.0 for x in pol_cat])
    u_c = np.array([x["u_corr"] / 100.0 for x in pol_cat])
    eq_c = np.array([x["eq_corr"] / 100.0 for x in pol_cat])
    eu_c = np.array([x["eu_corr"] / 100.0 for x in pol_cat])
    zs_all = np.array([x["z"] for x in pol_cat])
    s1a_c, s2a_c, fa_c, nll0a_c = fit_null_aniso_mix(q_c, u_c, eq_c, eu_c)
    psi2_16 = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)
    c2p16, s2p16 = np.cos(psi2_16), np.sin(psi2_16)
    aniso_chk = {}
    for bkey, ptab in [("SSC_r0_0p88", pi_tab_ssc), ("Cluster_r0_7p42", pi_tab_clu)]:
        pi_sn = np.column_stack([np.interp(zs_all, z_tab_lk, ptab[:, k]) for k in range(len(b_q))])
        vq1, vu1 = (eq_c**2 + s1a_c**2)[:, None, None], (eu_c**2 + s1a_c**2)[:, None, None]
        vq2, vu2 = (eq_c**2 + s2a_c**2)[:, None, None], (eu_c**2 + s2a_c**2)[:, None, None]
        dq = q_c[:, None, None] - pi_sn[:, :, None] * c2p16[None, None, :]
        du = u_c[:, None, None] - pi_sn[:, :, None] * s2p16[None, None, :]
        lp1a = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq1) + np.log(vu1)) - 0.5 * (dq**2 / vq1 + du**2 / vu1)
        lp2a = -np.log(2.0 * np.pi) - 0.5 * (np.log(vq2) + np.log(vu2)) - 0.5 * (dq**2 / vq2 + du**2 / vu2)
        lma = np.logaddexp(math.log(1.0 - fa_c) + lp1a, math.log(fa_c) + lp2a) + log_wq[None, :, None] - math.log(len(psi2_16))
        aniso_chk[bkey] = float(2.0 * (-np.sum(logsumexp(lma, axis=(1, 2))) - nll0a_c))
    stokes_subsets["anisotropic_16angle_crosscheck_103_corr"] = aniso_chk

    # 6. Cutoff-free 103-SN direct 95% C.L. limits g_95(z_*) and dR_95(z_*) across z_* in [0.005, 0.065]
    z_stars_95 = z_stars[:-1]  # [0.005, ..., 0.065]
    ma_stars_95 = ma_stars[:-1]
    g_ref = 1e-13
    P_unit = np.zeros((len(z_tab_lk), len(z_stars_95)))
    for iz, zv in enumerate(z_tab_lk):
        ps = np.zeros_like(ma_stars_95)
        for om in om_B_scan:
            ps += P_ag_evolving_multidomain(float(zv), np.full_like(ma_stars_95, g_ref), ma_stars_95,
                                            omega0_eV=float(om), B0_G=1e-9, ne0_cm3=N_E_VOID_CM3,
                                            s_Mpc=1e5, n_sub_total=160)
        P_unit[iz] = ps / len(om_B_scan)

    r_c = np.hypot(q_c, u_c); em2_c = 0.5 * (eq_c**2 + eu_c**2)
    s1c, s2c, fc, nll0c = fit_null_iso_mix(r_c, em2_c)
    init_c = [s1c, s2c - s1c, math.log(fc / (1.0 - fc))]
    q_r = np.array([x["q_raw"] / 100.0 for x in pol_cat])
    u_r = np.array([x["u_raw"] / 100.0 for x in pol_cat])
    eq_r = np.array([x["eq_raw"] / 100.0 for x in pol_cat])
    eu_r = np.array([x["eu_raw"] / 100.0 for x in pol_cat])
    r_r = np.hypot(q_r, u_r); em2_r = 0.5 * (eq_r**2 + eu_r**2)
    s1r, s2r, fr, nll0r = fit_null_iso_mix(r_r, em2_r)

    def solve_A_lim(p_sn_u, r_a, em2_a, s1, s2, f, nll0, thr_d2=2.70554, prof=False):
        init_p = [s1, s2 - s1, math.log(f / (1.0 - f))]
        def d2(A):
            dR_m = (A * p_sn_u[:, None]) * (b_q[None, :]**2)
            pi_m = dR_m / (1.0 + dR_m)
            val = nll_rice_3d_prof(r_a, em2_a, pi_m, init_p, single=False) if prof else nll_rice_3d(r_a, em2_a, pi_m, s1, s2, f, single=False)
            return 2.0 * (val - nll0)
        lo, hi = 0.0, 1.0
        while d2(hi) < thr_d2 and hi < 1e6:
            hi *= 2.0
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if d2(mid) < thr_d2:
                lo = mid
            else:
                hi = mid
        return float(hi)

    limits_95 = []
    for is_, zs in enumerate(z_stars_95):
        p_sn_u = np.interp(zs_all, z_tab_lk, P_unit[:, is_])
        z_ref = max(float(zs) + 0.025, 0.05)
        p_ref_u = float(np.mean([
            P_ag_evolving_multidomain(z_ref, g_ref, float(ma_stars_95[is_]), omega0_eV=float(om),
                                      B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=160)
            for om in om_B_scan
        ]))
        Ac = solve_A_lim(p_sn_u, r_c, em2_c, s1c, s2c, fc, nll0c, thr_d2=2.70554, prof=False)
        Ac_p = solve_A_lim(p_sn_u, r_c, em2_c, s1c, s2c, fc, nll0c, thr_d2=2.70554, prof=True)
        Ar = solve_A_lim(p_sn_u, r_r, em2_r, s1r, s2r, fr, nll0r, thr_d2=2.70554, prof=False)
        Ac_2s = solve_A_lim(p_sn_u, r_c, em2_c, s1c, s2c, fc, nll0c, thr_d2=3.84146, prof=True) if abs(zs - 0.0247) < 1e-3 else None
        g95_088 = g_ref * math.sqrt(Ac / (0.88 - 0.5))
        g95_088_p = g_ref * math.sqrt(Ac_p / (0.88 - 0.5))
        g95_742 = g_ref * math.sqrt(Ac / (7.420800943112463 - 0.5))
        g95_742_p = g_ref * math.sqrt(Ac_p / (7.420800943112463 - 0.5))
        # Exact non-linear check at g95_088_p
        p_ref_ex = float(np.mean([
            P_ag_evolving_multidomain(z_ref, g95_088_p, float(ma_stars_95[is_]), omega0_eV=float(om),
                                      B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=160)
            for om in om_B_scan
        ]))
        row_95 = {
            "z_star": float(zs), "m_a_eV": float(ma_stars_95[is_]), "z_ref": float(z_ref),
            "dR95_corr_pct": float(100.0 * Ac * p_ref_u),
            "dR95_corr_prof_pct": float(100.0 * Ac_p * p_ref_u),
            "dR95_raw_pct": float(100.0 * Ar * p_ref_u),
            "dR95_exact_nonlin_prof_pct": float(100.0 * p_ref_ex * (0.88 - 0.5)),
            "g95_r0_0p88_corr": float(g95_088),
            "g95_r0_0p88_prof": float(g95_088_p),
            "g95_r0_7p42_corr": float(g95_742),
            "g95_r0_7p42_prof": float(g95_742_p),
        }
        if Ac_2s is not None:
            row_95["dR95_twosided_3p84_prof_pct"] = float(100.0 * Ac_2s * p_ref_u)
        limits_95.append(row_95)

    # 7. Void sightline density-dispersion stress test (N_MC = 1000, exact vectorized ne0_cm3)
    rng = np.random.default_rng(2026)
    N_MC = 1000
    cos_mc = rng.uniform(0.0, 1.0, N_MC)
    b_mc = np.sqrt(1.5 * (1.0 - cos_mc**2))
    z_norm = rng.standard_normal(N_MC)
    density_disp = {}
    for bkey, g_v, r0_v in [("SSC_r0_0p88", 3.6e-12, 0.88), ("Cluster_r0_7p42", 6.3e-13, 7.420800943112463)]:
        drows = []
        for sig_dex in [0.0, 0.02, 0.05, 0.10, 0.20]:
            ne_mc = N_E_VOID_CM3 * (10.0**(sig_dex * z_norm))
            P_mc = np.zeros(N_MC)
            for om in om_B5:
                P_mc += P_ag_evolving_multidomain(0.05, g_v * b_mc, np.full(N_MC, ma_peak),
                                                  omega0_eV=float(om), B0_G=1e-9, ne0_cm3=ne_mc,
                                                  s_Mpc=1e5, n_sub_total=160)
            P_mc /= len(om_B5)
            R_fix = 1.0 + P_mc * (r0_v - 0.5)
            Pi_fix = np.abs(P_mc * (r0_v - 0.5)) / R_fix
            dm_fix = -2.5 * np.log10(R_fix)
            r0_sc = 0.5 + 0.20 / max(float(np.mean(P_mc)), 1e-12)
            R_sc = 1.0 + P_mc * (r0_sc - 0.5)
            Pi_sc = np.abs(P_mc * (r0_sc - 0.5)) / R_sc
            dm_sc = -2.5 * np.log10(R_sc)
            f2_sc = float(np.mean(Pi_sc <= 0.02))
            drows.append({
                "sigma_log10_ne_dex": sig_dex,
                "fixed_r0_mean_R": float(np.mean(R_fix)),
                "fixed_r0_sigma_dm_mag": float(np.std(dm_fix)),
                "fixed_r0_mean_Pi_pct": float(100.0 * np.mean(Pi_fix)),
                "scaled_R1p20_r0_req": float(r0_sc),
                "scaled_R1p20_sigma_dm_mag": float(np.std(dm_sc)),
                "scaled_R1p20_mean_Pi_pct": float(100.0 * np.mean(Pi_sc)),
                "scaled_R1p20_frac_Pi_le_2pct": f2_sc,
                "scaled_R1p20_log10_P18_le_2pct": float(18.0 * math.log10(max(f2_sc, 1e-4))),
            })
        density_disp[bkey] = drows

    # 8. Photon-only QSO / galaxy optical linear polarization check (r0 = 0, ma = 4.872e-15 eV)
    qso_rows = []
    for g_q in [3.6e-12, 6.3e-13]:
        for zq in [0.05, 0.10, 0.20, 0.50]:
            nsub_q = max(240, int(zq * 2400))
            pq = float(np.mean([
                P_ag_evolving_multidomain(zq, g_q, ma_peak, omega0_eV=float(om), B0_G=1e-9,
                                          ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=nsub_q)
                for om in om_B5
            ]))
            pq3 = np.zeros_like(b_q)
            for om in om_B5:
                pq3 += P_ag_evolving_multidomain(zq, g_q * b_q, np.full_like(b_q, ma_peak),
                                                 omega0_eV=float(om), B0_G=1e-9, ne0_cm3=N_E_VOID_CM3,
                                                 s_Mpc=1e5, n_sub_total=max(200, int(zq * 1600)))
            pq3 /= len(om_B5)
            pi3 = pq3 / (2.0 - pq3)
            qso_rows.append({
                "g_GeVinv": g_q, "z": zq,
                "P_B_fixed_Bperp": pq,
                "Pi_QSO_fixed_Bperp_pct": float(100.0 * pq / (2.0 - pq)),
                "Pi_QSO_3Diso_med_pct": float(100.0 * _weighted_quantile(pi3, w_q, [0.50])[0]),
                "Pi_QSO_3Diso_frac_le_2pct": float(_prob_le_threshold_smooth(pi3, t_q, w_q, 0.02)),
                "dm_QSO_dimming_mag": float(-2.5 * math.log10(1.0 - 0.5 * pq)),
            })

    # 9. Zero-parametric non-parametric redshift-trend tests (Spearman, Mann-Whitney, bootstrap)
    rng_np = np.random.default_rng(2026)
    nonparam = {}
    for skey, sub, col in [
        ("all_103_corr", pol_cat, "p_corr"),
        ("all_103_raw", pol_cat, "p_raw"),
        ("chu22_68_corr", [x for x in pol_cat if x["sample"] == "Chu22_IPOL"], "p_corr"),
    ]:
        zs_n = np.array([x["z"] for x in sub])
        ps_n = np.array([x[col] for x in sub])
        rho_s, p_sp = spearmanr(zs_n, ps_n)
        lo_n, hi_n = ps_n[zs_n < 0.015], ps_n[zs_n >= 0.040]
        boot_d = np.array([
            np.median(rng_np.choice(hi_n, len(hi_n), replace=True))
            - np.median(rng_np.choice(lo_n, len(lo_n), replace=True))
            for _ in range(10000)
        ])
        _, p_mwu = mannwhitneyu(hi_n, lo_n, alternative="greater")
        nonparam[skey] = {
            "N": len(sub),
            "spearman_rho": float(rho_s),
            "spearman_p": float(p_sp),
            "med_diff_ge0p04_minus_lt0p015_pct": float(np.median(hi_n) - np.median(lo_n)),
            "boot_95pct_upper_diff_pct": float(np.percentile(boot_d, 95)),
            "mannwhitney_hi_gt_lo_p": float(p_mwu),
        }

    # 10. Zero-parametric empirical low-z (z < 0.015, N=31) foreground vector-sum convolution test
    lowz_sub = [x for x in pol_cat if x["z"] < 0.015]
    r_emp_c = np.hypot([x["q_corr"] for x in lowz_sub], [x["u_corr"] for x in lowz_sub]) / 100.0
    r_emp_r = np.hypot([x["q_raw"] for x in lowz_sub], [x["u_raw"] for x in lowz_sub]) / 100.0
    r_hi_c = np.hypot([x["q_corr"] for x in sub18], [x["u_corr"] for x in sub18]) / 100.0
    r_hi_r = np.hypot([x["q_raw"] for x in sub18], [x["u_raw"] for x in sub18]) / 100.0
    zs18 = np.array([x["z"] for x in sub18])
    emp_conv = {}
    n_draw_ec = 5000
    for bkey, ptab in [("SSC_r0_0p88", pi_tab_ssc), ("Cluster_r0_7p42", pi_tab_clu)]:
        pi_18_g = np.column_stack([np.interp(zs18, z_tab_lk, ptab[:, k]) for k in range(len(b_q))])
        ec_b = {}
        for mode_k, r_emp, r_obs in [("corr", r_emp_c, r_hi_c), ("raw", r_emp_r, r_hi_r)]:
            idx_b = rng_np.choice(len(b_q), size=(len(sub18), n_draw_ec), p=w_q)
            pi_alp = pi_18_g[np.arange(len(sub18))[:, None], idx_b]
            r_dust = rng_np.choice(r_emp, size=(len(sub18), n_draw_ec))
            dphi = rng_np.uniform(0.0, 2.0 * np.pi, size=(len(sub18), n_draw_ec))
            p_vec = np.sqrt(pi_alp**2 + r_dust**2 + 2.0 * pi_alp * r_dust * np.cos(dphi))
            max_o = float(np.max(r_obs))
            lp_2 = float(np.sum(np.log10(np.maximum(np.mean(p_vec <= 0.02, axis=1), 1.0 / n_draw_ec))))
            lp_m = float(np.sum(np.log10(np.maximum(np.mean(p_vec <= max_o, axis=1), 1.0 / n_draw_ec))))
            ks_st, ks_pv = ks_2samp(r_obs, p_vec.ravel())
            ec_b[mode_k] = {
                "pred_convolved_med_pct": float(100.0 * np.median(p_vec)),
                "obs_18_med_pct": float(100.0 * np.median(r_obs)),
                "obs_18_max_pct": float(100.0 * max_o),
                "log10_P_all18_le_2pct": lp_2,
                "log10_P_all18_le_obsmax": lp_m,
                "ks_stat": float(ks_st),
                "ks_p": float(ks_pv),
            }
        emp_conv[bkey] = ec_b

    # 11. Exact 2D Stokes (q,u) MC Rice likelihood for L3 resonant sheets & filaments on 18 SNe z>=0.040
    om_B5_l3 = np.linspace(2.50, 3.10, 5)
    wp_fil50_l3 = float(omega_p_ev(1e-5))
    l3_stokes_rows = []
    q18_c = np.array([x["q_corr"] / 100.0 for x in sub18]); u18_c = np.array([x["u_corr"] / 100.0 for x in sub18])
    eq18_c = np.array([x["eq_corr"] / 100.0 for x in sub18]); eu18_c = np.array([x["eu_corr"] / 100.0 for x in sub18])
    r18_c = np.hypot(q18_c, u18_c); em2_18c = 0.5 * (eq18_c**2 + eu18_c**2)
    q18_r = np.array([x["q_raw"] / 100.0 for x in sub18]); u18_r = np.array([x["u_raw"] / 100.0 for x in sub18])
    eq18_r = np.array([x["eq_raw"] / 100.0 for x in sub18]); eu18_r = np.array([x["eu_raw"] / 100.0 for x in sub18])
    r18_r = np.hypot(q18_r, u18_r); em2_18r = 0.5 * (eq18_r**2 + eu18_r**2)

    def _l3_rice_d2(r18, em2_18, s1_d, s2_d, f_d, pi_samples):
        v1 = (em2_18 + s1_d**2)[:, None]; v2 = (em2_18 + s2_d**2)[:, None]
        nll0_l = float(-np.sum(np.logaddexp(math.log(1.0 - f_d) - np.log(2.0 * np.pi * v1[:, 0]) - 0.5 * r18**2 / v1[:, 0],
                                            math.log(f_d) - np.log(2.0 * np.pi * v2[:, 0]) - 0.5 * r18**2 / v2[:, 0])))
        pi_s = pi_samples[None, :]
        lp1 = -np.log(2.0 * np.pi * v1) - (r18[:, None] - pi_s)**2 / (2.0 * v1) + np.log(np.maximum(i0e(r18[:, None] * pi_s / v1), 1e-300))
        lp2 = -np.log(2.0 * np.pi * v2) - (r18[:, None] - pi_s)**2 / (2.0 * v2) + np.log(np.maximum(i0e(r18[:, None] * pi_s / v2), 1e-300))
        lm = np.logaddexp(math.log(1.0 - f_d) + lp1, math.log(f_d) + lp2)
        nll_l = float(-np.sum(logsumexp(lm, axis=1) - math.log(pi_s.shape[1])))
        return float(2.0 * (nll_l - nll0_l))

    for lbl_l, g_l, ma_l, B_l, ne_l, ff_l, s_l, r0_l, ev_l, nsub_l in [
        ("Evolving sheet 10nG, g=3.6e-12, s=20 Mpc, z=0.05", 3.6e-12, 6.671e-15, 1e-8, N_E_SHEET_CM3, 0.40, 20.0, 0.85, True, 16),
        ("Evolving sheet 10nG, g=6.3e-13, s=110 Mpc, z=0.05", 6.3e-13, 6.790e-15, 1e-8, N_E_SHEET_CM3, 0.40, 110.0, 1.20, True, 64),
        ("Collapsed const-ne filament 50nG, g=3.6e-12, s=6.3 Mpc, z=0.05", 3.6e-12, wp_fil50_l3, 5e-8, 1e-5, 0.05, 6.28, 0.85, False, 1),
        ("Collapsed const-ne filament 50nG, g=6.3e-13, s=36 Mpc, z=0.05", 6.3e-13, wp_fil50_l3, 5e-8, 1e-5, 0.05, 36.0, 1.20, False, 1),
        ("Evolving filament 50nG, g=3.6e-12, s=1.0 Mpc, z=0.05", 3.6e-12, 1.240e-13, 5e-8, 1e-5, 0.05, 1.0, 3.10, True, 4),
    ]:
        bb_l = propagate_broadband_mc(0.05, g_l, ma_l, om_B5_l3, B0_G=B_l, s_Mpc=s_l, n_e0_cm3=ne_l,
                                      f_fill=ff_l, n_mc=400, seed=99, r0_init=r0_l,
                                      evolve_density=ev_l, n_sub=nsub_l, return_samples=True)
        pi_sam = bb_l["Pi_band_samples"]
        l3_stokes_rows.append({
            "label": lbl_l,
            "Pi_band_mean_pct": float(100.0 * bb_l["Pi_band_mean"]),
            "frac_zero": float(bb_l["frac_zero"]),
            "d2lnL_18_corr": _l3_rice_d2(r18_c, em2_18c, s1c, s2c, fc, pi_sam),
            "d2lnL_18_raw": _l3_rice_d2(r18_r, em2_18r, s1r, s2r, fr, pi_sam),
        })

    # 12. Optical B-band (4000-4800 A) Faraday-rotation bandwidth depolarization check
    dlam2_B = (0.48e-6)**2 - (0.40e-6)**2
    faraday_chk = {
        "delta_lambda2_m2": float(dlam2_B),
        "dchi_rad_at_RM_30": float(30.0 * dlam2_B),
        "dchi_rad_at_RM_1000": float(1000.0 * dlam2_B),
        "RM_required_for_0p1rad": float(0.1 / dlam2_B),
    }

    # 13. Quantitative Polarimetry <-> DESI DR2 + Pantheon+ Redshift-Shape Handoff Certificate
    # across z_* in [0.005, 0.100] (proving zero exclusion gap across the z_* = 0.055 boundary)
    handoff_rows = []
    if cosmo is not None:
        if chi2_ae is None:
            chi2_ae = cosmo.fit_alpha_eps()["chi2"]
        z_stars_ho = np.array([0.005, 0.010, 0.020, 0.0247, 0.035, 0.050, 0.055, 0.060, 0.070, 0.085, 0.100])
        ma_ho = wp0 * (1.0 + z_stars_ho)**1.5
        # Vectorized rest-B and rest-V over all 11 masses simultaneously for each of the 30 Pantheon+ bins
        PB_ho = np.zeros((len(cosmo.zHD), len(z_stars_ho)))
        PV_ho = np.zeros((len(cosmo.zHD), len(z_stars_ho)))
        for iz, zv in enumerate(cosmo.zHD):
            zf = float(zv)
            ns_h = max(300, min(1400, int(zf * 4000)))
            PB_ho[iz] = P_ag_evolving_multidomain(zf, 3.6e-12, ma_ho, omega0_eV=2.82 / (1.0 + zf),
                                                  B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=ns_h)
            PV_ho[iz] = P_ag_evolving_multidomain(zf, 3.6e-12, ma_ho, omega0_eV=2.25 / (1.0 + zf),
                                                  B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=ns_h)
        # Vectorized 103-SN polarimetry table over (z_tab_lk, 11 masses x 64 orientations)
        MA_h, B_h = np.meshgrid(ma_ho, b_q, indexing="ij")
        ma_hfl, g_hfl = MA_h.ravel(), 3.6e-12 * B_h.ravel()
        P_ho_pol = np.zeros((len(z_tab_lk), len(z_stars_ho), len(b_q)))
        for iz, zv in enumerate(z_tab_lk):
            ps_h = np.zeros_like(ma_hfl)
            for om in om_B_scan:
                ps_h += P_ag_evolving_multidomain(float(zv), g_hfl, ma_hfl, omega0_eV=float(om),
                                                  B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=160)
            P_ho_pol[iz] = (ps_h / len(om_B_scan)).reshape(len(z_stars_ho), len(b_q))
        m_lowhf = (cosmo.zHD > 0.023) & (cosmo.zHD < 0.055)
        for ih, zs_h in enumerate(z_stars_ho):
            z_ref_h = max(float(zs_h) + 0.025, 0.05)
            ns_r = max(400, int(z_ref_h * 4000))
            pB_r = P_ag_evolving_multidomain(z_ref_h, 3.6e-12, float(ma_ho[ih]), omega0_eV=2.82 / (1.0 + z_ref_h),
                                             B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=ns_r)
            pV_r = P_ag_evolving_multidomain(z_ref_h, 3.6e-12, float(ma_ho[ih]), omega0_eV=2.25 / (1.0 + z_ref_h),
                                             B0_G=1e-9, ne0_cm3=N_E_VOID_CM3, s_Mpc=1e5, n_sub_total=ns_r)
            r0_h = 0.5 + 0.20 / max(pB_r, 1e-6)
            RB_sn = 1.0 + PB_ho[:, ih] * (r0_h - 0.5)
            RV_sn = 1.0 + PV_ho[:, ih] * (r0_h - 0.5)
            db_h = -2.5 * np.log10(RB_sn); dv_h = -2.5 * np.log10(RV_sn)
            c2_raw_h, _ = cosmo.chi2_with_eta_fn(lambda z: 1.0 / np.sqrt(RB_sn), use_priors=True)
            c2_salt_h, _ = cosmo.chi2_with_eta_fn(lambda z: 10.0**((db_h - 3.1 * (db_h - dv_h)) / 5.0), use_priors=True)
            P_sn_h = np.column_stack([np.interp(zs_all, z_tab_lk, P_ho_pol[:, ih, k]) for k in range(len(b_q))])
            dR_h = P_sn_h * (r0_h - 0.5)
            pi_h = np.abs(dR_h) / (1.0 + dR_h)
            d2_pol_h = float(2.0 * (nll_rice_3d(r_c, em2_c, pi_h, s1c, s2c, fc, single=False) - nll0c))
            dc_r = float(-2.5 * math.log10(1.0 + pB_r * (r0_h - 0.5)) + 2.5 * math.log10(1.0 + pV_r * (r0_h - 0.5)))
            handoff_rows.append({
                "z_star": float(zs_h), "m_a_eV": float(ma_ho[ih]),
                "N_post": int(sum(1 for x in pol_cat if x["z"] > float(zs_h) + 0.005)),
                "r0_for_RB_1p20": float(r0_h),
                "mean_RB_SH0ES_0p023_0p055": float(np.mean(RB_sn[m_lowhf])),
                "dc_BV_at_zref": dc_r,
                "d2lnL_pol_103_corr": d2_pol_h,
                "dchi2_DESI_Pantheon_raw": float(c2_raw_h - chi2_ae),
                "dchi2_DESI_Pantheon_salt2": float(c2_salt_h - chi2_ae),
            })

    return {
        "catalog_bins": bin_stats,
        "benchmarks": bench_out,
        "zstar_scan": zstar_scan,
        "multidomain_fixed_RB_1p20": multidom_rows,
        "stokes_2d_full_sample_likelihood": stokes_subsets,
        "stokes_95cl_limits_vs_zstar": limits_95,
        "void_density_dispersion_mc": density_disp,
        "qso_photon_only_polarization": qso_rows,
        "nonparametric_redshift_trend": nonparam,
        "empirical_lowz_foreground_convolution": emp_conv,
        "l3_resonant_stokes_2d_likelihood": l3_stokes_rows,
        "faraday_bandwidth_depolarization_check": faraday_chk,
        "zstar_pol_shape_handoff": handoff_rows,
    }


def compute_pantheon_catalog_stats(fit_ae):
    """Reproducible color, Galactic latitude, and Hubble residual RMS diagnostics
    from the compact Pantheon+ catalog cache (data/pantheon_catalog_stats.npz)."""
    d = np.load(os.path.join(DATA_DIR, "pantheon_catalog_stats.npz"), allow_pickle=False)
    cid, zHD, zHEL, mb = d["cid"], d["zHD"], d["zHEL"], d["m_b_corr"]
    is_cal, in_hf, c_val, c_err = d["is_cal"], d["in_hf"], d["c"], d["c_err"]
    gal_b, diag_ss, mu_diag = d["gal_b"], d["diag_stat_sys"], d["mu_shoes_err_diag"]

    def wmean(vals, errs, floor=0.03):
        w = 1.0 / (errs**2 + floor**2)
        return float(np.sum(w * vals) / np.sum(w)), float(1.0 / np.sqrt(np.sum(w)))

    def umean(vals):
        return float(np.mean(vals)), float(np.std(vals, ddof=1) / np.sqrt(len(vals)))

    m_cal = is_cal == 1
    m_hf08 = (is_cal == 0) & (in_hf == 1) & (zHD < 0.08)
    m_hf15 = (is_cal == 0) & (in_hf == 1)
    m_all023_08 = (is_cal == 0) & (zHD > 0.023) & (zHD < 0.08)
    m_all08 = (is_cal == 0) & (zHD > 0.01) & (zHD < 0.08)
    m_idx = (is_cal == 0) & (zHD > 0.01)
    m_z023 = (is_cal == 0) & (zHD > 0.023)

    c_cal_w, se_cal_w = wmean(c_val[m_cal], c_err[m_cal])
    c_hf08_w, se_hf08_w = wmean(c_val[m_hf08], c_err[m_hf08])
    c_hf15_w, se_hf15_w = wmean(c_val[m_hf15], c_err[m_hf15])
    c_cal_u, se_cal_u = umean(c_val[m_cal])
    c_hf08_u, se_hf08_u = umean(c_val[m_hf08])
    c_all023_08_u, se_all023_08_u = umean(c_val[m_all023_08])
    c_all08_u, se_all08_u = umean(c_val[m_all08])

    # Residuals against fitted LCDM+alpha+eps
    om, h0, _, mb0, alpha, eps = fit_ae["params"]
    zg = np.linspace(0.0, float(zHD[m_idx].max()) * 1.02, 1000)
    invE = 1.0 / E_lcdm(zg, om=om, o_r=0.0)
    Iz = np.zeros_like(zg); Iz[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(zg))
    dl = (alpha * C_KM_S / h0) * (1.0 + zHEL[m_idx]) * ((1.0 + zHD[m_idx])**eps) * np.interp(zHD[m_idx], zg, Iz)
    hres = mb[m_idx] - (25.0 + 5.0 * np.log10(dl) + mb0)
    ab = np.abs(gal_b[m_idx]); sig = diag_ss[m_idx]
    wl = 1.0 / sig[ab < 30.0]**2; wh = 1.0 / sig[ab >= 30.0]**2
    ml = float(np.sum(wl * hres[ab < 30.0]) / np.sum(wl)); sel = float(1.0 / np.sqrt(np.sum(wl)))
    mh = float(np.sum(wh * hres[ab >= 30.0]) / np.sum(wh)); seh = float(1.0 / np.sqrt(np.sum(wh)))
    x_csc = 1.0 / np.sin(np.radians(np.maximum(ab, 5.0)))
    A = np.vstack([np.ones_like(x_csc), x_csc]).T
    Aw = A * (1.0 / sig**2)[:, None]
    beta = np.linalg.solve(Aw.T @ A, Aw.T @ hres)
    se_b = float(np.sqrt(np.linalg.inv(Aw.T @ A)[1, 1]))
    # RMS on z>0.023
    hres_023 = hres[zHD[m_idx] > 0.023]
    return {
        "n_cal_rows": int(m_cal.sum()),
        "n_cal_unique_cid": int(len(np.unique(cid[m_cal]))),
        "n_hf08": int(m_hf08.sum()),
        "n_hf15": int(m_hf15.sum()),
        "n_all_023_008": int(m_all023_08.sum()),
        "n_all_001_008": int(m_all08.sum()),
        "color_sigma_floor": 0.03,
        "c_cal_weighted": [c_cal_w, se_cal_w],
        "c_hf08_weighted": [c_hf08_w, se_hf08_w],
        "c_hf15_weighted": [c_hf15_w, se_hf15_w],
        "dc_hf08_minus_cal_weighted": [c_hf08_w - c_cal_w, float(np.hypot(se_hf08_w, se_cal_w))],
        "dc_hf08_minus_cal_unweighted": [c_hf08_u - c_cal_u, float(np.hypot(se_hf08_u, se_cal_u))],
        "dc_all023_08_minus_cal_unweighted": [c_all023_08_u - c_cal_u, float(np.hypot(se_all023_08_u, se_cal_u))],
        "dc_all08_minus_cal_unweighted": [c_all08_u - c_cal_u, float(np.hypot(se_all08_u, se_cal_u))],
        "gal_lowb_mean": [ml, sel, int((ab < 30.0).sum())],
        "gal_highb_mean": [mh, seh, int((ab >= 30.0).sum())],
        "gal_diff_low_minus_high": [ml - mh, float(np.hypot(sel, seh))],
        "cscb_slope": [float(beta[1]), se_b],
        "hres_rms_z023": float(np.std(hres_023)),
        "median_diag_stat_sys_z023": float(np.median(diag_ss[m_z023])),
        "median_mu_shoes_err_diag_z023": float(np.median(mu_diag[m_z023])),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-pantheon", action="store_true",
                    help="Use full 1580-SN Pantheon+ covariance in .tmp/PC-008167/data/")
    ap.add_argument("--out", default=os.path.join(HERE, "results_summary.json"))
    args = ap.parse_args()

    t0 = time.time()
    full_dir = os.path.join(os.path.dirname(os.path.dirname(HERE)), ".tmp", "PC-008167", "data")
    cosmo = JointCosmoLikelihood(use_full_pantheon=args.full_pantheon, full_data_dir=full_dir)
    firas = load_firas()
    recomb_data = solve_recombination_xe()

    print(f"[1/6] Fitting DESI DR2 + Pantheon+ ({cosmo.mode})...")
    fit_lcdm = cosmo.fit_alpha_eps(fix_alpha=1.0, fix_eps=0.0)
    fit_alpha = cosmo.fit_alpha_eps(fix_eps=0.0)
    fit_eps = cosmo.fit_alpha_eps(fix_alpha=1.0)
    fit_ae = cosmo.fit_alpha_eps()
    fit_uncal_lcdm = cosmo.fit_alpha_eps(fix_alpha=1.0, fix_eps=0.0, use_priors=False)
    fit_uncal_eps = cosmo.fit_alpha_eps(fix_alpha=1.0, use_priors=False)
    print(f"      LCDM: chi2={fit_lcdm['chi2']:.2f} | +alpha: {fit_alpha['chi2']:.2f} (a={fit_alpha['params'][4]:.4f}+/-{fit_alpha['se'][4]:.4f}) | "
          f"+alpha+eps: {fit_ae['chi2']:.2f} (a={fit_ae['params'][4]:.4f}+/-{fit_ae['se'][4]:.4f}, e={fit_ae['params'][5]:.4f}+/-{fit_ae['se'][5]:.4f})")

    print("[2/6] Computing Case I / Case II production limits & SN Ia energy budget...")
    prod = compute_production_table()

    print("[3/6] Scanning (m_a, g_{a gamma}) with exact evolving-density optimal s and 43-channel COBE/FIRAS...")
    scan = scan_parameter_space(firas, recomb_data)
    for k, v in scan["closure_certificates"].items():
        print(f"      {k:38s}: min_all={v['min_ratio_all']:6.3f} (m_a={v['ma_at_min_all']:.2e}, s={v['s_opt_at_min_Mpc']:5.1f}), "
              f"off_lo={v['min_ratio_offres_low']:6.2f}, off_hi={v['min_ratio_offres_high']:6.2f}, maxP@bnd={v['max_P_at_bound']:.4f}")

    print("[4/6] Analyzing all 6 subtle loopholes...")
    loopholes = analyze_loopholes(cosmo, firas, recomb_data)
    for c in loopholes["L1_IGM_MSW_resonance"]:
        print(f"      L1 {c['label']:40s}: P_B={c['P_LZ_B']:.3e}, r0={c['r0_for_RB_1p20']:.2f}, "
              f"dc={c['delta_c_BV']:+.4f}, dchi2_SN={c['dchi2_vs_alpha_eps']:.1f}, dchi2_FIRAS={c['firas_dchi2']:.2f}")

    print("[5/6] Running redshift-matched SN Ia polarimetry comparison (103 SNe Ia: Chu+22 + Cikota+19)...")
    pol_cat = load_sn_pol_catalog()
    pol_matched = analyze_redshift_matched_polarization(pol_cat, cosmo=cosmo, chi2_ae=fit_ae["chi2"])
    b_ssc = pol_matched["benchmarks"]["SSC_r0_0p88"]["matched_18_z_ge_0p04"]
    b_clu = pol_matched["benchmarks"]["Cluster_r0_7p42"]["matched_18_z_ge_0p04"]
    print(f"      18 SNe z>=0.04 (obs raw<=1.11%, corr<=0.77%): SSC med={b_ssc['pred_fixed_Bperp_med_pct']:.1f}% (log10P={b_ssc['log10_P_3Diso_all_le_2pct']:.1f}), "
          f"Cluster med={b_clu['pred_fixed_Bperp_med_pct']:.1f}% (log10P={b_clu['log10_P_3Diso_all_le_2pct']:.1f})")

    print("[6/6] Running numerical convergence suite...")
    conv = run_convergence_suite(firas, recomb_data)

    # Also store FIRAS null & distortion validation
    x = 1.43877688 * firas["nu_cm"] / 2.725
    dI_y = firas["B_kJy"] * (x * np.exp(x) / np.expm1(x)) * (x / np.tanh(0.5 * x) - 4.0)
    dI_mu = -firas["B_kJy"] * (x * np.exp(x) / np.expm1(x)) / x
    def fit_tmpl(tmpl):
        X = np.vstack([tmpl, firas["dBdT"], firas["gal_kJy"]]).T / firas["sig_kJy"][:, None]
        rw = firas["res_kJy"] / firas["sig_kJy"]
        th = np.linalg.lstsq(X, rw, rcond=None)[0]
        se = np.sqrt(np.linalg.inv(X.T @ X)[0, 0])
        return {"val": float(th[0]), "se": float(se)}

    # Check exact null chi2 on FIRAS
    _, _, chi2_firas_null, _, _ = firas_dchi2(firas, np.zeros_like(firas["nu_cm"]), marg_gal=True)

    cat_stats = compute_pantheon_catalog_stats(fit_ae)
    summary = {
        "runtime_s": round(time.time() - t0, 2),
        "pantheon_mode": cosmo.mode,
        "pantheon_catalog_stats": cat_stats,
        "cosmo_fits": {
            "LCDM": fit_lcdm,
            "LCDM_alpha": fit_alpha,
            "LCDM_eps": fit_eps,
            "LCDM_alpha_eps": fit_ae,
            "uncal_LCDM": fit_uncal_lcdm,
            "uncal_LCDM_eps": fit_uncal_eps,
        },
        "firas_validation": {
            "chi2_null_43ch_2nuis": float(chi2_firas_null),
            "y": fit_tmpl(dI_y),
            "mu": fit_tmpl(dI_mu),
            "greybody": fit_tmpl(-0.5 * firas["B_kJy"]),
        },
        "constants_check": {
            "omega_p_void_eV": float(omega_p_ev(N_E_VOID_CM3)),
            "omega_p_sheet_eV": float(omega_p_ev(N_E_SHEET_CM3)),
            "omega_p_igm_avg_eV": float(omega_p_ev(N_E_IGM_AVG_CM3)),
            "mu_1e11_1nG_Mpcinv": float(2.0 * delta_ag_ev(1e-11, 1e-9) * MPC_TO_EV_INV),
            "L_a_1e11_1nG_1Mpc": float(8.0 / (3.0 * (2.0 * delta_ag_ev(1e-11, 1e-9) * MPC_TO_EV_INV)**2)),
            "delta_cmb_opt_z0_eV": float(delta_cmb_ev(2.5, z=0.0)),
            "delta_cmb_opt_z2_eV": float(delta_cmb_ev(2.5, z=2.0)),
        },
        "production": prod,
        "scan": scan,
        "loopholes": loopholes,
        "polarization_redshift_matched": pol_matched,
        "convergence": conv,
    }

    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {args.out} ({os.path.getsize(args.out)/1024:.1f} KB) in {summary['runtime_s']} s.")


if __name__ == "__main__":
    main()
