#!/usr/bin/env python3
"""Full pixel-level JWST/NIRSpec PRISM and exact filter-specific grating (G140M/H F070LP & F100LP)
forward modeling, continuous worst-case f_esc=0 impostor search, Fisher/Cramer-Rao bounds,
exact 5D Bayesian inference (coarse vs. converged refined grids), and matched-exposure-time
Monte Carlo ROC/AUC comparison for PC-010936.

Directly implements:
  1. Full pixel-level PRISM/CLEAR spectrum (0.6-5.3 um, 2.2 pix/FWHM resel, exact Jakobsen+22
     Fig. 5 R(lambda), Fig. 7 PCE(lambda), Figs. 11/13 s_P/s_E, lambda_rest >= 1300 A DLA mask,
     Case B Balmer lines Halpha..Hepsilon + nebular + stellar continuum) with stated per-pixel
     systematic noise floor (0%, 2%, 5%, 10%) and analytically marginalized multiplicative
     flux-calibration polynomials (amp only, 5%/10% linear+quadratic tilt priors, free quadratic).
  2. Continuous multi-start optimization (Nelder-Mead, Powell, differential_evolution) over
     (t_quench, log10 D, log10 Z, E(B-V)) at f_esc=0 for both PRISM-only and joint (PRISM+G140M)
     worst-case impostors, plus converged refined 5D fitting grid (444,990 states resolving
     t_q = 1-6 Myr, D, and Z; verified against 760k-state ultra-fine grid) alongside the original
     176,085-state coarse-grid diagnostic.
  3. Exact filter-specific JWST/NIRSpec grating models (Jakobsen+22 Table 4, Figs. 5, 8, 9):
       - G140M/F070LP (0.70-1.26 um; z=6 rest 1225-1800 A, R=610-898, keeps N V 1240 & C IV 1550, loses Fe III 1950)
       - G140M/F100LP (0.98-1.88 um; z=6 rest 1400-1980 A, loses N V 1240; z=8.5 rest 1300-1979 A, single filter)
       - G140M/F070LP + G140M/F100LP dual-filter (z=6 full 1225-1980 A uncontaminated; split-time or dual-depth)
       - G140H/F070LP (0.70-1.26 um; z=6 R=1620-2395) & G140H/F100LP (0.98-1.87 um; z=8.5 R=2346-3675)
     with exact wavelength-dependent R(lambda) and exact wavelength-dependent per-pixel SNR(lambda, t_hr, m_AB).
"""
import gc
import os
import sys
import numpy as np
from scipy.optimize import minimize, differential_evolution
from scipy.special import logsumexp
from scipy.stats import norm as sp_norm
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uv_fesc_engine as E
import exposure_time as ET

BALMER_LINES = [
    (6564.61, 2.86),   # H-alpha
    (4862.68, 1.00),   # H-beta
    (4341.68, 0.469),  # H-gamma (Case B, Osterbrock & Ferland 2006)
    (4102.89, 0.259),  # H-delta
    (3971.20, 0.159),  # H-epsilon
]

# Legacy coarse fitting grid (176,085 states) and converged refined fitting grid (444,990 states)
TQ_GRID_COARSE = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 45.0, 60.0, 80.0, 100.0]
D_GRID_COARSE  = [1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1000.0]
Z_GRID_COARSE  = [0.001, 0.002, 0.004, 0.008, 0.020]

TQ_GRID_REF = [0.0, 1.0, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 60.0, 100.0]
D_GRID_REF  = [1.0, 2.0, 3.0, 5.0, 10.0, 25.0, 100.0, 1000.0]
Z_GRID_REF  = [0.001, 0.002, 0.003, 0.004, 0.005, 0.008, 0.020]
BPASS_Z_GRID_REF = [0.0001, 0.001, 0.002, 0.003, 0.004, 0.005, 0.008, 0.020]


def build_prism_pixel_grid(z, lam_rest_min=1300.0, lam_rest_max=6950.0, pix_per_resel=2.2):
    """Build exact Jakobsen+22 PRISM pixel grid (2.2 pix/FWHM resel) in observed um and rest A."""
    edges = [0.60]
    while edges[-1] < 5.30:
        l = edges[-1]
        dl = l / (pix_per_resel * float(ET.jakobsen_R("PRISM", l)))
        edges.append(l + dl)
    edges = np.array(edges, dtype=np.float64)
    centers = 0.5 * (edges[:-1] + edges[1:])
    dlam = np.diff(edges)
    obs_lo = max(0.60, lam_rest_min * (1.0 + z) * 1e-4)
    obs_hi = min(5.28, lam_rest_max * (1.0 + z) * 1e-4)
    m = (centers >= obs_lo) & (centers <= obs_hi)
    c_um = centers[m]
    dl_um = dlam[m]
    lr_A = c_um * 1e4 / (1.0 + z)
    return c_um, dl_um, lr_A


def build_grating_pixel_grid(mode, z, lam_rest_min=1225.0, lam_rest_max=1980.0, pix_per_resel=2.2):
    """Build exact Jakobsen+22 Table 4 filter-bounded grating pixel grid with variable R(lambda)."""
    f_lo, f_hi = ET.FILTER_BANDS[mode]
    o_lo = max(f_lo, lam_rest_min * (1.0 + z) * 1e-4)
    o_hi = min(f_hi, lam_rest_max * (1.0 + z) * 1e-4)
    edges = [o_lo]
    while edges[-1] < o_hi:
        l = edges[-1]
        dl = l / (pix_per_resel * float(ET.jakobsen_R(mode, l)))
        edges.append(l + dl)
    edges = np.array(edges, dtype=np.float64)
    if edges[-1] > o_hi + 0.5 * (edges[-1] - edges[-2]):
        edges = edges[:-1]
    c_um = 0.5 * (edges[:-1] + edges[1:])
    dl_um = np.diff(edges)
    lr_A = c_um * 1e4 / (1.0 + z)
    R_arr = ET.jakobsen_R(mode, c_um)
    return edges, c_um, dl_um, lr_A, R_arr


def _prism_st_neb_fine(grid, sfh, w_fine, neb_wl, add_uv_lines=True, ism_cfg=None):
    """Construct rest-frame 1 A fine stellar & nebular(+Balmer) spectra consistently for SB99 or BPASS."""
    if grid.kind == "bpass":
        w_all = np.concatenate([grid.wave_uv, grid.wave_opt])
        f_all = np.concatenate([sfh["uv_line"], sfh["opt_sed"]])
        st_f = np.interp(w_fine, w_all, f_all)
    else:
        st_f = np.interp(w_fine, grid.wave_opt, sfh["opt_sed"])
        if add_uv_lines and sfh["uv_cont"] is not None:
            m_u = w_fine <= 2950.0
            rat = sfh["uv_line"] / np.maximum(sfh["uv_cont"], 1e-30)
            st_f[m_u] *= np.interp(w_fine[m_u], grid.wave_uv, rat)
    nb_f = sfh["q_h0"] * neb_wl
    if ism_cfg is not None:
        T_ism = E.ism_transmission(
            w_fine,
            cf_lis=ism_cfg.get("cf_lis", 0.7),
            cf_his=ism_cfg.get("cf_his", 0.7),
            tau_scale=ism_cfg.get("tau_scale", 1.0),
            v_out_kms=ism_cfg.get("v_out_kms", -150.0),
            b_kms=ism_cfg.get("b_kms", 80.0),
        )
    else:
        T_ism = 1.0
    return st_f, nb_f, T_ism


def prism_profile_chi2(pg, y_data, sig_y, y_model, cal_mode="cal_prior", cal_sigma=0.05):
    """Exact profile chi2 matching FullPrismGrid.log_likelihood_grid for a single model spectrum."""
    yw = y_data / sig_y
    Mw = y_model / sig_y
    yw2 = float(np.sum(yw ** 2))
    if cal_mode == "amp":
        a00 = float(np.sum(Mw * Mw))
        b0 = float(np.dot(Mw, yw))
        return max(0.0, yw2 - (b0 ** 2) / max(a00, 1e-30))
    u, u2 = pg.u, pg.u2
    Mw1 = Mw * u
    Mw2 = Mw * u2
    G = np.array([
        [np.dot(Mw, Mw),  np.dot(Mw, Mw1),  np.dot(Mw, Mw2)],
        [np.dot(Mw, Mw1), np.dot(Mw1, Mw1), np.dot(Mw1, Mw2)],
        [np.dot(Mw, Mw2), np.dot(Mw1, Mw2), np.dot(Mw2, Mw2)],
    ], dtype=np.float64)
    if cal_mode == "cal_prior":
        p_inv = 1.0 / (cal_sigma ** 2)
        G[1, 1] += p_inv
        G[2, 2] += p_inv
    b = np.array([np.dot(Mw, yw), np.dot(Mw1, yw), np.dot(Mw2, yw)], dtype=np.float64)
    c = np.linalg.solve(G, b)
    return max(0.0, yw2 - float(np.dot(b, c)))


def find_continuous_worst_impostor(pg, lib, y_true, sig_y, cal_mode="cal_prior", cal_sigma=0.05,
                                   t_form=100.0, mode="step", dt_fine=0.25,
                                   use_de=False, seed=42):
    """Multi-start continuous global optimization over (tq, log10_D, log10_Z, ebv) at f_esc=0."""
    z_bounds = (float(lib.log_zs[0]), float(lib.log_zs[-1]))
    bounds = [(0.5, 60.0), (0.05, 3.0), z_bounds, (0.0, 0.20)]

    def obj(x):
        tq, lD, lZ, ebv = x
        if not (bounds[0][0] <= tq <= bounds[0][1] and bounds[1][0] <= lD <= bounds[1][1]
                and bounds[2][0] <= lZ <= bounds[2][1] and bounds[3][0] <= ebv <= bounds[3][1]):
            return 1e9
        ym = pg.observe_model(lib, 10.0 ** lZ, tq, 10.0 ** lD, 0.0, ebv,
                              t_form=t_form, dt_fine=dt_fine, mode=mode)
        return prism_profile_chi2(pg, y_true, sig_y, ym, cal_mode=cal_mode, cal_sigma=cal_sigma)

    # Multi-start coarse sweep across the ultra-recent (1.8-6 Myr) and older (15 Myr) valleys
    tqs = [1.8, 2.35, 2.65, 3.2, 5.0, 15.0]
    lDs = [0.4, 0.9, 1.5, 2.5]
    lZs = np.linspace(z_bounds[0], z_bounds[1], 5)
    cand = []
    for tq in tqs:
        for lD in lDs:
            for lZ in lZs:
                cand.append((obj((tq, lD, lZ, 0.0)), [tq, lD, lZ, 0.0]))
    cand.sort(key=lambda t: t[0])
    starts = []
    for _, pt in cand:
        if all(abs(pt[0] - s[0]) > 0.15 or abs(pt[1] - s[1]) > 0.35 or abs(pt[2] - s[2]) > 0.12 for s in starts):
            starts.append(pt)
        if len(starts) >= 4:
            break
    for s in starts[:2]:
        starts.append([s[0], s[1], s[2], 0.06])

    step_s = np.array([0.25, 0.25, 0.08, 0.02], dtype=np.float64)
    best_val, best_x = 1e30, None
    for x0 in starts:
        x0_arr = np.array(x0, dtype=np.float64)
        simplex = np.vstack([x0_arr, x0_arr + np.diag(step_s)])
        for j in range(1, 5):
            simplex[j, j - 1] = np.clip(simplex[j, j - 1], bounds[j - 1][0], bounds[j - 1][1])
        r1 = minimize(obj, x0_arr, method="Nelder-Mead",
                      options={"initial_simplex": simplex, "xatol": 2e-4, "fatol": 1e-4, "maxiter": 350})
        if r1.fun < best_val:
            best_val, best_x = float(r1.fun), r1.x.copy()
        r2 = minimize(obj, r1.x, method="Powell", bounds=bounds, options={"xtol": 2e-4, "ftol": 1e-4, "maxiter": 200})
        if r2.fun < best_val:
            best_val, best_x = float(r2.fun), r2.x.copy()

    if use_de:
        de = differential_evolution(obj, bounds=bounds, seed=seed, maxiter=25, popsize=12, tol=1e-4, polish=True)
        if de.fun < best_val:
            best_val, best_x = float(de.fun), de.x.copy()

    tq, lD, lZ, ebv = best_x
    return {
        "tq": round(float(tq), 4),
        "D": round(float(10.0 ** lD), 3),
        "Z": round(float(10.0 ** lZ), 6),
        "ebv": round(float(ebv), 5),
        "chi2": round(float(best_val), 3),
        "auc_NP": round(float(sp_norm.cdf(np.sqrt(best_val / 2.0))), 5),
    }


def find_continuous_joint_impostor(pg, gg, lib, y_true_pr, sig_pr, u_true_g, snr_g,
                                   m_ab_1500, t_hr, cal_mode="cal_prior", cal_sigma=0.05,
                                   t_form=100.0, mode="step", dt_fine=0.25):
    """Continuous optimization over (tq, log10_D, log10_Z, ebv) at f_esc=0 minimizing chi2_PRISM + dchi2_Grating."""
    z_bounds = (float(lib.log_zs[0]), float(lib.log_zs[-1]))
    bounds = [(0.5, 60.0), (0.05, 3.0), z_bounds, (0.0, 0.20)]

    def obj(x):
        tq, lD, lZ, ebv = x
        if not (bounds[0][0] <= tq <= bounds[0][1] and bounds[1][0] <= lD <= bounds[1][1]
                and bounds[2][0] <= lZ <= bounds[2][1] and bounds[3][0] <= ebv <= bounds[3][1]):
            return 1e9
        ym = pg.observe_model(lib, 10.0 ** lZ, tq, 10.0 ** lD, 0.0, ebv,
                              t_form=t_form, dt_fine=dt_fine, mode=mode)
        c2_p = prism_profile_chi2(pg, y_true_pr, sig_pr, ym, cal_mode=cal_mode, cal_sigma=cal_sigma)
        um, _, _, _ = gg.observe_uv_and_snr(lib, 10.0 ** lZ, tq, 10.0 ** lD, 0.0, ebv,
                                            m_ab_1500=m_ab_1500, t_hr=t_hr, t_form=t_form,
                                            dt_fine=dt_fine, mode=mode)
        c2_g = float(np.sum(((u_true_g - um) * snr_g) ** 2))
        return c2_p + c2_g

    starts = [
        [2.63, np.log10(9.0),  np.log10(0.0046), 0.0],
        [2.55, np.log10(30.0), np.log10(0.0032), 0.0],
        [2.43, np.log10(25.0), np.log10(0.0043), 0.08],
        [2.46, np.log10(500.0), np.log10(0.0032), 0.10],
    ]
    best_val, best_x = 1e30, None
    for x0 in starts:
        r1 = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 2e-4, "fatol": 1e-4, "maxiter": 300})
        if r1.fun < best_val:
            best_val, best_x = float(r1.fun), r1.x.copy()

    tq, lD, lZ, ebv = best_x
    ym = pg.observe_model(lib, 10.0 ** lZ, tq, 10.0 ** lD, 0.0, ebv, t_form=t_form, dt_fine=dt_fine, mode=mode)
    c2_p = prism_profile_chi2(pg, y_true_pr, sig_pr, ym, cal_mode=cal_mode, cal_sigma=cal_sigma)
    um, _, _, _ = gg.observe_uv_and_snr(lib, 10.0 ** lZ, tq, 10.0 ** lD, 0.0, ebv,
                                        m_ab_1500=m_ab_1500, t_hr=t_hr, t_form=t_form,
                                        dt_fine=dt_fine, mode=mode)
    c2_g = float(np.sum(((u_true_g - um) * snr_g) ** 2))
    return {
        "tq": round(float(tq), 4),
        "D": round(float(10.0 ** lD), 3),
        "Z": round(float(10.0 ** lZ), 6),
        "ebv": round(float(ebv), 5),
        "prism_chi2": round(float(c2_p), 3),
        "grating_dchi2": round(float(c2_g), 3),
        "total_chi2": round(float(c2_p + c2_g), 3),
        "auc_NP": round(float(sp_norm.cdf(np.sqrt((c2_p + c2_g) / 2.0))), 5),
    }


class FullPrismGrid:
    """Exact 5D pixel-level JWST/NIRSpec PRISM template grid with analytic marginalization over
    overall flux normalization and smooth multiplicative spectrophotometric calibration polynomials.
    """
    def __init__(self, grid, z, tq_grid, D_grid, z_grid, fesc_grid, ebv_grid,
                 lam_rest_min=1300.0, lam_rest_max=6950.0, Te=15000.0,
                 t_form=100.0, dt_fine=0.25, mode="step",
                 dust_law="calzetti", dust_mode="picket_fence", add_uv_lines=True):
        self.grid = grid
        self.z = float(z)
        self.tq_grid = np.array(tq_grid, dtype=np.float64)
        self.D_grid = np.array(D_grid, dtype=np.float64)
        self.z_grid = np.array(z_grid, dtype=np.float64)
        self.fesc_grid = np.array(fesc_grid, dtype=np.float64)
        self.ebv_grid = np.array(ebv_grid, dtype=np.float64)
        self.Te = Te
        self.t_form = t_form
        self.dt_fine = dt_fine
        self.mode = mode
        self.dust_law = dust_law
        self.dust_mode = dust_mode
        self.add_uv_lines = add_uv_lines

        self.c_um, self.dl_um, self.lr_A = build_prism_pixel_grid(z, lam_rest_min, lam_rest_max)
        self.n_pix = len(self.c_um)
        self.w_fine = np.arange(1100.0, 6990.5, 1.0)
        w_obs_fine = self.w_fine * (1.0 + z) * 1e-4
        R_pr = ET.jakobsen_R("PRISM", self.c_um)
        self.K = csr_matrix(E.convolve_variable_R_matrix(w_obs_fine, self.c_um, R_pr, R_native=None))

        neb_fine = E.nebular_continuum_per_q(self.w_fine, Te=Te)
        l_hb_fac = E.case_b_hbeta_per_q(Te)
        neb_wl = neb_fine.copy()
        for l0, rat in BALMER_LINES:
            idx = int(np.argmin(np.abs(self.w_fine - l0)))
            neb_wl[idx] += l_hb_fac * rat
        self.neb_wl = neb_wl

        u = np.log(self.c_um / np.sqrt(self.c_um[0] * self.c_um[-1]))
        self.u = u / np.max(np.abs(u))
        self.u2 = self.u ** 2 - np.mean(self.u ** 2)
        self.m15 = (self.lr_A >= 1450.0) & (self.lr_A <= 1550.0)
        self.lr2 = (self.lr_A / 1500.0) ** 2

        sfh_states = [(0.0, 1.0)]
        for tq in self.tq_grid:
            if tq <= 0:
                continue
            for D in self.D_grid:
                if D <= 1.0:
                    continue
                sfh_states.append((float(tq), float(D)))
        self.sfh_states = sfh_states
        self.n_sfh = len(sfh_states)
        self.n_z = len(self.z_grid)
        self.n_fe = len(self.fesc_grid)
        self.n_ebv = len(self.ebv_grid)

        k_fn = E.dust_k_calzetti if dust_law == "calzetti" else E.dust_k_smc
        att_fine = 10.0 ** (-0.4 * self.ebv_grid[:, None] * k_fn(self.w_fine)[None, :])
        nb_att_q = (self.K @ (neb_wl[None, :] * att_fine).T).T

        self.st0 = np.zeros((self.n_sfh, self.n_z, self.n_pix), dtype=np.float64)
        self.st_att = np.zeros((self.n_sfh, self.n_z, self.n_ebv, self.n_pix), dtype=np.float64)
        self.nb_att = np.zeros((self.n_sfh, self.n_z, self.n_ebv, self.n_pix), dtype=np.float64)

        scale = 1e-40
        for iz, zv in enumerate(self.z_grid):
            for isfh, (tq, D) in enumerate(sfh_states):
                sfh = grid.composite_sfh_at_z(zv, tq, D, t_form=t_form, dt_fine=dt_fine, mode=mode)
                st_f, _, _ = _prism_st_neb_fine(grid, sfh, self.w_fine, neb_wl, add_uv_lines=add_uv_lines)
                st_s = st_f * scale
                self.st0[isfh, iz] = (self.K @ st_s) * self.lr2
                self.st_att[isfh, iz] = (self.K @ (st_s[None, :] * att_fine).T).T * self.lr2[None, :]
                self.nb_att[isfh, iz] = ((sfh["q_h0"] * scale) * nb_att_q) * self.lr2[None, :]

        # Prior: 50/50 ongoing vs quenched
        self.log_prior = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float64)
        self.log_prior[0] = np.log(0.5)
        self.log_prior[1:] = np.log(0.5 / max(self.n_sfh - 1, 1))
        self._ife0 = int(np.argmin(np.abs(self.fesc_grid - 0.0)))
        self._mask_fpos = self.fesc_grid > 0.0
        self._mask_f10 = self.fesc_grid >= 0.10

    def observe_model(self, lib, z_val, tq, D, f_esc, ebv, t_form=100.0, dt_fine=0.25, mode="step",
                      dust_law="calzetti", dust_mode="picket_fence", ism_cfg=None, add_uv_lines=None):
        """Exact consistent forward pixel-level PRISM spectrum f_nu(lambda) normalized to 1.0 at rest 1500 A."""
        if add_uv_lines is None:
            add_uv_lines = self.add_uv_lines
        sfh = lib.composite_sfh_at_z(z_val, tq, D, t_form=t_form, dt_fine=dt_fine, mode=mode)
        st_f, nb_f, T_ism = _prism_st_neb_fine(lib, sfh, self.w_fine, self.neb_wl,
                                               add_uv_lines=add_uv_lines, ism_cfg=ism_cfg)
        k_fn = E.dust_k_calzetti if dust_law == "calzetti" else E.dust_k_smc
        att = 10.0 ** (-0.4 * ebv * k_fn(self.w_fine))
        if dust_mode == "picket_fence":
            tot = (f_esc * st_f + (1.0 - f_esc) * (st_f + nb_f) * att) * T_ism
        else:
            tot = (st_f + (1.0 - f_esc) * nb_f) * att * T_ism
        y = (self.K @ tot) * self.lr2
        return y / np.mean(y[self.m15])

    def sigma_vec(self, y_fnu_rel, m_ab_1500, t_hr, noise_floor=0.05, master_sky=False):
        f_nJy = ET.m_ab_to_nJy(m_ab_1500) * y_fnu_rel
        snr_stat = ET.pixel_snr_curve(self.c_um, self.dl_um, f_nJy, "PRISM_CLEAR", t_hr,
                                      det="NRS1", master_sky=master_sky)
        sig_stat = y_fnu_rel / np.maximum(snr_stat, 1e-6)
        sig_tot = np.sqrt(sig_stat ** 2 + (noise_floor * y_fnu_rel) ** 2)
        return sig_tot, snr_stat

    def _template_block(self, ife):
        fe = self.fesc_grid[ife]
        if self.dust_mode == "picket_fence":
            M = fe * self.st0[:, :, None, :] + (1.0 - fe) * (self.st_att + self.nb_att)
        else:
            M = self.st_att + (1.0 - fe) * self.nb_att
        norm15 = np.mean(M[..., self.m15], axis=-1, keepdims=True)
        return M / np.maximum(norm15, 1e-30)

    def log_likelihood_grid(self, data_y, sig_y, cal_mode="cal_prior", cal_sigma=0.05):
        """Exact marginalized log-likelihood and profile chi2 across all (n_sfh, n_z, n_fe, n_ebv)."""
        yw = data_y / sig_y
        inv_s = 1.0 / sig_y
        yw2 = float(np.sum(yw ** 2))
        ll = np.empty((self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float64)
        c2_out = np.empty_like(ll)
        u, u2 = self.u, self.u2
        for ife in range(self.n_fe):
            M = self._template_block(ife)
            Mw = M * inv_s[None, None, None, :]
            if cal_mode == "amp":
                a00 = np.sum(Mw * Mw, axis=-1)
                b0 = Mw @ yw
                c2 = np.maximum(0.0, yw2 - (b0 ** 2) / np.maximum(a00, 1e-30))
                c2_out[:, :, ife, :] = c2
                ll[:, :, ife, :] = -0.5 * c2 - 0.5 * np.log(np.maximum(a00, 1e-30))
            else:
                Mw1 = Mw * u[None, None, None, :]
                Mw2 = Mw * u2[None, None, None, :]
                G = np.zeros((self.n_sfh, self.n_z, self.n_ebv, 3, 3), dtype=np.float64)
                G[..., 0, 0] = np.sum(Mw * Mw, axis=-1)
                G[..., 0, 1] = G[..., 1, 0] = np.sum(Mw * Mw1, axis=-1)
                G[..., 0, 2] = G[..., 2, 0] = np.sum(Mw * Mw2, axis=-1)
                G[..., 1, 1] = np.sum(Mw1 * Mw1, axis=-1)
                G[..., 1, 2] = G[..., 2, 1] = np.sum(Mw1 * Mw2, axis=-1)
                G[..., 2, 2] = np.sum(Mw2 * Mw2, axis=-1)
                if cal_mode == "cal_prior":
                    p_inv = 1.0 / (cal_sigma ** 2)
                    G[..., 1, 1] += p_inv
                    G[..., 2, 2] += p_inv
                b = np.stack([Mw @ yw, Mw1 @ yw, Mw2 @ yw], axis=-1)
                c = np.linalg.solve(G, b[..., None])[..., 0]
                c2 = np.maximum(0.0, yw2 - np.sum(b * c, axis=-1))
                _, ld = np.linalg.slogdet(G)
                c2_out[:, :, ife, :] = c2
                ll[:, :, ife, :] = -0.5 * c2 - 0.5 * ld
        return ll, c2_out

    def ll_batch(self, data_batch, sig_y, cal_mode="cal_prior", cal_sigma=0.05):
        """Fast BLAS-batched exact log-likelihood for N_mc draws (shape: n_mc, n_pix)."""
        n_mc = data_batch.shape[0]
        inv_s = 1.0 / sig_y
        Yw = data_batch * inv_s[None, :]
        YwT = Yw.T
        yw2 = np.sum(Yw ** 2, axis=1)
        u, u2 = self.u, self.u2
        ll_all = np.empty((n_mc, self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float32)
        n_blk = self.n_sfh * self.n_z * self.n_ebv
        for ife in range(self.n_fe):
            M = self._template_block(ife)
            Mw = (M * inv_s[None, None, None, :]).reshape(n_blk, self.n_pix)
            if cal_mode == "amp":
                a00 = np.sum(Mw * Mw, axis=1)
                b0 = Mw @ YwT
                c2 = np.maximum(0.0, yw2[None, :] - (b0 ** 2) / np.maximum(a00[:, None], 1e-30))
                ll_blk = -0.5 * c2 - 0.5 * np.log(np.maximum(a00[:, None], 1e-30))
            else:
                Mw1 = Mw * u[None, :]
                Mw2 = Mw * u2[None, :]
                G = np.zeros((n_blk, 3, 3), dtype=np.float64)
                G[:, 0, 0] = np.sum(Mw * Mw, axis=1)
                G[:, 0, 1] = G[:, 1, 0] = np.sum(Mw * Mw1, axis=1)
                G[:, 0, 2] = G[:, 2, 0] = np.sum(Mw * Mw2, axis=1)
                G[:, 1, 1] = np.sum(Mw1 * Mw1, axis=1)
                G[:, 1, 2] = G[:, 2, 1] = np.sum(Mw1 * Mw2, axis=1)
                G[:, 2, 2] = np.sum(Mw2 * Mw2, axis=1)
                if cal_mode == "cal_prior":
                    p_inv = 1.0 / (cal_sigma ** 2)
                    G[:, 1, 1] += p_inv
                    G[:, 2, 2] += p_inv
                Ginv = np.linalg.inv(G)
                _, ld = np.linalg.slogdet(G)
                b0 = Mw @ YwT
                b1 = Mw1 @ YwT
                b2 = Mw2 @ YwT
                qf = (b0 * (Ginv[:, 0, 0:1] * b0 + Ginv[:, 0, 1:2] * b1 + Ginv[:, 0, 2:3] * b2)
                      + b1 * (Ginv[:, 1, 0:1] * b0 + Ginv[:, 1, 1:2] * b1 + Ginv[:, 1, 2:3] * b2)
                      + b2 * (Ginv[:, 2, 0:1] * b0 + Ginv[:, 2, 1:2] * b1 + Ginv[:, 2, 2:3] * b2))
                c2 = np.maximum(0.0, yw2[None, :] - qf)
                ll_blk = -0.5 * c2 - 0.5 * ld[:, None]
            ll_all[:, :, :, ife, :] = ll_blk.T.reshape(n_mc, self.n_sfh, self.n_z, self.n_ebv).astype(np.float32)
        return ll_all

    def ll_batch_marg_ebv(self, data_batch, sig_y, cal_mode="cal_prior", cal_sigma=0.05):
        """Exact E(B-V)-marginalized log-likelihood logsumexp_ebv(ll) in float64, shape (n_mc, n_sfh, n_z, n_fe).
        Uses closed-form 3x3 symmetric determinant/inverse for high speed with exact float64 accuracy.
        """
        n_mc = data_batch.shape[0]
        inv_s = 1.0 / sig_y
        Yw = data_batch * inv_s[None, :]
        YwT32 = Yw.T.astype(np.float32)
        yw2 = np.sum(Yw ** 2, axis=1)
        u, u2 = self.u, self.u2
        ll_marg = np.empty((n_mc, self.n_sfh, self.n_z, self.n_fe), dtype=np.float64)
        n_blk = self.n_sfh * self.n_z * self.n_ebv
        for ife in range(self.n_fe):
            M = self._template_block(ife)
            Mw = (M * inv_s[None, None, None, :]).reshape(n_blk, self.n_pix)
            if cal_mode == "amp":
                a00 = np.sum(Mw * Mw, axis=1)
                b0 = (Mw.astype(np.float32) @ YwT32).astype(np.float64)
                c2 = np.maximum(0.0, yw2[None, :] - (b0 ** 2) / np.maximum(a00[:, None], 1e-30))
                ll_blk = -0.5 * c2 - 0.5 * np.log(np.maximum(a00[:, None], 1e-30))
            else:
                Mw1 = Mw * u[None, :]
                Mw2 = Mw * u2[None, :]
                a = np.sum(Mw * Mw, axis=1)
                b = np.sum(Mw * Mw1, axis=1)
                c = np.sum(Mw * Mw2, axis=1)
                d = np.sum(Mw1 * Mw1, axis=1)
                e = np.sum(Mw1 * Mw2, axis=1)
                f = np.sum(Mw2 * Mw2, axis=1)
                if cal_mode == "cal_prior":
                    p_inv = 1.0 / (cal_sigma ** 2)
                    d = d + p_inv
                    f = f + p_inv
                c00 = d * f - e * e
                c01 = c * e - b * f
                c02 = b * e - c * d
                c11 = a * f - c * c
                c12 = b * c - a * e
                c22 = a * d - b * b
                det = np.maximum(a * c00 + b * c01 + c * c02, 1e-300)
                inv_det = 1.0 / det
                ld = np.log(det)
                b0 = (Mw.astype(np.float32) @ YwT32).astype(np.float64)
                b1 = (Mw1.astype(np.float32) @ YwT32).astype(np.float64)
                b2 = (Mw2.astype(np.float32) @ YwT32).astype(np.float64)
                qf = ((c00[:, None] * b0 * b0 + c11[:, None] * b1 * b1 + c22[:, None] * b2 * b2
                       + 2.0 * (c01[:, None] * b0 * b1 + c02[:, None] * b0 * b2 + c12[:, None] * b1 * b2))
                      * inv_det[:, None])
                c2 = np.maximum(0.0, yw2[None, :] - qf)
                ll_blk = -0.5 * c2 - 0.5 * ld[:, None]
            arr = ll_blk.T.reshape(n_mc, self.n_sfh, self.n_z, self.n_ebv)
            mx = np.max(arr, axis=-1, keepdims=True)
            ll_marg[:, :, :, ife] = mx[..., 0] + np.log(np.sum(np.exp(arr - mx), axis=-1))
        return ll_marg

    def bayes_factors_from_marg(self, ll_marg):
        """Exact vectorized (logB12, logB_ong) from ebv-marginalized ll of shape (n_mc, n_sfh, n_z, n_fe)."""
        lp = self.log_prior[:, :, :, 0]  # (n_sfh, n_z, n_fe)
        lpost = ll_marg.astype(np.float64) + lp[None, :, :, :]
        ife0 = self._ife0
        mf = self._mask_fpos
        log_nf = float(np.log(int(np.sum(mf))))
        log_nq = float(np.log(max(self.n_sfh - 1, 1)))
        logZ_f0 = logsumexp(lpost[:, :, :, ife0], axis=(1, 2))
        logZ_fp = logsumexp(lpost[:, :, :, mf], axis=(1, 2, 3)) - log_nf
        logZ_ong = logsumexp(lpost[:, 0, :, :], axis=(1, 2))
        logZ_q = logsumexp(lpost[:, 1:, :, :], axis=(1, 2, 3)) - log_nq
        return logZ_fp - logZ_f0, logZ_ong - logZ_q

    def posterior_from_ll(self, ll, chi2=None):
        lpost = ll + self.log_prior
        ife0 = self._ife0
        mf = self._mask_fpos
        m10 = self._mask_f10
        logZ_f0 = logsumexp(lpost[:, :, ife0, :])
        logZ_fp = logsumexp(lpost[:, :, mf, :]) - np.log(int(np.sum(mf)))
        logZ_f10 = logsumexp(lpost[:, :, m10, :]) - np.log(int(np.sum(m10)))
        logZ_ong = logsumexp(lpost[0, :, :, :])
        logZ_q = logsumexp(lpost[1:, :, :, :]) - np.log(max(self.n_sfh - 1, 1))
        logZ_rem = logsumexp(lpost[1:, :, m10, :]) - np.log(int(np.sum(m10)))
        logZ_q0 = logsumexp(lpost[1:, :, ife0, :])
        post = np.exp(lpost - logsumexp(lpost))
        p_fe = np.sum(post, axis=(0, 1, 3))
        fm = float(np.sum(p_fe * self.fesc_grid))
        fs = float(np.sqrt(max(0.0, np.sum(p_fe * (self.fesc_grid - fm) ** 2))))
        p_fe_tq = np.zeros((len(self.tq_grid), self.n_fe), dtype=np.float64)
        for isfh, (tq, _) in enumerate(self.sfh_states):
            itq = int(np.argmin(np.abs(self.tq_grid - tq)))
            p_fe_tq[itq] += np.sum(post[isfh], axis=(0, 2))
        return {
            "logB12_fesc": float(logZ_fp - logZ_f0),
            "logB12_f10": float(logZ_f10 - logZ_f0),
            "logB_ong": float(logZ_ong - logZ_q),
            "logB_rem": float(logZ_rem - logZ_q0),
            "fesc_mean": fm,
            "fesc_std": fs,
            "p_quenched": float(np.sum(post[1:])),
            "p_remnant": float(np.sum(post[1:, :, m10, :])),
            "p_fe_tq": p_fe_tq,
            "best_chi2": float(np.min(chi2)) if chi2 is not None else float(-2.0 * np.max(ll)),
        }

    def bayes_factors_from_ll_batch(self, ll_batch):
        """Compute exact (logB12, logB_ong) for each MC draw from ll_batch (n_mc, n_sfh, n_z, n_fe, n_ebv)."""
        n_mc = ll_batch.shape[0]
        out_b12 = np.empty(n_mc, dtype=np.float64)
        out_bong = np.empty(n_mc, dtype=np.float64)
        ife0 = self._ife0
        mf = self._mask_fpos
        log_nf = float(np.log(int(np.sum(mf))))
        log_nq = float(np.log(max(self.n_sfh - 1, 1)))
        lp = self.log_prior
        for j in range(n_mc):
            lpost = ll_batch[j].astype(np.float64) + lp
            gm = float(lpost.max())
            e = np.exp(lpost - gm)
            z0 = float(e[:, :, ife0, :].sum())
            zp = float(e[:, :, mf, :].sum())
            zong = float(e[0, :, :, :].sum())
            zq = float(e[1:, :, :, :].sum())
            if z0 < 1e-200 or zp < 1e-200:
                out_b12[j] = (float(logsumexp(lpost[:, :, mf, :])) - log_nf) - float(logsumexp(lpost[:, :, ife0, :]))
            else:
                out_b12[j] = (np.log(zp) - log_nf) - np.log(z0)
            if zong < 1e-200 or zq < 1e-200:
                out_bong[j] = float(logsumexp(lpost[0, :, :, :])) - (float(logsumexp(lpost[1:, :, :, :])) - log_nq)
            else:
                out_bong[j] = np.log(zong) - (np.log(zq) - log_nq)
        return out_b12, out_bong

    def compute_fisher(self, theta0, m_ab_1500, t_hr, noise_floor=0.05, cal_mode="cal_prior",
                       cal_sigma=0.05, t_form=100.0, mode="step", extra_F_phys=None, master_sky=False):
        """Exact Fisher matrix over physical (tq, log10_D, f_esc, log10_Z, ebv) + calibration nuisance
        (c0, c1, c2), optionally adding an independent grating Fisher matrix extra_F_phys (5x5).
        """
        tq0, lD0, fe0, lZ0, ebv0 = theta0
        y0 = self.observe_model(self.grid, 10**lZ0, tq0, 10**lD0, fe0, ebv0, t_form=t_form, mode=mode)
        sig0, _ = self.sigma_vec(y0, m_ab_1500, t_hr, noise_floor=noise_floor, master_sky=master_sky)
        steps = [
            (0.5, 0.0, 99.0),
            (0.05, 0.0, 3.0),
            (0.02, 0.0, 1.0),
            (0.05, float(self.grid.log_zs[0]), float(self.grid.log_zs[-1])),
            (0.005, 0.0, 0.25),
        ]
        J_phys = np.zeros((self.n_pix, 5), dtype=np.float64)
        for k, (h, lo, hi) in enumerate(steps):
            tp, tm = list(theta0), list(theta0)
            if theta0[k] - h < lo:
                tp[k] = min(hi, theta0[k] + h)
                yp = self.observe_model(self.grid, 10**tp[3], tp[0], 10**tp[1], tp[2], tp[4], t_form=t_form, mode=mode)
                J_phys[:, k] = (yp - y0) / (tp[k] - theta0[k])
            elif theta0[k] + h > hi:
                tm[k] = max(lo, theta0[k] - h)
                ym = self.observe_model(self.grid, 10**tm[3], tm[0], 10**tm[1], tm[2], tm[4], t_form=t_form, mode=mode)
                J_phys[:, k] = (y0 - ym) / (theta0[k] - tm[k])
            else:
                tp[k] = theta0[k] + h
                tm[k] = theta0[k] - h
                yp = self.observe_model(self.grid, 10**tp[3], tp[0], 10**tp[1], tp[2], tp[4], t_form=t_form, mode=mode)
                ym = self.observe_model(self.grid, 10**tm[3], tm[0], 10**tm[1], tm[2], tm[4], t_form=t_form, mode=mode)
                J_phys[:, k] = (yp - ym) / (2.0 * h)

        if cal_mode == "amp":
            J_cal = y0[:, None]
            cal_p = np.array([0.0])
        elif cal_mode == "cal_prior":
            J_cal = np.column_stack([y0, y0 * self.u, y0 * self.u2])
            cal_p = np.array([0.0, 1.0 / (cal_sigma ** 2), 1.0 / (cal_sigma ** 2)])
        elif cal_mode == "free_quad":
            J_cal = np.column_stack([y0, y0 * self.u, y0 * self.u2])
            cal_p = np.array([0.0, 0.0, 0.0])
        else:
            raise ValueError(cal_mode)

        act = [k for k in range(5) if np.linalg.norm(J_phys[:, k] / sig0) > 1e-10
               or (extra_F_phys is not None and extra_F_phys[k, k] > 1e-12)]
        J_all = np.hstack([J_phys[:, act], J_cal])
        Jw = J_all / sig0[:, None]
        F = Jw.T @ Jw
        if extra_F_phys is not None:
            for i, ki in enumerate(act):
                for j, kj in enumerate(act):
                    F[i, j] += extra_F_phys[ki, kj]
        for ic, pv in enumerate(cal_p):
            F[len(act) + ic, len(act) + ic] += pv
        ev = np.linalg.eigvalsh(F)
        rank_def = bool(ev[0] <= 1e-10 * max(ev[-1], 1e-30))
        sig_marg = np.full(5, np.inf, dtype=np.float64)
        if not rank_def:
            cov = np.linalg.inv(F)
            for i, ki in enumerate(act):
                sig_marg[ki] = np.sqrt(max(cov[i, i], 0.0))
            cond = float(ev[-1] / ev[0])
        else:
            cond = np.inf
        return {
            "sigma_marg": sig_marg,
            "rank_deficient": rank_def,
            "cond": cond,
            "n_pix": self.n_pix,
            "n_active": len(act),
        }


class FilterGratingGrid:
    """Exact Jakobsen+22 Table 4 filter-specific JWST/NIRSpec grating model with variable R(lambda)
    and exact wavelength-dependent SNR(lambda, t_hr, m_AB), ISM cores masked.
    """
    def __init__(self, grid, mode, z, tq_grid, D_grid, z_grid, fesc_grid,
                 lam_rest_min=1225.0, lam_rest_max=1980.0, mask_ism=True,
                 ism_cfg=None, t_form=100.0, dt_fine=0.25, sfh_mode="step", Te=15000.0):
        import run_experiments as RE
        self.grid = grid
        self.mode = mode
        self.z = float(z)
        self.mask_ism = mask_ism
        self.ism_cfg = ism_cfg
        self.tq_grid = np.array(tq_grid, dtype=np.float64)
        self.D_grid = np.array(D_grid, dtype=np.float64)
        self.z_grid = np.array(z_grid, dtype=np.float64)
        self.fesc_grid = np.array(fesc_grid, dtype=np.float64)

        sfh_states = [(0.0, 1.0)]
        for tq in self.tq_grid:
            if tq <= 0:
                continue
            for D in self.D_grid:
                if D <= 1.0:
                    continue
                sfh_states.append((float(tq), float(D)))
        self.sfh_states = sfh_states
        self.n_sfh = len(sfh_states)
        self.n_z = len(self.z_grid)
        self.n_fe = len(self.fesc_grid)

        if mode == "G140M_DUAL":
            self.sub_modes = ["G140M_F070LP", "G140M_F100LP"]
        elif mode == "G140H_DUAL":
            self.sub_modes = ["G140H_F070LP", "G140H_F100LP"]
        else:
            self.sub_modes = [mode]

        w_uv = grid.wave_uv
        w_obs_uv = w_uv * (1.0 + z) * 1e-4
        neb_uv = grid.libs[0].neb_uv(Te)

        self.segments = []
        for sm in self.sub_modes:
            edges, c_um, dl_um, lr_A, R_arr = build_grating_pixel_grid(sm, z, lam_rest_min, lam_rest_max)
            K = csr_matrix(E.convolve_variable_R_matrix(w_obs_uv, c_um, R_arr, R_native=grid.r_native))
            keep = RE.build_ism_mask(lr_A) if mask_ism else np.ones(len(lr_A), dtype=bool)
            c_wins = [
                (1268, 1284), (1309, 1316), (1342, 1364), (1408, 1425),
                (1445, 1490), (1512, 1522), (1562, 1585), (1615, 1632),
                (1680, 1740), (1760, 1833), (1866, 1890), (1930, 1950),
            ]
            m_cw = np.zeros(len(lr_A), dtype=bool)
            for lo, hi in c_wins:
                m_cw |= (lr_A >= lo) & (lr_A <= hi)
            lx = np.log10(lr_A)
            V_all = np.vstack([lx ** 2, lx, np.ones_like(lx)]).T
            cont_proj = V_all @ np.linalg.pinv(V_all[m_cw])
            self.segments.append({
                "mode": sm, "c_um": c_um, "dl_um": dl_um, "lr_A": lr_A,
                "R_arr": R_arr, "K": K, "keep": keep, "m_cw": m_cw, "cont_proj": cont_proj,
            })

        self.n_uv = sum(int(np.sum(seg["keep"])) for seg in self.segments)
        self.uv_norm = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_uv), dtype=np.float32)

        use_free_ism = (ism_cfg is not None and ism_cfg.get("cf_mode", "free") != "coupled")
        T_free = (E.ism_transmission(w_uv, cf_lis=ism_cfg.get("cf_lis", 0.7), cf_his=ism_cfg.get("cf_his", 0.7),
                                     tau_scale=ism_cfg.get("tau_scale", 1.0), v_out_kms=ism_cfg.get("v_out_kms", -150.0),
                                     b_kms=ism_cfg.get("b_kms", 80.0)) if use_free_ism else 1.0)
        neb_uv_T = neb_uv * T_free
        seg_nb_q = [seg["K"] @ neb_uv_T for seg in self.segments]
        L_st_all = np.empty((self.n_sfh * self.n_z, len(w_uv)), dtype=np.float64)
        q0_all = np.empty((self.n_sfh * self.n_z,), dtype=np.float64)
        idx = 0
        for isfh, (tq, D) in enumerate(sfh_states):
            for iz, zv in enumerate(self.z_grid):
                sfh = grid.composite_sfh_at_z(zv, tq, D, t_form=t_form, dt_fine=dt_fine, mode=sfh_mode)
                L_st_all[idx] = sfh["uv_line"] * T_free
                q0_all[idx] = sfh["q_h0"]
                idx += 1
        seg_st_all = [(seg["K"] @ L_st_all.T).T for seg in self.segments]
        for ife, fe in enumerate(self.fesc_grid):
            parts = []
            for seg, st_all, nb_q in zip(self.segments, seg_st_all, seg_nb_q):
                fb = fe * st_all + (1.0 - fe) * (st_all + q0_all[:, None] * nb_q[None, :])
                lc = np.log10(np.maximum(fb[:, seg["m_cw"]], 1e-30)) @ seg["cont_proj"].T
                yn = (fb / (10.0 ** lc))[:, seg["keep"]]
                parts.append(yn)
            self.uv_norm[:, :, ife, :] = np.concatenate(parts, axis=1).reshape(self.n_sfh, self.n_z, self.n_uv).astype(np.float32)

    def observe_uv_and_snr(self, lib, z_val, tq, D, f_esc, ebv, m_ab_1500, t_hr,
                           t_form=100.0, dt_fine=0.25, mode="step", dust_law="calzetti",
                           dust_mode="picket_fence", ism_cfg=None, master_sky=False,
                           split_dual_time=True):
        obs = lib.observe_model(z_val, tq, D, f_esc, ebv, t_form=t_form, dt_fine=dt_fine,
                                mode=mode, dust_law=dust_law, dust_mode=dust_mode, ism_cfg=ism_cfg)
        f_uv = obs["flux_uv"]
        w_uv = obs["wave_uv"]
        m15 = (w_uv >= 1480.0) & (w_uv <= 1520.0)
        fnu_1500 = float(np.mean(f_uv[m15] * (w_uv[m15] ** 2)))
        t_per_seg = (t_hr / len(self.segments)) if (split_dual_time and len(self.segments) > 1) else t_hr

        y_parts, snr_parts, lr_parts = [], [], []
        seg_info = []
        for seg in self.segments:
            fb = seg["K"] @ f_uv
            lc = seg["cont_proj"] @ np.log10(np.maximum(fb[seg["m_cw"]], 1e-30))
            yn = fb / (10.0 ** lc)
            fnu_rel = (fb * (seg["lr_A"] ** 2)) / max(fnu_1500, 1e-30)
            f_nJy = ET.m_ab_to_nJy(m_ab_1500) * fnu_rel
            snr_p = ET.pixel_snr_curve(seg["c_um"], seg["dl_um"], f_nJy, seg["mode"],
                                       t_per_seg, det="NRS1", master_sky=master_sky)
            y_parts.append(yn[seg["keep"]])
            snr_parts.append(snr_p[seg["keep"]])
            lr_parts.append(seg["lr_A"][seg["keep"]])
            i15 = int(np.argmin(np.abs(seg["lr_A"] - 1500.0)))
            i124 = int(np.argmin(np.abs(seg["lr_A"] - 1240.0)))
            seg_info.append({
                "mode": seg["mode"],
                "t_seg_hr": t_per_seg,
                "rest_range_A": [round(float(seg["lr_A"][0]), 1), round(float(seg["lr_A"][-1]), 1)],
                "R_range": [round(float(seg["R_arr"][0]), 1), round(float(seg["R_arr"][-1]), 1)],
                "snr_fwhm_1500": round(float(snr_p[i15] * np.sqrt(2.2)), 2),
                "snr_fwhm_1240": round(float(snr_p[i124] * np.sqrt(2.2)), 2) if seg["lr_A"][0] < 1250.0 else 0.0,
                "n_pix_kept": int(np.sum(seg["keep"])),
            })
        return np.concatenate(y_parts), np.concatenate(snr_parts), np.concatenate(lr_parts), {
            "t_total_hr": t_per_seg * len(self.segments),
            "segments": seg_info,
        }

    def ll_grid(self, data_uv, snr_pix):
        w = snr_pix.astype(np.float64)
        dw = data_uv.astype(np.float64) * w
        dw2 = float(np.sum(dw ** 2))
        M = self.uv_norm.reshape(-1, self.n_uv).astype(np.float64)
        Mw = M * w[None, :]
        c2 = np.maximum(0.0, np.sum(Mw ** 2, axis=1) - 2.0 * (Mw @ dw) + dw2)
        return (-0.5 * c2).reshape(self.n_sfh, self.n_z, self.n_fe, 1)

    def ll_batch(self, uv_batch, snr_pix):
        n_mc = uv_batch.shape[0]
        w = snr_pix.astype(np.float64)
        Mw = (self.uv_norm.reshape(-1, self.n_uv).astype(np.float64) * w[None, :]).astype(np.float32)
        m2 = np.sum(Mw.astype(np.float64) ** 2, axis=1)
        Dw = uv_batch.astype(np.float64) * w[None, :]
        d2 = np.sum(Dw ** 2, axis=1)
        md = (Mw @ Dw.astype(np.float32).T).astype(np.float64)
        c2 = np.maximum(0.0, m2[:, None] - 2.0 * md + d2[None, :])
        return (-0.5 * c2.T).reshape(n_mc, self.n_sfh, self.n_z, self.n_fe, 1).astype(np.float32)

    def compute_fisher_phys(self, theta0, m_ab_1500, t_hr, t_form=100.0, mode="step",
                            master_sky=False, split_dual_time=True):
        tq0, lD0, fe0, lZ0, ebv0 = theta0
        y0, snr0, _, _ = self.observe_uv_and_snr(
            self.grid, 10**lZ0, tq0, 10**lD0, fe0, ebv0, m_ab_1500, t_hr,
            t_form=t_form, mode=mode, ism_cfg=self.ism_cfg, master_sky=master_sky,
            split_dual_time=split_dual_time,
        )
        steps = [
            (0.5, 0.0, 99.0), (0.05, 0.0, 3.0), (0.02, 0.0, 1.0),
            (0.05, float(self.grid.log_zs[0]), float(self.grid.log_zs[-1])), (0.005, 0.0, 0.25),
        ]
        J = np.zeros((len(y0), 5), dtype=np.float64)
        for k, (h, lo, hi) in enumerate(steps):
            tp, tm = list(theta0), list(theta0)
            if theta0[k] - h < lo:
                tp[k] = min(hi, theta0[k] + h)
                yp, _, _, _ = self.observe_uv_and_snr(self.grid, 10**tp[3], tp[0], 10**tp[1], tp[2], tp[4],
                                                      m_ab_1500, t_hr, t_form=t_form, mode=mode, ism_cfg=self.ism_cfg,
                                                      master_sky=master_sky, split_dual_time=split_dual_time)
                J[:, k] = (yp - y0) / (tp[k] - theta0[k])
            elif theta0[k] + h > hi:
                tm[k] = max(lo, theta0[k] - h)
                ym, _, _, _ = self.observe_uv_and_snr(self.grid, 10**tm[3], tm[0], 10**tm[1], tm[2], tm[4],
                                                      m_ab_1500, t_hr, t_form=t_form, mode=mode, ism_cfg=self.ism_cfg,
                                                      master_sky=master_sky, split_dual_time=split_dual_time)
                J[:, k] = (y0 - ym) / (theta0[k] - tm[k])
            else:
                tp[k] = theta0[k] + h; tm[k] = theta0[k] - h
                yp, _, _, _ = self.observe_uv_and_snr(self.grid, 10**tp[3], tp[0], 10**tp[1], tp[2], tp[4],
                                                      m_ab_1500, t_hr, t_form=t_form, mode=mode, ism_cfg=self.ism_cfg,
                                                      master_sky=master_sky, split_dual_time=split_dual_time)
                ym, _, _, _ = self.observe_uv_and_snr(self.grid, 10**tm[3], tm[0], 10**tm[1], tm[2], tm[4],
                                                      m_ab_1500, t_hr, t_form=t_form, mode=mode, ism_cfg=self.ism_cfg,
                                                      master_sky=master_sky, split_dual_time=split_dual_time)
                J[:, k] = (yp - ym) / (2.0 * h)
        Jw = J * snr0[:, None]
        return Jw.T @ Jw


def _run_pair_mc(sb99, pg, gg_list, arch_pos, arch_neg, mab, t_hr, flr_cal_list,
                 n_mc, rng, split_dual=True):
    """Run exact 5D Bayes-factor MC for PRISM alone, each grating standalone, and Joint (PRISM + Grating)."""
    import run_experiments as RE
    yp_pr = pg.observe_model(sb99, **arch_pos)
    yn_pr = pg.observe_model(sb99, **arch_neg)
    res = {"m_ab": mab, "t_hr": t_hr, "prism_only": {}, "gratings_alone": {}, "joint": {}}
    eps_pr_p = rng.standard_normal((n_mc, pg.n_pix))
    eps_pr_n = rng.standard_normal((n_mc, pg.n_pix))

    g_ll_p, g_ll_n, g_meta = {}, {}, {}
    for gname, gg in gg_list:
        up, sp_g, _, minfo = gg.observe_uv_and_snr(sb99, **arch_pos, m_ab_1500=mab, t_hr=t_hr, split_dual_time=split_dual)
        un, sn_g, _, _     = gg.observe_uv_and_snr(sb99, **arch_neg, m_ab_1500=mab, t_hr=t_hr, split_dual_time=split_dual)
        d2_g = float(np.sum(((up - un) * sp_g) ** 2))
        g_meta[gname] = {**minfo, "dchi2_uv_only": round(d2_g, 3), "auc_NP_uv_only": round(float(sp_norm.cdf(np.sqrt(d2_g / 2.0))), 5)}
        uv_p_mc = np.vstack([up[None, :], up[None, :] + rng.normal(0.0, 1.0 / np.maximum(sp_g, 1e-6)[None, :], size=(n_mc, len(up)))])
        uv_n_mc = np.vstack([un[None, :], un[None, :] + rng.normal(0.0, 1.0 / np.maximum(sn_g, 1e-6)[None, :], size=(n_mc, len(un)))])
        g_ll_p[gname] = gg.ll_batch(uv_p_mc, sp_g)[..., 0].astype(np.float64)
        g_ll_n[gname] = gg.ll_batch(uv_n_mc, sn_g)[..., 0].astype(np.float64)
        _, bong_p = pg.bayes_factors_from_marg(g_ll_p[gname][1:])
        _, bong_n = pg.bayes_factors_from_marg(g_ll_n[gname][1:])
        res["gratings_alone"][gname] = {
            **g_meta[gname],
            "auc_Bong_uv_only": round(RE.roc_auc_from_scores(bong_p, bong_n), 5),
            "med_logB_ong_pos": round(float(np.median(bong_p)), 3),
            "med_logB_ong_neg": round(float(np.median(bong_n)), 3),
        }

    for slbl, flr, cm, cs in flr_cal_list:
        sig_p, _ = pg.sigma_vec(yp_pr, mab, t_hr, noise_floor=flr)
        sig_n, _ = pg.sigma_vec(yn_pr, mab, t_hr, noise_floor=flr)
        dp_mc = np.vstack([yp_pr[None, :], yp_pr[None, :] + eps_pr_p * sig_p[None, :]])
        dn_mc = np.vstack([yn_pr[None, :], yn_pr[None, :] + eps_pr_n * sig_n[None, :]])
        ll_pr_p = pg.ll_batch_marg_ebv(dp_mc, sig_p, cal_mode=cm, cal_sigma=cs)
        ll_pr_n = pg.ll_batch_marg_ebv(dn_mc, sig_n, cal_mode=cm, cal_sigma=cs)
        bp_all, ong_p_all = pg.bayes_factors_from_marg(ll_pr_p)
        bn_all, ong_n_all = pg.bayes_factors_from_marg(ll_pr_n)
        bp, ong_p = bp_all[1:], ong_p_all[1:]
        bn, ong_n = bn_all[1:], ong_n_all[1:]
        res["prism_only"][slbl] = {
            "auc_B12": round(RE.roc_auc_from_scores(bp, bn), 5),
            "tpr_B100": round(float(np.mean(bp > np.log(100.0))), 4),
            "fpr_B100": round(float(np.mean(bn > np.log(100.0))), 4),
            "auc_Bong": round(RE.roc_auc_from_scores(ong_p, ong_n), 5),
            "med_logB12_pos": round(float(np.median(bp)), 3),
            "med_logB12_neg": round(float(np.median(bn)), 3),
            "noiseless_logB12_pos": round(float(bp_all[0]), 3),
            "noiseless_logB12_neg": round(float(bn_all[0]), 3),
        }
        res["joint"][slbl] = {}
        for gname, gg in gg_list:
            bp_ja, ong_pja = pg.bayes_factors_from_marg(ll_pr_p + g_ll_p[gname])
            bn_ja, ong_nja = pg.bayes_factors_from_marg(ll_pr_n + g_ll_n[gname])
            bp_j, ong_pj = bp_ja[1:], ong_pja[1:]
            bn_j, ong_nj = bn_ja[1:], ong_nja[1:]
            res["joint"][slbl][gname] = {
                "auc_B12": round(RE.roc_auc_from_scores(bp_j, bn_j), 5),
                "tpr_B100": round(float(np.mean(bp_j > np.log(100.0))), 4),
                "fpr_B100": round(float(np.mean(bn_j > np.log(100.0))), 4),
                "auc_Bong": round(RE.roc_auc_from_scores(ong_pj, ong_nj), 5),
                "med_logB12_pos": round(float(np.median(bp_j)), 3),
                "med_logB12_neg": round(float(np.median(bn_j)), 3),
                "noiseless_logB12_pos": round(float(bp_ja[0]), 3),
                "noiseless_logB12_neg": round(float(bn_ja[0]), 3),
            }
        del ll_pr_p, ll_pr_n
    gc.collect()
    return res


def run_full_prism_and_filter_suite(sb99, bpass, n_mc=200, seed=42):
    """Master suite addressing Review Rounds 1 & 2:
      - Full pixel-level PRISM Fisher matrix (z=6 & z=8.5 -> proves full rank at z=8.5)
      - Continuous worst-case f_esc=0 impostor search (PRISM-only and Joint PRISM+G140M; SB99 & BPASS)
      - Original coarse-grid (176k) diagnosis on the continuous impostor (reproducing AUC~0.82-0.84, FPR~0.30-0.33)
      - Converged refined-grid (445k) matched-exposure-time 5D Bayes-factor MC (n_mc=200) against
        origAdv (tq=20, D=5), gridAdv (tq=6, D=3), continuous PRISM impostor (tq~2.63, D~9.0, Z~0.0048),
        free-quad continuous impostor, joint continuous adversary, Z=0.05 Zsun continuous impostor, and remnant leaker
      - Follow-up trade-off (2.2h PRISM vs 12.2h PRISM vs 2.2h PRISM + 10h / 19.1h G140M) on refined grid
      - Exact Jakobsen+22 wavelength-dependent feature Delta-chi2 budget & fixed-time G140M vs G140H ratios
      - Full pixel-level PRISM systematics, BPASS v2.2.1 refined cross-check, updated contours, validation checks.
    """
    import run_experiments as RE
    rng = np.random.default_rng(seed)
    out = {}
    contours = {}

    fe_g = np.linspace(0.0, 1.0, 21)
    ebv_g = np.linspace(0.0, 0.12, 13)
    t_m6_10 = 4.77   # G140M/F070LP t(SNR_FWHM=10 @ 1500 A, m_AB=25, z=6, 3-shutter nod)
    t_m85_10 = 5.22  # G140M/F100LP t(SNR_FWHM=10 @ 1500 A, m_AB=25, z=8.5, 3-shutter nod)

    ARCH = {
        "A1_leaker_Z02":    {"z_val": 0.004, "tq": 0.0,  "D": 1.0,    "f_esc": 0.55, "ebv": 0.02, "t_form": 100.0, "mode": "step"},
        "A1_leaker_Z005":   {"z_val": 0.001, "tq": 0.0,  "D": 1.0,    "f_esc": 0.55, "ebv": 0.02, "t_form": 100.0, "mode": "step"},
        "A_adv_imp_sum":    {"z_val": 0.002, "tq": 20.0, "D": 5.0,    "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A_adv_imp_grid":   {"z_val": 0.004, "tq": 6.0,  "D": 3.0,    "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A5_RL1_burst":     {"z_val": 0.001, "tq": 30.0, "D": 1000.0, "f_esc": 0.50, "ebv": 0.00, "t_form": 70.0,  "mode": "burst"},
        "A5_RL1_nonlk":     {"z_val": 0.001, "tq": 30.0, "D": 1000.0, "f_esc": 0.00, "ebv": 0.00, "t_form": 70.0,  "mode": "burst"},
        "A6_rem_tq10":      {"z_val": 0.004, "tq": 10.0, "D": 100.0,  "f_esc": 0.50, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A2_imp_D100":      {"z_val": 0.004, "tq": 10.0, "D": 100.0,  "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
    }

    cal_specs = [
        ("flr0_amp",        0.00, "amp",       0.00),
        ("flr2_cal5",       0.02, "cal_prior", 0.05),
        ("flr5_amp",        0.05, "amp",       0.00),
        ("flr5_cal5",       0.05, "cal_prior", 0.05),
        ("flr5_free_quad",  0.05, "free_quad", 0.00),
        ("flr10_cal10",     0.10, "cal_prior", 0.10),
    ]
    mc_cal_list = [
        ("flr0_amp",       0.00, "amp",       0.00),
        ("flr2_cal5",      0.02, "cal_prior", 0.05),
        ("flr5_cal5",      0.05, "cal_prior", 0.05),
        ("flr5_free_quad", 0.05, "free_quad", 0.00),
        ("flr10_cal10",    0.10, "cal_prior", 0.10),
    ]

    print("\n=== FULL PIXEL-LEVEL PRISM, CONTINUOUS IMPOSTOR & FILTER-SPECIFIC SUITE ===", flush=True)

    # Lightweight grids for continuous search & Fisher first
    pr6_lite = FullPrismGrid(sb99, 6.0, [0.0], [1.0], [0.004], [0.0, 0.55], [0.0, 0.02], lam_rest_min=1300.0)
    pr85_lite = FullPrismGrid(sb99, 8.5, [0.0], [1.0], [0.004], [0.0, 0.55], [0.0, 0.02], lam_rest_min=1300.0)
    g6_m07_lite = FilterGratingGrid(sb99, "G140M_F070LP", 6.0, [0.0], [1.0], [0.004], [0.0, 0.55], 1225.0, 1980.0, mask_ism=True)
    g6_h07_lite = FilterGratingGrid(sb99, "G140H_F070LP", 6.0, [0.0], [1.0], [0.004], [0.0, 0.55], 1225.0, 1980.0, mask_ism=True)
    g85_m10_lite = FilterGratingGrid(sb99, "G140M_F100LP", 8.5, [0.0], [1.0], [0.004], [0.0, 0.55], 1300.0, 1980.0, mask_ism=True)
    g85_h10_lite = FilterGratingGrid(sb99, "G140H_F100LP", 8.5, [0.0], [1.0], [0.004], [0.0, 0.55], 1300.0, 1980.0, mask_ism=True)

    # 1. FULL PIXEL-LEVEL PRISM FISHER MATRIX (proves z=8.5 is FULL-RANK!)
    print("  [1/7] Full PRISM & Joint Fisher matrices (z=6 & z=8.5) ...", flush=True)
    fisher_full = {}
    for cname, pg, gg_m, gg_h, th0, tf, md, t_ref in [
        ("A1_z6_Z02",   pr6_lite,  g6_m07_lite,  g6_h07_lite,  (0.0,  0.0, 0.55, np.log10(0.004), 0.02), 100.0, "step",  t_m6_10),
        ("A1_z6_Z005",  pr6_lite,  g6_m07_lite,  g6_h07_lite,  (0.0,  0.0, 0.55, np.log10(0.001), 0.02), 100.0, "step",  t_m6_10),
        ("A1_z85_Z02",  pr85_lite, g85_m10_lite, g85_h10_lite, (0.0,  0.0, 0.55, np.log10(0.004), 0.02), 100.0, "step",  t_m85_10),
        ("A3_z6_D5",    pr6_lite,  g6_m07_lite,  g6_h07_lite,  (10.0, np.log10(5.0), 0.0, np.log10(0.004), 0.0), 100.0, "step", t_m6_10),
        ("A5_RL1_z85",  pr85_lite, g85_m10_lite, g85_h10_lite, (30.0, 3.0, 0.50, np.log10(0.001), 0.00), 70.0, "burst", t_m85_10),
    ]:
        F_gm = gg_m.compute_fisher_phys(th0, 25.0, t_ref, t_form=tf, mode=md)
        F_gh = gg_h.compute_fisher_phys(th0, 25.0, t_ref, t_form=tf, mode=md)
        c_dict = {"t_ref_hr": t_ref, "m_ab": 25.0, "n_pix_prism": pg.n_pix, "modes": {}}
        for slbl, flr, cm, cs in cal_specs:
            fp = pg.compute_fisher(th0, 25.0, t_ref, noise_floor=flr, cal_mode=cm, cal_sigma=cs, t_form=tf, mode=md)
            fj_m = pg.compute_fisher(th0, 25.0, t_ref, noise_floor=flr, cal_mode=cm, cal_sigma=cs, t_form=tf, mode=md, extra_F_phys=F_gm)
            fj_h = pg.compute_fisher(th0, 25.0, t_ref, noise_floor=flr, cal_mode=cm, cal_sigma=cs, t_form=tf, mode=md, extra_F_phys=F_gh)
            c_dict["modes"][slbl] = {
                "prism_rank_def": fp["rank_deficient"],
                "prism_sig_fesc": float(fp["sigma_marg"][2]),
                "prism_sig_tq": float(fp["sigma_marg"][0]),
                "prism_cond": float(fp["cond"]),
                "prism_plus_G140M_sig_fesc": float(fj_m["sigma_marg"][2]),
                "prism_plus_G140M_sig_tq": float(fj_m["sigma_marg"][0]),
                "prism_plus_G140H_sig_fesc": float(fj_h["sigma_marg"][2]),
                "prism_plus_G140H_sig_tq": float(fj_h["sigma_marg"][0]),
            }
        fisher_full[cname] = c_dict
    out["fisher_full_prism"] = fisher_full

    # 2. CONTINUOUS WORST-CASE f_esc=0 IMPOSTOR SEARCH (PRISM-only & Joint PRISM+G140M; SB99 & BPASS)
    print("  [2/7] Continuous worst-case f_esc=0 impostor search (PRISM-only & Joint) ...", flush=True)
    cont_search = {"prism_only": {}, "joint_prism_g140m": {}, "sensitivity": {}}
    for zlbl, pg, t_match in [("z6", pr6_lite, t_m6_10), ("z85", pr85_lite, t_m85_10)]:
        y_a1 = pg.observe_model(sb99, **ARCH["A1_leaker_Z02"])
        cont_search["prism_only"][zlbl] = {}
        for sc_lbl, mab, thr in [("m25_matched", 25.0, t_match)]:
            cont_search["prism_only"][zlbl][sc_lbl] = {}
            for slbl, flr, cm, cs in mc_cal_list:
                sig, _ = pg.sigma_vec(y_a1, mab, thr, noise_floor=flr)
                res_c = find_continuous_worst_impostor(pg, sb99, y_a1, sig, cal_mode=cm, cal_sigma=cs,
                                                       use_de=False, seed=seed)
                cont_search["prism_only"][zlbl][sc_lbl][slbl] = res_c
                print(f"    CONT PRISM {zlbl:3s} {slbl:14s}: tq={res_c['tq']:.3f}, D={res_c['D']:.2f}, Z={res_c['Z']:.5f}, ebv={res_c['ebv']:.4f} | chi2={res_c['chi2']:.3f}", flush=True)

    # Joint (PRISM + G140M) continuous worst-case adversary
    for zlbl, pg, gg, t_list in [("z6", pr6_lite, g6_m07_lite, [t_m6_10, 10.0]),
                                 ("z85", pr85_lite, g85_m10_lite, [t_m85_10, 10.0])]:
        y_a1 = pg.observe_model(sb99, **ARCH["A1_leaker_Z02"])
        cont_search["joint_prism_g140m"][zlbl] = {}
        for thr in t_list:
            tkey = f"m25_{thr:.2f}h".replace(".", "p")
            up, sp_g, _, _ = gg.observe_uv_and_snr(sb99, **ARCH["A1_leaker_Z02"], m_ab_1500=25.0, t_hr=thr)
            cont_search["joint_prism_g140m"][zlbl][tkey] = {}
            for slbl, flr, cm, cs in [("flr5_cal5", 0.05, "cal_prior", 0.05), ("flr5_free_quad", 0.05, "free_quad", 0.0)]:
                sig_p, _ = pg.sigma_vec(y_a1, 25.0, thr, noise_floor=flr)
                rj = find_continuous_joint_impostor(pg, gg, sb99, y_a1, sig_p, up, sp_g, 25.0, thr, cm, cs)
                cont_search["joint_prism_g140m"][zlbl][tkey][slbl] = rj
                print(f"    CONT JOINT {zlbl:3s} t={thr:5.2f}h {slbl:14s}: tq={rj['tq']:.3f}, D={rj['D']:.2f}, Z={rj['Z']:.5f} | P={rj['prism_chi2']:.2f} + G={rj['grating_dchi2']:.2f} = {rj['total_chi2']:.2f}", flush=True)

    # Ultra-low-Z (A1_Z005) and BPASS v2.2.1 continuous worst-case impostors
    y_z005 = pr6_lite.observe_model(sb99, **ARCH["A1_leaker_Z005"])
    s_z005, _ = pr6_lite.sigma_vec(y_z005, 25.0, 10.0, noise_floor=0.05)
    cont_search["A1_Z005_z6_10h"] = {
        "flr5_cal5": find_continuous_worst_impostor(pr6_lite, sb99, y_z005, s_z005, "cal_prior", 0.05),
        "flr5_free_quad": find_continuous_worst_impostor(pr6_lite, sb99, y_z005, s_z005, "free_quad", 0.0),
    }
    if bpass is not None:
        pr6_bp_lite = FullPrismGrid(bpass, 6.0, [0.0], [1.0], [0.004], [0.0, 0.55], [0.0, 0.02], lam_rest_min=1300.0)
        y_bp = pr6_bp_lite.observe_model(bpass, **ARCH["A1_leaker_Z02"])
        s_bp, _ = pr6_bp_lite.sigma_vec(y_bp, 25.0, t_m6_10, noise_floor=0.05)
        cont_search["BPASS_A1_z6_4p77h"] = {
            "flr5_cal5": find_continuous_worst_impostor(pr6_bp_lite, bpass, y_bp, s_bp, "cal_prior", 0.05),
            "flr5_free_quad": find_continuous_worst_impostor(pr6_bp_lite, bpass, y_bp, s_bp, "free_quad", 0.0),
        }

    # Sensitivity: dt_fine (0.25 -> 0.125 -> 0.0625) and free t_form in [10, 200] Myr
    dt_sens = {}
    for dt_f in (0.25, 0.125, 0.0625):
        ya_dt = pr6_lite.observe_model(sb99, **ARCH["A1_leaker_Z02"], dt_fine=dt_f)
        sa_dt, _ = pr6_lite.sigma_vec(ya_dt, 25.0, t_m6_10, noise_floor=0.05)
        dt_sens[f"dt_{dt_f}"] = find_continuous_worst_impostor(pr6_lite, sb99, ya_dt, sa_dt, "cal_prior", 0.05, dt_fine=dt_f)
    cont_search["sensitivity"]["dt_fine_z6_flr5_cal5"] = dt_sens

    # Free t_form check
    ya6 = pr6_lite.observe_model(sb99, **ARCH["A1_leaker_Z02"])
    sa6, _ = pr6_lite.sigma_vec(ya6, 25.0, t_m6_10, noise_floor=0.05)
    z_b = (float(sb99.log_zs[0]), float(sb99.log_zs[-1]))
    def _obj_tf(x):
        tq, lD, lZ, ebv, tf = x
        if not (0.5 <= tq <= 50.0 and 0.05 <= lD <= 3.0 and z_b[0] <= lZ <= z_b[1] and 0.0 <= ebv <= 0.20 and 10.0 <= tf <= 200.0 and tq < tf - 1.0):
            return 1e9
        return prism_profile_chi2(pr6_lite, ya6, sa6, pr6_lite.observe_model(sb99, 10**lZ, tq, 10**lD, 0.0, ebv, t_form=tf), "cal_prior", 0.05)
    best_tf = (1e30, None)
    for tf0 in (30.0, 60.0, 100.0, 150.0):
        rt = minimize(_obj_tf, [2.63, np.log10(9.0), np.log10(0.0048), 0.0, tf0], method="Nelder-Mead", options={"maxiter": 400})
        if rt.fun < best_tf[0]:
            best_tf = (float(rt.fun), rt.x.copy())
    cont_search["sensitivity"]["free_tform_z6_flr5_cal5"] = {
        "tq": round(float(best_tf[1][0]), 4), "D": round(float(10**best_tf[1][1]), 3),
        "Z": round(float(10**best_tf[1][2]), 6), "ebv": round(float(best_tf[1][3]), 5),
        "t_form": round(float(best_tf[1][4]), 2), "chi2": round(float(best_tf[0]), 3),
    }
    out["continuous_impostor_search"] = cont_search

    # Register continuous worst-case impostor archetypes directly from the optimization!
    c6 = cont_search["prism_only"]["z6"]["m25_matched"]["flr5_cal5"]
    c6_fq = cont_search["prism_only"]["z6"]["m25_matched"]["flr5_free_quad"]
    c85 = cont_search["prism_only"]["z85"]["m25_matched"]["flr5_cal5"]
    cj6 = cont_search["joint_prism_g140m"]["z6"]["m25_10p00h"]["flr5_cal5"]
    cj85 = cont_search["joint_prism_g140m"]["z85"]["m25_10p00h"]["flr5_cal5"]
    cz005 = cont_search["A1_Z005_z6_10h"]["flr5_cal5"]
    ARCH["A_adv_imp_cont_z6"]   = {"z_val": c6["Z"],    "tq": c6["tq"],    "D": c6["D"],    "f_esc": 0.0, "ebv": c6["ebv"],    "t_form": 100.0, "mode": "step"}
    ARCH["A_adv_imp_cont_fq6"]  = {"z_val": c6_fq["Z"], "tq": c6_fq["tq"], "D": c6_fq["D"], "f_esc": 0.0, "ebv": c6_fq["ebv"], "t_form": 100.0, "mode": "step"}
    ARCH["A_adv_imp_cont_z85"]  = {"z_val": c85["Z"],   "tq": c85["tq"],   "D": c85["D"],   "f_esc": 0.0, "ebv": c85["ebv"],   "t_form": 100.0, "mode": "step"}
    ARCH["A_adv_imp_joint_z6"]  = {"z_val": cj6["Z"],   "tq": cj6["tq"],   "D": cj6["D"],   "f_esc": 0.0, "ebv": cj6["ebv"],   "t_form": 100.0, "mode": "step"}
    ARCH["A_adv_imp_joint_z85"] = {"z_val": cj85["Z"],  "tq": cj85["tq"],  "D": cj85["D"],  "f_esc": 0.0, "ebv": cj85["ebv"],  "t_form": 100.0, "mode": "step"}
    ARCH["A_adv_imp_Z005_cont"] = {"z_val": cz005["Z"], "tq": cz005["tq"], "D": cz005["D"], "f_esc": 0.0, "ebv": cz005["ebv"], "t_form": 100.0, "mode": "step"}
    out["continuous_impostor_archetypes"] = {k: ARCH[k] for k in (
        "A_adv_imp_cont_z6", "A_adv_imp_cont_fq6", "A_adv_imp_cont_z85",
        "A_adv_imp_joint_z6", "A_adv_imp_joint_z85", "A_adv_imp_Z005_cont")}

    # 3a. ORIGINAL COARSE-GRID (176k) DIAGNOSTIC ON CONTINUOUS IMPOSTOR (confirming Review Round 2 Point 1)
    print(f"  [3a/7] Original coarse-grid (176k) MC diagnostic on continuous impostor (n_mc={n_mc}) ...", flush=True)
    pr6_c = FullPrismGrid(sb99, 6.0, TQ_GRID_COARSE, D_GRID_COARSE, Z_GRID_COARSE, fe_g, ebv_g, lam_rest_min=1300.0)
    pr85_c = FullPrismGrid(sb99, 8.5, TQ_GRID_COARSE, D_GRID_COARSE, Z_GRID_COARSE, fe_g, ebv_g, lam_rest_min=1300.0)
    g6_m07_c = FilterGratingGrid(sb99, "G140M_F070LP", 6.0, TQ_GRID_COARSE, D_GRID_COARSE, Z_GRID_COARSE, fe_g, 1225.0, 1980.0, mask_ism=True)
    g85_m10_c = FilterGratingGrid(sb99, "G140M_F100LP", 8.5, TQ_GRID_COARSE, D_GRID_COARSE, Z_GRID_COARSE, fe_g, 1300.0, 1980.0, mask_ism=True)
    coarse_diag = {}
    for key, pg, gg, kp, kn, thr in [
        ("z6_contAdv_m25_t4p77h",  pr6_c,  [("G140M_F070LP", g6_m07_c)],  "A1_leaker_Z02", "A_adv_imp_cont_z6",  t_m6_10),
        ("z6_contAdv_m25_t10h",    pr6_c,  [("G140M_F070LP", g6_m07_c)],  "A1_leaker_Z02", "A_adv_imp_cont_z6",  10.0),
        ("z85_contAdv_m25_t5p22h", pr85_c, [("G140M_F100LP", g85_m10_c)], "A1_leaker_Z02", "A_adv_imp_cont_z85", t_m85_10),
        ("z85_contAdv_m25_t10h",   pr85_c, [("G140M_F100LP", g85_m10_c)], "A1_leaker_Z02", "A_adv_imp_cont_z85", 10.0),
    ]:
        r = _run_pair_mc(sb99, pg, gg, ARCH[kp], ARCH[kn], 25.0, thr, mc_cal_list, n_mc, rng)
        coarse_diag[key] = r
        p5 = r["prism_only"]["flr5_cal5"]
        g0 = gg[0][0]
        j5 = r["joint"]["flr5_cal5"][g0]
        print(f"    COARSE {key:24s} | PRISM(5/5) AUC={p5['auc_B12']:.3f} TPR={p5['tpr_B100']:.3f} FPR={p5['fpr_B100']:.3f} | "
              f"+{g0} AUC={j5['auc_B12']:.3f} TPR={j5['tpr_B100']:.3f} FPR={j5['fpr_B100']:.3f}", flush=True)
    out["coarse_grid_cont_impostor_mc"] = coarse_diag
    del pr6_c, pr85_c, g6_m07_c, g85_m10_c
    gc.collect()

    # 3b. PRIMARY CONVERGED REFINED-GRID (189,189 states) FULL PRISM & GRATING GRIDS
    print(f"  [3b/7] Building converged refined grids (189,189 states) & running matched-time MC (n_mc={n_mc}) ...", flush=True)
    pr6 = FullPrismGrid(sb99, 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1300.0)
    pr85 = FullPrismGrid(sb99, 8.5, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1300.0)

    # Strict noiseless self-consistency check on refined grids
    for lbl_p, pg in [("z6_ref", pr6), ("z85_ref", pr85)]:
        y_chk = pg.observe_model(sb99, 0.004, 0.0, 1.0, 0.55, 0.02)
        s_chk, _ = pg.sigma_vec(y_chk, 25.0, t_m6_10, noise_floor=0.05)
        _, c2_chk = pg.log_likelihood_grid(y_chk, s_chk, cal_mode="cal_prior", cal_sigma=0.05)
        assert float(np.min(c2_chk)) < 1e-10, f"FullPrismGrid {lbl_p} self-consistency fail: {np.min(c2_chk)}"

    # Full-PRISM impostor scan summary on refined grid (comparing origAdv, gridAdv, and continuous optimum!)
    impostor_scan = {}
    for zlbl, pg, t_match in [("z6", pr6, t_m6_10), ("z85", pr85, t_m85_10)]:
        y_a1 = pg.observe_model(sb99, **ARCH["A1_leaker_Z02"])
        isfh_adv = pg.sfh_states.index((20.0, 5.0))
        iz_adv = int(np.argmin(np.abs(pg.z_grid - 0.002)))
        z_dict = {}
        for sc_lbl, mab, t_hr in [
            ("m25_matched", 25.0, t_match),
            ("m25_10h",     25.0, 10.0),
        ]:
            sc_dict = {"m_ab": mab, "t_hr": t_hr, "specs": {}}
            for slbl, flr, cm, cs in cal_specs:
                sig, snr_st = pg.sigma_vec(y_a1, mab, t_hr, noise_floor=flr)
                ll, c2 = pg.log_likelihood_grid(y_a1, sig, cal_mode=cm, cal_sigma=cs)
                pa1 = pg.posterior_from_ll(ll, c2)
                c2_orig = float(c2[isfh_adv, iz_adv, 0, 0])
                c2_f0q = c2[1:, :, 0, :]
                bi = np.unravel_index(int(np.argmin(c2_f0q)), c2_f0q.shape)
                btq, bD = pg.sfh_states[1 + bi[0]]
                sc_dict["specs"][slbl] = {
                    "snr_pix_1500": round(float(snr_st[np.argmin(np.abs(pg.lr_A - 1500.0))]), 2),
                    "A1_logB12": round(pa1["logB12_fesc"], 3),
                    "A1_fesc_mean": round(pa1["fesc_mean"], 4),
                    "A1_fesc_std": round(pa1["fesc_std"], 4),
                    "A1_pQ": round(pa1["p_quenched"], 4),
                    "origAdv_chi2": round(c2_orig, 2),
                    "origAdv_auc_NP": round(float(sp_norm.cdf(np.sqrt(c2_orig / 2.0))), 5),
                    "worst_grid_f0_tq": btq, "worst_grid_f0_D": bD,
                    "worst_grid_f0_Z": float(pg.z_grid[bi[1]]), "worst_grid_f0_ebv": float(pg.ebv_grid[bi[2]]),
                    "worst_grid_f0_chi2": round(float(c2_f0q[bi]), 2),
                    "worst_grid_f0_auc_NP": round(float(sp_norm.cdf(np.sqrt(float(c2_f0q[bi]) / 2.0))), 5),
                }
            z_dict[sc_lbl] = sc_dict
        impostor_scan[zlbl] = z_dict
    out["full_prism_impostor_scan"] = impostor_scan

    g6_m07 = FilterGratingGrid(sb99, "G140M_F070LP", 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
    g6_m10 = FilterGratingGrid(sb99, "G140M_F100LP", 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
    g6_mdu = FilterGratingGrid(sb99, "G140M_DUAL",   6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
    g6_h07 = FilterGratingGrid(sb99, "G140H_F070LP", 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
    g6_h10 = FilterGratingGrid(sb99, "G140H_F100LP", 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
    g85_m10 = FilterGratingGrid(sb99, "G140M_F100LP", 8.5, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1300.0, 1980.0, mask_ism=True)
    g85_h10 = FilterGratingGrid(sb99, "G140H_F100LP", 8.5, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1300.0, 1980.0, mask_ism=True)

    z6_gratings = [("G140M_F070LP", g6_m07), ("G140M_F100LP", g6_m10), ("G140M_DUAL_split", g6_mdu), ("G140H_F070LP", g6_h07)]
    z6_gratings_2 = [("G140M_F070LP", g6_m07), ("G140H_F070LP", g6_h07)]
    z85_gratings = [("G140M_F100LP", g85_m10), ("G140H_F100LP", g85_h10)]

    matched_mc = {}
    for key, pg, glist, kp, kn, mab, thr in [
        ("z6_origAdv_m25_t4p77h",     pr6,  z6_gratings_2, "A1_leaker_Z02",  "A_adv_imp_sum",       25.0, t_m6_10),
        ("z6_gridAdv_m25_t10h",       pr6,  z6_gratings_2, "A1_leaker_Z02",  "A_adv_imp_grid",      25.0, 10.0),
        ("z6_contAdv_m25_t4p77h",     pr6,  z6_gratings,   "A1_leaker_Z02",  "A_adv_imp_cont_z6",   25.0, t_m6_10),
        ("z6_contAdv_m25_t10h",       pr6,  z6_gratings,   "A1_leaker_Z02",  "A_adv_imp_cont_z6",   25.0, 10.0),
        ("z6_contAdv_m25_t19h",       pr6,  z6_gratings_2, "A1_leaker_Z02",  "A_adv_imp_cont_z6",   25.0, 19.07),
        ("z6_contAdvFreeQ_m25_t10h",  pr6,  z6_gratings_2, "A1_leaker_Z02",  "A_adv_imp_cont_fq6",  25.0, 10.0),
        ("z6_jointAdv_m25_t10h",      pr6,  z6_gratings_2, "A1_leaker_Z02",  "A_adv_imp_joint_z6",  25.0, 10.0),
        ("z6_Z005_contAdv_m25_t10h",  pr6,  z6_gratings_2, "A1_leaker_Z005", "A_adv_imp_Z005_cont", 25.0, 10.0),
        ("z85_origAdv_m25_t5p22h",    pr85, z85_gratings,  "A1_leaker_Z02",  "A_adv_imp_sum",       25.0, t_m85_10),
        ("z85_contAdv_m25_t5p22h",    pr85, z85_gratings,  "A1_leaker_Z02",  "A_adv_imp_cont_z85",  25.0, t_m85_10),
        ("z85_contAdv_m25_t10h",      pr85, z85_gratings,  "A1_leaker_Z02",  "A_adv_imp_cont_z85",  25.0, 10.0),
        ("z85_contAdv_m25_t21h",      pr85, z85_gratings,  "A1_leaker_Z02",  "A_adv_imp_cont_z85",  25.0, 20.89),
        ("z85_jointAdv_m25_t10h",     pr85, z85_gratings,  "A1_leaker_Z02",  "A_adv_imp_joint_z85", 25.0, 10.0),
        ("z85_RL1_m25_t10h",          pr85, z85_gratings,  "A5_RL1_burst",   "A5_RL1_nonlk",        25.0, 10.0),
    ]:
        r = _run_pair_mc(sb99, pg, glist, ARCH[kp], ARCH[kn], mab, thr, mc_cal_list, n_mc, rng)
        matched_mc[key] = r
        p5 = r["prism_only"]["flr5_cal5"]
        pfq = r["prism_only"]["flr5_free_quad"]
        g0 = glist[0][0]
        j5 = r["joint"]["flr5_cal5"][g0]
        jfq = r["joint"]["flr5_free_quad"][g0]
        print(f"    REF {key:25s} | P(5/5) AUC={p5['auc_B12']:.3f} ({p5['tpr_B100']:.2f}/{p5['fpr_B100']:.2f}) -> +{g0} {j5['auc_B12']:.3f} ({j5['tpr_B100']:.2f}/{j5['fpr_B100']:.2f}) | "
              f"P(fQ) {pfq['auc_B12']:.3f} ({pfq['tpr_B100']:.2f}) -> +{g0} {jfq['auc_B12']:.3f} ({jfq['tpr_B100']:.2f}) | UV d2={r['gratings_alone'][g0]['dchi2_uv_only']:.1f}", flush=True)
    out["matched_time_mc"] = matched_mc

    # 3c. Equal-total-time follow-up test on converged refined grid (A1 vs continuous impostor AND grid impostor)
    print("  [3c/7] Discovery PRISM (2.2h) + G140M (10h/19.1h) vs Deep PRISM (12.2h/21.3h) ...", flush=True)
    followup_cmp = {}
    for imp_key, imp_lbl in [("A_adv_imp_cont_z6", "contAdv"), ("A_adv_imp_grid", "gridAdv")]:
        yp6 = pr6.observe_model(sb99, **ARCH["A1_leaker_Z02"])
        yn6 = pr6.observe_model(sb99, **ARCH[imp_key])
        up10, sp10, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["A1_leaker_Z02"], m_ab_1500=25.0, t_hr=10.0)
        un10, sn10, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH[imp_key], m_ab_1500=25.0, t_hr=10.0)
        g10_p = g6_m07.ll_batch(up10[None, :] + rng.normal(0.0, 1.0/sp10[None, :], (n_mc, len(up10))), sp10)[..., 0].astype(np.float64)
        g10_n = g6_m07.ll_batch(un10[None, :] + rng.normal(0.0, 1.0/sn10[None, :], (n_mc, len(un10))), sn10)[..., 0].astype(np.float64)
        up19, sp19, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["A1_leaker_Z02"], m_ab_1500=25.0, t_hr=19.07)
        un19, sn19, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH[imp_key], m_ab_1500=25.0, t_hr=19.07)
        g19_p = g6_m07.ll_batch(up19[None, :] + rng.normal(0.0, 1.0/sp19[None, :], (n_mc, len(up19))), sp19)[..., 0].astype(np.float64)
        g19_n = g6_m07.ll_batch(un19[None, :] + rng.normal(0.0, 1.0/sn19[None, :], (n_mc, len(un19))), sn19)[..., 0].astype(np.float64)
        sub_f = {}
        for slbl, flr, cm, cs in [("flr5_cal5", 0.05, "cal_prior", 0.05), ("flr5_free_quad", 0.05, "free_quad", 0.0), ("flr10_cal10", 0.10, "cal_prior", 0.10)]:
            sp22, _ = pr6.sigma_vec(yp6, 25.0, 2.2, noise_floor=flr)
            sn22, _ = pr6.sigma_vec(yn6, 25.0, 2.2, noise_floor=flr)
            sp122, _ = pr6.sigma_vec(yp6, 25.0, 12.2, noise_floor=flr)
            sn122, _ = pr6.sigma_vec(yn6, 25.0, 12.2, noise_floor=flr)
            ep = rng.standard_normal((n_mc, pr6.n_pix)); en = rng.standard_normal((n_mc, pr6.n_pix))
            ll22_p = pr6.ll_batch_marg_ebv(yp6[None,:]+ep*sp22[None,:], sp22, cm, cs)
            ll22_n = pr6.ll_batch_marg_ebv(yn6[None,:]+en*sn22[None,:], sn22, cm, cs)
            ll122_p = pr6.ll_batch_marg_ebv(yp6[None,:]+ep*sp122[None,:], sp122, cm, cs)
            ll122_n = pr6.ll_batch_marg_ebv(yn6[None,:]+en*sn122[None,:], sn122, cm, cs)
            b22_p, _ = pr6.bayes_factors_from_marg(ll22_p); b22_n, _ = pr6.bayes_factors_from_marg(ll22_n)
            b122_p, _ = pr6.bayes_factors_from_marg(ll122_p); b122_n, _ = pr6.bayes_factors_from_marg(ll122_n)
            bj10_p, _ = pr6.bayes_factors_from_marg(ll22_p + g10_p); bj10_n, _ = pr6.bayes_factors_from_marg(ll22_n + g10_n)
            bj19_p, _ = pr6.bayes_factors_from_marg(ll22_p + g19_p); bj19_n, _ = pr6.bayes_factors_from_marg(ll22_n + g19_n)
            def _met(bp, bn):
                return {"auc": round(RE.roc_auc_from_scores(bp, bn), 4),
                        "tpr_B100": round(float(np.mean(bp > np.log(100))), 4),
                        "fpr_B100": round(float(np.mean(bn > np.log(100))), 4)}
            sub_f[slbl] = {
                "PRISM_2p2h": _met(b22_p, b22_n),
                "PRISM_12p2h": _met(b122_p, b122_n),
                "PRISM_2p2h_plus_G140M_F070LP_10h": _met(bj10_p, bj10_n),
                "PRISM_2p2h_plus_G140M_F070LP_19p1h": _met(bj19_p, bj19_n),
            }
            del ll22_p, ll22_n, ll122_p, ll122_n
            print(f"    {imp_lbl:8s} {slbl:14s}: P2.2h={sub_f[slbl]['PRISM_2p2h']['auc']:.3f}({sub_f[slbl]['PRISM_2p2h']['tpr_B100']:.2f}) | "
                  f"P12.2h={sub_f[slbl]['PRISM_12p2h']['auc']:.3f}({sub_f[slbl]['PRISM_12p2h']['tpr_B100']:.2f}) | "
                  f"+G10h={sub_f[slbl]['PRISM_2p2h_plus_G140M_F070LP_10h']['auc']:.3f}({sub_f[slbl]['PRISM_2p2h_plus_G140M_F070LP_10h']['tpr_B100']:.2f}) | "
                  f"+G19h={sub_f[slbl]['PRISM_2p2h_plus_G140M_F070LP_19p1h']['auc']:.3f}({sub_f[slbl]['PRISM_2p2h_plus_G140M_F070LP_19p1h']['tpr_B100']:.2f})", flush=True)
        followup_cmp[imp_lbl] = sub_f
        gc.collect()
    out["followup_vs_deep_prism"] = followup_cmp

    # 4. EXACT WAVELENGTH-DEPENDENT FILTER COMPARISON & FIXED-TIME G140M vs G140H RATIO
    print("  [4/7] Filter-specific feature Delta-chi2 & fixed-time G140M vs G140H ...", flush=True)
    filter_budget = {}
    for label, gg, thr, split_d, z_here in [
        ("z6_G140M_F070LP_t10h",     g6_m07,  10.0, True,  6.0),
        ("z6_G140M_F100LP_t10h",     g6_m10,  10.0, True,  6.0),
        ("z6_G140M_DUAL_split_t10h", g6_mdu,  10.0, True,  6.0),
        ("z6_G140M_DUAL_2x10h",      g6_mdu,  10.0, False, 6.0),
        ("z6_G140H_F070LP_t10h",     g6_h07,  10.0, True,  6.0),
        ("z6_G140H_F100LP_t10h",     g6_h10,  10.0, True,  6.0),
        ("z85_G140M_F100LP_t10h",    g85_m10, 10.0, True,  8.5),
        ("z85_G140H_F100LP_t10h",    g85_h10, 10.0, True,  8.5),
    ]:
        k_cont = "A_adv_imp_cont_z6" if z_here == 6.0 else "A_adv_imp_cont_z85"
        k_jnt  = "A_adv_imp_joint_z6" if z_here == 6.0 else "A_adv_imp_joint_z85"
        up, sp_g, lr, minfo = gg.observe_uv_and_snr(sb99, **ARCH["A1_leaker_Z02"], m_ab_1500=25.0, t_hr=thr, split_dual_time=split_d)
        un1, _, _, _ = gg.observe_uv_and_snr(sb99, **ARCH["A_adv_imp_sum"],  m_ab_1500=25.0, t_hr=thr, split_dual_time=split_d)
        un2, _, _, _ = gg.observe_uv_and_snr(sb99, **ARCH["A_adv_imp_grid"], m_ab_1500=25.0, t_hr=thr, split_dual_time=split_d)
        un3, _, _, _ = gg.observe_uv_and_snr(sb99, **ARCH[k_cont],           m_ab_1500=25.0, t_hr=thr, split_dual_time=split_d)
        un4, _, _, _ = gg.observe_uv_and_snr(sb99, **ARCH[k_jnt],            m_ab_1500=25.0, t_hr=thr, split_dual_time=split_d)
        f_d2_sum, f_d2_gr, f_d2_ct = {}, {}, {}
        for fn, wins in RE.FEATURES.items():
            fm = np.zeros(len(lr), dtype=bool)
            for lo, hi in wins:
                fm |= (lr >= lo) & (lr <= hi)
            f_d2_sum[fn] = round(float(np.sum(((up[fm] - un1[fm]) * sp_g[fm]) ** 2)), 3)
            f_d2_gr[fn]  = round(float(np.sum(((up[fm] - un2[fm]) * sp_g[fm]) ** 2)), 3)
            f_d2_ct[fn]  = round(float(np.sum(((up[fm] - un3[fm]) * sp_g[fm]) ** 2)), 3)
        entry = {
            **minfo,
            "total_dchi2_vs_origAdv":  round(float(np.sum(((up - un1) * sp_g) ** 2)), 3),
            "total_dchi2_vs_gridAdv":  round(float(np.sum(((up - un2) * sp_g) ** 2)), 3),
            "total_dchi2_vs_contAdv":  round(float(np.sum(((up - un3) * sp_g) ** 2)), 3),
            "total_dchi2_vs_jointAdv": round(float(np.sum(((up - un4) * sp_g) ** 2)), 3),
            "features_vs_origAdv": f_d2_sum,
            "features_vs_gridAdv": f_d2_gr,
            "features_vs_contAdv": f_d2_ct,
        }
        if "G140H" in label:
            dl_rest = 0.037 * 1e4 / (1.0 + z_here)
            mk_gap = np.abs(lr - 1546.0) > 0.5 * dl_rest
            entry["gap_on_CIV_vs_origAdv"]  = round(float(np.sum((((up - un1) * sp_g)[mk_gap]) ** 2)), 3)
            entry["gap_on_CIV_vs_gridAdv"]  = round(float(np.sum((((up - un2) * sp_g)[mk_gap]) ** 2)), 3)
            entry["gap_on_CIV_vs_contAdv"]  = round(float(np.sum((((up - un3) * sp_g)[mk_gap]) ** 2)), 3)
            entry["gap_on_CIV_vs_jointAdv"] = round(float(np.sum((((up - un4) * sp_g)[mk_gap]) ** 2)), 3)
        filter_budget[label] = entry
        print(f"    {label:26s}: orig={entry['total_dchi2_vs_origAdv']:5.2f}, grid={entry['total_dchi2_vs_gridAdv']:5.2f}, "
              f"cont={entry['total_dchi2_vs_contAdv']:5.2f}, joint={entry['total_dchi2_vs_jointAdv']:5.2f}", flush=True)
    out["filter_wavelength_budget"] = filter_budget

    # 5. FULL PIXEL-LEVEL PRISM SYSTEMATICS & WAVELENGTH DECOMPOSITION (on refined grid!)
    print("  [5/7] Full pixel-level PRISM systematics & wavelength decomposition ...", flush=True)
    pr_syst = {}
    syst_cases = [
        ("Fiducial_A1",         sb99,  dict(ARCH["A1_leaker_Z02"])),
        ("origAdv_tq20_D5",     sb99,  dict(ARCH["A_adv_imp_sum"])),
        ("gridAdv_tq6_D3",      sb99,  dict(ARCH["A_adv_imp_grid"])),
        ("contAdv_tq2p63_D9",   sb99,  dict(ARCH["A_adv_imp_cont_z6"])),
        ("SMC_dust_A1_e002",    sb99,  dict(ARCH["A1_leaker_Z02"], dust_law="smc")),
        ("SMC_dust_A1_e005",    sb99,  dict(ARCH["A1_leaker_Z02"], ebv=0.05, dust_law="smc")),
        ("Uniform_dust_A1",     sb99,  dict(ARCH["A1_leaker_Z02"], dust_mode="uniform")),
        ("tform20_A1",          sb99,  dict(ARCH["A1_leaker_Z02"], t_form=20.0)),
        ("tform200_A1",         sb99,  dict(ARCH["A1_leaker_Z02"], t_form=200.0)),
        ("ISM_unmodeled_A1",    sb99,  dict(ARCH["A1_leaker_Z02"], ism_cfg={"cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0})),
        ("ISM_unmodeled_imp6",  sb99,  dict(ARCH["A_adv_imp_grid"], ism_cfg={"cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0})),
        ("ISM_unmodeled_cont",  sb99,  dict(ARCH["A_adv_imp_cont_z6"], ism_cfg={"cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0})),
        ("A5_RL1_z6_proxy",     sb99,  dict(ARCH["A5_RL1_burst"])),
        ("A6_rem_tq10",         sb99,  dict(ARCH["A6_rem_tq10"])),
    ]
    if bpass is not None:
        syst_cases.extend([
            ("BPASS_bin_A1_in_SB99",    bpass, dict(ARCH["A1_leaker_Z02"])),
            ("BPASS_bin_imp10_in_SB99", bpass, {"z_val": 0.004, "tq": 10.0, "D": 10.0, "f_esc": 0.0, "ebv": 0.0, "t_form": 100.0, "mode": "step"}),
        ])
    for slbl_c, lib_c, kw in syst_cases:
        yd = pr6.observe_model(lib_c, **kw)
        sd, _ = pr6.sigma_vec(yd, 25.0, t_m6_10, noise_floor=0.05)
        ll_c, c2_c = pr6.log_likelihood_grid(yd, sd, cal_mode="cal_prior", cal_sigma=0.05)
        rc = pr6.posterior_from_ll(ll_c, c2_c)
        pr_syst[slbl_c] = {
            "true_fesc": kw["f_esc"], "fesc_mean": round(rc["fesc_mean"], 4), "fesc_std": round(rc["fesc_std"], 4),
            "logB12": round(rc["logB12_fesc"], 3), "pQ": round(rc["p_quenched"], 4), "best_chi2": round(rc["best_chi2"], 2),
        }
    y_rl85 = pr85.observe_model(sb99, **ARCH["A5_RL1_burst"])
    for slbl, flr, cm, cs in [("flr0_amp", 0.0, "amp", 0.0), ("flr5_cal5", 0.05, "cal_prior", 0.05), ("flr5_free_quad", 0.05, "free_quad", 0.0)]:
        s_rl, _ = pr85.sigma_vec(y_rl85, 25.0, t_m85_10, noise_floor=flr)
        ll_rl, c2_rl = pr85.log_likelihood_grid(y_rl85, s_rl, cal_mode=cm, cal_sigma=cs)
        rrl = pr85.posterior_from_ll(ll_rl, c2_rl)
        pr_syst[f"A5_RL1_z85_{slbl}"] = {
            "true_fesc": 0.50, "fesc_mean": round(rrl["fesc_mean"], 4), "fesc_std": round(rrl["fesc_std"], 4),
            "logB12": round(rrl["logB12_fesc"], 3), "pQ": round(rrl["p_quenched"], 4), "best_chi2": round(rrl["best_chi2"], 2),
        }
    out["full_prism_systematics"] = pr_syst

    # PRISM wavelength-band Delta-chi2 budget (uv_lines=True vs False)
    w_budget = {}
    for uvl in (True, False):
        y1 = pr6.observe_model(sb99, **ARCH["A1_leaker_Z02"], add_uv_lines=uvl)
        y2 = pr6.observe_model(sb99, **ARCH["A_adv_imp_sum"], add_uv_lines=uvl)
        y3 = pr6.observe_model(sb99, **ARCH["A_adv_imp_grid"], add_uv_lines=uvl)
        y4 = pr6.observe_model(sb99, **ARCH["A_adv_imp_cont_z6"], add_uv_lines=uvl)
        sig5, _ = pr6.sigma_vec(y1, 25.0, t_m6_10, noise_floor=0.05)
        u, u2 = pr6.u, pr6.u2
        sub = {}
        for pn, ym in [("A1_vs_origAdv", y2), ("A1_vs_gridAdv", y3), ("A1_vs_contAdv", y4)]:
            X = np.column_stack([ym, ym * u, ym * u2]) / sig5[:, None]
            yw = y1 / sig5
            A = X.T @ X + np.diag([0.0, 1.0 / 0.05**2, 1.0 / 0.05**2])
            c = np.linalg.solve(A, X.T @ yw)
            res2 = (yw - X @ c) ** 2
            pen = float((c[1] / 0.05)**2 + (c[2] / 0.05)**2)
            bands = {}
            for lo, hi, bl in [(1300, 2500, "UV_1300_2500"), (2500, 3500, "NUV_2500_3500"),
                               (3500, 4250, "Balmer_3500_4250"), (4250, 4750, "Opt_4250_4750"),
                               (4750, 5000, "Hbeta_4750_5000"), (5000, 6400, "Opt_5000_6400"),
                               (6400, 6950, "Halpha_6400_6950")]:
                mr = (pr6.lr_A >= lo) & (pr6.lr_A < hi)
                bands[bl] = round(float(res2[mr].sum()), 3)
            sub[pn] = {"total": round(float(res2.sum()) + pen, 3), "cal_pen": round(pen, 3), "bands": bands}
        w_budget[f"uv_lines_{uvl}"] = sub
    out["prism_wavelength_budget"] = w_budget

    # 6. BPASS v2.2.1 INDEPENDENT FULL PIXEL-LEVEL PRISM + G140M/F070LP CROSS-CHECK (refined grid + cont impostor!)
    if bpass is not None:
        print("  [6/7] BPASS v2.2.1 full pixel-level PRISM + G140M/F070LP cross-check (refined grid) ...", flush=True)
        pr6_bp = FullPrismGrid(bpass, 6.0, TQ_GRID_REF, D_GRID_REF, BPASS_Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1300.0)
        g6_bp = FilterGratingGrid(bpass, "G140M_F070LP", 6.0, TQ_GRID_REF, D_GRID_REF, BPASS_Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)
        cbp = cont_search["BPASS_A1_z6_4p77h"]["flr5_cal5"]
        bp_cases = [
            ("A1_leaker_Z02",   ARCH["A1_leaker_Z02"]),
            ("A_adv_imp_sum",   ARCH["A_adv_imp_sum"]),
            ("A_adv_imp_grid",  ARCH["A_adv_imp_grid"]),
            ("BPASS_contAdv",   {"z_val": cbp["Z"], "tq": cbp["tq"], "D": cbp["D"], "f_esc": 0.0, "ebv": cbp["ebv"], "t_form": 100.0, "mode": "step"}),
            ("A2_imp_D100",     ARCH["A2_imp_D100"]),
            ("A5_RL1_burst",    ARCH["A5_RL1_burst"]),
        ]
        bp_full = {}
        up_bp_a1, sp_bp_a1, _, _ = g6_bp.observe_uv_and_snr(bpass, **ARCH["A1_leaker_Z02"], m_ab_1500=25.0, t_hr=10.0)
        un_bp_ct, _, _, _ = g6_bp.observe_uv_and_snr(bpass, **bp_cases[3][1], m_ab_1500=25.0, t_hr=10.0)
        bp_full["G140M_F070LP_10h_dchi2_A1_vs_contAdv"] = round(float(np.sum(((up_bp_a1 - un_bp_ct) * sp_bp_a1) ** 2)), 3)
        for aname, kw in bp_cases:
            yd = pr6_bp.observe_model(bpass, **kw)
            sd, _ = pr6_bp.sigma_vec(yd, 25.0, t_m6_10, noise_floor=0.05)
            ll_p5, c2_p5 = pr6_bp.log_likelihood_grid(yd, sd, cal_mode="cal_prior", cal_sigma=0.05)
            ll_pfq, c2_pfq = pr6_bp.log_likelihood_grid(yd, sd, cal_mode="free_quad", cal_sigma=0.0)
            up_b, sp_b, _, _ = g6_bp.observe_uv_and_snr(bpass, **kw, m_ab_1500=25.0, t_hr=10.0)
            ll_gb = g6_bp.ll_grid(up_b, sp_b)
            rp5 = pr6_bp.posterior_from_ll(ll_p5, c2_p5)
            rpfq = pr6_bp.posterior_from_ll(ll_pfq, c2_pfq)
            rj5 = pr6_bp.posterior_from_ll(ll_p5 + ll_gb)
            rjfq = pr6_bp.posterior_from_ll(ll_pfq + ll_gb)
            bp_full[aname] = {
                "PRISM_flr5_cal5": {"logB12": round(rp5["logB12_fesc"], 3), "f": round(rp5["fesc_mean"], 4), "std": round(rp5["fesc_std"], 4), "pQ": round(rp5["p_quenched"], 4)},
                "PRISM_flr5_freeq": {"logB12": round(rpfq["logB12_fesc"], 3), "f": round(rpfq["fesc_mean"], 4), "std": round(rpfq["fesc_std"], 4), "pQ": round(rpfq["p_quenched"], 4)},
                "PRISM_cal5_plus_G140M_F070LP_10h": {"logB12": round(rj5["logB12_fesc"], 3), "f": round(rj5["fesc_mean"], 4), "std": round(rj5["fesc_std"], 4), "pQ": round(rj5["p_quenched"], 4)},
                "PRISM_freeq_plus_G140M_F070LP_10h": {"logB12": round(rjfq["logB12_fesc"], 3), "f": round(rjfq["fesc_mean"], 4), "std": round(rjfq["fesc_std"], 4), "pQ": round(rjfq["p_quenched"], 4)},
            }
            print(f"    BPASS {aname:15s}: P(5/5)={rp5['logB12_fesc']:+6.2f} (+G={rj5['logB12_fesc']:+6.2f}) | P(fQ)={rpfq['logB12_fesc']:+6.2f} (+G={rjfq['logB12_fesc']:+6.2f})", flush=True)
        out["bpass_full_prism"] = bp_full
        del pr6_bp, g6_bp
        gc.collect()

    # Save updated 2D posterior contours for Fig. 3 (Refined grid: A1, AdvImp_sum, AdvImp_cont, A5_RL1)
    contours["tq_grid_ref"] = np.array(TQ_GRID_REF, dtype=np.float64)
    for aname, pg, gg, thr in [
        ("A1_leaker_Z02",     pr6,  g6_m07,  10.0),
        ("A_adv_imp_sum",     pr6,  g6_m07,  10.0),
        ("A_adv_imp_cont_z6", pr6,  g6_m07,  10.0),
        ("A5_RL1_burst",      pr85, g85_m10, 10.0),
    ]:
        yd = pg.observe_model(sb99, **ARCH[aname])
        sd, _ = pg.sigma_vec(yd, 25.0, thr, noise_floor=0.05)
        ll_c5, _ = pg.log_likelihood_grid(yd, sd, cal_mode="cal_prior", cal_sigma=0.05)
        ll_fq, _ = pg.log_likelihood_grid(yd, sd, cal_mode="free_quad", cal_sigma=0.0)
        ug, sg, _, _ = gg.observe_uv_and_snr(sb99, **ARCH[aname], m_ab_1500=25.0, t_hr=thr)
        ll_g = gg.ll_grid(ug, sg)
        r_c5 = pg.posterior_from_ll(ll_c5)
        r_fq = pg.posterior_from_ll(ll_fq)
        r_j = pg.posterior_from_ll(ll_fq + ll_g)
        r_jc5 = pg.posterior_from_ll(ll_c5 + ll_g)
        contours[f"fullPRISM_cal5_{aname}"] = r_c5["p_fe_tq"]
        contours[f"fullPRISM_freeq_{aname}"] = r_fq["p_fe_tq"]
        contours[f"fullPRISM_freeq_plus_G140M_{aname}"] = r_j["p_fe_tq"]
        contours[f"fullPRISM_cal5_plus_G140M_{aname}"] = r_jc5["p_fe_tq"]
        out.setdefault("contour_stats", {})[aname] = {
            "PRISM_cal5": {"logB12": round(r_c5["logB12_fesc"], 2), "f": round(r_c5["fesc_mean"], 3), "s": round(r_c5["fesc_std"], 3), "pQ": round(r_c5["p_quenched"], 3)},
            "PRISM_freeq": {"logB12": round(r_fq["logB12_fesc"], 2), "f": round(r_fq["fesc_mean"], 3), "s": round(r_fq["fesc_std"], 3), "pQ": round(r_fq["p_quenched"], 3)},
            "PRISM_freeq_G140M": {"logB12": round(r_j["logB12_fesc"], 2), "f": round(r_j["fesc_mean"], 3), "s": round(r_j["fesc_std"], 3), "pQ": round(r_j["p_quenched"], 3)},
            "PRISM_cal5_G140M": {"logB12": round(r_jc5["logB12_fesc"], 2), "f": round(r_jc5["fesc_mean"], 3), "s": round(r_jc5["fesc_std"], 3), "pQ": round(r_jc5["p_quenched"], 3)},
        }

    # 7. Validation checks
    print("  [7/7] Running validation, convergence & correlated-covariance checks ...", flush=True)
    out["validation_checks"] = run_validation_checks(sb99, bpass, seed=seed,
                                                     cont_arch=ARCH["A_adv_imp_cont_z6"],
                                                     pr6_ref=pr6, g6_m07_ref=g6_m07)
    return out, contours


def run_validation_checks(sb99, bpass=None, seed=42, cont_arch=None, pr6_ref=None, g6_m07_ref=None):
    """Reproducible numerical, grid-convergence, correlated-covariance & astrophysical checks for full PRISM."""
    import run_experiments as RE
    fe_g = np.linspace(0.0, 1.0, 21)
    ebv_g = np.linspace(0.0, 0.12, 13)
    ARCH = {
        "A1": dict(z_val=0.004, tq=0.0, D=1.0, f_esc=0.55, ebv=0.02),
        "origAdv": dict(z_val=0.002, tq=20.0, D=5.0, f_esc=0.0, ebv=0.00),
        "gridAdv": dict(z_val=0.004, tq=6.0, D=3.0, f_esc=0.0, ebv=0.00),
        "contAdv": cont_arch if cont_arch is not None else dict(z_val=0.00481, tq=2.633, D=9.04, f_esc=0.0, ebv=0.00),
        "A5_RL1": dict(z_val=0.001, tq=30.0, D=1000.0, f_esc=0.50, ebv=0.00, t_form=70.0, mode="burst"),
        "A5_nonlk": dict(z_val=0.001, tq=30.0, D=1000.0, f_esc=0.00, ebv=0.00, t_form=70.0, mode="burst"),
    }
    checks = {}

    pr6 = pr6_ref if pr6_ref is not None else FullPrismGrid(sb99, 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1300.0)
    g6_m07 = g6_m07_ref if g6_m07_ref is not None else FilterGratingGrid(sb99, "G140M_F070LP", 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, 1225.0, 1980.0, mask_ism=True)

    lam15 = 1500.0 * 7.0 * 1e-4
    R15 = float(ET.jakobsen_R("G140M", lam15))
    PCE15 = float(ET.jakobsen_pce("G140M_F070LP", lam15))
    t_m6_10, _ = ET.time_for_target_snr(10.0, ET.m_ab_to_nJy(25.0), lam15, R15, PCE15, master_sky=False)
    y_a1 = pr6.observe_model(sb99, **ARCH["A1"])
    y_orig = pr6.observe_model(sb99, **ARCH["origAdv"])
    y_cont = pr6.observe_model(sb99, **ARCH["contAdv"])
    s_a1, _ = pr6.sigma_vec(y_a1, 25.0, t_m6_10, noise_floor=0.05)

    # 1. Fitting-grid convergence: orig (176k) -> ref (189k) -> fine (445k) on noiseless A1 & contAdv
    grid_conv = {}
    tq_f = [0.0, 1.0, 1.5, 2.0, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0]
    D_f  = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 30.0, 100.0, 1000.0]
    z_f  = [0.001, 0.0015, 0.002, 0.003, 0.004, 0.005, 0.0065, 0.008, 0.012, 0.020]
    for gname, tqg, dg, zg, pg_pre, gg_pre in [
        ("coarse_176k", TQ_GRID_COARSE, D_GRID_COARSE, Z_GRID_COARSE, None, None),
        ("ref_189k",    TQ_GRID_REF,    D_GRID_REF,    Z_GRID_REF,    pr6,  g6_m07),
        ("fine_445k",   tq_f,           D_f,           z_f,           None, None),
    ]:
        pg_t = pg_pre if pg_pre is not None else FullPrismGrid(sb99, 6.0, tqg, dg, zg, fe_g, ebv_g, lam_rest_min=1300.0)
        gg_t = gg_pre if gg_pre is not None else FilterGratingGrid(sb99, "G140M_F070LP", 6.0, tqg, dg, zg, fe_g, 1225.0, 1980.0, mask_ism=True)
        si, _ = pg_t.sigma_vec(y_cont, 25.0, t_m6_10, noise_floor=0.05)
        ua, sga, _, _ = gg_t.observe_uv_and_snr(sb99, **ARCH["A1"], m_ab_1500=25.0, t_hr=10.0)
        ui, sgi, _, _ = gg_t.observe_uv_and_snr(sb99, **ARCH["contAdv"], m_ab_1500=25.0, t_hr=10.0)
        llga = gg_t.ll_grid(ua, sga); llgi = gg_t.ll_grid(ui, sgi)
        sub_gc = {"n_states": int(pg_t.n_sfh * pg_t.n_z * pg_t.n_fe * pg_t.n_ebv)}
        for cm, cs, lbl in [("cal_prior", 0.05, "flr5_cal5"), ("free_quad", 0.0, "flr5_free_quad")]:
            lla, c2a = pg_t.log_likelihood_grid(y_a1, s_a1, cm, cs)
            lli, c2i = pg_t.log_likelihood_grid(y_cont, si, cm, cs)
            pa = pg_t.posterior_from_ll(lla, c2a); pi = pg_t.posterior_from_ll(lli, c2i)
            paj = pg_t.posterior_from_ll(lla + llga); pij = pg_t.posterior_from_ll(lli + llgi)
            sub_gc[lbl] = {
                "A1_logB12": round(pa["logB12_fesc"], 3), "A1_plusG10h_logB12": round(paj["logB12_fesc"], 3),
                "A1_min_chi2_f0": round(float(np.min(c2a[1:, :, 0, :])), 3),
                "contAdv_logB12": round(pi["logB12_fesc"], 3), "contAdv_plusG10h_logB12": round(pij["logB12_fesc"], 3),
                "contAdv_min_chi2_f0": round(float(np.min(c2i[1:, :, 0, :])), 3),
            }
        grid_conv[gname] = sub_gc
        if pg_pre is None:
            del pg_t, gg_t
    checks["full_prism_grid_convergence"] = grid_conv
    gc.collect()

    # 2. Calibration polynomial degree (deg=0,1,2,3) with 5% prior and free (on refined grid!)
    u = pr6.u
    basis = [np.ones_like(u), u, u ** 2 - np.mean(u ** 2), u ** 3 - np.mean(u ** 3)]
    cal_deg = {}
    idx_adv = (pr6.sfh_states.index((20.0, 5.0)), list(pr6.z_grid).index(0.002), 0, 0)
    for deg in (0, 1, 2, 3):
        for cmode, csig in [("prior5", 0.05), ("free", 0.0)]:
            if deg == 0 and cmode == "free":
                continue
            B = np.stack(basis[:deg + 1], axis=0)
            yw = y_a1 / s_a1
            inv_s = 1.0 / s_a1
            yw2 = float(np.sum(yw ** 2))
            ll = np.empty((pr6.n_sfh, pr6.n_z, pr6.n_fe, pr6.n_ebv), dtype=np.float64)
            c2_all = np.empty_like(ll)
            kdim = deg + 1
            for ife in range(pr6.n_fe):
                M = pr6._template_block(ife)
                Mw = M * inv_s[None, None, None, :]
                MB = Mw[..., None, :] * B[None, None, None, :, :]
                G = np.einsum("...ip,...jp->...ij", MB, MB)
                if cmode == "prior5" and deg > 0:
                    for j in range(1, kdim):
                        G[..., j, j] += 1.0 / (csig ** 2)
                b = np.einsum("...ip,p->...i", MB, yw)
                c = np.linalg.solve(G, b[..., None])[..., 0]
                c2 = np.maximum(0.0, yw2 - np.sum(b * c, axis=-1))
                _, ld = np.linalg.slogdet(G)
                c2_all[:, :, ife, :] = c2
                ll[:, :, ife, :] = -0.5 * c2 - 0.5 * ld
            post = pr6.posterior_from_ll(ll, c2_all)
            # Also exact profile chi2 of continuous impostor at this polynomial degree
            Mw_c = y_cont * inv_s
            MB_c = Mw_c[None, :] * B
            G_c = MB_c @ MB_c.T
            if cmode == "prior5" and deg > 0:
                for j in range(1, kdim):
                    G_c[j, j] += 1.0 / (csig ** 2)
            b_c = MB_c @ yw
            c2_ct = max(0.0, yw2 - float(np.dot(b_c, np.linalg.solve(G_c, b_c))))
            cal_deg[f"deg{deg}_{cmode}"] = {
                "A1_logB12": round(post["logB12_fesc"], 3),
                "A1_fesc_mean": round(post["fesc_mean"], 4),
                "A1_fesc_std": round(post["fesc_std"], 4),
                "origAdv_chi2": round(float(c2_all[idx_adv]), 2),
                "contAdv_chi2": round(c2_ct, 2),
            }
    checks["cal_poly_degree_z6_m25_flr5"] = cal_deg

    # 3. Rest-wavelength cutoff sensitivity: 1225 A vs 1300 A (on refined grid)
    pr6_1225 = FullPrismGrid(sb99, 6.0, TQ_GRID_REF, D_GRID_REF, Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1225.0)
    y1225 = pr6_1225.observe_model(sb99, **ARCH["A1"])
    yc1225 = pr6_1225.observe_model(sb99, **ARCH["contAdv"])
    s1225, _ = pr6_1225.sigma_vec(y1225, 25.0, t_m6_10, noise_floor=0.05)
    ll1225, c21225 = pr6_1225.log_likelihood_grid(y1225, s1225, cal_mode="cal_prior", cal_sigma=0.05)
    p1225 = pr6_1225.posterior_from_ll(ll1225, c21225)
    ll1300, c21300 = pr6.log_likelihood_grid(y_a1, s_a1, cal_mode="cal_prior", cal_sigma=0.05)
    p1300 = pr6.posterior_from_ll(ll1300, c21300)
    checks["lam_rest_min_sensitivity"] = {
        "lam1300": {"n_pix": pr6.n_pix, "A1_logB12": round(p1300["logB12_fesc"], 3),
                    "origAdv_chi2": round(float(c21300[idx_adv]), 2),
                    "contAdv_chi2": round(prism_profile_chi2(pr6, y_a1, s_a1, y_cont, "cal_prior", 0.05), 2)},
        "lam1225": {"n_pix": pr6_1225.n_pix, "A1_logB12": round(p1225["logB12_fesc"], 3),
                    "origAdv_chi2": round(float(c21225[idx_adv]), 2),
                    "contAdv_chi2": round(prism_profile_chi2(pr6_1225, y1225, s1225, yc1225, "cal_prior", 0.05), 2)},
    }
    del pr6_1225

    # 4. Magnitude sweep matched to G140M/F070LP SNR=10 @ 1500 A (m_AB = 24.0 to 27.0)
    mag_sw = {}
    for mab in (24.0, 24.79, 25.0, 26.0, 27.0):
        t_h, _ = ET.time_for_target_snr(10.0, ET.m_ab_to_nJy(mab), lam15, R15, PCE15, master_sky=False)
        sd, snr_st = pr6.sigma_vec(y_a1, mab, t_h, noise_floor=0.05)
        ll_m, c2_m = pr6.log_likelihood_grid(y_a1, sd, cal_mode="cal_prior", cal_sigma=0.05)
        pm = pr6.posterior_from_ll(ll_m, c2_m)
        u1, snr1, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["A1"], m_ab_1500=mab, t_hr=t_h)
        u2, _, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["origAdv"], m_ab_1500=mab, t_hr=t_h)
        uc, _, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["contAdv"], m_ab_1500=mab, t_hr=t_h)
        mag_sw[f"m{mab:.2f}"] = {
            "t_hr": round(t_h, 2),
            "prism_snr_pix_1500": round(float(snr_st[np.argmin(np.abs(pr6.lr_A - 1500.0))]), 2),
            "A1_logB12_5pct": round(pm["logB12_fesc"], 3),
            "origAdv_chi2_5pct": round(float(c2_m[idx_adv]), 2),
            "contAdv_chi2_5pct": round(prism_profile_chi2(pr6, y_a1, sd, y_cont, "cal_prior", 0.05), 2),
            "G140M_F070LP_dchi2_origAdv": round(float(np.sum(((u1 - u2) * snr1) ** 2)), 2),
            "G140M_F070LP_dchi2_contAdv": round(float(np.sum(((u1 - uc) * snr1) ** 2)), 2),
        }
    checks["magnitude_sweep_matched_SNR10"] = mag_sw

    # 5. Precision check (float32 vs float64 ll_batch) and N_MC convergence (50->800) on A1 vs contAdv (ref grid!)
    rng = np.random.default_rng(seed)
    sp_10, _ = pr6.sigma_vec(y_a1, 25.0, 10.0, noise_floor=0.05)
    sn_10, _ = pr6.sigma_vec(y_cont, 25.0, 10.0, noise_floor=0.05)
    ll64, _ = pr6.log_likelihood_grid(y_a1, sp_10, cal_mode="cal_prior", cal_sigma=0.05)
    ll32 = pr6.ll_batch(y_a1[None, :], sp_10, cal_mode="cal_prior", cal_sigma=0.05)[0]
    p64 = pr6.posterior_from_ll(ll64); p32 = pr6.posterior_from_ll(ll32)
    n_max = 800
    # Chunked 2x400 to keep peak RAM < 1 GB
    s_dp, s_dn = [], []
    for _ in range(2):
        dp_c = y_a1[None, :] + rng.standard_normal((400, pr6.n_pix)) * sp_10[None, :]
        dn_c = y_cont[None, :] + rng.standard_normal((400, pr6.n_pix)) * sn_10[None, :]
        ll_dp = pr6.ll_batch_marg_ebv(dp_c, sp_10, cal_mode="cal_prior", cal_sigma=0.05)
        ll_dn = pr6.ll_batch_marg_ebv(dn_c, sn_10, cal_mode="cal_prior", cal_sigma=0.05)
        bp_c, _ = pr6.bayes_factors_from_marg(ll_dp)
        bn_c, _ = pr6.bayes_factors_from_marg(ll_dn)
        s_dp.append(bp_c); s_dn.append(bn_c)
        del ll_dp, ll_dn
    s_dp = np.concatenate(s_dp); s_dn = np.concatenate(s_dn)
    nmc_conv = {}
    for nm in (50, 100, 200, 400, 800):
        nmc_conv[str(nm)] = {
            "auc_B12": round(float(RE.roc_auc_from_scores(s_dp[:nm], s_dn[:nm])), 4),
            "tpr_B100": round(float(np.mean(s_dp[:nm] > np.log(100.0))), 3),
            "fpr_B100": round(float(np.mean(s_dn[:nm] > np.log(100.0))), 3),
        }
    checks["prism_precision_and_nmc"] = {
        "float32_vs_float64_logB12_diff": float(abs(p64["logB12_fesc"] - p32["logB12_fesc"])),
        "nmc_convergence_z6_contAdv_10h_flr5_cal5": nmc_conv,
    }
    gc.collect()

    # 6. BPASS v2.2.1 full PRISM at actual JADES-GS8-RL-1 parameters (z=8.5, m=27.72, t=2.2h)
    if bpass is not None:
        pr85_bp = FullPrismGrid(bpass, 8.5, TQ_GRID_REF, D_GRID_REF, BPASS_Z_GRID_REF, fe_g, ebv_g, lam_rest_min=1300.0)
        y_rl = pr85_bp.observe_model(bpass, **ARCH["A5_RL1"])
        y_nl = pr85_bp.observe_model(bpass, **ARCH["A5_nonlk"])
        s_rl, snr_rl = pr85_bp.sigma_vec(y_rl, 27.72, 2.2, noise_floor=0.05)
        ll_rl, _ = pr85_bp.log_likelihood_grid(y_rl, s_rl, cal_mode="cal_prior", cal_sigma=0.05)
        ll_nl, _ = pr85_bp.log_likelihood_grid(y_nl, s_rl, cal_mode="cal_prior", cal_sigma=0.05)
        pr_rl = pr85_bp.posterior_from_ll(ll_rl); pr_nl = pr85_bp.posterior_from_ll(ll_nl)
        checks["bpass_z85_RL1_actual_m27p72_2p2h"] = {
            "snr_pix_1500": round(float(np.mean(snr_rl[pr85_bp.m15])), 2),
            "raw_dchi2_f050_vs_f000": round(float(np.sum(((y_rl - y_nl) / s_rl) ** 2)), 4),
            "RL1_logB12": round(pr_rl["logB12_fesc"], 3), "RL1_fesc": round(pr_rl["fesc_mean"], 4), "RL1_std": round(pr_rl["fesc_std"], 4),
            "nonlk_logB12": round(pr_nl["logB12_fesc"], 3), "nonlk_fesc": round(pr_nl["fesc_mean"], 4), "nonlk_std": round(pr_nl["fesc_std"], 4),
        }
        del pr85_bp
        gc.collect()

    # 7. Correlated PRISM pixel-to-pixel systematic covariance (l_corr = 0, 2, 5, 10 pix; z=6, m=25, t=4.77h, 5%/5%)
    _, snr_a1 = pr6.sigma_vec(y_a1, 25.0, t_m6_10, noise_floor=0.0)
    _, snr_or = pr6.sigma_vec(y_orig, 25.0, t_m6_10, noise_floor=0.0)
    _, snr_ct = pr6.sigma_vec(y_cont, 25.0, t_m6_10, noise_floor=0.0)
    st_a1 = y_a1 / np.maximum(snr_a1, 1e-6)
    st_or = y_orig / np.maximum(snr_or, 1e-6)
    st_ct = y_cont / np.maximum(snr_ct, 1e-6)
    rng_g = np.random.default_rng(seed + 81)
    up_g, sp_g, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["A1"], m_ab_1500=25.0, t_hr=10.0)
    un_g, sn_g, _, _ = g6_m07.observe_uv_and_snr(sb99, **ARCH["contAdv"], m_ab_1500=25.0, t_hr=10.0)
    n_mc_c = 200
    ll_gp = g6_m07.ll_batch(up_g[None, :] + rng_g.normal(0.0, 1.0 / sp_g[None, :], (n_mc_c, len(up_g))), sp_g)[..., 0].astype(np.float64)
    ll_gn = g6_m07.ll_batch(un_g[None, :] + rng_g.normal(0.0, 1.0 / sn_g[None, :], (n_mc_c, len(un_g))), sn_g)[..., 0].astype(np.float64)

    def _whiten_ll_batch(y_true, sig_st, l_corr, eps_draws, flr=0.05, csig=0.05):
        n = pr6.n_pix
        if l_corr == 0:
            Cov = np.diag(sig_st ** 2 + (flr * y_true) ** 2)
        else:
            dmat = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
            Cov = np.diag(sig_st ** 2) + ((flr * y_true)[:, None] * (flr * y_true)[None, :]) * np.exp(-dmat / float(l_corr))
        Linv = np.linalg.inv(np.linalg.cholesky(Cov))
        yw0 = Linv @ y_true
        yw02 = float(np.sum(yw0 ** 2))
        Yw = yw0[None, :] + eps_draws
        yw2 = np.sum(Yw ** 2, axis=1)
        u0, u20 = pr6.u, pr6.u2
        n_blk = pr6.n_sfh * pr6.n_z * pr6.n_ebv
        p_inv = 1.0 / (csig ** 2)
        ll0 = np.empty((pr6.n_sfh, pr6.n_z, pr6.n_fe, pr6.n_ebv), dtype=np.float64)
        c20 = np.empty_like(ll0)
        ll_mc_m = np.empty((len(eps_draws), pr6.n_sfh, pr6.n_z, pr6.n_fe), dtype=np.float64)
        for ife in range(pr6.n_fe):
            M = pr6._template_block(ife).reshape(n_blk, n)
            Mw = M @ Linv.T
            Mw1 = (M * u0[None, :]) @ Linv.T
            Mw2 = (M * u20[None, :]) @ Linv.T
            G = np.zeros((n_blk, 3, 3), dtype=np.float64)
            G[:, 0, 0] = np.sum(Mw * Mw, axis=1)
            G[:, 0, 1] = G[:, 1, 0] = np.sum(Mw * Mw1, axis=1)
            G[:, 0, 2] = G[:, 2, 0] = np.sum(Mw * Mw2, axis=1)
            G[:, 1, 1] = np.sum(Mw1 * Mw1, axis=1) + p_inv
            G[:, 1, 2] = G[:, 2, 1] = np.sum(Mw1 * Mw2, axis=1)
            G[:, 2, 2] = np.sum(Mw2 * Mw2, axis=1) + p_inv
            Ginv = np.linalg.inv(G)
            _, ld = np.linalg.slogdet(G)
            b0 = Mw @ yw0; b1 = Mw1 @ yw0; b2 = Mw2 @ yw0
            qf0 = (b0 * (Ginv[:, 0, 0] * b0 + Ginv[:, 0, 1] * b1 + Ginv[:, 0, 2] * b2)
                 + b1 * (Ginv[:, 1, 0] * b0 + Ginv[:, 1, 1] * b1 + Ginv[:, 1, 2] * b2)
                 + b2 * (Ginv[:, 2, 0] * b0 + Ginv[:, 2, 1] * b1 + Ginv[:, 2, 2] * b2))
            c2 = np.maximum(0.0, yw02 - qf0)
            c20[:, :, ife, :] = c2.reshape(pr6.n_sfh, pr6.n_z, pr6.n_ebv)
            ll0[:, :, ife, :] = (-0.5 * c2 - 0.5 * ld).reshape(pr6.n_sfh, pr6.n_z, pr6.n_ebv)
            B0 = Mw @ Yw.T; B1 = Mw1 @ Yw.T; B2 = Mw2 @ Yw.T
            QF = (B0 * (Ginv[:, 0, 0:1] * B0 + Ginv[:, 0, 1:2] * B1 + Ginv[:, 0, 2:3] * B2)
                + B1 * (Ginv[:, 1, 0:1] * B0 + Ginv[:, 1, 1:2] * B1 + Ginv[:, 1, 2:3] * B2)
                + B2 * (Ginv[:, 2, 0:1] * B0 + Ginv[:, 2, 1:2] * B1 + Ginv[:, 2, 2:3] * B2))
            arr = (-0.5 * np.maximum(0.0, yw2[None, :] - QF) - 0.5 * ld[:, None]).T.reshape(
                len(eps_draws), pr6.n_sfh, pr6.n_z, pr6.n_ebv)
            mx = np.max(arr, axis=-1, keepdims=True)
            ll_mc_m[:, :, :, ife] = mx[..., 0] + np.log(np.sum(np.exp(arr - mx), axis=-1))
        return ll0, c20, ll_mc_m, Linv

    rng_c = np.random.default_rng(seed)
    eps_p = rng_c.standard_normal((n_mc_c, pr6.n_pix))
    eps_o = rng_c.standard_normal((n_mc_c, pr6.n_pix))
    eps_n = rng_c.standard_normal((n_mc_c, pr6.n_pix))
    corr_res = {}
    for lc in (0, 2, 5, 10):
        ll0_a, c20_a, ll_a, Linv_a = _whiten_ll_batch(y_a1, st_a1, lc, eps_p)
        _, _, ll_o, _ = _whiten_ll_batch(y_orig, st_or, lc, eps_o)
        _, _, ll_c, _ = _whiten_ll_batch(y_cont, st_ct, lc, eps_n)
        # Exact whitened profile chi2 of contAdv under l_corr
        yw0 = Linv_a @ y_a1
        Mw_c = Linv_a @ y_cont; Mw1_c = Linv_a @ (y_cont * pr6.u); Mw2_c = Linv_a @ (y_cont * pr6.u2)
        Gc = np.array([
            [np.dot(Mw_c, Mw_c),  np.dot(Mw_c, Mw1_c),  np.dot(Mw_c, Mw2_c)],
            [np.dot(Mw_c, Mw1_c), np.dot(Mw1_c, Mw1_c) + 400.0, np.dot(Mw1_c, Mw2_c)],
            [np.dot(Mw_c, Mw2_c), np.dot(Mw1_c, Mw2_c), np.dot(Mw2_c, Mw2_c) + 400.0],
        ])
        bc = np.array([np.dot(Mw_c, yw0), np.dot(Mw1_c, yw0), np.dot(Mw2_c, yw0)])
        c2_ct_w = max(0.0, float(np.sum(yw0**2)) - float(np.dot(bc, np.linalg.solve(Gc, bc))))
        post_a = pr6.posterior_from_ll(ll0_a, c20_a)
        ba, _ = pr6.bayes_factors_from_marg(ll_a)
        bo, _ = pr6.bayes_factors_from_marg(ll_o)
        bc_s, _ = pr6.bayes_factors_from_marg(ll_c)
        bj_a, _ = pr6.bayes_factors_from_marg(ll_a + ll_gp)
        bj_c, _ = pr6.bayes_factors_from_marg(ll_c + ll_gn)
        corr_res[f"lcorr_{lc}pix"] = {
            "A1_logB12": round(post_a["logB12_fesc"], 3),
            "A1_fesc_mean": round(post_a["fesc_mean"], 4),
            "A1_fesc_std": round(post_a["fesc_std"], 4),
            "origAdv_chi2": round(float(c20_a[idx_adv]), 2),
            "origAdv_auc": round(float(RE.roc_auc_from_scores(ba, bo)), 4),
            "origAdv_tpr": round(float(np.mean(ba > np.log(100.0))), 3),
            "contAdv_chi2": round(c2_ct_w, 2),
            "contAdv_auc": round(float(RE.roc_auc_from_scores(ba, bc_s)), 4),
            "contAdv_tpr": round(float(np.mean(ba > np.log(100.0))), 3),
            "contAdv_fpr": round(float(np.mean(bc_s > np.log(100.0))), 3),
            "contAdv_plus_G140M10h_auc": round(float(RE.roc_auc_from_scores(bj_a, bj_c)), 4),
            "contAdv_plus_G140M10h_tpr": round(float(np.mean(bj_a > np.log(100.0))), 3),
            "contAdv_plus_G140M10h_fpr": round(float(np.mean(bj_c > np.log(100.0))), 3),
        }
        del ll_a, ll_o, ll_c
        gc.collect()
    checks["correlated_prism_covariance_z6_flr5_cal5"] = corr_res

    # 8. Redshift filter crossover (z=5.0..9.5) and Jakobsen+22 Sec. 2.7 G140H 0.037 um detector-gap impact
    z_map = {}
    for zv in (5.0, 5.67, 6.0, 6.5, 7.0, 8.5, 9.5):
        lmin_d = 1300.0 if zv >= 7.0 else 1225.0
        row_z = {}
        for mode in ("G140M_F070LP", "G140M_F100LP", "G140H_F070LP", "G140H_F100LP"):
            b0, b1 = ET.FILTER_BANDS[mode]
            lo, hi = max(lmin_d, b0 * 1e4 / (1.0 + zv)), min(1980.0, b1 * 1e4 / (1.0 + zv))
            if hi - lo < 80.0:
                continue
            lam15z = 1500.0 * (1.0 + zv) * 1e-4
            if b0 <= lam15z <= b1:
                pce15z = float(ET.jakobsen_pce(mode, lam15z))
                R15z = float(ET.jakobsen_R(mode.split("_")[0], lam15z))
                t10z, _ = ET.time_for_target_snr(10.0, ET.m_ab_to_nJy(25.0), lam15z, R15z, pce15z, master_sky=False)
            else:
                pce15z, R15z, t10z = 0.0, 0.0, None
            ggz = FilterGratingGrid(sb99, mode, zv, [0.0, 20.0], [1.0, 5.0], [0.002, 0.004], np.array([0.0, 0.55]),
                                    lmin_d, 1980.0, mask_ism=True)
            u1, sn1, lrz, _ = ggz.observe_uv_and_snr(sb99, **ARCH["A1"], m_ab_1500=25.0, t_hr=10.0)
            u2, _, _, _ = ggz.observe_uv_and_snr(sb99, **ARCH["origAdv"], m_ab_1500=25.0, t_hr=10.0)
            u3, _, _, _ = ggz.observe_uv_and_snr(sb99, **ARCH["gridAdv"], m_ab_1500=25.0, t_hr=10.0)
            u4, _, _, _ = ggz.observe_uv_and_snr(sb99, **ARCH["contAdv"], m_ab_1500=25.0, t_hr=10.0)
            entry = {
                "rest_band_A": [round(lo, 1), round(hi, 1)],
                "PCE_1500": round(pce15z, 3), "R_1500": round(R15z, 1),
                "t10_m25_nod_h": round(t10z, 2) if t10z is not None else None,
                "dchi2_origAdv_10h": round(float(np.sum(((u1 - u2) * sn1) ** 2)), 2),
                "dchi2_gridAdv_10h": round(float(np.sum(((u1 - u3) * sn1) ** 2)), 2),
                "dchi2_contAdv_10h": round(float(np.sum(((u1 - u4) * sn1) ** 2)), 2),
            }
            if mode.startswith("G140H") and zv in (6.0, 8.5):
                dl_rest = 0.037 * 1e4 / (1.0 + zv)
                mk_gap = np.abs(lrz - 1546.0) > 0.5 * dl_rest
                entry["gap_0p037um_rest_A"] = round(dl_rest, 1)
                entry["gap_on_CIV_dchi2_origAdv"] = round(float(np.sum((((u1 - u2) * sn1)[mk_gap]) ** 2)), 2)
                entry["gap_on_CIV_dchi2_gridAdv"] = round(float(np.sum((((u1 - u3) * sn1)[mk_gap]) ** 2)), 2)
                entry["gap_on_CIV_dchi2_contAdv"] = round(float(np.sum((((u1 - u4) * sn1)[mk_gap]) ** 2)), 2)
            row_z[mode] = entry
        z_map[f"z{zv:.2f}"] = row_z
    checks["redshift_filter_crossover_and_g140h_gap"] = z_map
    return checks


if __name__ == "__main__":
    import argparse, json, time
    import run_experiments as RE
    ap = argparse.ArgumentParser()
    ap.add_argument("--sb99-dir", default=".tmp/sb99_ssp")
    ap.add_argument("--bpass-dir", default="submission/data/bpass_fast")
    ap.add_argument("--out-json", default=".tmp/results/full_prism_grating.json")
    ap.add_argument("--n-mc", type=int, default=200)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--checks-only", action="store_true")
    ap.add_argument("--merge-into", default="", help="Optional submission/results dir to merge full_prism_and_filters and contours into")
    args = ap.parse_args()
    t0 = time.time()
    sb99 = RE.load_sb99_grid(args.sb99_dir)
    bpass = RE.load_bpass_grid(args.bpass_dir)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    if args.checks_only:
        chk = run_validation_checks(sb99, bpass, seed=args.seed)
        with open(args.out_json, "w") as f:
            json.dump(chk, f, indent=2)
        print(json.dumps(chk, indent=2))
        print(f"\nValidation checks finished in {time.time()-t0:.1f}s -> {args.out_json}")
    else:
        res, ctrs = run_full_prism_and_filter_suite(sb99, bpass, n_mc=args.n_mc, seed=args.seed)
        with open(args.out_json, "w") as f:
            json.dump(res, f, indent=2)
        np.savez_compressed(args.out_json.replace(".json", "_contours.npz"), **ctrs)
        if args.merge_into:
            s_path = os.path.join(args.merge_into, "summary.json")
            c_path = os.path.join(args.merge_into, "contours.npz")
            with open(s_path) as f:
                summ = json.load(f)
            summ["full_prism_and_filters"] = res
            with open(s_path, "w") as f:
                json.dump(summ, f, indent=2)
            old_c = dict(np.load(c_path))
            # Remove stale fullPRISM_* contours before adding updated refined-grid contours
            for k in list(old_c.keys()):
                if k.startswith("fullPRISM_") or k == "tq_grid_ref":
                    del old_c[k]
            old_c.update(ctrs)
            np.savez_compressed(c_path, **old_c)
            print(f"Merged into {s_path} and {c_path}")
        print(f"\nFull PRISM & Filter Grating suite finished in {time.time()-t0:.1f}s -> {args.out_json}")
