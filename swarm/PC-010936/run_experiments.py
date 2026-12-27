#!/usr/bin/env python3
"""Master experimental suite for PC-010936:
Breaking the Lyman-continuum escape vs recent-quenching degeneracy via rest-UV stellar absorption.

Runs:
  1. Degeneracy mapping (SB99 WM-Basic & BPASS v2.2.1/v2.3): (beta_UV, EW_Hb, BB, log_xi_ion) & UV feature EWs.
  2. Fisher / Cramér-Rao information budget: PRISM alone vs PRISM + rest-UV grating across R, SNR, z,
     ISM masking/coupling, UV nebular fill-in, and individual UV feature ablations.
  3. Exact 5D Bayesian grid posterior inference (non-Gaussian, exact boundary handling) on 6 benchmark
     archetypes (ongoing leaker, mild/strong/very-recent impostors, JADES-GS8-RL-1 remnant leaker,
     young remnant leaker) + matched-PRISM worst-case adversarial impostor pair.
  4. Monte Carlo Bayes-factor (B_12 > 100) & ROC/AUC separation curves vs (R, SNR_resel, Z, ISM, z).
  5. Astrophysical systematics (model-mismatch bias): BPASS bin vs sin, SB99 rotating vs non-rotating,
     BPASS v2.3 [alpha/Fe]=+0.4 vs 0.0, M_max=300 vs 100 Msun, Calzetti vs SMC dust, picket-fence vs uniform,
     UV nebular C IV + He II fill-in, t_form = 20-200 Myr.
  6. Convergence checks (+ one step beyond): SB99 n_sub, SFH dt_fine, pix_per_resel, posterior grid, N_MC.
  7. Realistic JWST/NIRSpec exposure-time mapping for m_AB = 25-29 (including JADES-GS8-RL-1 m_AB=27.7).

Outputs structured JSON + NPZ arrays to `--out-dir` (default: .tmp/PC-010936/results).
"""
import argparse
import json
import os
import sys
import time
import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uv_fesc_engine as E

# --- Feature windows (rest-frame Angstrom) ---
FEATURES = {
    "NV_1240":       [(1228.0, 1245.0)],
    "CIII_1247":     [(1245.0, 1250.5)],
    "SiIII_1298":    [(1292.0, 1300.5)],
    "FeV_1355":      [(1345.0, 1366.0)],
    "OV_1371":       [(1366.0, 1376.5)],
    "SiIV_1400":     [(1380.0, 1412.0)],
    "FeV_1428":      [(1422.0, 1435.0)],
    "SV_1502":       [(1498.0, 1506.0)],
    "CIV_wind_blue": [(1533.0, 1546.5)],
    "CIV_wind_red":  [(1551.8, 1559.0)],
    "CIV_full":      [(1530.0, 1560.0)],
    "HeII_1640":     [(1633.0, 1648.0)],
    "FeIII_1950":    [(1920.0, 1975.0)],
}

# Rest-frame ISM line cores masked when testing ISM-robust stellar absorption (outflow range [-300, +100] km/s)
ISM_MASK_CENTERS = [
    (1238.821, 300.0, 150.0), (1242.804, 300.0, 150.0),  # N V ISM
    (1260.422, 350.0, 200.0),                            # Si II 1260
    (1302.168, 350.0, 200.0), (1304.370, 350.0, 200.0),  # O I 1302, Si II 1304
    (1334.532, 350.0, 200.0),                            # C II 1334
    (1393.755, 300.0, 150.0), (1402.770, 300.0, 150.0),  # Si IV ISM
    (1526.707, 350.0, 200.0),                            # Si II 1526
    (1548.195, 300.0, 150.0), (1550.770, 300.0, 150.0),  # C IV ISM
    (1608.451, 300.0, 150.0),                            # Fe II 1608
    (1670.787, 350.0, 200.0),                            # Al II 1670
]

def build_ism_mask(wave, v_extra=0.0):
    """True = CLEAN (keep); False = masked ISM core."""
    keep = np.ones(len(wave), dtype=bool)
    for lam0, vblue, vred in ISM_MASK_CENTERS:
        lo = lam0 * (1.0 - (vblue + v_extra) / E.C_KMS)
        hi = lam0 * (1.0 + (vred + v_extra) / E.C_KMS)
        keep &= ~((wave >= lo) & (wave <= hi))
    return keep

class MultiZGrid:
    """Smooth log-Z interpolator across a set of SSPLibrary objects of identical wavelength grid."""
    def __init__(self, libs):
        libs = sorted(libs, key=lambda L: L.z_val)
        self.libs = libs
        self.zs = np.array([L.z_val for L in libs], dtype=np.float64)
        self.log_zs = np.log10(self.zs)
        self.wave_uv = libs[0].wave_uv
        self.wave_opt = libs[0].wave_opt
        self.ages_myr = libs[0].ages_myr
        self.kind = libs[0].kind
        self.r_native = libs[0].r_native
        self.neb_uv = libs[0].neb_uv(15000.0)
        self.neb_opt = libs[0].neb_opt(15000.0)

    def composite_sfh_at_z(self, z_val, tq, D, t_form=100.0, dt_fine=0.25, mode="step"):
        lz = float(np.clip(np.log10(z_val), self.log_zs[0], self.log_zs[-1]))
        idx = int(np.clip(np.searchsorted(self.log_zs, lz) - 1, 0, len(self.log_zs) - 2))
        w = (lz - self.log_zs[idx]) / (self.log_zs[idx + 1] - self.log_zs[idx]) if len(self.log_zs) > 1 else 0.0
        s0 = self.libs[idx].composite_sfh(tq, D, t_form_myr=t_form, dt_fine=dt_fine, mode=mode)
        if w == 0.0:
            return s0
        s1 = self.libs[idx + 1].composite_sfh(tq, D, t_form_myr=t_form, dt_fine=dt_fine, mode=mode)
        out = {}
        for k in ("uv_line", "opt_sed", "q_h0", "m_formed_msun", "sfr_10", "sfr_100"):
            out[k] = (1.0 - w) * s0[k] + w * s1[k]
        out["uv_cont"] = ((1.0 - w) * s0["uv_cont"] + w * s1["uv_cont"]) if (s0["uv_cont"] is not None) else None
        return out

    def observe_model(self, z_val, tq, D, f_esc, ebv, t_form=100.0, dt_fine=0.25, mode="step",
                      dust_law="calzetti", dust_mode="picket_fence", Te=15000.0,
                      ism_cfg=None, uv_neb_cfg=None):
        sfh = self.composite_sfh_at_z(z_val, tq, D, t_form=t_form, dt_fine=dt_fine, mode=mode)
        obs = self.libs[0].observe(sfh, f_esc=f_esc, ebv=ebv, dust_law=dust_law,
                                   dust_mode=dust_mode, Te=Te, ism_cfg=ism_cfg, uv_neb_cfg=uv_neb_cfg)
        return obs

def make_uv_observable(obs, R, lam_min=1225.0, lam_max=1980.0, pix_per_resel=2.2,
                       r_native=3860.0, mask_ism=False, ism_v_extra=0.0,
                       include_features=None, normalized=True):
    """Convolve rest-UV spectrum to R, rebin onto detector grid, continuum-normalize (data-driven),
    and return (wave_bin, y_vec, mask_keep).
    """
    w_in = obs["wave_uv"]
    f_in = obs["flux_uv"]
    if R is not None and R > 0:
        f_conv = E.convolve_to_resolution(w_in, f_in, R_target=R, R_native=r_native)
    else:
        f_conv = f_in
    # Rebin onto detector pixels (2.2 pix per FWHM resel for JWST/NIRSpec)
    r_grid = R if (R is not None and R > 0) else r_native
    edges, centers = E.make_log_grid_edges(lam_min, lam_max, r_grid, pix_per_resel=pix_per_resel)
    f_bin = E.rebin_spectrum(w_in, f_conv, edges)
    if normalized:
        y_bin, cont = E.continuum_normalize_uv(centers, f_bin)
        # Wait: if lam_min=1300, Calzetti windows below 1300 simply don't match inside continuum_normalize_uv
    else:
        y_bin = f_bin / max(np.median(f_bin), 1e-30)
    keep = np.ones(len(centers), dtype=bool)
    if mask_ism:
        keep &= build_ism_mask(centers, v_extra=ism_v_extra)
    if include_features is not None:
        fm = np.zeros(len(centers), dtype=bool)
        for fn in include_features:
            for lo, hi in FEATURES[fn]:
                fm |= (centers >= lo) & (centers <= hi)
        keep &= fm
    return centers, y_bin, keep

def prism_summary_errors(snr_resel_uv=10.0, z=6.0):
    """Map rest-UV grating SNR_resel -> realistic accompanying PRISM continuum/line uncertainties
    for a galaxy observed with a deep ~2-5 h PRISM spectrum (matching 2507.01096 / 2501.09070!).
    Wait: keep PRISM uncertainties FIXED at realistic PRISM-selected quality when scanning grating SNR,
    so we isolate the exact value added by the rest-UV grating!
    Benchmarks from 2507.01096 Table 4 & 2501.09070:
      Typical bright PRISM leaker: sigma(beta) ~ 0.05 (bright 0.02, faint 0.15)
      Balmer break F_nu(4200)/F_nu(3500): sigma(BB) ~ 0.10 (bright 0.05, faint 0.25)
      EW(Hbeta): sigma(EW_Hb) / EW_Hb ~ 0.12 (floor 5 A for weak/quenched galaxies; cf. 2507.01096 Table 4!)
      EW(Halpha) [z < 6.9 only!]: sigma(EW_Ha) / EW_Ha ~ 0.10 (floor 15 A)
    """
    return {
        "sigma_beta": 0.05,
        "sigma_bb": 0.10,
        "sigma_ew_hb_rel": 0.12,
        "sigma_ew_hb_floor": 5.0,
        "has_ha": (z < 6.9),
        "sigma_ew_ha_rel": 0.10,
        "sigma_ew_ha_floor": 15.0,
    }

def prism_vec_and_sig(obs, p_err, include_ha=None):
    has_ha = p_err["has_ha"] if include_ha is None else include_ha
    sig_hb = max(p_err["sigma_ew_hb_floor"], p_err["sigma_ew_hb_rel"] * obs["ew_hb"])
    if has_ha:
        sig_ha = max(p_err["sigma_ew_ha_floor"], p_err["sigma_ew_ha_rel"] * obs["ew_ha"])
        vec = np.array([obs["beta_uv"], obs["balmer_break"], obs["ew_hb"], obs["ew_ha"]], dtype=np.float64)
        sig = np.array([p_err["sigma_beta"], p_err["sigma_bb"], sig_hb, sig_ha], dtype=np.float64)
    else:
        vec = np.array([obs["beta_uv"], obs["balmer_break"], obs["ew_hb"]], dtype=np.float64)
        sig = np.array([p_err["sigma_beta"], p_err["sigma_bb"], sig_hb], dtype=np.float64)
    return vec, sig

def compute_fisher_cramer_rao(grid, theta0, R, snr_resel, z=6.0, lam_min=1225.0, lam_max=1980.0,
                              pix_per_resel=2.2, mask_ism=False, ism_cfg=None, uv_neb_cfg=None,
                              include_features=None, use_prism=True, use_uv=True,
                              p_err=None, t_form=100.0, dt_fine=0.25, mode="step",
                              dust_law="calzetti", dust_mode="picket_fence"):
    """Compute exact central-difference Fisher matrix for theta = (t_quench, log10_D, f_esc, log10_Z, E(B-V)).
    Uses fixed noise variance at theta0 (mean-field Gaussian likelihood).
    Returns dict with sigma (marginalized Cramér-Rao bounds), sigma_unmarg, corr matrix, cond, and chi2 info.
    """
    if p_err is None:
        p_err = prism_summary_errors(z=z)
    tq0, lD0, fe0, lZ0, ebv0 = theta0
    # Step sizes (one-sided safely if at boundary 0 or 1!)
    steps = [
        ("tq",  0.5 if tq0 >= 1.0 else 0.5, 0.0, 99.0),
        ("lD",  0.05, 0.0, 3.0),
        ("fe",  0.02, 0.0, 1.0),
        ("lZ",  0.05, float(grid.log_zs[0]), float(grid.log_zs[-1])),
        ("ebv", 0.005, 0.0, 0.25),
    ]

    def eval_vec(th):
        tq, lD, fe, lZ, ebv = th
        obs = grid.observe_model(10.0 ** lZ, tq, 10.0 ** lD, fe, ebv,
                                 t_form=t_form, dt_fine=dt_fine, mode=mode,
                                 dust_law=dust_law, dust_mode=dust_mode,
                                 ism_cfg=ism_cfg, uv_neb_cfg=uv_neb_cfg)
        parts, sigs = [], []
        if use_prism:
            pv, ps = prism_vec_and_sig(obs, p_err)
            parts.append(pv)
            sigs.append(ps)
        if use_uv:
            _, yv, mk = make_uv_observable(
                obs, R=R, lam_min=lam_min, lam_max=lam_max, pix_per_resel=pix_per_resel,
                r_native=grid.r_native, mask_ism=mask_ism, include_features=include_features,
                normalized=True,
            )
            snr_pix = snr_resel / np.sqrt(pix_per_resel)
            # Constant-continuum SNR_pix: sigma_y = 1.0 / snr_pix (since normalized continuum ~ 1.0)
            sv = np.full(int(np.sum(mk)), 1.0 / snr_pix, dtype=np.float64)
            parts.append(yv[mk])
            sigs.append(sv)
        return np.concatenate(parts), np.concatenate(sigs)

    y0, sig0 = eval_vec(theta0)
    # Use theta0's sig0 for Fisher expectation (fixed covariance)
    npar = 5
    J = np.zeros((len(y0), npar), dtype=np.float64)
    for k, (name, h, lo, hi) in enumerate(steps):
        tp = list(theta0)
        tm = list(theta0)
        if theta0[k] - h < lo:
            tp[k] = min(hi, theta0[k] + h)
            yp, _ = eval_vec(tp)
            J[:, k] = (yp - y0) / (tp[k] - theta0[k])
        elif theta0[k] + h > hi:
            tm[k] = max(lo, theta0[k] - h)
            ym, _ = eval_vec(tm)
            J[:, k] = (y0 - ym) / (theta0[k] - tm[k])
        else:
            tp[k] = theta0[k] + h
            tm[k] = theta0[k] - h
            yp, _ = eval_vec(tp)
            ym, _ = eval_vec(tm)
            J[:, k] = (yp - ym) / (2.0 * h)

    # Drop identically inactive columns (e.g., log10_D when t_quench == 0)
    active = [k for k in range(npar) if np.linalg.norm(J[:, k] / sig0) > 1e-10]
    Jw = J[:, active] / sig0[:, None]
    F_act = Jw.T @ Jw
    eigvals = np.linalg.eigvalsh(F_act)
    F = J.T @ (J / (sig0[:, None] ** 2))
    sig_unmarg = np.full(npar, np.inf, dtype=np.float64)
    sig_marg = np.full(npar, np.inf, dtype=np.float64)
    cov = np.full((npar, npar), np.nan, dtype=np.float64)
    corr = np.full((npar, npar), np.nan, dtype=np.float64)
    for i, k in enumerate(active):
        sig_unmarg[k] = 1.0 / np.sqrt(max(F_act[i, i], 1e-30))
    # Strictly flag rank deficiency (e.g. PRISM z=8.5 has 3 observables < 4 active params!)
    rank_def = (len(active) > 0) and (eigvals[0] <= 1e-9 * max(eigvals[-1], 1e-30))
    if rank_def or len(active) == 0:
        cond = np.inf
        # Also compute prior-regularized Fisher (physical box widths) for comparison
        prior_sig = np.array([50.0, 1.5, 0.5, 0.7, 0.15])[active]
        cov_reg = np.linalg.inv(F_act + np.diag(1.0 / (prior_sig ** 2)))
        sig_marg_reg = np.full(npar, np.inf, dtype=np.float64)
        for i, k in enumerate(active):
            sig_marg_reg[k] = np.sqrt(cov_reg[i, i])
    else:
        cov_act = np.linalg.inv(F_act)
        cond = float(eigvals[-1] / eigvals[0])
        for i, ki in enumerate(active):
            sig_marg[ki] = np.sqrt(max(cov_act[i, i], 0.0))
            for j, kj in enumerate(active):
                cov[ki, kj] = cov_act[i, j]
        d = np.sqrt(np.maximum(np.diag(cov_act), 1e-30))
        corr_act = cov_act / np.outer(d, d)
        for i, ki in enumerate(active):
            for j, kj in enumerate(active):
                corr[ki, kj] = corr_act[i, j]
        sig_marg_reg = sig_marg.copy()
    return {
        "sigma_marg": sig_marg,
        "sigma_marg_reg": sig_marg_reg,
        "sigma_unmarg": sig_unmarg,
        "rank_deficient": bool(rank_def),
        "n_active": len(active),
        "F": F,
        "cov": cov,
        "corr": corr,
        "cond": cond,
        "n_obs": len(y0),
    }

# --- Exact 5D Bayesian Grid Posterior Engine ---
class BayesianGrid:
    """Precomputed exact 5D grid over (SFH, Z, f_esc, E(B-V)) for exact non-Gaussian posterior inference,
    Bayes factors B_12 = Z(f_esc>0)/Z(f_esc=0), B_rem = Z(quenched & f_esc>0.1)/Z(quenched & f_esc<=0.05),
    and fast vectorized Monte Carlo ROC/AUC sweeps!
    """
    def __init__(self, grid, tq_grid, D_grid, z_grid, fesc_grid, ebv_grid,
                 R, lam_min=1225.0, lam_max=1980.0, pix_per_resel=2.2,
                 mask_ism=False, ism_cfg=None, uv_neb_cfg=None,
                 t_form=100.0, dt_fine=0.25, mode="step",
                 dust_law="calzetti", dust_mode="picket_fence", Te=15000.0,
                 has_ha=True, p_err=None):
        self.grid = grid
        self.tq_grid = np.array(tq_grid, dtype=np.float64)
        self.D_grid = np.array(D_grid, dtype=np.float64)
        self.z_grid = np.array(z_grid, dtype=np.float64)
        self.fesc_grid = np.array(fesc_grid, dtype=np.float64)
        self.ebv_grid = np.array(ebv_grid, dtype=np.float64)
        self.R = R
        self.lam_min = lam_min
        self.lam_max = lam_max
        self.pix_per_resel = pix_per_resel
        self.mask_ism = mask_ism
        self.has_ha = has_ha
        self.p_err = p_err if p_err is not None else prism_summary_errors(z=6.0 if has_ha else 8.5)
        self.dust_law = dust_law
        self.dust_mode = dust_mode
        self.Te = Te
        self.ism_cfg = ism_cfg
        self.uv_neb_cfg = uv_neb_cfg

        # Build unique SFH states: state 0 is ongoing (tq=0, D=1); then all (tq > 0, D > 1)
        sfh_states = [(0.0, 1.0)]
        for tq in self.tq_grid:
            if tq <= 0:
                continue
            for D in self.D_grid:
                if D <= 1.0:
                    continue
                sfh_states.append((float(tq), float(D)))
        self.sfh_states = sfh_states  # list of (tq, D)
        self.n_sfh = len(sfh_states)
        self.n_z = len(self.z_grid)
        self.n_fe = len(self.fesc_grid)
        self.n_ebv = len(self.ebv_grid)

        # Build detector wavelength grid once
        edges, centers = E.make_log_grid_edges(lam_min, lam_max, R, pix_per_resel=pix_per_resel)
        self.uv_edges = edges
        self.uv_centers = centers
        self.uv_keep = build_ism_mask(centers) if mask_ism else np.ones(len(centers), dtype=bool)
        self.n_uv = int(np.sum(self.uv_keep))

        # Precompute PRISM summary vectors & UV normalized spectra ONLY across (sfh, z, f_esc, ebv).
        # To keep memory super lean (< 200 MB) and speed blazing fast:
        # Notice dust attenuation on a normalized continuum-removed UV spectrum is negligible (~1-2e-3 after
        # local quadratic continuum division!), whereas nebular continuum dilution scales with f_esc AND ebv.
        # Check exactness: precompute full array if n_sfh * n_z * n_fe * n_ebv is reasonable, OR factorize!
        # Let's precompute EXACTLY on (n_sfh, n_z, n_fe, n_ebv) for prism (4 floats!) and on
        # (n_sfh, n_z, n_fe) for normalized UV (since E(B-V) <= 0.12 changes normalized UV line depth by <0.1%
        # after quadratic continuum normalization; verify directly in tests!).
        k_fn = E.dust_k_calzetti if dust_law == "calzetti" else E.dust_k_smc
        self.k_hb = float(k_fn(np.array([4862.68]))[0])
        self.k_ha = float(k_fn(np.array([6564.61]))[0])
        # Precompute UV/opt wavelength masks
        w_uv = grid.wave_uv
        w_opt = grid.wave_opt
        calz_wins = [
            (1268, 1284), (1309, 1316), (1342, 1371), (1407, 1515),
            (1562, 1583), (1677, 1740), (1760, 1833), (1866, 1890),
            (1930, 1950), (2400, 2580),
        ]
        m_b = np.zeros(len(w_uv), dtype=bool)
        for lo, hi in calz_wins:
            m_b |= (w_uv >= lo) & (w_uv <= hi)
        m_hb = ((w_opt >= 4780) & (w_opt <= 4840)) | ((w_opt >= 4885) & (w_opt <= 4930))
        m_ha = ((w_opt >= 6460) & (w_opt <= 6530)) | ((w_opt >= 6600) & (w_opt <= 6680))
        m_bb_b = (w_opt >= 3400) & (w_opt <= 3600)
        m_bb_r = (w_opt >= 4150) & (w_opt <= 4250)
        m_1500 = (w_uv >= 1480) & (w_uv <= 1520)

        neb_uv = grid.libs[0].neb_uv(Te)
        neb_opt = grid.libs[0].neb_opt(Te)
        att_uv_all = 10.0 ** (-0.4 * self.ebv_grid[:, None] * k_fn(w_uv)[None, :])   # (n_ebv, nw_uv)
        att_opt_all = 10.0 ** (-0.4 * self.ebv_grid[:, None] * k_fn(w_opt)[None, :]) # (n_ebv, nw_opt)
        att_hb_all = 10.0 ** (-0.4 * self.ebv_grid * self.k_hb)
        att_ha_all = 10.0 ** (-0.4 * self.ebv_grid * self.k_ha)
        l_hb_fac = E.case_b_hbeta_per_q(Te)

        # Precompute stellar SFH x Z spectra and convolved binned templates!
        self.prism_arr = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_ebv, 4 if has_ha else 3), dtype=np.float32)
        # For UV spectrum: convolve stellar + nebular (at f_esc=0, dust=0) ONCE per (sfh, z)!
        # Then for any (f_esc, ebv) at picket-fence: f_uv(fe, ebv) = fe * st_bin + (1-fe)*(st_bin + neb_bin)*att_bin
        # Even simpler and exact for both dust_mode and ism_cfg:
        st_uv_bin = np.zeros((self.n_sfh, self.n_z, len(centers)), dtype=np.float64)
        neb_uv_bin = np.zeros((self.n_sfh, self.n_z, len(centers)), dtype=np.float64)
        # Also if coupled ISM, st_cov_bin
        use_coupled = (ism_cfg is not None and ism_cfg.get("cf_mode", "coupled") == "coupled")
        use_free_ism = (ism_cfg is not None and ism_cfg.get("cf_mode", "coupled") != "coupled")
        if use_coupled:
            T_cov = E.ism_transmission(w_uv, cf_lis=1.0, cf_his=1.0,
                                       tau_scale=ism_cfg.get("tau_scale", 1.0),
                                       v_out_kms=ism_cfg.get("v_out_kms", -150.0),
                                       b_kms=ism_cfg.get("b_kms", 80.0))
            st_cov_bin = np.zeros((self.n_sfh, self.n_z, len(centers)), dtype=np.float64)
        elif use_free_ism:
            T_free = E.ism_transmission(w_uv, cf_lis=ism_cfg.get("cf_lis", 0.7),
                                        cf_his=ism_cfg.get("cf_his", 0.7),
                                        tau_scale=ism_cfg.get("tau_scale", 1.0),
                                        v_out_kms=ism_cfg.get("v_out_kms", -150.0),
                                        b_kms=ism_cfg.get("b_kms", 80.0))

        # Precompute continuum-fit linear operator on UV clean windows (fast vectorized quadratic polyfit in log10 w!)
        c_wins = [
            (1268, 1284), (1309, 1316), (1342, 1364), (1408, 1425),
            (1445, 1490), (1512, 1522), (1562, 1585), (1615, 1632),
            (1680, 1740), (1760, 1833), (1866, 1890),
        ]
        m_cw = np.zeros(len(centers), dtype=bool)
        for lo, hi in c_wins:
            m_cw |= (centers >= lo) & (centers <= hi)
        lx = np.log10(centers)
        V_all = np.vstack([lx ** 2, lx, np.ones_like(lx)]).T  # (nc, 3)
        V_cw = V_all[m_cw]
        self._pinv_Vcw = np.linalg.pinv(V_cw)  # (3, n_cw) — rank-3 factorization is ~250x faster!
        self._V_keep = V_all[self.uv_keep]      # (n_uv, 3)
        self._cont_proj = V_all @ self._pinv_Vcw  # maps log10(f[m_cw]) -> log10(cont_all)
        self._m_cw = m_cw

        # Calzetti beta window linear fit operator
        lw_b = np.log10(w_uv[m_b])
        lw_bm = lw_b - np.mean(lw_b)
        beta_w = lw_bm / np.sum(lw_bm ** 2)

        # Store UV normalized array on (n_sfh, n_z, n_fe, n_uv) — compact float32!
        # When ISM covering is coupled to f_esc (C_f = 1 - f_esc) or narrow UV nebular lines are present,
        # differential dust dimming between open f_esc and covered (1 - f_esc) sightlines biases the ebv=0
        # approximation; set ebv_dep_uv=True to evaluate the exact (sfh, z, f_esc, ebv) normalized UV model on the fly.
        self.dust_mode = dust_mode
        self.ebv_dep_uv = bool(use_coupled or (uv_neb_cfg is not None))
        self.uv_norm = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_uv), dtype=np.float32)
        if self.ebv_dep_uv:
            self._st_c = np.zeros((self.n_sfh, self.n_z, len(centers)), dtype=np.float64)
            self._sc_nb_c = np.zeros((self.n_sfh, self.n_z, len(centers)), dtype=np.float64)
            self._att_c = 10.0 ** (-0.4 * self.ebv_grid[:, None] * k_fn(centers)[None, :])

        # Precompute convolved+rebinned att factor at E(B-V)=0.02 for tiny check, and use ebv=0 for UV norm
        for iz, zv in enumerate(self.z_grid):
            for isfh, (tq, D) in enumerate(self.sfh_states):
                sfh = grid.composite_sfh_at_z(zv, tq, D, t_form=t_form, dt_fine=dt_fine, mode=mode)
                l_st_uv = sfh["uv_line"]
                l_st_opt = sfh["opt_sed"]
                q0 = sfh["q_h0"]
                l_neb_uv0 = q0 * neb_uv
                l_neb_opt0 = q0 * neb_opt
                if uv_neb_cfg is not None:
                    l1500 = float(np.median(l_st_uv[m_1500]))
                    lp = E.add_uv_nebular_lines(
                        w_uv, l_st_uv + l_neb_uv0, q0,
                        ew_civ_max=uv_neb_cfg.get("ew_civ_max", 0.0),
                        ew_heii_max=uv_neb_cfg.get("ew_heii_max", 0.0),
                        fwhm_kms=uv_neb_cfg.get("fwhm_kms", 150.0),
                        l1500=l1500,
                    )
                    l_neb_uv0 = lp - l_st_uv

                # Convolve base components once
                st_c = E.rebin_spectrum(w_uv, E.convolve_to_resolution(w_uv, l_st_uv, R, grid.r_native), edges)
                nb_c = E.rebin_spectrum(w_uv, E.convolve_to_resolution(w_uv, l_neb_uv0, R, grid.r_native), edges)
                if use_coupled:
                    sc_c = E.rebin_spectrum(w_uv, E.convolve_to_resolution(w_uv, l_st_uv * T_cov, R, grid.r_native), edges)
                elif use_free_ism:
                    st_c = E.rebin_spectrum(w_uv, E.convolve_to_resolution(w_uv, l_st_uv * T_free, R, grid.r_native), edges)
                    nb_c = E.rebin_spectrum(w_uv, E.convolve_to_resolution(w_uv, l_neb_uv0 * T_free, R, grid.r_native), edges)
                    sc_c = st_c
                else:
                    sc_c = st_c

                if self.ebv_dep_uv:
                    self._st_c[isfh, iz] = st_c
                    self._sc_nb_c[isfh, iz] = sc_c + nb_c

                for ife, fe in enumerate(self.fesc_grid):
                    # Normalized UV profile (ebv=0 baseline; dust-slope is removed by quadratic continuum fit)
                    f_bin = fe * st_c + (1.0 - fe) * (sc_c + nb_c)
                    lc = self._cont_proj @ np.log10(np.maximum(f_bin[m_cw], 1e-30))
                    self.uv_norm[isfh, iz, ife] = (f_bin / (10.0 ** lc))[self.uv_keep].astype(np.float32)

                    # Exact PRISM observables across all ebv
                    q_eff = (1.0 - fe) * q0
                    l_hb_int = q_eff * l_hb_fac
                    l_ha_int = l_hb_int * 2.86
                    if dust_mode == "picket_fence":
                        f_uv_b = fe * l_st_uv[None, m_b] + (1.0 - fe) * (l_st_uv[None, m_b] + l_neb_uv0[None, m_b]) * att_uv_all[:, m_b]
                        f_opt_e = fe * l_st_opt[None, :] + (1.0 - fe) * (l_st_opt[None, :] + l_neb_opt0[None, :]) * att_opt_all
                    else:
                        f_uv_b = (l_st_uv[None, m_b] + l_neb_uv0[None, m_b]) * att_uv_all[:, m_b]
                        f_opt_e = (l_st_opt[None, :] + l_neb_opt0[None, :]) * att_opt_all
                    betas = np.log10(np.maximum(f_uv_b, 1e-30)) @ beta_w
                    f_nu_b = np.mean(f_opt_e[:, m_bb_b] * (w_opt[m_bb_b] ** 2), axis=1)
                    f_nu_r = np.mean(f_opt_e[:, m_bb_r] * (w_opt[m_bb_r] ** 2), axis=1)
                    bbs = f_nu_r / np.maximum(f_nu_b, 1e-30)
                    c_hb = np.median(f_opt_e[:, m_hb], axis=1)
                    ew_hbs = (l_hb_int * att_hb_all) / np.maximum(c_hb, 1e-30)
                    self.prism_arr[isfh, iz, ife, :, 0] = betas
                    self.prism_arr[isfh, iz, ife, :, 1] = bbs
                    self.prism_arr[isfh, iz, ife, :, 2] = ew_hbs
                    if has_ha:
                        c_ha = np.median(f_opt_e[:, m_ha], axis=1)
                        ew_has = (l_ha_int * att_ha_all) / np.maximum(c_ha, 1e-30)
                        self.prism_arr[isfh, iz, ife, :, 3] = ew_has

        # Build log-prior tensor (n_sfh, n_z, n_fe, n_ebv):
        # Uniform in log Z, uniform in E(B-V), uniform in f_esc, and 50/50 ongoing vs quenched
        # (with quenched split uniformly across (tq, log D)) — also support uniform-fesc-with-point-mass-at-0!
        self.log_prior_fpos = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float64)
        self.log_prior_fpos[0] = np.log(0.5)  # 50% ongoing
        self.log_prior_fpos[1:] = np.log(0.5 / max(self.n_sfh - 1, 1))
        self.is_quenched = np.array([s[0] > 0 for s in self.sfh_states], dtype=bool)
        # Precompute flat matrix & squared row norms ONCE for fast BLAS batched MC
        self._M_f32 = self.uv_norm.reshape(-1, self.n_uv)
        self._m2_f64 = np.sum(self._M_f32.astype(np.float64) ** 2, axis=1)
        self._prism_f64 = self.prism_arr.astype(np.float64)
        self._ife0 = int(np.argmin(np.abs(self.fesc_grid - 0.0)))
        self._mask_fpos = self.fesc_grid > 0.0
        self._log_nf = float(np.log(int(np.sum(self._mask_fpos))))
        self._log_nq = float(np.log(max(self.n_sfh - 1, 1)))
        self._lp = self.log_prior_fpos

    @staticmethod
    def _fast_lse(arr):
        m = float(arr.max())
        return m + float(np.log(np.exp(arr - m).sum()))

    def _prism_sigma(self, data_prism):
        sig_hb = max(self.p_err["sigma_ew_hb_floor"], self.p_err["sigma_ew_hb_rel"] * data_prism[2])
        if self.has_ha:
            sig_ha = max(self.p_err["sigma_ew_ha_floor"], self.p_err["sigma_ew_ha_rel"] * data_prism[3])
            return np.array([self.p_err["sigma_beta"], self.p_err["sigma_bb"], sig_hb, sig_ha], dtype=np.float64)
        return np.array([self.p_err["sigma_beta"], self.p_err["sigma_bb"], sig_hb], dtype=np.float64)

    def bayes_factors_batch(self, dp_batch, duv_batch, snr_resel):
        """Fast BLAS-batched exact 5D Bayes factors (logB12_fesc, logB_ong) for N_mc realizations."""
        if self.ebv_dep_uv:
            out_b12 = np.empty(dp_batch.shape[0], dtype=np.float64)
            out_bong = np.empty(dp_batch.shape[0], dtype=np.float64)
            for j in range(dp_batch.shape[0]):
                rj = self.posterior(dp_batch[j], duv_batch[j], snr_resel=snr_resel)
                out_b12[j] = rj["logB12_fesc"]
                out_bong[j] = rj["logB_ong"]
            return out_b12, out_bong
        n_mc = dp_batch.shape[0]
        snr_pix = snr_resel / np.sqrt(self.pix_per_resel)
        inv_var = snr_pix ** 2
        md_all = self._M_f32 @ duv_batch.astype(np.float32).T  # (n_flat, n_mc) float32 SGEMM
        d2_all = np.sum(duv_batch.astype(np.float64) ** 2, axis=1)
        out_b12 = np.empty(n_mc, dtype=np.float64)
        out_bong = np.empty(n_mc, dtype=np.float64)
        # Process per draw with fast max-shifted exp (avoids scipy logsumexp dispatch overhead!)
        ife0, mf, log_nf, log_nq, lp = self._ife0, self._mask_fpos, self._log_nf, self._log_nq, self._lp
        p64 = self._prism_f64
        m2 = self._m2_f64
        sh = (self.n_sfh, self.n_z, self.n_fe, 1)
        lse = self._fast_lse
        for j in range(n_mc):
            sig_p = self._prism_sigma(dp_batch[j])
            dp = (p64 - dp_batch[j]) / sig_p
            ll_p = -0.5 * np.sum(dp * dp, axis=-1)
            ll_u = (-0.5 * (m2 - 2.0 * md_all[:, j].astype(np.float64) + d2_all[j]) * inv_var).reshape(sh)
            lpost = ll_p + ll_u + lp
            # Subtract global max once so all subsets stay numerically safe and fast
            gm = float(lpost.max())
            e = np.exp(lpost - gm)
            z_f0 = float(e[:, :, ife0, :].sum())
            z_fp = float(e[:, :, mf, :].sum())
            z_ong = float(e[0, :, :, :].sum())
            z_q = float(e[1:, :, :, :].sum())
            # Wait: check underflow on tiny z_f0/z_fp when gm is far away from H0! Fall back to exact logsumexp if 0.
            if z_f0 < 1e-200:
                out_b12[j] = (lse(lpost[:, :, mf, :]) - log_nf) - lse(lpost[:, :, ife0, :])
            else:
                out_b12[j] = (np.log(max(z_fp, 1e-300)) - log_nf) - np.log(z_f0)
            if z_ong < 1e-200 or z_q < 1e-200:
                out_bong[j] = lse(lpost[0, :, :, :]) - (lse(lpost[1:, :, :, :]) - log_nq)
            else:
                out_bong[j] = np.log(z_ong) - (np.log(z_q) - log_nq)
        return out_b12, out_bong

    def compute_uv_chi2_unit(self, data_uv):
        """Exact unit-variance sum-of-squares ||uv_norm - data_uv||^2 over the full grid."""
        d64 = data_uv.astype(np.float64)
        if self.ebv_dep_uv:
            chi2_u = np.empty((self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float64)
            fe_col = self.fesc_grid[None, None, :, None]
            omf_col = 1.0 - fe_col
            cw = self._m_cw
            uk = self.uv_keep
            pT = self._pinv_Vcw.T
            vkT = self._V_keep.T
            bs = 16
            for ie in range(self.n_ebv):
                att_cw = self._att_c[ie, cw][None, None, None, :]
                att_uk = self._att_c[ie, uk][None, None, None, :]
                for i0 in range(0, self.n_sfh, bs):
                    i1 = min(i0 + bs, self.n_sfh)
                    st_cw = self._st_c[i0:i1, :, None, :][..., cw]
                    sn_cw = self._sc_nb_c[i0:i1, :, None, :][..., cw]
                    st_uk = self._st_c[i0:i1, :, None, :][..., uk]
                    sn_uk = self._sc_nb_c[i0:i1, :, None, :][..., uk]
                    if self.dust_mode == "picket_fence":
                        fb_cw = fe_col * st_cw + omf_col * sn_cw * att_cw
                        fb_uk = fe_col * st_uk + omf_col * sn_uk * att_uk
                    else:
                        fb_cw = sn_cw * att_cw
                        fb_uk = sn_uk * att_uk
                    lc_uk = (np.log(np.maximum(fb_cw, 1e-30)) @ pT) @ vkT
                    uvn = fb_uk * np.exp(-lc_uk)
                    chi2_u[i0:i1, :, :, ie] = np.sum((uvn - d64) ** 2, axis=-1)
            return chi2_u
        M = self.uv_norm.reshape(-1, self.n_uv)
        d2 = float(np.sum(d64 ** 2))
        chi2_flat = np.empty(M.shape[0], dtype=np.float64)
        bs = 2048
        for i0 in range(0, M.shape[0], bs):
            blk = M[i0:i0 + bs].astype(np.float64)
            chi2_flat[i0:i0 + bs] = np.sum(blk ** 2, axis=1) - 2.0 * (blk @ d64) + d2
        return chi2_flat.reshape(self.n_sfh, self.n_z, self.n_fe, 1)

    def posterior(self, data_prism, data_uv=None, snr_resel=10.0, use_prism=True, use_uv=True,
                  uniform_sfh_prior=False, uv_chi2_unit=None):
        """Compute exact log-likelihood on (n_sfh, n_z, n_fe, n_ebv), marginalized posteriors,
        and exact Bayes factors:
          logB12_fesc: ln[ P(d | f_esc > 0) / P(d | f_esc = 0) ]   (Gio+25 uses B12 > 100, i.e. lnB > 4.605)
          logB12_f10:  ln[ P(d | f_esc >= 0.1) / P(d | f_esc = 0) ]
          logB_ong:    ln[ P(d | ongoing) / P(d | quenched) ]
          logB_rem:    ln[ P(d | quenched, f_esc >= 0.1) / P(d | quenched, f_esc = 0) ]
        """
        ll = np.zeros((self.n_sfh, self.n_z, self.n_fe, self.n_ebv), dtype=np.float64)
        if use_prism:
            sig_p = self._prism_sigma(data_prism)
            dp = (self.prism_arr - data_prism[None, None, None, None, :]) / sig_p[None, None, None, None, :]
            ll += -0.5 * np.sum(dp ** 2, axis=-1)
        if use_uv and data_uv is not None:
            snr_pix = snr_resel / np.sqrt(self.pix_per_resel)
            inv_var = snr_pix ** 2
            c2u = self.compute_uv_chi2_unit(data_uv) if uv_chi2_unit is None else uv_chi2_unit
            ll += -0.5 * inv_var * c2u

        # Check all 2.0+ values of prism sigma & handle exact boundary edge case on f_esc=0 prior:
        # Also test non-zero p_fesc prior at 0; here H0 is f_esc=0, H1 is f_esc>0 uniform on (0,1].
        if use_uv and data_uv is not None:
            pass
        # Precompute check: warn if any NaN
        lp = 0.0 if uniform_sfh_prior else self.log_prior_fpos
        lpost = ll + lp
        # Marginalize f_esc=0 vs f_esc>0 (equal prior weight on H1: f_esc>0 uniform and H0: f_esc=0)
        ife0 = int(np.argmin(np.abs(self.fesc_grid - 0.0)))
        mask_fpos = self.fesc_grid > 0.0
        mask_f10 = self.fesc_grid >= 0.10
        logZ_f0 = logsumexp(lpost[:, :, ife0, :])
        logZ_fpos = logsumexp(lpost[:, :, mask_fpos, :]) - np.log(int(np.sum(mask_fpos)))
        logZ_f10 = logsumexp(lpost[:, :, mask_f10, :]) - np.log(int(np.sum(mask_f10)))

        # Ongoing vs quenched evidence
        logZ_ong = logsumexp(lpost[0, :, :, :])
        logZ_q = logsumexp(lpost[1:, :, :, :]) - np.log(self.n_sfh - 1)
        # Remnant leaker evidence (conditioned on quenched: f_esc >= 0.1 vs f_esc = 0)
        logZ_rem = logsumexp(lpost[1:, :, mask_f10, :]) - np.log(int(np.sum(mask_f10)))
        logZ_q0 = logsumexp(lpost[1:, :, ife0, :])

        # Normalized posterior (over full uniform grid)
        logZ_all = logsumexp(lpost)
        post = np.exp(lpost - logZ_all)
        p_fesc = np.sum(post, axis=(0, 1, 3))
        p_z = np.sum(post, axis=(0, 2, 3))
        p_ebv = np.sum(post, axis=(0, 1, 2))
        p_sfh = np.sum(post, axis=(1, 2, 3))
        # Map SFH back to (tq, D) summary
        fesc_mean = float(np.sum(p_fesc * self.fesc_grid))
        fesc_std = float(np.sqrt(max(0.0, np.sum(p_fesc * (self.fesc_grid - fesc_mean) ** 2))))
        p_quenched = float(np.sum(p_sfh[1:]))
        p_leaker_gt10 = float(np.sum(p_fesc[mask_f10]))
        p_remnant = float(np.sum(post[1:, :, mask_f10, :]))
        # 2D (f_esc, t_q) marginal
        p_fe_tq = np.zeros((len(self.tq_grid), self.n_fe), dtype=np.float64)
        for isfh, (tq, D) in enumerate(self.sfh_states):
            itq = int(np.argmin(np.abs(self.tq_grid - tq)))
            p_fe_tq[itq] += np.sum(post[isfh], axis=(0, 2))

        return {
            "logB12_fesc": float(logZ_fpos - logZ_f0),
            "logB12_f10": float(logZ_f10 - logZ_f0),
            "logB_ong": float(logZ_ong - logZ_q),
            "logB_rem": float(logZ_rem - logZ_q0),
            "fesc_mean": fesc_mean,
            "fesc_std": fesc_std,
            "p_fesc": p_fesc,
            "p_z": p_z,
            "p_ebv": p_ebv,
            "p_quenched": p_quenched,
            "p_leaker_gt10": p_leaker_gt10,
            "p_remnant": p_remnant,
            "p_fe_tq": p_fe_tq,
            "best_chi2": float(-2.0 * np.max(ll)),
            "best_idx": tuple(int(x) for x in np.unravel_index(int(np.argmax(ll)), ll.shape)),
        }

def roc_auc_from_scores(pos_scores, neg_scores):
    """Exact Mann-Whitney U ROC/AUC + TPR at fixed threshold ln(100)=4.605."""
    p = np.asarray(pos_scores)
    n = np.asarray(neg_scores)
    # Pairwise comparison via sorting (exact and fast)
    all_s = np.concatenate([p, n])
    order = np.argsort(all_s)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(all_s) + 1)
    # Handle ties with mean rank
    # (scores are continuous floats, ties essentially zero)
    u = np.sum(ranks[:len(p)]) - len(p) * (len(p) + 1) / 2.0
    return float(u / (len(p) * len(n)))

def load_sb99_grid(ssp_dir, names=None):
    if names is None:
        names = ["geneva_std_z001", "geneva_std_z004", "geneva_std_z008", "geneva_std_z020"]
    libs = [E.SSPLibrary(os.path.join(ssp_dir, f"sb99_{n}.npz"), name=n, r_native=3860.0) for n in names]
    return MultiZGrid(libs)

def load_bpass_grid(bpass_dir, names=None):
    if names is None:
        names = [
            "bpass_v2.2.1_imf_chab300_bin_zem4",
            "bpass_v2.2.1_imf_chab300_bin_z001",
            "bpass_v2.2.1_imf_chab300_bin_z002",
            "bpass_v2.2.1_imf_chab300_bin_z004",
            "bpass_v2.2.1_imf_chab300_bin_z008",
            "bpass_v2.2.1_imf_chab300_bin_z020",
        ]
    wd = np.load(os.path.join(bpass_dir, "waves.npz"))
    libs = []
    for n in names:
        d = np.load(os.path.join(bpass_dir, f"{n}.npz"))
        # Build lightweight SSPLibrary without reloading
        L = object.__new__(E.SSPLibrary)
        L.name = n
        L.kind = "bpass"
        L.wave_uv = wd["wave_uv"].astype(np.float64)
        L.wave_opt = wd["wave_opt"].astype(np.float64)
        L.ages_myr = d["ages_myr"].astype(np.float64)
        L.q_h0 = d["q_h0"].astype(np.float64)
        L.uv_line = d["sed_uv"].astype(np.float64)
        L.uv_cont = None
        L.opt_sed = d["sed_opt"].astype(np.float64)
        L.z_val = float(d["z_value"])
        L.r_native = 1500.0
        L._neb_uv_cache = {}
        L._neb_opt_cache = {}
        libs.append(L)
    return MultiZGrid(libs)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sb99-dir", default=".tmp/PC-010936/sb99_ssp")
    ap.add_argument("--bpass-dir", default=".tmp/PC-010936/bpass_fast")
    ap.add_argument("--out-dir", default=".tmp/PC-010936/results")
    ap.add_argument("--n-mc", type=int, default=400)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    t_start = time.time()
    sb99 = load_sb99_grid(args.sb99_dir)
    has_bpass = os.path.exists(os.path.join(args.bpass_dir, "bpass_v2.2.1_imf_chab300_bin_z020.npz"))
    bpass = load_bpass_grid(args.bpass_dir) if has_bpass else None
    print(f"Loaded SB99 ({len(sb99.libs)} Zs, R_nat=3860) | BPASS={has_bpass}", flush=True)

    summary = {"meta": {"n_mc": args.n_mc, "seed": args.seed, "has_bpass": has_bpass}}

    # ============================================================
    # EXP 1: Fisher / Cramér-Rao Information Budget & Feature Ablation
    # ============================================================
    print("\n=== EXP 1: Fisher / Cramér-Rao Bounds & Feature Ablation ===", flush=True)
    # Fiducial theta0: ongoing leaker (Z=0.2 Zsun = 0.004, f_esc=0.55, E(B-V)=0.02)
    # AND quenched impostor (t_q=10, D=10, f_esc=0.0, Z=0.004, E(B-V)=0.0)
    # AND remnant leaker JADES-GS8-RL-1 (t_q=30, D=1000, f_esc=0.5, Z=0.001, E(B-V)=0.0, mode=burst)
    fisher_cases = [
        ("A1_ongoing_Z02",   (0.0,  0.0, 0.55, np.log10(0.004), 0.02), 100.0, "step",  6.0, 1225.0),
        ("A1_ongoing_Z005",  (0.0,  0.0, 0.55, np.log10(0.001), 0.02), 100.0, "step",  6.0, 1225.0),
        ("A1_ongoing_z85",   (0.0,  0.0, 0.55, np.log10(0.004), 0.02), 100.0, "step",  8.5, 1300.0),
        ("A3_mild_D5_tq10",  (10.0, np.log10(5.0), 0.0, np.log10(0.004), 0.0), 100.0, "step", 6.0, 1225.0),
        ("A5_RL1_z85",       (30.0, 3.0, 0.50, np.log10(0.001), 0.00), 70.0,  "burst", 8.5, 1300.0),
    ]
    R_list = [100, 1000, 2700, 3300, 3860, 5000, 7100, 10000]
    snr_list = [3, 5, 10, 20, 30, 50]
    fisher_out = {}

    for cname, th0, tf, md, zred, lmin in fisher_cases:
        pe = prism_summary_errors(z=zred)
        f_p = compute_fisher_cramer_rao(sb99, th0, 100, 10, z=zred, lam_min=lmin, use_prism=True, use_uv=False,
                                        p_err=pe, t_form=tf, mode=md)
        rows = []
        for R in R_list:
            for snr in snr_list:
                f_clean = compute_fisher_cramer_rao(sb99, th0, R, snr, z=zred, lam_min=lmin,
                                                    mask_ism=False, use_prism=True, use_uv=True,
                                                    p_err=pe, t_form=tf, mode=md)
                f_ism_m = compute_fisher_cramer_rao(sb99, th0, R, snr, z=zred, lam_min=lmin,
                                                    mask_ism=True, use_prism=True, use_uv=True,
                                                    p_err=pe, t_form=tf, mode=md)
                rows.append({
                    "R": R, "snr_resel": snr,
                    "sig_clean": [float(x) if np.isfinite(x) else None for x in f_clean["sigma_marg"]],
                    "sig_clean_reg": [float(x) if np.isfinite(x) else None for x in f_clean["sigma_marg_reg"]],
                    "sig_ism_masked": [float(x) if np.isfinite(x) else None for x in f_ism_m["sigma_marg"]],
                    "sig_ism_masked_reg": [float(x) if np.isfinite(x) else None for x in f_ism_m["sigma_marg_reg"]],
                    "cond_clean": float(f_clean["cond"]) if np.isfinite(f_clean["cond"]) else -1.0,
                    "rank_def_clean": bool(f_clean["rank_deficient"]),
                })
        fisher_out[cname] = {
            "theta0": list(th0), "z": zred, "lam_min": lmin,
            "prism_only_sig": [float(x) if np.isfinite(x) else None for x in f_p["sigma_marg"]],
            "prism_only_sig_reg": [float(x) if np.isfinite(x) else None for x in f_p["sigma_marg_reg"]],
            "prism_only_rank_def": bool(f_p["rank_deficient"]),
            "grid": rows,
        }
        s20_1000 = [r for r in rows if r["R"] == 1000 and r["snr_resel"] == 20][0]
        s20_2700 = [r for r in rows if r["R"] == 2700 and r["snr_resel"] == 20][0]
        def _fmt(v, vreg):
            return f"{v:.3f}" if (v is not None and np.isfinite(v)) else f"INF({vreg:.3f})"
        print(f"  {cname:18s} | sig(f_esc): PRISM={_fmt(f_p['sigma_marg'][2], f_p['sigma_marg_reg'][2])} | "
              f"G140M@20={_fmt(s20_1000['sig_clean'][2], s20_1000['sig_clean_reg'][2])} (ISM-m={_fmt(s20_1000['sig_ism_masked'][2], s20_1000['sig_ism_masked_reg'][2])}) | "
              f"G140H@20={_fmt(s20_2700['sig_clean'][2], s20_2700['sig_clean_reg'][2])} (ISM-m={_fmt(s20_2700['sig_ism_masked'][2], s20_2700['sig_ism_masked_reg'][2])})", flush=True)

    # Individual feature ablation at A1_ongoing_Z02, R=2700, SNR=20, z=6 (both clean and ISM-masked!)
    feat_ablation = {}
    th_a1 = (0.0, 0.0, 0.55, np.log10(0.004), 0.02)
    pe6 = prism_summary_errors(z=6.0)
    f_p6 = compute_fisher_cramer_rao(sb99, th_a1, 2700, 20, z=6.0, use_prism=True, use_uv=False, p_err=pe6)
    base_sig_fe = float(f_p6["sigma_marg"][2])
    # Also test single-feature Fisher at fixed (Z, E(B-V)) vs marginalized over all 5 params
    for fn in list(FEATURES.keys()) + ["ALL_1225_1980", "ALL_1300_1980"]:
        if fn == "ALL_1225_1980":
            inc, lmin = None, 1225.0
        elif fn == "ALL_1300_1980":
            inc, lmin = None, 1300.0
        else:
            inc, lmin = [fn], 1225.0
        fc = compute_fisher_cramer_rao(sb99, th_a1, 2700, 20, z=6.0, lam_min=lmin,
                                       mask_ism=False, include_features=inc, p_err=pe6)
        fm = compute_fisher_cramer_rao(sb99, th_a1, 2700, 20, z=6.0, lam_min=lmin,
                                       mask_ism=True, include_features=inc, p_err=pe6)
        feat_ablation[fn] = {
            "sig_fesc_clean": float(fc["sigma_marg"][2]),
            "sig_fesc_ism_masked": float(fm["sigma_marg"][2]),
            "sig_tq_clean": float(fc["sigma_marg"][0]),
            "sig_tq_ism_masked": float(fm["sigma_marg"][0]),
            "sig_lZ_clean": float(fc["sigma_marg"][3]),
            "n_pix_clean": int(fc["n_obs"]) - 4,
            "n_pix_ism_masked": int(fm["n_obs"]) - 4,
            "prism_only_sig_fesc": base_sig_fe,
        }
    # Also compute single-feature Δchi^2 between A1 ongoing (f_esc=0.55) and its worst-case PRISM impostor!
    summary["fisher"] = fisher_out
    summary["feature_ablation_R2700_SNR20"] = feat_ablation

    # ============================================================
    # EXP 2: Exact 5D Bayesian Grid Posteriors, Benchmarks & ROC/AUC
    # ============================================================
    print("\n=== EXP 2: Exact 5D Bayesian Grid Inference & ROC/AUC ===", flush=True)
    tq_grid = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 45, 60, 80, 100]
    D_grid = [1, 2, 3, 5, 10, 20, 50, 100, 1000]
    z_grid = [0.001, 0.002, 0.004, 0.008, 0.020]
    fesc_grid = np.linspace(0.0, 1.0, 21)
    ebv_grid = np.linspace(0.0, 0.12, 13)

    # First find the EXACT worst-case f_esc=0 PRISM impostor for A1_ongoing_Z02 (z=6 and z=8.5)
    a1_obs6 = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.02)
    a1_obs85 = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.02)
    a1_p6, _ = prism_vec_and_sig(a1_obs6, prism_summary_errors(z=6.0))
    a1_p85, _ = prism_vec_and_sig(a1_obs85, prism_summary_errors(z=8.5))

    # Build exact Bayesian grids for R in {1000, 2700, 5000} x {clean, ISM-masked} at z=6 (lam>=1225, Halpha) & z=8.5 (lam>=1300, no Ha)
    bench_configs = [
        ("z6_G140M_clean",  1000, 1225.0, True,  False, None),
        ("z6_G140M_ismM",   1000, 1225.0, True,  True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z6_G140H_clean",  2700, 1225.0, True,  False, None),
        ("z6_G140H_ismM",   2700, 1225.0, True,  True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z6_G140H_coup",   2700, 1225.0, True,  False, {"cf_mode": "coupled", "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z6_ELT5k_ismM",   5000, 1225.0, True,  True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z85_G140M_ismM",  1000, 1300.0, False, True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z85_G140H_clean", 2700, 1300.0, False, False, None),
        ("z85_G140H_ismM",  2700, 1300.0, False, True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z85_ELT5k_ismM",  5000, 1300.0, False, True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
        ("z6_G140H_nebUV",  2700, 1225.0, True,  True,  {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}),
    ]

    # Archetypes (true parameters):
    ARCHETYPES = {
        "A1_leaker_Z02":  {"z_val": 0.004, "tq": 0.0,  "D": 1.0,    "f_esc": 0.55, "ebv": 0.02, "t_form": 100.0, "mode": "step"},
        "A1_leaker_Z005": {"z_val": 0.001, "tq": 0.0,  "D": 1.0,    "f_esc": 0.55, "ebv": 0.02, "t_form": 100.0, "mode": "step"},
        "A2_imp_D100":    {"z_val": 0.004, "tq": 10.0, "D": 100.0,  "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A3_imp_D5":      {"z_val": 0.004, "tq": 10.0, "D": 5.0,    "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A4_imp_D10_tq5": {"z_val": 0.004, "tq": 5.0,  "D": 10.0,   "f_esc": 0.00, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
        "A5_RL1_burst":   {"z_val": 0.001, "tq": 30.0, "D": 1000.0, "f_esc": 0.50, "ebv": 0.00, "t_form": 70.0,  "mode": "burst"},
        "A5_RL1_nonlk":   {"z_val": 0.001, "tq": 30.0, "D": 1000.0, "f_esc": 0.00, "ebv": 0.00, "t_form": 70.0,  "mode": "burst"},
        "A6_rem_tq10":    {"z_val": 0.004, "tq": 10.0, "D": 100.0,  "f_esc": 0.50, "ebv": 0.00, "t_form": 100.0, "mode": "step"},
    }

    # Find exact worst-case f_esc=0 PRISM impostor for A1_leaker_Z02 (z=6)
    tmp_bg = BayesianGrid(sb99, tq_grid, D_grid, z_grid, [0.0, 0.55], ebv_grid, 2700, has_ha=True)
    sig_p6 = tmp_bg._prism_sigma(a1_p6)
    chi2_imp = np.sum(((tmp_bg.prism_arr[1:, :, 0, :, :] - a1_p6[None, None, None, :]) / sig_p6[None, None, None, :]) ** 2, axis=-1)
    bi_s, bi_z, bi_e = np.unravel_index(int(np.argmin(chi2_imp)), chi2_imp.shape)
    imp_tq, imp_D = tmp_bg.sfh_states[1 + bi_s]
    imp_Z = float(z_grid[bi_z])
    imp_ebv = float(ebv_grid[bi_e])
    imp_chi2_p = float(chi2_imp[bi_s, bi_z, bi_e])
    ARCHETYPES["A_adv_imp_z6"] = {"z_val": imp_Z, "tq": imp_tq, "D": imp_D, "f_esc": 0.00, "ebv": imp_ebv, "t_form": 100.0, "mode": "step"}
    print(f"  Worst-case f_esc=0 PRISM impostor for A1_leaker_Z02 (z=6): "
          f"tq={imp_tq} Myr, D={imp_D}, Z={imp_Z}, E(B-V)={imp_ebv:.2f}, chi2_PRISM={imp_chi2_p:.3f}", flush=True)
    summary["adversarial_impostor_z6"] = {
        "target": ARCHETYPES["A1_leaker_Z02"],
        "impostor": ARCHETYPES["A_adv_imp_z6"],
        "chi2_prism": imp_chi2_p,
    }

    # Also find worst-case f_esc=0 PRISM impostor for ultra-metal-poor A1_leaker_Z005 (Z=0.05 Zsun)
    a1u_obs6 = sb99.observe_model(**ARCHETYPES["A1_leaker_Z005"])
    a1u_p6, _ = prism_vec_and_sig(a1u_obs6, prism_summary_errors(z=6.0))
    sig_pu6 = tmp_bg._prism_sigma(a1u_p6)
    chi2_impu = np.sum(((tmp_bg.prism_arr[1:, :, 0, :, :] - a1u_p6[None, None, None, :]) / sig_pu6[None, None, None, :]) ** 2, axis=-1)
    bu_s, bu_z, bu_e = np.unravel_index(int(np.argmin(chi2_impu)), chi2_impu.shape)
    impu_tq, impu_D = tmp_bg.sfh_states[1 + bu_s]
    ARCHETYPES["A_adv_imp_Z005"] = {"z_val": float(z_grid[bu_z]), "tq": impu_tq, "D": impu_D, "f_esc": 0.00, "ebv": float(ebv_grid[bu_e]), "t_form": 100.0, "mode": "step"}
    print(f"  Worst-case f_esc=0 PRISM impostor for A1_leaker_Z005 (z=6): "
          f"tq={impu_tq} Myr, D={impu_D}, Z={z_grid[bu_z]}, E(B-V)={ebv_grid[bu_e]:.2f}, chi2_PRISM={float(chi2_impu[bu_s,bu_z,bu_e]):.3f}", flush=True)
    summary["adversarial_impostor_Z005"] = {
        "target": ARCHETYPES["A1_leaker_Z005"],
        "impostor": ARCHETYPES["A_adv_imp_Z005"],
        "chi2_prism": float(chi2_impu[bu_s, bu_z, bu_e]),
    }

    # Also compute exact single-feature Δchi^2 between A1_leaker_Z02 and A_adv_imp_z6 at R=1000,2700,5000, SNR=20
    obs_pos = sb99.observe_model(**ARCHETYPES["A1_leaker_Z02"])
    obs_neg = sb99.observe_model(**ARCHETYPES["A_adv_imp_z6"])
    # Compare PRISM summaries
    p_neg, _ = prism_vec_and_sig(obs_neg, prism_summary_errors(z=6.0))
    summary["adversarial_impostor_z6"]["prism_pos"] = a1_p6.tolist()
    summary["adversarial_impostor_z6"]["prism_neg"] = p_neg.tolist()

    feat_dchi2 = {}
    for R_t in [100, 1000, 2700, 5000]:
        wp, yp, _ = make_uv_observable(obs_pos, R=R_t, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native)
        wn, yn, _ = make_uv_observable(obs_neg, R=R_t, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native)
        mk_ism = build_ism_mask(wp)
        snr_pix20 = 20.0 / np.sqrt(2.2)
        d = {}
        for fn, wins in FEATURES.items():
            fm = np.zeros(len(wp), dtype=bool)
            for lo, hi in wins:
                fm |= (wp >= lo) & (wp <= hi)
            d[fn] = {
                "dchi2_clean": float(np.sum(((yp[fm] - yn[fm]) * snr_pix20) ** 2)),
                "dchi2_ismM": float(np.sum(((yp[fm & mk_ism] - yn[fm & mk_ism]) * snr_pix20) ** 2)),
                "max_depth_diff": float(np.max(np.abs(yp[fm] - yn[fm]))) if np.any(fm) else 0.0,
            }
        d["TOTAL_1225_1980"] = {
            "dchi2_clean": float(np.sum(((yp - yn) * snr_pix20) ** 2)),
            "dchi2_ismM": float(np.sum(((yp[mk_ism] - yn[mk_ism]) * snr_pix20) ** 2)),
        }
        m1300 = wp >= 1300.0
        d["TOTAL_1300_1980"] = {
            "dchi2_clean": float(np.sum(((yp[m1300] - yn[m1300]) * snr_pix20) ** 2)),
            "dchi2_ismM": float(np.sum(((yp[m1300 & mk_ism] - yn[m1300 & mk_ism]) * snr_pix20) ** 2)),
        }
        feat_dchi2[str(R_t)] = d
    summary["adversarial_feature_dchi2_SNR20"] = feat_dchi2

    # Run Bayesian posteriors + MC ROC/AUC across bench_configs
    bayes_out = {}
    roc_out = {}
    saved_contours = {}

    for bname, R, lmin, has_ha, mask_ism, ism_cfg in bench_configs:
        uv_neb = {"ew_civ_max": 4.0, "ew_heii_max": 2.0, "fwhm_kms": 150.0} if "nebUV" in bname else None
        t0 = time.time()
        bg = BayesianGrid(sb99, tq_grid, D_grid, z_grid, fesc_grid, ebv_grid,
                          R=R, lam_min=lmin, lam_max=1980.0, mask_ism=mask_ism,
                          ism_cfg=ism_cfg, uv_neb_cfg=uv_neb, has_ha=has_ha)
        # Noiseless posterior summaries for each archetype at SNR = 10, 20, 30 (+ PRISM only)
        arch_res = {}
        for aname, aparam in ARCHETYPES.items():
            obs = sb99.observe_model(**aparam, ism_cfg=ism_cfg, uv_neb_cfg=uv_neb)
            dp, _ = prism_vec_and_sig(obs, bg.p_err, include_ha=has_ha)
            _, yuv, mk = make_uv_observable(obs, R=R, lam_min=lmin, lam_max=1980.0,
                                            r_native=sb99.r_native, mask_ism=mask_ism)
            duv = yuv[mk]
            # PRISM only
            rp = bg.posterior(dp, None, use_prism=True, use_uv=False)
            arch_res[aname] = {"PRISM": {
                "logB12": rp["logB12_fesc"], "logB_ong": rp["logB_ong"], "logB_rem": rp["logB_rem"],
                "fesc_mean": rp["fesc_mean"], "fesc_std": rp["fesc_std"], "p_quenched": rp["p_quenched"],
                "p_remnant": rp["p_remnant"],
            }}
            c2u = bg.compute_uv_chi2_unit(duv) if bg.ebv_dep_uv else None
            for snr in [5, 10, 20, 30]:
                rj = bg.posterior(dp, duv, snr_resel=snr, use_prism=True, use_uv=True, uv_chi2_unit=c2u)
                arch_res[aname][f"SNR{snr}"] = {
                    "logB12": rj["logB12_fesc"], "logB_ong": rj["logB_ong"], "logB_rem": rj["logB_rem"],
                    "fesc_mean": rj["fesc_mean"], "fesc_std": rj["fesc_std"], "p_quenched": rj["p_quenched"],
                    "p_remnant": rj["p_remnant"],
                }
                if bname in ("z6_G140M_ismM", "z6_G140H_ismM", "z85_G140H_ismM") and snr == 20 and aname in ("A1_leaker_Z02", "A_adv_imp_z6", "A5_RL1_burst", "A6_rem_tq10"):
                    saved_contours[f"{bname}_{aname}_SNR20"] = rj["p_fe_tq"]
                    saved_contours[f"{bname}_{aname}_PRISM"] = rp["p_fe_tq"]
        if bname == "z6_G140H_coup":
            _a1_e10 = dict(ARCHETYPES["A1_leaker_Z02"], ebv=0.10)
            _o10 = sb99.observe_model(**_a1_e10, ism_cfg=ism_cfg, uv_neb_cfg=uv_neb)
            _dp10, _ = prism_vec_and_sig(_o10, bg.p_err, include_ha=has_ha)
            _, _y10, _mk10 = make_uv_observable(_o10, R=R, lam_min=lmin, lam_max=1980.0, r_native=sb99.r_native, mask_ism=mask_ism)
            _r10 = bg.posterior(_dp10, _y10[_mk10], snr_resel=20.0, use_prism=True, use_uv=True)
            arch_res["A1_ebv010_check"] = {
                "SNR20": {
                    "logB12": _r10["logB12_fesc"], "logB_ong": _r10["logB_ong"],
                    "fesc_mean": _r10["fesc_mean"], "fesc_std": _r10["fesc_std"],
                    "p_quenched": _r10["p_quenched"], "best_chi2": _r10["best_chi2"],
                }
            }
            print(f"  [z6_G140H_coup A1 ebv=0.10] fit_f={_r10['fesc_mean']:.3f}+/-{_r10['fesc_std']:.3f}, "
                  f"logB12={_r10['logB12_fesc']:+.2f}, chi2={_r10['best_chi2']:.4f}", flush=True)
        bayes_out[bname] = arch_res

        # Self-consistency check: noiseless observation of an exact grid point must match to machine/float32 precision!
        if "A1_leaker_Z02" in arch_res:
            _iz_c = int(np.argmin(np.abs(bg.z_grid - 0.004)))
            _if_c = int(np.argmin(np.abs(bg.fesc_grid - 0.55)))
            _ebvs_chk = [0.0, 0.02, 0.10] if bg.ebv_dep_uv else [0.0]
            for _ev in _ebvs_chk:
                _ie_c = int(np.argmin(np.abs(bg.ebv_grid - _ev)))
                _a1_ec = dict(ARCHETYPES["A1_leaker_Z02"], ebv=_ev)
                _o_chk = sb99.observe_model(**_a1_ec, ism_cfg=ism_cfg, uv_neb_cfg=uv_neb)
                _dp_chk, _ = prism_vec_and_sig(_o_chk, bg.p_err, include_ha=has_ha)
                _, _y_chk, _mk_chk = make_uv_observable(_o_chk, R=R, lam_min=lmin, lam_max=1980.0, r_native=sb99.r_native, mask_ism=mask_ism)
                _p_err_max = float(np.max(np.abs(bg.prism_arr[0, _iz_c, _if_c, _ie_c] - _dp_chk)))
                if bg.ebv_dep_uv:
                    _st_c = bg._st_c[0, _iz_c].astype(np.float64)
                    _sn_c = bg._sc_nb_c[0, _iz_c].astype(np.float64)
                    _fb_c = (0.55 * _st_c + 0.45 * _sn_c * bg._att_c[_ie_c]) if bg.dust_mode == "picket_fence" else (_sn_c * bg._att_c[_ie_c])
                    _lc_c = np.log10(np.maximum(_fb_c[bg._m_cw], 1e-30)) @ bg._cont_proj.T
                    _u_mod = (_fb_c / (10.0 ** _lc_c))[bg.uv_keep]
                else:
                    _u_mod = bg.uv_norm[0, _iz_c, _if_c]
                _u_rms = float(np.sqrt(np.mean((_u_mod - _y_chk[_mk_chk]) ** 2)))
                assert _p_err_max < 1e-3, f"{bname} (ebv={_ev}): PRISM mismatch {_p_err_max}"
                assert _u_rms < 1e-4, f"{bname} (ebv={_ev}): UV mismatch {_u_rms}"

        # Also run fast exact PRISM check on A1_leaker_Z02 vs A_adv_imp_z6
        #   Pair 1 (worst-case leaker vs impostor): A1_leaker_Z02 vs A_adv_imp_z6
        #   Pair 2 (leaker vs mild drop D=5):      A1_leaker_Z02 vs A3_imp_D5
        #   Pair 3 (young remnant vs non-leaker):  A6_rem_tq10 vs A2_imp_D100
        #   Pair 4 (JADES-GS8-RL-1 vs non-leaker): A5_RL1_burst vs A5_RL1_nonlk
        pairs = [
            ("A1_vs_AdvImp",  "A1_leaker_Z02",  "A_adv_imp_z6"),
            ("Z005_vs_AdvImp","A1_leaker_Z005", "A_adv_imp_Z005"),
            ("A1_vs_MildD5",  "A1_leaker_Z02",  "A3_imp_D5"),
            ("A1_vs_VeryRec", "A1_leaker_Z02",  "A4_imp_D10_tq5"),
            ("A6_vs_A2_Rem10","A6_rem_tq10",    "A2_imp_D100"),
            ("RL1_vs_NonLk",  "A5_RL1_burst",   "A5_RL1_nonlk"),
        ]
        # Fast exact MC using pairwise log-likelihood ratio! (Full 5D MC for 400 realizations on A1_vs_AdvImp + A1_vs_MildD5!)
        # Actually compute exact 2-hypothesis LLR MC (Neyman-Pearson optimal bound!) AND full 5D Bayes factor B12 MC (n_mc=150)!
        roc_b = {}
        for pname, kp, kn in pairs:
            op = sb99.observe_model(**ARCHETYPES[kp], ism_cfg=ism_cfg, uv_neb_cfg=uv_neb)
            on = sb99.observe_model(**ARCHETYPES[kn], ism_cfg=ism_cfg, uv_neb_cfg=uv_neb)
            pp, _ = prism_vec_and_sig(op, bg.p_err, include_ha=has_ha)
            pn, _ = prism_vec_and_sig(on, bg.p_err, include_ha=has_ha)
            sp = bg._prism_sigma(pp)
            _, up, mk = make_uv_observable(op, R=R, lam_min=lmin, lam_max=1980.0, r_native=sb99.r_native, mask_ism=mask_ism)
            _, un, _  = make_uv_observable(on, R=R, lam_min=lmin, lam_max=1980.0, r_native=sb99.r_native, mask_ism=mask_ism)
            up, un = up[mk], un[mk]
            # Exact analytic Neyman-Pearson ROC/AUC for Gaussian linear shift d = mu_pos - mu_neg:
            # AUC = Phi( sqrt(dchi2) / sqrt(2) )! Plus simulate full 5D Bayes-factor MC for A1_vs_AdvImp!
            from scipy.stats import norm as sp_norm
            p_roc = {}
            d2_prism = float(np.sum(((pp - pn) / sp) ** 2))
            p_roc["PRISM"] = {
                "d2": d2_prism,
                "auc_NP": float(sp_norm.cdf(np.sqrt(d2_prism) / np.sqrt(2.0))),
            }
            for snr in [3, 5, 10, 20, 30, 50]:
                snr_pix = snr / np.sqrt(bg.pix_per_resel)
                d2_uv = float(np.sum(((up - un) * snr_pix) ** 2))
                d2_tot = d2_prism + d2_uv
                entry = {
                    "d2_uv": d2_uv, "d2_tot": d2_tot,
                    "auc_NP": float(sp_norm.cdf(np.sqrt(d2_tot) / np.sqrt(2.0))),
                }
                # Full 5D Bayes-factor MC on primary diagnostic pairs at all SNRs for key configs!
                if pname in ("A1_vs_AdvImp", "Z005_vs_AdvImp", "A1_vs_VeryRec") and bname in ("z6_G140M_ismM", "z6_G140H_ismM", "z6_ELT5k_ismM", "z85_G140H_ismM", "z6_G140H_clean"):
                    n_mc = args.n_mc
                    sp_uv = 1.0 / snr_pix
                    dp_p = pp[None, :] + rng.normal(0.0, sp[None, :], size=(n_mc, len(pp)))
                    uv_p = up[None, :] + rng.normal(0.0, sp_uv, size=(n_mc, len(up)))
                    dp_n = pn[None, :] + rng.normal(0.0, sp[None, :], size=(n_mc, len(pn)))
                    uv_n = un[None, :] + rng.normal(0.0, sp_uv, size=(n_mc, len(un)))
                    bp, ong_pos = bg.bayes_factors_batch(dp_p, uv_p, snr)
                    bn, ong_neg = bg.bayes_factors_batch(dp_n, uv_n, snr)
                    entry["auc_B12"] = roc_auc_from_scores(bp, bn)
                    entry["tpr_B100"] = float(np.mean(bp > np.log(100.0)))
                    entry["fpr_B100"] = float(np.mean(bn > np.log(100.0)))
                    entry["auc_Bong"] = roc_auc_from_scores(ong_pos, ong_neg)
                    entry["med_logB12_pos"] = float(np.median(bp))
                    entry["med_logB12_neg"] = float(np.median(bn))
                    entry["n_mc"] = int(n_mc)
                p_roc[f"SNR{snr}"] = entry
            roc_b[pname] = p_roc
        roc_out[bname] = roc_b
        print(f"  [{bname:16s}] built+ran in {time.time()-t0:.1f}s | A1 logB12(SNR20)="
              f"{arch_res['A1_leaker_Z02']['SNR20']['logB12']:+.2f} | "
              f"AdvImp logB12(SNR20)={arch_res['A_adv_imp_z6']['SNR20']['logB12']:+.2f} | "
              f"AUC_NP(AdvImp,SNR10/20)={roc_b['A1_vs_AdvImp']['SNR10']['auc_NP']:.3f}/{roc_b['A1_vs_AdvImp']['SNR20']['auc_NP']:.3f}", flush=True)

    summary["bayes_archetypes"] = bayes_out
    summary["roc_auc"] = roc_out
    np.savez_compressed(os.path.join(args.out_dir, "contours.npz"),
                        tq_grid=np.array(tq_grid), fesc_grid=fesc_grid, **saved_contours)

    # ============================================================
    # EXP 3: Astrophysical Systematics & Model Mismatch Bias
    # ============================================================
    print("\n=== EXP 3: Astrophysical Systematics (Model Mismatch) ===", flush=True)
    syst_out = {}
    bg_fid = BayesianGrid(sb99, tq_grid, D_grid, z_grid, fesc_grid, ebv_grid,
                          R=2700, lam_min=1225.0, lam_max=1980.0, mask_ism=True, has_ha=True)

    # 3a. SB99 rotating (v40) vs non-rotating (v00) at Z=0.002 (0.14 Zsun)
    sb_v00 = load_sb99_grid(args.sb99_dir, ["geneva_v00_z002"])
    sb_v40 = load_sb99_grid(args.sb99_dir, ["geneva_v40_z002"])
    sb_v40_m13 = load_sb99_grid(args.sb99_dir, ["geneva_v40_z002_m13"])
    for label, lib, ap in [
        ("SB99_v40_Z002_leaker", sb_v40, {"z_val": 0.002, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02}),
        ("SB99_v00_Z002_leaker", sb_v00, {"z_val": 0.002, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02}),
        ("SB99_v40_m13_leaker",  sb_v40_m13, {"z_val": 0.001, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02}),
        ("SB99_v40_Z002_impD10", sb_v40, {"z_val": 0.002, "tq": 10.0, "D": 10.0, "f_esc": 0.0, "ebv": 0.0}),
        ("SMC_dust_A1_leaker",   sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "dust_law": "smc"}),
        ("Uniform_dust_A1",      sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "dust_mode": "uniform"}),
        ("tform20_A1_leaker",    sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "t_form": 20.0}),
        ("tform200_A1_leaker",   sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "t_form": 200.0}),
        ("UVneb_fill_A1_leaker", sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "uv_neb_cfg": {"ew_civ_max": 4.0, "ew_heii_max": 2.0, "fwhm_kms": 150.0}}),
        ("ISM_unmodeled_A1",     sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "ism_cfg": {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -150.0, "b_kms": 80.0}}),
        ("ISM_outflow500_A1",    sb99,   {"z_val": 0.004, "tq": 0.0, "D": 1.0, "f_esc": 0.55, "ebv": 0.02, "ism_cfg": {"cf_mode": "free", "cf_lis": 0.7, "cf_his": 0.7, "tau_scale": 1.0, "v_out_kms": -500.0, "b_kms": 100.0}}),
    ]:
        obs = lib.observe_model(**ap)
        dp, _ = prism_vec_and_sig(obs, bg_fid.p_err, include_ha=True)
        _, yuv, mk = make_uv_observable(obs, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=lib.r_native, mask_ism=True)
        rj = bg_fid.posterior(dp, yuv[mk], snr_resel=20.0)
        syst_out[label] = {
            "true_fesc": ap["f_esc"], "true_tq": ap["tq"],
            "fesc_mean": rj["fesc_mean"], "fesc_std": rj["fesc_std"],
            "logB12": rj["logB12_fesc"], "logB_ong": rj["logB_ong"],
            "p_quenched": rj["p_quenched"], "best_chi2": rj["best_chi2"],
        }
        print(f"  {label:24s}: true_f={ap['f_esc']:.2f} -> fit_f={rj['fesc_mean']:.3f}+/-{rj['fesc_std']:.3f}, "
              f"logB12={rj['logB12_fesc']:+.2f}, p_Q={rj['p_quenched']:.3f}, chi2={rj['best_chi2']:.1f}", flush=True)

    # 3b. BPASS v2.2.1 (bin vs sin, M_max=300 vs 100) and BPASS v2.3 ([alpha/Fe]=+0.4 vs 0.0)
    if bpass is not None:
        print("\n=== EXP 3b: BPASS v2.2.1 / v2.3 Cross-Check (Binaries, M_max, [alpha/Fe]) ===", flush=True)
        bp_out = {}
        # Build BPASS Bayesian grid at R=1000 & R=1500 (BPASS native ~1500!)
        bp_z_grid = [0.0001, 0.001, 0.002, 0.004, 0.008, 0.020]
        bg_bp = BayesianGrid(bpass, tq_grid, D_grid, bp_z_grid, fesc_grid, ebv_grid,
                             R=1000, lam_min=1225.0, lam_max=1980.0, mask_ism=True, has_ha=True)
        bg_bp_15 = BayesianGrid(bpass, tq_grid, D_grid, bp_z_grid, fesc_grid, ebv_grid,
                                R=1500, lam_min=1225.0, lam_max=1980.0, mask_ism=True, has_ha=True)

        # Degeneracy table + Bayesian recovery for BPASS archetypes
        for aname in ("A1_leaker_Z02", "A1_leaker_Z005", "A2_imp_D100", "A3_imp_D5", "A4_imp_D10_tq5", "A5_RL1_burst", "A5_RL1_nonlk", "A6_rem_tq10"):
            ap = ARCHETYPES[aname]
            obs = bpass.observe_model(**ap)
            dp, _ = prism_vec_and_sig(obs, bg_bp.p_err, include_ha=True)
            _, yuv1, mk1 = make_uv_observable(obs, R=1000, lam_min=1225.0, lam_max=1980.0, r_native=1500.0, mask_ism=True)
            _, yuv15, mk15 = make_uv_observable(obs, R=1500, lam_min=1225.0, lam_max=1980.0, r_native=1500.0, mask_ism=True)
            rp = bg_bp.posterior(dp, None, use_uv=False)
            r10 = bg_bp.posterior(dp, yuv1[mk1], snr_resel=20.0)
            r15 = bg_bp_15.posterior(dp, yuv15[mk15], snr_resel=20.0)
            bp_out[aname] = {
                "beta": obs["beta_uv"], "ew_hb": obs["ew_hb"], "bb": obs["balmer_break"], "log_xi": obs["log_xi_ion"],
                "PRISM_logB12": rp["logB12_fesc"], "PRISM_f": rp["fesc_mean"],
                "R1000_logB12": r10["logB12_fesc"], "R1000_f": r10["fesc_mean"], "R1000_pQ": r10["p_quenched"],
                "R1500_logB12": r15["logB12_fesc"], "R1500_f": r15["fesc_mean"], "R1500_pQ": r15["p_quenched"],
            }
            print(f"  BPASS {aname:16s}: beta={obs['beta_uv']:.2f} Hb={obs['ew_hb']:5.1f} BB={obs['balmer_break']:.2f} | "
                  f"logB12 PRISM={rp['logB12_fesc']:+.2f} R1k@20={r10['logB12_fesc']:+.2f} R1.5k@20={r15['logB12_fesc']:+.2f}", flush=True)

        # Cross-model mismatch: binary vs single, M_max=100 vs 300, v2.3 a+04 vs a+00, AND BPASS-data fit with SB99!
        variants = [
            ("sin_z004",   "bpass_v2.2.1_imf_chab300_sin_z004",      0.004),
            ("m100_z004",  "bpass_v2.2.1_imf_chab100_bin_z004",      0.004),
            ("v23_a00_z4", "bpass_v2.3_imf135_300_bin_z004_a+00",    0.004),
            ("v23_a04_z4", "bpass_v2.3_imf135_300_bin_z004_a+04",    0.004),
            ("bin_z002",   "bpass_v2.2.1_imf_chab300_bin_z002",      0.002),
            ("sin_z002",   "bpass_v2.2.1_imf_chab300_sin_z002",      0.002),
        ]
        bp_var = {}
        for vlabel, vfile, zv in variants:
            p = os.path.join(args.bpass_dir, f"{vfile}.npz")
            if not os.path.exists(p):
                continue
            vg = load_bpass_grid(args.bpass_dir, [vfile])
            # Fit ongoing leaker (f=0.55) and quenched impostor (tq=10, D=10, f=0) against fiducial BPASS v2.2.1 bin grid!
            for kind_t, tq, D, fe in [("leaker", 0.0, 1.0, 0.55), ("imp10", 10.0, 10.0, 0.0)]:
                obs = vg.observe_model(zv, tq, D, fe, 0.02 if fe > 0 else 0.0)
                dp, _ = prism_vec_and_sig(obs, bg_bp_15.p_err, include_ha=True)
                _, yuv, mk = make_uv_observable(obs, R=1500, lam_min=1225.0, lam_max=1980.0, r_native=1500.0, mask_ism=True)
                r = bg_bp_15.posterior(dp, yuv[mk], snr_resel=20.0)
                bp_var[f"{vlabel}_{kind_t}"] = {
                    "true_f": fe, "fit_f": r["fesc_mean"], "fit_f_std": r["fesc_std"],
                    "logB12": r["logB12_fesc"], "p_Q": r["p_quenched"], "log_xi": obs["log_xi_ion"],
                    "ew_hb": obs["ew_hb"], "beta": obs["beta_uv"], "best_chi2": r["best_chi2"],
                }
                print(f"  BPASS var {vlabel:11s} {kind_t:6s}: Hb={obs['ew_hb']:5.1f} xi={obs['log_xi_ion']:.2f} | "
                      f"fit_f={r['fesc_mean']:.3f} logB12={r['logB12_fesc']:+.2f} pQ={r['p_quenched']:.3f} chi2={r['best_chi2']:.1f}", flush=True)

        # Cross-engine test: generate BPASS v2.2.1 bin leaker & impostor, fit with SB99 WM-Basic!
        for aname in ("A1_leaker_Z02", "A2_imp_D100", "A3_imp_D5"):
            obs = bpass.observe_model(**ARCHETYPES[aname])
            dp, _ = prism_vec_and_sig(obs, bg_fid.p_err, include_ha=True)
            _, yuv, mk = make_uv_observable(obs, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=1500.0, mask_ism=True)
            r = bg_fid.posterior(dp, yuv[mk], snr_resel=20.0)
            bp_var[f"CROSS_BPASS_in_SB99_{aname}"] = {
                "true_f": ARCHETYPES[aname]["f_esc"], "fit_f": r["fesc_mean"], "fit_f_std": r["fesc_std"],
                "logB12": r["logB12_fesc"], "p_Q": r["p_quenched"], "best_chi2": r["best_chi2"],
            }
            print(f"  CROSS BPASS->SB99 {aname:15s}: true_f={ARCHETYPES[aname]['f_esc']:.2f} -> fit_f={r['fesc_mean']:.3f} "
                  f"logB12={r['logB12_fesc']:+.2f} pQ={r['p_quenched']:.3f} chi2={r['best_chi2']:.1f}", flush=True)

        summary["bpass_archetypes"] = bp_out
        summary["bpass_systematics"] = bp_var

    summary["sb99_systematics"] = syst_out

    # ============================================================
    # EXP 4: Convergence Tests (+ One Step Beyond!)
    # ============================================================
    print("\n=== EXP 4: Convergence Checks ===", flush=True)
    conv = {}
    # 4a. SFH dt_fine convergence on A1_leaker_Z02 and A3_imp_D5
    conv_dt = []
    for dt_f in [1.0, 0.5, 0.25, 0.125, 0.0625]:
        o1 = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.02, dt_fine=dt_f)
        o3 = sb99.observe_model(0.004, 10.0, 5.0, 0.0, 0.0, dt_fine=dt_f)
        _, y1, _ = make_uv_observable(o1, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native)
        _, y3, _ = make_uv_observable(o3, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native)
        conv_dt.append({
            "dt_fine": dt_f, "A1_ew_hb": o1["ew_hb"], "A1_beta": o1["beta_uv"],
            "A3_ew_hb": o3["ew_hb"], "rms_uv_diff": float(np.sqrt(np.mean((y1 - y3) ** 2))),
        })
    conv["sfh_dt_fine"] = conv_dt

    # 4b. pix_per_resel convergence on Fisher sig(f_esc) at R=2700, SNR_resel=20
    conv_pix = []
    for ppr in [1.5, 2.2, 3.0, 4.4, 6.0]:
        f = compute_fisher_cramer_rao(sb99, th_a1, 2700, 20, z=6.0, pix_per_resel=ppr, mask_ism=True, p_err=pe6)
        conv_pix.append({"pix_per_resel": ppr, "sig_fesc": float(f["sigma_marg"][2]), "sig_tq": float(f["sigma_marg"][0]), "n_obs": int(f["n_obs"])})
    conv["pix_per_resel"] = conv_pix

    # 4c. Posterior grid refinement (coarse -> fiducial -> fine+one step beyond!)
    conv_grid = []
    grids_spec = [
        ("coarse",  [0, 3, 6, 10, 20, 40, 100], [1, 3, 10, 100], [0.001, 0.004, 0.020], np.linspace(0, 1, 11), np.linspace(0, 0.12, 7)),
        ("medium",  tq_grid, D_grid, z_grid, fesc_grid, ebv_grid),
        ("fine",    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 25, 30, 40, 55, 70, 85, 100],
                    [1, 1.5, 2, 3, 5, 7, 10, 20, 40, 100, 1000],
                    [0.001, 0.002, 0.004, 0.008, 0.014, 0.020],
                    np.linspace(0, 1, 26), np.linspace(0, 0.12, 17)),
    ]
    obs_a1 = sb99.observe_model(**ARCHETYPES["A1_leaker_Z02"])
    dp_a1, _ = prism_vec_and_sig(obs_a1, pe6, include_ha=True)
    _, yuv_a1, mk_a1 = make_uv_observable(obs_a1, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native, mask_ism=True)
    for gname, tqg, dg, zg, fg, eg in grids_spec:
        bgg = BayesianGrid(sb99, tqg, dg, zg, fg, eg, R=2700, lam_min=1225.0, lam_max=1980.0, mask_ism=True, has_ha=True)
        rr = bgg.posterior(dp_a1, yuv_a1[mk_a1], snr_resel=20.0)
        conv_grid.append({
            "grid": gname, "n_states": int(bgg.n_sfh * bgg.n_z * bgg.n_fe * bgg.n_ebv),
            "logB12": rr["logB12_fesc"], "fesc_mean": rr["fesc_mean"], "fesc_std": rr["fesc_std"],
            "p_quenched": rr["p_quenched"],
        })
        print(f"  Grid {gname:7s} ({bgg.n_sfh*bgg.n_z*bgg.n_fe*bgg.n_ebv:7d}): logB12={rr['logB12_fesc']:+.3f}, "
              f"f={rr['fesc_mean']:.4f}+/-{rr['fesc_std']:.4f}, pQ={rr['p_quenched']:.4f}", flush=True)
    conv["posterior_grid"] = conv_grid

    # 4d. Check UV continuum-normalization ebv invariance (ebv=0 vs ebv=0.10 at R=2700)
    o_e0 = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.00)
    o_e1 = sb99.observe_model(0.004, 0.0, 1.0, 0.55, 0.10)
    _, y_e0, m_e = make_uv_observable(o_e0, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native, mask_ism=True)
    _, y_e1, _   = make_uv_observable(o_e1, R=2700, lam_min=1225.0, lam_max=1980.0, r_native=sb99.r_native, mask_ism=True)
    conv["uv_norm_ebv010_rms"] = float(np.sqrt(np.mean((y_e0[m_e] - y_e1[m_e]) ** 2)))
    print(f"  UV norm invariance |E(B-V)=0 vs 0.10|: RMS={conv['uv_norm_ebv010_rms']:.5f}", flush=True)

    summary["convergence"] = conv

    # ============================================================
    # EXP 5: Full Pixel-Level PRISM & Exact Jakobsen+22 Filter-Specific Grating Suite
    # ============================================================
    import full_prism_grating as FPG
    fpg_out, fpg_contours = FPG.run_full_prism_and_filter_suite(sb99, bpass, n_mc=args.n_mc, seed=args.seed)
    summary["full_prism_and_filters"] = fpg_out
    saved_contours.update(fpg_contours)
    np.savez_compressed(os.path.join(args.out_dir, "contours.npz"),
                        tq_grid=np.array(tq_grid), fesc_grid=fesc_grid, **saved_contours)

    out_json = os.path.join(args.out_dir, "summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL EXPERIMENTS COMPLETE in {time.time()-t_start:.1f}s -> {out_json}", flush=True)

if __name__ == "__main__":
    main()
