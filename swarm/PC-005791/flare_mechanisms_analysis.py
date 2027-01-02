#!/usr/bin/env python3
"""
PC-005791 Revised Mechanism-Specific, Equal-Terms Analysis & Confrontation:
  Model A: Full-jet conical shock
           (r' = theta_j * d, B' = B'_0(d), Gamma = Gamma_j, delta = delta_j,
            open post-shock advection t'_esc = 3 r'/c)
  Model B: Standing hydrodynamic recollimation pinch
           (r' = f_pinch * theta_j * d, flux-compressed B' = B'_0(d) / f_pinch,
            post-shock deceleration factor 0.75 + 0.25 f_pinch, open advection t'_esc = 3 r'/c;
            evaluated with both global f_pinch [k=29/27] and per-flare f_{pinch,k} [k=56/52],
            plus physical decomposition ablations isolating B-compression vs open advection
            and 3x-capped shock compression)
  Model C: External-Compton-dragged relativistic magnetic-reconnection plasmoids
           (r''_p = f_p * theta_j * d with f_p = 0.05, PIC-calibrated internal field
            B''_p = sqrt(2) * B'_0(d) [Sironi+16; Christie+19 Sec. 2.1], exact Beloborodov 2017
            Eqs. 26 & 33-37 drag-limited (Gamma_lab(d), delta_p(d)), and closed magnetic-island
            electron confinement t''_esc -> inf [Petropoulou+16 Eq. 8; Christie+19 Eq. 2];
            evaluated alongside explicit mechanism ablations: leaky esc=20, open esc=3,
            minijet boost=1, causality removed, and PGS16 Eq. 18 growth-timescale causality)

Post-Review Revisions Addressed Completely:
  1. Exact Jones (1968) IC kernel with restored E_dim factor (verified bolometric energy
     conservation < 1e-3 in physics_kernel.py), recomputing all lags, Kundu+25 ratios,
     multi-plasmoid chains, and the Section 4 1/30 GeV flux dominance map with refined
     alignment-angle sampling; explicitly distinguishing mu=60 iterative rescaling from
     the true free-Alfven u_A = sqrt(sigma) drag threshold (13.955 / 5.672 at f_p = 0.05;
     15.256 / 5.981 at f_p = 0.06).
  2. Direct mechanism-by-mechanism comparison against Acharyya+2021's measured 6-hour
     boxcar-binned Welsh (1999) LCCF correlation peaks (using exact bin-boundary-integrated
     bin_average_lightcurve) across ALL models in Sections 3.3-3.4, with variability-bound-
     consistent injection (sigma_inj,obs = tau_obs = tau_int*(1+z)) as primary and native
     light-crossing injection (t'_inj = r'/c) + calibrated centroid proxy as explicit
     companions; growth-time injection audit enforces variability consistency and includes
     all 25-crossing cases in reported ranges.
  3. Strictly flare-matched opacity limits in build_source_base and
     evaluate_28_flares_mechanism_specific: unmatched 8-year source-level Acharyya+2021
     VHE photons (e.g., PKS 1510-089 107.6 GeV at MJD 55687.83 outside both fitted flares)
     are dropped from the primary comparison (retaining the 10 strictly flare-matched
     Meyer+2019 limits; N_obs = 58/54, or 86/80 with CD >= 2), with a secondary
     window-matched sensitivity check retaining the 3 Acharyya+21 multi-month-window photons.

All production runs execute at exact relied-on resolutions (128x256 for tau_gg, 400x400 for
the implicit upwind kinetic PDE, N_MC = 8,000 converged to 16,000) 100% offline from data/*.csv.
"""
import json, os, sys, time
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
from physics_kernel import (
    C_CGS, PC_CM, ME_C2_ERG, SIGMA_T, QE_CGS, ME_CGS,
    ExternalRadiationField, solve_flare_kinetics,
    plasmoid_terminal_kinematics, find_drag_transition_radius,
    simulate_multi_plasmoid_lccf, bin_average_lightcurve, lccf_welsh_lag,
    lccf_6hr_phase_median,
)

# Canonical uncapped conical upstream jet magnetic field profile B'_0(d) = 0.4 G (d/pc)^(-1)
# Calibrated to Ghisellini & Tavecchio (2009). Inside reconnection plasmoids (Model C),
# PIC simulations (Sironi, Giannios & Petropoulou 2016; Christie et al. 2019 Sec. 2.1) give
# area-averaged internal field B''_p = sqrt(2) * B'_0(d) (u''_B,p = 2 u'_{B,0}).
B_1PC_G = 0.40
B_PLASMOID_MULT = float(np.sqrt(2.0))
F_P_FIDUCIAL = 0.05
ESC_SHOCK = 3.0       # Post-shock advective escape across standing shock nozzle (v'_down ~ c/3)
ESC_CLOSED = 1.0e6    # Closed magnetic island electron confinement (Petropoulou+16 Eq. 8; Christie+19 Eq. 2)
PGS16_GROWTH_FAC = float(2.0 * (1.0 - 1.0 / np.sqrt(2.0)) / 0.10)  # 5.8579

F_GRID_B_KIN = np.array([0.05, 0.08, 0.13, 0.20, 0.30, 0.45, 0.65, 0.80, 1.00])
D_KIN_FR = np.array([0.20, 0.50, 0.80, 1.00, 1.40, 2.00, 3.00, 5.00, 8.00,
                     12.50, 18.00, 25.00, 38.00, 58.00, 95.00])
E_OBS_GRID = np.unique(np.concatenate([np.geomspace(0.1, 100.0, 20), [0.316, 1.0, 30.0]]))

# Only 3 of 18 Acharyya+21 flares have the 8-yr E_max photon within their broad multi-month
# flare window (still 35.7-67.8 days offset from the 3-hr variability epoch; Sec. 6.1):
A21_WINDOW_MATCHED = {
    ('CTA 102', 'Feb 2016'),       # Emax 46.5 GeV at MJD 57404.15 (35.7 d before 57439.89)
    ('PKS 1502+106', 'July 2015'), # Emax 145.1 GeV at MJD 57283.92 (67.8 d after 57216.14)
    ('4C 21.35', 'June 2010'),     # Emax 84.1 GeV at MJD 55317.89 (51.8 d before 55369.64)
}


def b_conical_G(d_cm):
    return B_1PC_G * (PC_CM / np.maximum(d_cm, 1e-4 * PC_CM))


def source_viewing_angles(Gamma_j, delta_j):
    """
    Exact viewing angle theta_obs matching (Gamma_j, delta_j) and exact observer-aligned
    comoving reconnection-sheet angle theta_rec = theta'_obs from relativistic aberration.
    Guarantees pk['delta_j'] == delta_j and pk['delta_p'] <= 2 * pk['Gamma_lab'] everywhere.
    """
    bj = float(np.sqrt(1.0 - 1.0 / (Gamma_j * Gamma_j)))
    cos_th_obs = float(np.clip((1.0 - 1.0 / (Gamma_j * delta_j)) / bj, -1.0, 1.0))
    th_obs = float(np.arccos(cos_th_obs))
    cos_th_rec = float(np.clip((cos_th_obs - bj) / (1.0 - bj * cos_th_obs), -1.0, 1.0))
    th_rec = float(np.arccos(cos_th_rec))
    return th_obs, th_rec


def d_min_opacity(d_grid, tau_arr, tau_thresh=2.0):
    """Exact lower limit d_min/R_BLR where tau_{gg}(E_max, d) <= tau_thresh."""
    if tau_arr[-1] > tau_thresh:
        return float(d_grid[-1])
    if tau_arr[0] <= tau_thresh:
        return float(d_grid[0])
    idx = np.where(tau_arr > tau_thresh)[0]
    i1 = int(idx[-1])
    i2 = min(i1 + 1, len(d_grid) - 1)
    if i1 == i2:
        return float(d_grid[i1])
    f = (tau_arr[i1] - tau_thresh) / max(tau_arr[i1] - tau_arr[i2], 1e-12)
    return float(10.0**(np.log10(d_grid[i1]) + f * (np.log10(d_grid[i2]) - np.log10(d_grid[i1]))))


def cd_penalty(cd_arr):
    return np.where(cd_arr < 2.0, (np.log10(2.0 / np.maximum(cd_arr, 1e-4)) / 0.30)**2, 0.0)


# ---------------------------------------------------------------------------
# 1. Precompute Exact Radiation Fields & Flare-Matched Opacity (128x256)
# ---------------------------------------------------------------------------
def build_source_base(df_src, df_m19, d_grid, n_mu=128, n_l=256):
    """
    Precompute exact 128x256 full-angle BLR+DT+AD/corona radiation fields per source and
    FLARE-MATCHED tau_gg profiles:
      - tau_m19_by_idx: per-flare tau_gg(EHEP_GeV * (1+z), d) for all 10 Meyer+19 flares.
      - tau_a21_window: tau_gg(Emax_GeV_a21 * (1+z), d) ONLY for the 3 sources that have
        one multi-month-window-matched Acharyya+21 flare (used solely in the secondary
        window_matched sensitivity check, NOT in primary strict_matched fits).
      - Unmatched 8-year source-level VHE photons (e.g., PKS 1510-089 107.6 GeV at
        MJD 55687.83 outside both fitted flares) are NOT attached as flare constraints.
    """
    window_sources = {s for s, _ in A21_WINDOW_MATCHED}
    base = {}
    for _, row in df_src.iterrows():
        src = row['source']
        if src == '3C 273':
            continue
        z = float(row['z'])
        ld46 = float(row['Ldisk_46'])
        Gj = float(row['Gamma_vlba'])
        dj = float(row['delta_vlba'])
        emax = float(row['Emax_GeV_a21'])
        emax_mjd = float(row['Emax_MJD_a21']) if 'Emax_MJD_a21' in row and np.isfinite(row['Emax_MJD_a21']) else np.nan
        rf = ExternalRadiationField(Ldisk_46=ld46, xi_BLR=0.10, xi_DT=0.30,
                                    geometry='shell', n_mu=n_mu, n_l=n_l, include_disk=True)
        tau_kin_mat = np.array([rf.tau_gg(E_OBS_GRID * (1.0 + z), fr * rf.R_BLR) for fr in D_KIN_FR])
        cf_jet_kin = [rf.comoving_fields(fr * rf.R_BLR, Gj) for fr in D_KIN_FR]
        tau_a21_win = np.array([rf.tau_gg(emax * (1.0 + z), fr * rf.R_BLR) for fr in d_grid]) if src in window_sources else None
        base[src] = dict(
            z=z, Ldisk_46=ld46, R_BLR_pc=rf.R_BLR / PC_CM, R_DT_pc=rf.R_DT / PC_CM,
            R_BLR_cm=rf.R_BLR, Gamma_j=Gj, delta_j=dj,
            Emax_GeV_8yr=emax, Emax_MJD_8yr=emax_mjd,
            rf=rf, d_grid=d_grid,
            tau_a21_window=tau_a21_win,
            tau_kin_mat=tau_kin_mat, cf_jet_kin=cf_jet_kin,
            tau_m19_by_idx={},
        )
    # Precompute strictly flare-matched Meyer+19 opacity curves
    for idx, r in df_m19.iterrows():
        src = r['source']
        b = base[src]; rf = b['rf']; z = b['z']
        b['tau_m19_by_idx'][int(idx)] = np.array([
            rf.tau_gg(float(r['EHEP_GeV']) * (1.0 + z), fr * rf.R_BLR) for fr in d_grid
        ])
    return base


def build_shared_jetscale_profiles(base, n_gamma=400, n_time=400):
    """Reproduce the original shared jet-scale profile (r_com=max(0.06/Gj*d, 1.5e15), esc=20)."""
    d_orig_fr = np.array([0.20, 0.5, 0.8, 1.0, 1.3, 1.8, 2.5, 4.0, 7.0, 11.0, 16.0, 22.0, 30.0, 42.0, 58.0])
    out = {}
    for src, b in base.items():
        rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        clag, l6, tdec, g2f, utot = [], [], [], [], []
        for fr in d_orig_fr:
            d_cm = fr * rf.R_BLR
            B_d = float(b_conical_G(d_cm))
            r_com = max(0.06 * (1.0 / Gj) * d_cm, 1.5e15)
            tv = rf.tau_gg(E_OBS_GRID * (1.0 + z), d_cm)
            k = solve_flare_kinetics(rf, d_cm, z, Gj, dj, B_d, r_com,
                                     n_gamma=n_gamma, n_time=n_time, esc_factor=20.0,
                                     tau_vec_precomp=tv, compute_lag=False, compute_lccf_6hr=True)
            clag.append(k['cent_lag_hr']); l6.append(k['lccf_6hr_hr']); tdec.append(k['tau_decay_316_hr'])
            g2f.append(k['mean_g2_fkn']); utot.append(k['u_BLR_com'] + k['u_DT_com'] + k['u_AD_com'])
        out[src] = dict(d_kin_fr=d_orig_fr, cent_lag_hr=np.array(clag), lccf_6hr_hr=np.array(l6),
                        tau_decay_hr=np.array(tdec), mean_g2_fkn=np.array(g2f), u_tot_com=np.array(utot))
    return out


# ---------------------------------------------------------------------------
# 2. Mechanism-Specific 400x400 Kinetic Profiles (Exact 6-hr Welsh LCCF + Centroid)
# ---------------------------------------------------------------------------
def build_mechanism_profiles(base, opening_mode='vlba', f_p_C=F_P_FIDUCIAL, sigma_C=15.0,
                             mu_eff_C=60.0, include_B_ablations=False, n_gamma=400, n_time=400):
    """
    Compute exact 400x400 mechanism-specific kinetic profiles (returning BOTH exact 6-hr
    Welsh LCCF peak lags lccf_6hr_hr and continuous centroid lags cent_lag_hr) for every
    FSRQ under native light-crossing injection (t'_inj = r'/c), plus reusable kinematics
    and comoving fields for flare-specific variability-bound-matched injection profiles.
    """
    nd = len(D_KIN_FR)
    nf = len(F_GRID_B_KIN)
    profs = {}

    for src, b in base.items():
        rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        tk = b['tau_kin_mat']; cf_jet = b['cf_jet_kin']
        thj = (0.25 / Gj) if opening_mode == 'vlba' else ((1.0 / Gj) if opening_mode == 'invG' else 0.15)

        B_l6 = np.zeros((nf, nd)); B_cent = np.zeros((nf, nd)); B_tdec = np.zeros((nf, nd)); B_cd = np.zeros((nf, nd))
        g2f_jet = np.zeros(nd)
        cf_b_all = []
        B_abl = {}
        if include_B_ablations:
            for vn in ('B_comp_esc20', 'B_uncomp_esc3', 'B_cap3_esc3', 'B_cap3_esc20'):
                B_abl[vn] = dict(l6=np.zeros((nf, nd)), cent=np.zeros((nf, nd)),
                                 tdec=np.zeros((nf, nd)), cd=np.zeros((nf, nd)))

        for ifp, fp in enumerate(F_GRID_B_KIN):
            dec_f = 0.75 + 0.25 * fp
            G_b = max(Gj * dec_f, 1.5)
            d_b = max(dj * dec_f, 1.5)
            cf_b_list = cf_jet if fp == 1.0 else [rf.comoving_fields(fr * rf.R_BLR, G_b) for fr in D_KIN_FR]
            cf_b_all.append(cf_b_list)
            for idr, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR
                B0 = float(b_conical_G(d_cm))
                r_val = max(fp * thj * d_cm, 1.0e14)
                k = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0 / fp, r_val,
                                         n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_SHOCK,
                                         tau_vec_precomp=tk[idr], cf_precomp=cf_b_list[idr],
                                         compute_lag=False, compute_lccf_6hr=True)
                B_l6[ifp, idr] = k['lccf_6hr_hr']
                B_cent[ifp, idr] = k['cent_lag_hr']
                B_tdec[ifp, idr] = k['tau_decay_316_hr']
                B_cd[ifp, idr] = (k['u_BLR_com'] + k['u_DT_com'] + k['u_AD_com']) / k['u_B']
                if fp == 1.0:
                    g2f_jet[idr] = k['mean_g2_fkn']
                if include_B_ablations:
                    k20 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0 / fp, r_val,
                                               n_gamma=n_gamma, n_time=n_time, esc_factor=20.0,
                                               tau_vec_precomp=tk[idr], cf_precomp=cf_b_list[idr],
                                               compute_lag=False, compute_lccf_6hr=True)
                    B_abl['B_comp_esc20']['l6'][ifp, idr] = k20['lccf_6hr_hr']
                    B_abl['B_comp_esc20']['cent'][ifp, idr] = k20['cent_lag_hr']
                    B_abl['B_comp_esc20']['tdec'][ifp, idr] = k20['tau_decay_316_hr']
                    B_abl['B_comp_esc20']['cd'][ifp, idr] = (k20['u_BLR_com'] + k20['u_DT_com'] + k20['u_AD_com']) / k20['u_B']
                    if fp == 1.0:
                        B_abl['B_uncomp_esc3']['l6'][ifp, idr] = B_l6[ifp, idr]
                        B_abl['B_uncomp_esc3']['cent'][ifp, idr] = B_cent[ifp, idr]
                        B_abl['B_uncomp_esc3']['tdec'][ifp, idr] = B_tdec[ifp, idr]
                        B_abl['B_uncomp_esc3']['cd'][ifp, idr] = B_cd[ifp, idr]
                    else:
                        ku = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0, r_val,
                                                  n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_SHOCK,
                                                  tau_vec_precomp=tk[idr], cf_precomp=cf_b_list[idr],
                                                  compute_lag=False, compute_lccf_6hr=True)
                        B_abl['B_uncomp_esc3']['l6'][ifp, idr] = ku['lccf_6hr_hr']
                        B_abl['B_uncomp_esc3']['cent'][ifp, idr] = ku['cent_lag_hr']
                        B_abl['B_uncomp_esc3']['tdec'][ifp, idr] = ku['tau_decay_316_hr']
                        B_abl['B_uncomp_esc3']['cd'][ifp, idr] = (ku['u_BLR_com'] + ku['u_DT_com'] + ku['u_AD_com']) / ku['u_B']
                    B_cap = min(B0 / fp, 3.0 * B0)
                    if abs(B_cap - B0 / fp) < 1e-12:
                        for kk, src_m in [('l6', B_l6), ('cent', B_cent), ('tdec', B_tdec), ('cd', B_cd)]:
                            B_abl['B_cap3_esc3'][kk][ifp, idr] = src_m[ifp, idr]
                        for kk in ('l6', 'cent', 'tdec', 'cd'):
                            B_abl['B_cap3_esc20'][kk][ifp, idr] = B_abl['B_comp_esc20'][kk][ifp, idr]
                    else:
                        kc3 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B_cap, r_val,
                                                   n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_SHOCK,
                                                   tau_vec_precomp=tk[idr], cf_precomp=cf_b_list[idr],
                                                   compute_lag=False, compute_lccf_6hr=True)
                        B_abl['B_cap3_esc3']['l6'][ifp, idr] = kc3['lccf_6hr_hr']
                        B_abl['B_cap3_esc3']['cent'][ifp, idr] = kc3['cent_lag_hr']
                        B_abl['B_cap3_esc3']['tdec'][ifp, idr] = kc3['tau_decay_316_hr']
                        B_abl['B_cap3_esc3']['cd'][ifp, idr] = (kc3['u_BLR_com'] + kc3['u_DT_com'] + kc3['u_AD_com']) / kc3['u_B']
                        kc320 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B_cap, r_val,
                                                     n_gamma=n_gamma, n_time=n_time, esc_factor=20.0,
                                                     tau_vec_precomp=tk[idr], cf_precomp=cf_b_list[idr],
                                                     compute_lag=False, compute_lccf_6hr=True)
                        B_abl['B_cap3_esc20']['l6'][ifp, idr] = kc320['lccf_6hr_hr']
                        B_abl['B_cap3_esc20']['cent'][ifp, idr] = kc320['cent_lag_hr']
                        B_abl['B_cap3_esc20']['tdec'][ifp, idr] = kc320['tau_decay_316_hr']
                        B_abl['B_cap3_esc20']['cd'][ifp, idr] = (kc320['u_BLR_com'] + kc320['u_DT_com'] + kc320['u_AD_com']) / kc320['u_B']

        th_obs_s, th_rec_s = source_viewing_angles(Gj, dj)
        pk_list = []; cf_c_list = []
        for idr, fr in enumerate(D_KIN_FR):
            d_cm = fr * rf.R_BLR
            pk = plasmoid_terminal_kinematics(
                rf, d_cm, Gj, th_obs_s, th_rec_s,
                sigma=sigma_C, f_p=f_p_C, theta_j_rad=thj, mu_eff=mu_eff_C,
                g2_fkn_eff=float(g2f_jet[idr]), cf_precomp=cf_jet[idr]
            )
            pk_list.append(pk)
            cf_c_list.append(rf.comoving_fields(d_cm, pk['Gamma_lab']))

        C_variants = {}
        for mname, force_b1, esc_u in [
            ('C_fast_closed', False, ESC_CLOSED),
            ('C_fast_esc20',  False, 20.0),
            ('C_fast_esc3',   False, ESC_SHOCK),
            ('C_b1_closed',   True,  ESC_CLOSED),
        ]:
            cl6 = np.zeros(nd); ccent = np.zeros(nd); ctdec = np.zeros(nd); ccd = np.zeros(nd)
            cboost = np.zeros(nd); cGp = np.zeros(nd); cGlab = np.zeros(nd)
            for idr, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR
                B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
                r_p = max(f_p_C * thj * d_cm, 1.0e14)
                if force_b1:
                    G_tot, d_tot, b_val, Gp_val = Gj, dj, 1.0, 1.0
                    cf_use = cf_jet[idr]
                else:
                    pk = pk_list[idr]
                    G_tot, d_tot, b_val, Gp_val = pk['Gamma_lab'], pk['delta_p'], pk['minijet_boost'], pk['Gamma_p']
                    cf_use = cf_c_list[idr]
                k = solve_flare_kinetics(rf, d_cm, z, G_tot, d_tot, B_p, r_p,
                                         n_gamma=n_gamma, n_time=n_time, esc_factor=esc_u,
                                         tau_vec_precomp=tk[idr], cf_precomp=cf_use,
                                         compute_lag=False, compute_lccf_6hr=True)
                cl6[idr] = k['lccf_6hr_hr']
                ccent[idr] = k['cent_lag_hr']
                ctdec[idr] = k['tau_decay_316_hr']
                ccd[idr] = (k['u_BLR_com'] + k['u_DT_com'] + k['u_AD_com']) / k['u_B']
                cboost[idr] = b_val; cGp[idr] = Gp_val; cGlab[idr] = G_tot
            C_variants[mname] = dict(l6=cl6, cent=ccent, tdec=ctdec, cd=ccd, boost=cboost, Gp=cGp, Glab=cGlab)

        profs[src] = dict(
            thj=thj, g2f_jet=g2f_jet, cf_b_all=cf_b_all, pk_list=pk_list, cf_c_list=cf_c_list,
            B_l6=B_l6, B_cent=B_cent, B_tdec=B_tdec, B_cd=B_cd, B_ablations=B_abl,
            C=C_variants,
        )
    return profs


def build_flare_tauobs_lag_profiles(base, flares, mech_profs, f_p_C=F_P_FIDUCIAL,
                                    include_B_ablations=False, n_gamma=400, n_time=400):
    """
    For every non-negative-lag Acharyya+2021 flare (8 flares across 5 FSRQs), compute exact
    400x400 6-hour Welsh LCCF peak lags for EVERY mechanism (Models A, B, optional Model B
    ablations, and all Model C variants) using an injection duration strictly consistent with
    that flare's observed variability bound: sigma_{inj,obs} = tau_obs = tau_int * (1 + z).
    """
    nd = len(D_KIN_FR)
    nf = len(F_GRID_B_KIN)
    out = {}

    for fl in flares:
        if not np.isfinite(fl['lag_hr']) or fl['lag_hr'] < -3.0:
            continue
        src = fl['source']; b = base[src]; mp = mech_profs[src]
        rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        tk = b['tau_kin_mat']; cf_jet = b['cf_jet_kin']; thj = mp['thj']
        tau_obs_hr = fl['tau_hr'] * (1.0 + z)

        def tinj_for(r_cm, delta_val):
            t_lc_hr = r_cm * (1.0 + z) / (C_CGS * delta_val * 3600.0)
            return max(tau_obs_hr / max(t_lc_hr, 1e-6), 0.05)

        B_l6 = np.zeros((nf, nd)); B_cent = np.zeros((nf, nd))
        B_abl_l6 = {}
        if include_B_ablations:
            for vn in ('B_comp_esc20', 'B_uncomp_esc3', 'B_cap3_esc3', 'B_cap3_esc20'):
                B_abl_l6[vn] = np.zeros((nf, nd))

        for ifp, fp in enumerate(F_GRID_B_KIN):
            dec_f = 0.75 + 0.25 * fp
            G_b = max(Gj * dec_f, 1.5); d_b = max(dj * dec_f, 1.5)
            cf_b_list = mp['cf_b_all'][ifp]
            for idr, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR; B0 = float(b_conical_G(d_cm))
                r_val = max(fp * thj * d_cm, 1.0e14)
                tfac = tinj_for(r_val, d_b)
                k = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0 / fp, r_val,
                                         n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                         esc_factor=ESC_SHOCK, tau_vec_precomp=tk[idr],
                                         cf_precomp=cf_b_list[idr], compute_lag=False, compute_lccf_6hr=True)
                B_l6[ifp, idr] = k['lccf_6hr_hr']
                B_cent[ifp, idr] = k['cent_lag_hr']
                if include_B_ablations:
                    k20 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0 / fp, r_val,
                                               n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                               esc_factor=20.0, tau_vec_precomp=tk[idr],
                                               cf_precomp=cf_b_list[idr], compute_lag=False, compute_lccf_6hr=True)
                    B_abl_l6['B_comp_esc20'][ifp, idr] = k20['lccf_6hr_hr']
                    if fp == 1.0:
                        B_abl_l6['B_uncomp_esc3'][ifp, idr] = B_l6[ifp, idr]
                    else:
                        ku = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B0, r_val,
                                                  n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                                  esc_factor=ESC_SHOCK, tau_vec_precomp=tk[idr],
                                                  cf_precomp=cf_b_list[idr], compute_lag=False, compute_lccf_6hr=True)
                        B_abl_l6['B_uncomp_esc3'][ifp, idr] = ku['lccf_6hr_hr']
                    B_cap = min(B0 / fp, 3.0 * B0)
                    if abs(B_cap - B0 / fp) < 1e-12:
                        B_abl_l6['B_cap3_esc3'][ifp, idr] = B_l6[ifp, idr]
                        B_abl_l6['B_cap3_esc20'][ifp, idr] = B_abl_l6['B_comp_esc20'][ifp, idr]
                    else:
                        kc3 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B_cap, r_val,
                                                   n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                                   esc_factor=ESC_SHOCK, tau_vec_precomp=tk[idr],
                                                   cf_precomp=cf_b_list[idr], compute_lag=False, compute_lccf_6hr=True)
                        B_abl_l6['B_cap3_esc3'][ifp, idr] = kc3['lccf_6hr_hr']
                        kc320 = solve_flare_kinetics(rf, d_cm, z, G_b, d_b, B_cap, r_val,
                                                     n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                                     esc_factor=20.0, tau_vec_precomp=tk[idr],
                                                     cf_precomp=cf_b_list[idr], compute_lag=False, compute_lccf_6hr=True)
                        B_abl_l6['B_cap3_esc20'][ifp, idr] = kc320['lccf_6hr_hr']

        C_l6 = {}; C_cent = {}
        for mname, force_b1, esc_u in [
            ('C_fast_closed', False, ESC_CLOSED),
            ('C_fast_esc20',  False, 20.0),
            ('C_fast_esc3',   False, ESC_SHOCK),
            ('C_b1_closed',   True,  ESC_CLOSED),
        ]:
            cl6 = np.zeros(nd); ccent = np.zeros(nd)
            for idr, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR
                B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
                r_p = max(f_p_C * thj * d_cm, 1.0e14)
                if force_b1:
                    G_tot, d_tot, cf_use = Gj, dj, cf_jet[idr]
                else:
                    pk = mp['pk_list'][idr]
                    G_tot, d_tot, cf_use = pk['Gamma_lab'], pk['delta_p'], mp['cf_c_list'][idr]
                tfac = tinj_for(r_p, d_tot)
                k = solve_flare_kinetics(rf, d_cm, z, G_tot, d_tot, B_p, r_p,
                                         n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                         esc_factor=esc_u, tau_vec_precomp=tk[idr],
                                         cf_precomp=cf_use, compute_lag=False, compute_lccf_6hr=True)
                cl6[idr] = k['lccf_6hr_hr']; ccent[idr] = k['cent_lag_hr']
            C_l6[mname] = cl6; C_cent[mname] = ccent

        out[fl['id']] = dict(tau_obs_hr=round(tau_obs_hr, 3), B_l6=B_l6, B_cent=B_cent,
                             B_abl_l6=B_abl_l6, C_l6=C_l6, C_cent=C_cent)
    return out


def build_modelC_only_profile(base, flares, vlba_profs, f_p_C=F_P_FIDUCIAL, sigma_C=15.0,
                              mu_eff_C=60.0, n_gamma=400, n_time=400):
    """Build Model C_fast_closed profiles (both source-level & flare-tauobs 6-hr LCCF) for (f_p, mu_eff) sweeps."""
    nd = len(D_KIN_FR)
    src_out = {}; fl_out = {}
    for src, b in base.items():
        rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        tk = b['tau_kin_mat']; cf_jet = b['cf_jet_kin']
        thj = 0.25 / Gj; th_obs_s, th_rec_s = source_viewing_angles(Gj, dj)
        g2f_jet = vlba_profs[src]['g2f_jet']
        cl6 = np.zeros(nd); ctdec = np.zeros(nd); ccd = np.zeros(nd); cboost = np.zeros(nd)
        pk_l = []; cf_l = []
        for idr, fr in enumerate(D_KIN_FR):
            d_cm = fr * rf.R_BLR
            B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
            r_p = max(f_p_C * thj * d_cm, 1.0e14)
            pk = plasmoid_terminal_kinematics(rf, d_cm, Gj, th_obs_s, th_rec_s,
                                              sigma=sigma_C, f_p=f_p_C, theta_j_rad=thj,
                                              mu_eff=mu_eff_C, g2_fkn_eff=float(g2f_jet[idr]),
                                              cf_precomp=cf_jet[idr])
            cf_p = rf.comoving_fields(d_cm, pk['Gamma_lab'])
            pk_l.append(pk); cf_l.append(cf_p)
            k = solve_flare_kinetics(rf, d_cm, z, pk['Gamma_lab'], pk['delta_p'], B_p, r_p,
                                     n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED,
                                     tau_vec_precomp=tk[idr], cf_precomp=cf_p,
                                     compute_lag=False, compute_lccf_6hr=True)
            cl6[idr] = k['lccf_6hr_hr']; ctdec[idr] = k['tau_decay_316_hr']
            ccd[idr] = (k['u_BLR_com'] + k['u_DT_com'] + k['u_AD_com']) / k['u_B']
            cboost[idr] = pk['minijet_boost']
        src_out[src] = dict(l6=cl6, tdec=ctdec, cd=ccd, boost=cboost, pk_l=pk_l, cf_l=cf_l)

    for fl in flares:
        if not np.isfinite(fl['lag_hr']) or fl['lag_hr'] < -3.0:
            continue
        src = fl['source']; b = base[src]; rf = b['rf']; z = b['z']; Gj = b['Gamma_j']
        thj = 0.25 / Gj; tk = b['tau_kin_mat']; tau_obs_hr = fl['tau_hr'] * (1.0 + z)
        cl6 = np.zeros(nd)
        for idr, fr in enumerate(D_KIN_FR):
            d_cm = fr * rf.R_BLR; B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
            r_p = max(f_p_C * thj * d_cm, 1.0e14)
            pk = src_out[src]['pk_l'][idr]; cf_p = src_out[src]['cf_l'][idr]
            t_lc_hr = r_p * (1.0 + z) / (C_CGS * pk['delta_p'] * 3600.0)
            tfac = max(tau_obs_hr / max(t_lc_hr, 1e-6), 0.05)
            k = solve_flare_kinetics(rf, d_cm, z, pk['Gamma_lab'], pk['delta_p'], B_p, r_p,
                                     n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                     esc_factor=ESC_CLOSED, tau_vec_precomp=tk[idr], cf_precomp=cf_p,
                                     compute_lag=False, compute_lccf_6hr=True)
            cl6[idr] = k['lccf_6hr_hr']
        fl_out[fl['id']] = cl6
    return dict(src=src_out, fl_l6=fl_out)


# ---------------------------------------------------------------------------
# 3. Construct Unified 28-Flare Catalog with Explicit Temporal Opacity Matching
# ---------------------------------------------------------------------------
def build_flare_list(df_src, df_a21, df_m19, base):
    src_map = {r['source']: r for _, r in df_src.iterrows()}
    flares = []
    for idx, r in df_a21.iterrows():
        src = r['source']
        b = base[src]
        in_win = (src, r['flare_label']) in A21_WINDOW_MATCHED
        dmin_win = d_min_opacity(b['d_grid'], b['tau_a21_window'], tau_thresh=2.0) if (in_win and b['tau_a21_window'] is not None) else 0.0
        flares.append(dict(
            catalog='Acharyya21', id=f"A21_{idx+1:02d}", source=src, label=r['flare_label'],
            Tstart_MJD=float(r['Tstart_MJD']), Tstop_MJD=float(r['Tstop_MJD']),
            tau_hr=float(r['tau_int_hr']), e_tau_hr=float(r['e_tau_int_hr']),
            lag_hr=float(r['lccf_lag_hr']) if np.isfinite(r['lccf_lag_hr']) else np.nan,
            e_lag_hr=float(r['e_lccf_lag_hr']) if np.isfinite(r['e_lccf_lag_hr']) else np.nan,
            Fpeak=float(r['Fpeak_1e6']),
            E_vhe_GeV=float(src_map[src]['Emax_GeV_a21']),
            Emax_MJD_8yr=b['Emax_MJD_8yr'],
            vhe_blr=src_map[src]['vhe_blr_a21'],
            opacity_strict_matched=False,
            opacity_window_matched=bool(in_win),
            dmin_vhe_strict_RBLR=0.0,
            dmin_vhe_window_RBLR=dmin_win,
            rlim_pub_cm=np.nan, tau_decay_hr=np.nan, e_tau_decay_hr=np.nan,
        ))
    for idx, r in df_m19.iterrows():
        src = r['source']; sr = src_map[src]; b = base[src]
        tau_hep = b['tau_m19_by_idx'][int(idx)]
        dmin_hep = d_min_opacity(b['d_grid'], tau_hep, tau_thresh=2.0)
        rlim_cm = float(r['rlim_1e17cm']) * 1e17
        rlim_RBLR = rlim_cm / b['R_BLR_cm']
        t_var = max(float(r['tau_decay_hr']), 0.3) / (1.0 + float(sr['z']))
        e_tvar = max(float(r['e_tau_decay_hr']), 0.2) / (1.0 + float(sr['z']))
        flares.append(dict(
            catalog='Meyer19', id=f"M19_{idx+1:02d}", m19_idx=int(idx), source=src,
            label=f"MJD {r['t0_MJD']:.0f}",
            Tstart_MJD=float(r['t0_MJD']), Tstop_MJD=float(r['t0_MJD']) + float(r['dt_days']),
            tau_hr=t_var, e_tau_hr=e_tvar,
            lag_hr=np.nan, e_lag_hr=np.nan,
            Fpeak=np.nan, E_vhe_GeV=float(r['EHEP_GeV']),
            Emax_MJD_8yr=np.nan, vhe_blr='Meyer19_rlim',
            opacity_strict_matched=True,
            opacity_window_matched=True,
            dmin_vhe_strict_RBLR=max(dmin_hep, rlim_RBLR),
            dmin_vhe_window_RBLR=max(dmin_hep, rlim_RBLR),
            rlim_pub_cm=rlim_cm,
            tau_decay_hr=float(r['tau_decay_hr']), e_tau_decay_hr=float(r['e_tau_decay_hr']),
        ))
    return flares


# ---------------------------------------------------------------------------
# 4. Transparent Reproduction of Legacy Shared Jet-Scale Baseline (VLBA)
# ---------------------------------------------------------------------------
def evaluate_shared_jetscale_baseline(df_src, flares, base, jet_profs, n_mc=8000, seed=5791):
    """
    Reproduce the original round-1 shared jet-scale baseline (unmatched 8-yr opacity +
    uncalibrated centroid proxy on shared esc=20 profile) with the corrected Jones kernel,
    for historical audit continuity alongside our revised mechanism-specific comparison.
    """
    rng = np.random.default_rng(seed)
    src_map = {r['source']: r for _, r in df_src.iterrows()}
    d_cand = np.geomspace(0.20, 50.0, 90)
    f_grid_B = np.geomspace(0.05, 1.0, 25)

    # Legacy 8-yr source-level tau_emax computed ONLY inside this historical audit function
    legacy_tau_emax = {}
    for src, b in base.items():
        rf = b['rf']; z = b['z']
        legacy_tau_emax[src] = np.array([rf.tau_gg(b['Emax_GeV_8yr'] * (1.0 + z), fr * rf.R_BLR) for fr in b['d_grid']])

    src_drag = {}
    for src, b in base.items():
        rf = b['rf']; Gj = b['Gamma_j']; jp = jet_profs[src]
        g2f_c = np.interp(d_cand, jp['d_kin_fr'], jp['mean_g2_fkn'])
        boost_c = np.empty_like(d_cand); Glab_rat_c = np.empty_like(d_cand)
        for idc, fr in enumerate(d_cand):
            pk = plasmoid_terminal_kinematics(rf, fr * rf.R_BLR, Gj, 1.0 / Gj, 0.5 * np.pi,
                                              sigma=15.0, f_p=0.025, mu_eff=60.0, g2_fkn_eff=float(g2f_c[idc]))
            boost_c[idc] = pk['minijet_boost']; Glab_rat_c[idc] = pk['Gamma_lab'] / Gj
        src_drag[src] = dict(boost=boost_c, Glab_rat=Glab_rat_c)

    sums = {k: 0.0 for k in (
        'A_28_cd', 'Bpf_28_cd', 'C_28_cd_orig', 'C_28_cd_eqlag', 'C_28_cd_b1', 'C_28_cd_nocaus',
        'A_26_cd', 'Bpf_26_cd', 'C_26_cd',
        'A_28_nocd', 'Bpf_28_nocd', 'C_28_nocd_eqlag',
        'A_26_nocd', 'Bpf_26_nocd', 'C_26_nocd',
    )}
    Bg_cd = np.zeros((len(flares), len(f_grid_B)))
    Bg_nocd = np.zeros((len(flares), len(f_grid_B)))
    is_neg = np.zeros(len(flares), dtype=bool)

    for ifl, fl in enumerate(flares):
        src = fl['source']; sr = src_map[src]; b = base[src]; jp = jet_profs[src]
        R_BLR_cm = b['R_BLR_cm']
        Gj0, eGj = float(sr['Gamma_vlba']), float(sr['e_Gamma'])
        dj0, edj = float(sr['delta_vlba']), float(sr['e_delta'])
        Gj_mc = np.clip(rng.normal(Gj0, eGj, n_mc), 3.0, 60.0)
        dj_mc = np.clip(rng.normal(dj0, edj, n_mc), 2.5, 70.0)
        tau_mc = np.clip(rng.normal(fl['tau_hr'], fl['e_tau_hr'], n_mc), 0.15, 200.0)
        rblr_mc = 10.0**rng.normal(0.0, 0.25, n_mc)
        thj_mc = rng.uniform(0.15, 0.35, n_mc) / Gj_mc
        dmax_A_mc = (C_CGS * dj_mc * (tau_mc * 3600.0)) / (thj_mc * R_BLR_cm * rblr_mc)
        _ = rng.normal(0.0, 0.12, n_mc); _ = rng.uniform(0.05, 0.30, n_mc)
        _ = rng.uniform(0.02, 0.15, n_mc); _ = rng.uniform(0.50, 1.00, n_mc)

        med_thj = float(np.median(thj_mc))
        sig_log_caus = float(np.std(np.log10(dmax_A_mc)))
        dmax_A_nom = (C_CGS * dj0 * (fl['tau_hr'] * 3600.0)) / (med_thj * R_BLR_cm)
        tau_c = np.interp(d_cand, b['d_grid'], legacy_tau_emax[src])
        if fl['catalog'] == 'Meyer19':
            rlim_R = fl['rlim_pub_cm'] / R_BLR_cm
            chi2_op = np.where(d_cand < rlim_R, ((np.log10(rlim_R / d_cand)) / 0.12)**2, 0.0)
        else:
            chi2_op = np.where(tau_c > 2.0, ((tau_c - 2.0) / 1.2)**2, 0.0) if fl['vhe_blr'] == 'Incompatible' else np.where(tau_c > 5.0, ((tau_c - 5.0) / 2.0)**2, 0.0)

        clag_c = np.interp(d_cand, jp['d_kin_fr'], jp['cent_lag_hr'])
        tdec_c = np.interp(d_cand, jp['d_kin_fr'], jp['tau_decay_hr'])
        uext_c = np.interp(d_cand, jp['d_kin_fr'], jp['u_tot_com'])
        uB0_c = (b_conical_G(d_cand * R_BLR_cm)**2) / (8.0 * np.pi)

        has_neg = np.isfinite(fl['lag_hr']) and (fl['lag_hr'] < -3.0)
        is_neg[ifl] = has_neg
        if np.isfinite(fl['lag_hr']):
            if has_neg:
                chi2_lag_eq = np.full_like(d_cand, min((fl['lag_hr'] / max(fl['e_lag_hr'], 1.5))**2, 25.0))
                chi2_lag_C0 = np.zeros_like(d_cand)
            else:
                chi2_lag_eq = ((fl['lag_hr'] - clag_c) / np.hypot(fl['e_lag_hr'], 1.5))**2
                chi2_lag_C0 = chi2_lag_eq.copy()
        else:
            chi2_lag_eq = np.zeros_like(d_cand); chi2_lag_C0 = np.zeros_like(d_cand)
        chi2_dec = ((fl['tau_decay_hr'] - tdec_c) / np.hypot(fl['e_tau_decay_hr'], 0.35 * max(fl['tau_decay_hr'], 1.0)))**2 if fl['catalog'] == 'Meyer19' else np.zeros_like(d_cand)

        c_caus_A = np.where(d_cand > dmax_A_nom, (np.log10(d_cand / dmax_A_nom) / sig_log_caus)**2, 0.0)
        cA_cd = float(np.min(c_caus_A + cd_penalty(uext_c / uB0_c) + chi2_op + chi2_lag_eq + chi2_dec))
        cA_nocd = float(np.min(c_caus_A + chi2_op + chi2_lag_eq + chi2_dec))

        b_cd_list, b_nocd_list = [], []
        for ifp, fp in enumerate(f_grid_B):
            dmax_Bf = (0.75 + 0.25 * fp) * dmax_A_nom / fp
            cc = np.where(d_cand > dmax_Bf, (np.log10(d_cand / dmax_Bf) / sig_log_caus)**2, 0.0)
            v_cd = float(np.min(cc + cd_penalty(uext_c / (uB0_c / (fp * fp))) + chi2_op + chi2_lag_eq + chi2_dec))
            v_nc = float(np.min(cc + chi2_op + chi2_lag_eq + chi2_dec))
            b_cd_list.append(v_cd); b_nocd_list.append(v_nc)
            Bg_cd[ifl, ifp] = v_cd; Bg_nocd[ifl, ifp] = v_nc
        cB_cd = float(min(b_cd_list)); cB_nocd = float(min(b_nocd_list))

        boost_c = src_drag[src]['boost']; Glab_rat = src_drag[src]['Glab_rat']
        c_caus_C = np.where(d_cand > dmax_A_nom * boost_c / 0.025, (np.log10(d_cand / (dmax_A_nom * boost_c / 0.025)) / sig_log_caus)**2, 0.0)
        c_caus_Cb1 = np.where(d_cand > dmax_A_nom / 0.025, (np.log10(d_cand / (dmax_A_nom / 0.025)) / sig_log_caus)**2, 0.0)
        c_cd_C = cd_penalty((Glab_rat**2) * uext_c / uB0_c)

        cC_orig = float(np.min(c_caus_C + c_cd_C + chi2_op + chi2_lag_C0 + chi2_dec))
        cC_eqlag = float(np.min(c_caus_C + c_cd_C + chi2_op + chi2_lag_eq + chi2_dec))
        cC_b1 = float(np.min(c_caus_Cb1 + c_cd_C + chi2_op + chi2_lag_C0 + chi2_dec))
        cC_nocaus = float(np.min(c_cd_C + chi2_op + chi2_lag_C0 + chi2_dec))
        cC_nocd_eq = float(np.min(c_caus_C + chi2_op + chi2_lag_eq + chi2_dec))

        sums['A_28_cd'] += cA_cd; sums['Bpf_28_cd'] += cB_cd
        sums['C_28_cd_orig'] += cC_orig; sums['C_28_cd_eqlag'] += cC_eqlag
        sums['C_28_cd_b1'] += cC_b1; sums['C_28_cd_nocaus'] += cC_nocaus
        sums['A_28_nocd'] += cA_nocd; sums['Bpf_28_nocd'] += cB_nocd; sums['C_28_nocd_eqlag'] += cC_nocd_eq
        if not has_neg:
            sums['A_26_cd'] += cA_cd; sums['Bpf_26_cd'] += cB_cd; sums['C_26_cd'] += cC_orig
            sums['A_26_nocd'] += cA_nocd; sums['Bpf_26_nocd'] += cB_nocd; sums['C_26_nocd'] += cC_nocd_eq

    sums['Bg_28_cd'] = float(np.min(np.sum(Bg_cd, axis=0)))
    sums['Bg_28_nocd'] = float(np.min(np.sum(Bg_nocd, axis=0)))
    sums['Bg_26_nocd'] = float(np.min(np.sum(Bg_nocd[~is_neg], axis=0)))
    return {k: round(v, 2) for k, v in sums.items()}


# ---------------------------------------------------------------------------
# 5. Primary Equal-Terms Mechanism-Specific Evaluation (Flare-Matched Opacity + 6-hr LCCF)
# ---------------------------------------------------------------------------
def evaluate_28_flares_mechanism_specific(df_src, flares, base, mech_profs, tauobs_profs=None,
                                          n_mc=8000, seed=5791, opening_mode='vlba',
                                          f_p_C=F_P_FIDUCIAL, include_B_ablations=False,
                                          lag_mode='lccf_6hr_tauobs', opacity_mode='strict_matched'):
    """
    Evaluate Models A, B (global & per-flare), and C (plus full plasmoid mechanism ablations)
    using each model's OWN 400x400 kinetic profiles, strictly equal negative-lag treatment,
    flare-matched opacity limits, and measured 6-hour Welsh LCCF correlation peaks:
      - lag_mode:
          * 'lccf_6hr_tauobs' (PRIMARY): exact 6-hr Welsh LCCF peak with variability-bound-
            consistent injection sigma_{inj,obs} = tau_obs = tau_int*(1+z) across all models.
          * 'lccf_6hr_tlc'    (COMPANION): exact 6-hr Welsh LCCF peak with native light-crossing
            injection t'_inj = r'/c.
          * 'cent_proxy_uncalibrated' (CALIBRATION BASELINE): uncalibrated centroid proxy.
      - opacity_mode:
          * 'strict_matched'  (PRIMARY): ONLY the 10 strictly flare-matched Meyer+19 limits
            (dropping all 18 unmatched 8-year Acharyya+21 source-level photons -> N_obs = 58 / 54).
          * 'window_matched'  (SENSITIVITY): Meyer+19 (10) + 3 Acharyya+21 multi-month-window
            photons (CTA 102 Feb 2016, PKS 1502+106 July 2015, 4C 21.35 June 2010 -> N_obs = 61 / 56).
    """
    rng = np.random.default_rng(seed)
    src_map = {r['source']: r for _, r in df_src.iterrows()}
    d_cand = np.geomspace(0.20, 95.0, 110)
    nf = len(F_GRID_B_KIN)

    flare_mc_data = []
    is_neg_mask = np.zeros(len(flares), dtype=bool)
    n_obs_28, n_obs_26 = 0, 0
    n_active_26, n_obs_active_26 = 0, 0

    def get_lag_arrays(fl, mp):
        if lag_mode == 'lccf_6hr_tauobs' and (tauobs_profs is not None) and (fl['id'] in tauobs_profs):
            tp = tauobs_profs[fl['id']]
            return tp['B_l6'], tp['B_abl_l6'], tp['C_l6']
        elif lag_mode == 'cent_proxy_uncalibrated':
            B_a = {vn: mp['B_ablations'][vn]['cent'] for vn in mp['B_ablations']} if include_B_ablations else {}
            C_a = {vn: mp['C'][vn]['cent'] for vn in mp['C']}
            return mp['B_cent'], B_a, C_a
        else:
            B_a = {vn: mp['B_ablations'][vn]['l6'] for vn in mp['B_ablations']} if include_B_ablations else {}
            C_a = {vn: mp['C'][vn]['l6'] for vn in mp['C']}
            return mp['B_l6'], B_a, C_a

    for ifl, fl in enumerate(flares):
        src = fl['source']; sr = src_map[src]; b = base[src]; mp = mech_profs[src]
        R_BLR_cm = b['R_BLR_cm']
        Gj0, eGj = float(sr['Gamma_vlba']), float(sr['e_Gamma'])
        dj0, edj = float(sr['delta_vlba']), float(sr['e_delta'])

        Gj_mc = np.clip(rng.normal(Gj0, eGj, n_mc), 3.0, 60.0)
        dj_mc = np.clip(rng.normal(dj0, edj, n_mc), 2.5, 70.0)
        tau_mc = np.clip(rng.normal(fl['tau_hr'], fl['e_tau_hr'], n_mc), 0.15, 200.0)
        rblr_fac_mc = 10.0**rng.normal(0.0, 0.25, n_mc)
        if opening_mode == 'vlba':
            thj_mc = rng.uniform(0.15, 0.35, n_mc) / Gj_mc
        elif opening_mode == 'canon':
            thj_mc = rng.uniform(0.10, 0.20, n_mc)
        else:
            thj_mc = 1.0 / Gj_mc

        dmax_A_mc = (C_CGS * dj_mc * (tau_mc * 3600.0)) / (thj_mc * R_BLR_cm * rblr_fac_mc)
        med_thj = float(np.median(thj_mc))
        sig_log_caus = float(np.std(np.log10(dmax_A_mc)))
        dmax_A_nom = (C_CGS * dj0 * (fl['tau_hr'] * 3600.0)) / (med_thj * R_BLR_cm)

        has_neg = np.isfinite(fl['lag_hr']) and (fl['lag_hr'] < -3.0)
        has_pos_lag = np.isfinite(fl['lag_hr']) and (fl['lag_hr'] > 6.0)
        is_neg_mask[ifl] = has_neg

        # Flare-matched opacity constraint (Point 3)
        has_op = False
        if fl['catalog'] == 'Meyer19':
            rlim_R = fl['rlim_pub_cm'] / R_BLR_cm
            chi2_op = np.where(d_cand < rlim_R, ((np.log10(rlim_R / d_cand)) / 0.12)**2, 0.0)
            dmin_op = fl['dmin_vhe_strict_RBLR']
            has_op = True
        elif opacity_mode == 'window_matched' and fl['opacity_window_matched'] and (b['tau_a21_window'] is not None):
            tau_c = np.interp(d_cand, b['d_grid'], b['tau_a21_window'])
            chi2_op = np.where(tau_c > 2.0, ((tau_c - 2.0) / 1.2)**2, 0.0) if fl['vhe_blr'] == 'Incompatible' else np.where(tau_c > 5.0, ((tau_c - 5.0) / 2.0)**2, 0.0)
            dmin_op = fl['dmin_vhe_window_RBLR']
            has_op = True
        else:
            chi2_op = np.zeros_like(d_cand)
            dmin_op = 0.0

        obs_this = 1 + (1 if has_op else 0) + (1 if np.isfinite(fl['lag_hr']) else 0) + (1 if fl['catalog'] == 'Meyer19' else 0)
        n_obs_28 += obs_this
        is_active = has_op or np.isfinite(fl['lag_hr']) or (fl['catalog'] == 'Meyer19')
        if not has_neg:
            n_obs_26 += obs_this
            if is_active:
                n_active_26 += 1
                n_obs_active_26 += obs_this

        B_lag_arr, B_abl_lag, C_lag_dict = get_lag_arrays(fl, mp)

        # Equal-terms MC feasibility using each model's own active lag/decay curves
        def model_dmin_need(lag_vec, tdec_vec):
            if has_pos_lag:
                tl = max(fl['lag_hr'] - 1.5 * fl['e_lag_hr'], 3.0)
                idx_l = np.where(lag_vec >= tl)[0]
                if len(idx_l) == 0:
                    return False, 95.0
                return True, max(dmin_op, float(D_KIN_FR[idx_l[0]]))
            elif fl['catalog'] == 'Meyer19' and fl['tau_decay_hr'] > 5.0:
                td = max(fl['tau_decay_hr'] - 1.5 * fl['e_tau_decay_hr'], 3.0)
                idx_d = np.where(tdec_vec >= td)[0]
                if len(idx_d) == 0:
                    return False, 95.0
                return True, max(dmin_op, float(D_KIN_FR[idx_d[0]]))
            return True, dmin_op

        ok_A, dmin_req_A = model_dmin_need(B_lag_arr[-1], mp['B_tdec'][-1])
        if ok_A and dmin_req_A > 0.0:
            dmin_mc_A = dmin_req_A * (10.0**rng.normal(0.0, 0.12, n_mc))
            p_feas_A = float(np.mean(dmax_A_mc >= dmin_mc_A))
        else:
            p_feas_A = 1.0 if ok_A else 0.0

        ok_C, dmin_req_C = model_dmin_need(C_lag_dict['C_fast_closed'], mp['C']['C_fast_closed']['tdec'])
        if ok_C and dmin_req_C > 0.0:
            dmin_mc_C = dmin_req_C * (10.0**rng.normal(0.0, 0.12, n_mc))
            boost_C_mc = np.maximum(1.0, np.interp(dmin_mc_C, D_KIN_FR, mp['C']['C_fast_closed']['boost']) * rng.uniform(0.50, 1.00, n_mc))
            p_feas_C = float(np.mean((dmax_A_mc * boost_C_mc / f_p_C) >= dmin_mc_C))
            p_feas_C_pgs = float(np.mean((dmax_A_mc * boost_C_mc / (PGS16_GROWTH_FAC * f_p_C)) >= dmin_mc_C))
        else:
            p_feas_C = 1.0 if ok_C else 0.0
            p_feas_C_pgs = 1.0 if ok_C else 0.0

        f_ok_obs, f_ok_cd = [], []
        for ifp, fp in enumerate(F_GRID_B_KIN):
            ok_b, d_need = model_dmin_need(B_lag_arr[ifp], mp['B_tdec'][ifp])
            if ok_b:
                f_ok_obs.append((fp, d_need))
                cd_at = float(np.interp(max(d_need, D_KIN_FR[0]), D_KIN_FR, mp['B_cd'][ifp]))
                if cd_at >= 2.0:
                    f_ok_cd.append((fp, d_need))
        if f_ok_obs:
            fp_b, d_nb = max(f_ok_obs, key=lambda x: ((0.75 + 0.25 * x[0]) / x[0]) / max(x[1], 0.01))
            if d_nb > 0.0:
                dmin_mc_B = d_nb * (10.0**rng.normal(0.0, 0.12, n_mc))
                p_feas_B_obs = float(np.mean(((0.75 + 0.25 * fp_b) * dmax_A_mc / fp_b) >= dmin_mc_B))
            else:
                p_feas_B_obs = 1.0
        else:
            p_feas_B_obs = 0.0
        if f_ok_cd:
            fp_b, d_nb = max(f_ok_cd, key=lambda x: ((0.75 + 0.25 * x[0]) / x[0]) / max(x[1], 0.01))
            if d_nb > 0.0:
                dmin_mc_B = d_nb * (10.0**rng.normal(0.0, 0.12, n_mc))
                p_feas_B_cd = float(np.mean(((0.75 + 0.25 * fp_b) * dmax_A_mc / fp_b) >= dmin_mc_B))
            else:
                p_feas_B_cd = 1.0
        else:
            p_feas_B_cd = 0.0

        flare_mc_data.append(dict(
            fl=fl, has_neg=has_neg, is_active=is_active, has_op=has_op,
            dmax_A_nom=dmax_A_nom, sig_log_caus=sig_log_caus,
            chi2_op=chi2_op, B_lag_arr=B_lag_arr, B_abl_lag=B_abl_lag, C_lag_dict=C_lag_dict,
            p_feas_A=p_feas_A, p_feas_B_obs=p_feas_B_obs, p_feas_B_cd=p_feas_B_cd,
            p_feas_C=p_feas_C, p_feas_C_pgs=p_feas_C_pgs,
        ))

    def run_pass(use_cd_prior):
        keys = ['A_conical', 'B_pinch_perflare', 'C_fast_closed', 'C_fast_esc20', 'C_fast_esc3',
                'C_b1_closed', 'C_fast_nocaus', 'C_fast_pgs16', 'C_b1_pgs16']
        if include_B_ablations:
            keys += ['B_comp_esc20_pf', 'B_uncomp_esc3_pf', 'B_cap3_esc3_pf', 'B_cap3_esc20_pf']
        tot28 = {k: 0.0 for k in keys}
        tot26 = {k: 0.0 for k in keys}
        B_glob_mat = np.zeros((len(flares), nf))
        B_abl_glob = {vn: np.zeros((len(flares), nf)) for vn in ('B_comp_esc20', 'B_uncomp_esc3', 'B_cap3_esc3', 'B_cap3_esc20')} if include_B_ablations else {}

        n_pass_26 = {'A_conical': 0, 'B_pinch': 0, 'C_plasmoid': 0, 'C_plasmoid_pgs16': 0}
        flare_rows = []

        for ifl, fd in enumerate(flare_mc_data):
            fl = fd['fl']; src = fl['source']; mp = mech_profs[src]
            dmax_A_nom = fd['dmax_A_nom']; sig_log_caus = fd['sig_log_caus']
            chi2_op = fd['chi2_op']; has_neg = fd['has_neg']
            B_lag_arr = fd['B_lag_arr']; B_abl_lag = fd['B_abl_lag']; C_lag_dict = fd['C_lag_dict']

            def eval_curve(dmax_eff, lag_arr, tdec_arr, cd_arr, drop_caus=False):
                c = chi2_op.copy()
                if not drop_caus:
                    c = c + np.where(d_cand > dmax_eff, (np.log10(d_cand / dmax_eff) / sig_log_caus)**2, 0.0)
                if use_cd_prior:
                    c = c + cd_penalty(cd_arr)
                if np.isfinite(fl['lag_hr']):
                    if has_neg:
                        c = c + min((fl['lag_hr'] / max(fl['e_lag_hr'], 1.5))**2, 25.0)
                    else:
                        c = c + ((fl['lag_hr'] - lag_arr) / np.hypot(fl['e_lag_hr'], 1.5))**2
                if fl['catalog'] == 'Meyer19':
                    c = c + ((fl['tau_decay_hr'] - tdec_arr) / np.hypot(fl['e_tau_decay_hr'], 0.35 * max(fl['tau_decay_hr'], 1.0)))**2
                i_min = int(np.argmin(c))
                return float(c[i_min]), float(d_cand[i_min]), float(lag_arr[i_min])

            b_best = (1e18, 0.0, 1.0, 0.0)
            a_val, d_best_A = 0.0, 0.0
            for ifp, fp in enumerate(F_GRID_B_KIN):
                dm = (0.75 + 0.25 * fp) * dmax_A_nom / fp
                lag_c = np.interp(d_cand, D_KIN_FR, B_lag_arr[ifp])
                tdec_c = np.interp(d_cand, D_KIN_FR, mp['B_tdec'][ifp])
                cd_c = np.interp(d_cand, D_KIN_FR, mp['B_cd'][ifp])
                v, db, lb = eval_curve(dm, lag_c, tdec_c, cd_c)
                B_glob_mat[ifl, ifp] = v
                if v < b_best[0]:
                    b_best = (v, db, float(fp), lb)
                if fp == 1.0:
                    a_val, d_best_A = v, db
            assert b_best[0] <= a_val + 1e-9, f"Monotonicity violation on {fl['id']}: B={b_best[0]} > A={a_val}"

            b_abl_vals = {}
            if include_B_ablations:
                for vn in ('B_comp_esc20', 'B_uncomp_esc3', 'B_cap3_esc3', 'B_cap3_esc20'):
                    best_v = 1e18
                    for ifp, fp in enumerate(F_GRID_B_KIN):
                        dm = (0.75 + 0.25 * fp) * dmax_A_nom / fp
                        v, _, _ = eval_curve(dm,
                                             np.interp(d_cand, D_KIN_FR, B_abl_lag[vn][ifp]),
                                             np.interp(d_cand, D_KIN_FR, mp['B_ablations'][vn]['tdec'][ifp]),
                                             np.interp(d_cand, D_KIN_FR, mp['B_ablations'][vn]['cd'][ifp]))
                        B_abl_glob[vn][ifl, ifp] = v
                        if v < best_v:
                            best_v = v
                    b_abl_vals[vn + '_pf'] = best_v

            cf = mp['C']['C_fast_closed']; c20 = mp['C']['C_fast_esc20']
            c3 = mp['C']['C_fast_esc3']; cb1 = mp['C']['C_b1_closed']
            bf = np.interp(d_cand, D_KIN_FR, cf['boost'])

            c_fc, d_best_C, lag_C_at_db = eval_curve(dmax_A_nom * bf / f_p_C,
                                                     np.interp(d_cand, D_KIN_FR, C_lag_dict['C_fast_closed']),
                                                     np.interp(d_cand, D_KIN_FR, cf['tdec']),
                                                     np.interp(d_cand, D_KIN_FR, cf['cd']))
            c_20, _, _ = eval_curve(dmax_A_nom * bf / f_p_C,
                                    np.interp(d_cand, D_KIN_FR, C_lag_dict['C_fast_esc20']),
                                    np.interp(d_cand, D_KIN_FR, c20['tdec']),
                                    np.interp(d_cand, D_KIN_FR, c20['cd']))
            c_3, _, _ = eval_curve(dmax_A_nom * bf / f_p_C,
                                   np.interp(d_cand, D_KIN_FR, C_lag_dict['C_fast_esc3']),
                                   np.interp(d_cand, D_KIN_FR, c3['tdec']),
                                   np.interp(d_cand, D_KIN_FR, c3['cd']))
            c_b1, d_best_Cb1, lag_Cb1_at_db = eval_curve(dmax_A_nom / f_p_C,
                                                         np.interp(d_cand, D_KIN_FR, C_lag_dict['C_b1_closed']),
                                                         np.interp(d_cand, D_KIN_FR, cb1['tdec']),
                                                         np.interp(d_cand, D_KIN_FR, cb1['cd']))
            c_nc, _, _ = eval_curve(dmax_A_nom * bf / f_p_C,
                                    np.interp(d_cand, D_KIN_FR, C_lag_dict['C_fast_closed']),
                                    np.interp(d_cand, D_KIN_FR, cf['tdec']),
                                    np.interp(d_cand, D_KIN_FR, cf['cd']), drop_caus=True)
            c_pgs, _, _ = eval_curve(dmax_A_nom * bf / (PGS16_GROWTH_FAC * f_p_C),
                                     np.interp(d_cand, D_KIN_FR, C_lag_dict['C_fast_closed']),
                                     np.interp(d_cand, D_KIN_FR, cf['tdec']),
                                     np.interp(d_cand, D_KIN_FR, cf['cd']))
            c_b1_pgs, _, _ = eval_curve(dmax_A_nom / (PGS16_GROWTH_FAC * f_p_C),
                                        np.interp(d_cand, D_KIN_FR, C_lag_dict['C_b1_closed']),
                                        np.interp(d_cand, D_KIN_FR, cb1['tdec']),
                                        np.interp(d_cand, D_KIN_FR, cb1['cd']))

            vals = dict(
                A_conical=a_val, B_pinch_perflare=b_best[0],
                C_fast_closed=c_fc, C_fast_esc20=c_20, C_fast_esc3=c_3,
                C_b1_closed=c_b1, C_fast_nocaus=c_nc,
                C_fast_pgs16=c_pgs, C_b1_pgs16=c_b1_pgs,
            )
            vals.update(b_abl_vals)
            for k, v in vals.items():
                tot28[k] += v
                if not has_neg:
                    tot26[k] += v

            p_feas_B = fd['p_feas_B_cd'] if use_cd_prior else fd['p_feas_B_obs']
            if not has_neg:
                if fd['p_feas_A'] >= 0.05: n_pass_26['A_conical'] += 1
                if p_feas_B >= 0.05: n_pass_26['B_pinch'] += 1
                if fd['p_feas_C'] >= 0.05: n_pass_26['C_plasmoid'] += 1
                if fd['p_feas_C_pgs'] >= 0.05: n_pass_26['C_plasmoid_pgs16'] += 1

            boost_at_db = float(np.interp(d_best_C, D_KIN_FR, cf['boost']))
            cd_at_db = float(np.interp(d_best_C, D_KIN_FR, cf['cd']))
            flare_rows.append(dict(
                id=fl['id'], catalog=fl['catalog'], source=src, label=fl['label'],
                tau_hr=fl['tau_hr'], dmax_A_RBLR=round(dmax_A_nom, 3),
                has_matched_opacity=bool(fd['has_op']), is_active_constrained=bool(fd['is_active']),
                p_feas_A=round(fd['p_feas_A'], 4), p_feas_B=round(p_feas_B, 4),
                p_feas_C=round(fd['p_feas_C'], 4), p_feas_C_pgs16=round(fd['p_feas_C_pgs'], 4),
                chi2_A=round(a_val, 2), d_best_A=round(d_best_A, 2),
                chi2_B_perflare=round(b_best[0], 2), d_best_B=round(b_best[1], 2), f_pinch_best=round(b_best[2], 3),
                chi2_C=round(c_fc, 2), d_best_C=round(d_best_C, 2),
                pred_lag_C_hr=round(lag_C_at_db, 2) if np.isfinite(fl['lag_hr']) else None,
                boost_C_at_dbest=round(boost_at_db, 2), CD_C_at_dbest=round(cd_at_db, 2),
                chi2_C_b1=round(c_b1, 2), d_best_C_b1=round(d_best_Cb1, 2),
                pred_lag_Cb1_hr=round(lag_Cb1_at_db, 2) if np.isfinite(fl['lag_hr']) else None,
                chi2_C_esc20=round(c_20, 2), chi2_C_esc3=round(c_3, 2), chi2_C_pgs16=round(c_pgs, 2),
                has_neg_lag=bool(has_neg),
                Fpeak=None if not np.isfinite(fl['Fpeak']) else fl['Fpeak'],
                lag_hr=None if not np.isfinite(fl['lag_hr']) else fl['lag_hr'],
            ))

        Bg28_vec = np.sum(B_glob_mat, axis=0)
        ig28 = int(np.argmin(Bg28_vec))
        tot28['B_pinch_global'] = float(Bg28_vec[ig28])
        f_glob_28 = float(F_GRID_B_KIN[ig28])
        assert tot28['B_pinch_global'] <= tot28['A_conical'] + 1e-8

        Bg26_vec = np.sum(B_glob_mat[~is_neg_mask], axis=0)
        ig26 = int(np.argmin(Bg26_vec))
        tot26['B_pinch_global'] = float(Bg26_vec[ig26])
        f_glob_26 = float(F_GRID_B_KIN[ig26])
        assert tot26['B_pinch_global'] <= tot26['A_conical'] + 1e-8

        if include_B_ablations:
            for vn in ('B_comp_esc20', 'B_uncomp_esc3', 'B_cap3_esc3', 'B_cap3_esc20'):
                tot28[vn + '_glob'] = float(np.min(np.sum(B_abl_glob[vn], axis=0)))
                tot26[vn + '_glob'] = float(np.min(np.sum(B_abl_glob[vn][~is_neg_mask], axis=0)))

        n28 = n_obs_28 + (28 if use_cd_prior else 0)
        n26 = n_obs_26 + (26 if use_cd_prior else 0)
        n_act26 = n_obs_active_26 + (n_active_26 if use_cd_prior else 0)
        ln28, ln26, ln_act26 = float(np.log(n28)), float(np.log(n26)), float(np.log(n_act26))
        bic28 = {
            'A_conical': tot28['A_conical'] + 28 * ln28,
            'B_pinch_global': tot28['B_pinch_global'] + 29 * ln28,
            'B_pinch_perflare': tot28['B_pinch_perflare'] + 56 * ln28,
            'C_fast_closed': tot28['C_fast_closed'] + 31 * ln28,
            'C_b1_closed': tot28['C_b1_closed'] + 29 * ln28,
        }
        bic26 = {
            'A_conical': tot26['A_conical'] + 26 * ln26,
            'B_pinch_global': tot26['B_pinch_global'] + 27 * ln26,
            'B_pinch_perflare': tot26['B_pinch_perflare'] + 52 * ln26,
            'C_fast_closed': tot26['C_fast_closed'] + 29 * ln26,
            'C_b1_closed': tot26['C_b1_closed'] + 27 * ln26,
        }
        bic26_active = {
            'A_conical': tot26['A_conical'] + n_active_26 * ln_act26,
            'B_pinch_global': tot26['B_pinch_global'] + (n_active_26 + 1) * ln_act26,
            'B_pinch_perflare': tot26['B_pinch_perflare'] + (2 * n_active_26) * ln_act26,
            'C_fast_closed': tot26['C_fast_closed'] + (n_active_26 + 3) * ln_act26,
            'C_b1_closed': tot26['C_b1_closed'] + (n_active_26 + 1) * ln_act26,
        }
        return dict(
            use_cd_prior=use_cd_prior, n_flares=28, n_constraints=n28,
            n_flares_26=26, n_constraints_26=n26,
            n_active_flares_26=n_active_26, n_constraints_active_26=n_act26,
            f_pinch_global_28=round(f_glob_28, 3), f_pinch_global_26=round(f_glob_26, 3),
            tot_chi2_28={k: round(v, 2) for k, v in tot28.items()},
            tot_chi2_26={k: round(v, 2) for k, v in tot26.items()},
            bic_28={k: round(v, 2) for k, v in bic28.items()},
            bic_26={k: round(v, 2) for k, v in bic26.items()},
            bic_26_active={k: round(v, 2) for k, v in bic26_active.items()},
            n_pass_5pct_26=n_pass_26,
            flares=flare_rows,
        )

    return dict(
        opening_mode=opening_mode, lag_mode=lag_mode, opacity_mode=opacity_mode,
        f_p_C=f_p_C, B_plasmoid_mult=round(B_PLASMOID_MULT, 4),
        observed_only=run_pass(use_cd_prior=False),
        with_cd_prior=run_pass(use_cd_prior=True),
    )


def eval_modelC_sensitivity_point(df_src, flares, base, c_bundle, f_p_C, seed=7000):
    """Evaluate Model C (observed-only & CD>=2, strict_matched opacity, 6-hr Welsh LCCF tauobs) on VLBA."""
    rng = np.random.default_rng(seed)
    src_map = {r['source']: r for _, r in df_src.iterrows()}
    d_cand = np.geomspace(0.20, 95.0, 110)
    out = {k: 0.0 for k in ('obs_26', 'obs_28', 'cd_26', 'cd_28', 'pgs_obs_26')}
    for fl in flares:
        src = fl['source']; sr = src_map[src]; b = base[src]; cp = c_bundle['src'][src]
        R_BLR_cm = b['R_BLR_cm']
        Gj0, eGj = float(sr['Gamma_vlba']), float(sr['e_Gamma'])
        dj0, edj = float(sr['delta_vlba']), float(sr['e_delta'])
        Gj_mc = np.clip(rng.normal(Gj0, eGj, 4000), 3.0, 60.0)
        dj_mc = np.clip(rng.normal(dj0, edj, 4000), 2.5, 70.0)
        tau_mc = np.clip(rng.normal(fl['tau_hr'], fl['e_tau_hr'], 4000), 0.15, 200.0)
        rblr_mc = 10.0**rng.normal(0.0, 0.25, 4000)
        thj_mc = rng.uniform(0.15, 0.35, 4000) / Gj_mc
        dmax_A_mc = (C_CGS * dj_mc * (tau_mc * 3600.0)) / (thj_mc * R_BLR_cm * rblr_mc)
        sig_c = float(np.std(np.log10(dmax_A_mc)))
        dmax_A_nom = (C_CGS * dj0 * (fl['tau_hr'] * 3600.0)) / (float(np.median(thj_mc)) * R_BLR_cm)
        chi2_op = np.where(d_cand < fl['rlim_pub_cm'] / R_BLR_cm, ((np.log10((fl['rlim_pub_cm'] / R_BLR_cm) / d_cand)) / 0.12)**2, 0.0) if fl['catalog'] == 'Meyer19' else np.zeros_like(d_cand)
        has_neg = np.isfinite(fl['lag_hr']) and (fl['lag_hr'] < -3.0)
        lag_src = c_bundle['fl_l6'][fl['id']] if fl['id'] in c_bundle['fl_l6'] else cp['l6']
        lag_c = np.interp(d_cand, D_KIN_FR, lag_src)
        tdec_c = np.interp(d_cand, D_KIN_FR, cp['tdec'])
        cd_c = np.interp(d_cand, D_KIN_FR, cp['cd'])
        bf = np.interp(d_cand, D_KIN_FR, cp['boost'])
        base_c = chi2_op.copy()
        if np.isfinite(fl['lag_hr']):
            base_c = base_c + (min((fl['lag_hr'] / max(fl['e_lag_hr'], 1.5))**2, 25.0) if has_neg else ((fl['lag_hr'] - lag_c) / np.hypot(fl['e_lag_hr'], 1.5))**2)
        if fl['catalog'] == 'Meyer19':
            base_c = base_c + ((fl['tau_decay_hr'] - tdec_c) / np.hypot(fl['e_tau_decay_hr'], 0.35 * max(fl['tau_decay_hr'], 1.0)))**2
        dm_lc = dmax_A_nom * bf / f_p_C
        dm_pgs = dmax_A_nom * bf / (PGS16_GROWTH_FAC * f_p_C)
        c_lc = np.where(d_cand > dm_lc, (np.log10(d_cand / dm_lc) / sig_c)**2, 0.0)
        c_pgs = np.where(d_cand > dm_pgs, (np.log10(d_cand / dm_pgs) / sig_c)**2, 0.0)
        v_obs = float(np.min(base_c + c_lc))
        v_cd = float(np.min(base_c + c_lc + cd_penalty(cd_c)))
        v_pgs = float(np.min(base_c + c_pgs))
        out['obs_28'] += v_obs; out['cd_28'] += v_cd
        if not has_neg:
            out['obs_26'] += v_obs; out['cd_26'] += v_cd; out['pgs_obs_26'] += v_pgs
    return {k: round(v, 2) for k, v in out.items()}


# ---------------------------------------------------------------------------
# 6. Model B Intra-Source Power-Scaling Test
# ---------------------------------------------------------------------------
def test_recollimation_power_scaling(df_a21, df_k25, flare_results):
    a21_map = {(r['source'], r['label']): r for r in flare_results if r['catalog'] == 'Acharyya21'}
    pairs = []
    for src, grp in df_a21.groupby('source'):
        if len(grp) == 2:
            r0, r1 = grp.iloc[0], grp.iloc[1]
            d0 = a21_map[(src, r0['flare_label'])]['d_best_C']
            d1 = a21_map[(src, r1['flare_label'])]['d_best_C']
            f0, f1 = float(r0['Fpeak_1e6']), float(r1['Fpeak_1e6'])
            has_distinct = abs(d1 - d0) > 1e-6
            pairs.append(dict(
                source=src, f0=f0, f1=f1, d0=d0, d1=d1,
                dlogF=float(np.log10(f1 / f0)), dlogd=float(np.log10(d1 / d0)),
                has_distinct_distance=bool(has_distinct),
                brighter_is_closer=bool((f1 > f0 and d1 < d0) or (f0 > f1 and d0 < d1)),
            ))
    k25_spread = []
    for src, grp in df_k25.groupby('source'):
        if len(grp) >= 2:
            k25_spread.append(dict(
                source=src, n_pairs=int(len(grp)),
                d_min_pc=float(grp['d_k25_pc'].min()), d_max_pc=float(grp['d_k25_pc'].max()),
                d_ratio_max_min=round(float(grp['d_k25_pc'].max() / grp['d_k25_pc'].min()), 2),
                R_ratio_max_min=round(float(grp['R_obs'].max() / grp['R_obs'].min()), 1),
            ))
    dlogF_all = np.array([p['dlogF'] for p in pairs])
    dlogd_all = np.array([p['dlogd'] for p in pairs])
    r_all, p_all = stats.pearsonr(dlogF_all, dlogd_all) if np.std(dlogd_all) > 1e-12 else (0.0, 1.0)

    dist_pairs = [p for p in pairs if p['has_distinct_distance']]
    dlogF_dist = np.array([p['dlogF'] for p in dist_pairs])
    dlogd_dist = np.array([p['dlogd'] for p in dist_pairs])
    r_dist, p_dist = stats.pearsonr(dlogF_dist, dlogd_dist) if (len(dist_pairs) >= 3 and np.std(dlogd_dist) > 1e-12) else (0.0, 1.0)

    return dict(
        acharyya21_pairs=pairs,
        intra_source_corr_all9=dict(n=len(pairs), r=round(float(r_all), 3), p=round(float(p_all), 4)),
        intra_source_corr_distinct=dict(
            n=len(dist_pairs), sources=[p['source'] for p in dist_pairs],
            r=round(float(r_dist), 3), p=round(float(p_dist), 4),
            n_brighter_closer=int(sum(p['brighter_is_closer'] for p in dist_pairs)),
        ),
        n_brighter_closer=int(sum(p['brighter_is_closer'] for p in pairs)),
        n_pairs=len(pairs),
        kundu25_intra_source_spread=k25_spread,
        median_k25_distance_swing_factor=round(float(np.median([x['d_ratio_max_min'] for x in k25_spread])), 2),
    )


# ---------------------------------------------------------------------------
# 7. Exact Beloborodov (2017) Compton-Drag Phase Diagram & 1/30 GeV Map (Fixed Jones)
# ---------------------------------------------------------------------------
def compute_compton_drag_phase_map():
    """
    Compute exact Beloborodov (2017) drag transition radius, critical composition thresholds
    (mu_crit_BLR, mu_crit_05RDT), and exact 400x400 kinetic Jones-KN 1 GeV & 30 GeV flux
    dominance map using the corrected Jones IC kernel (with restored E_dim factor), PIC field
    B''_p = sqrt(2) B'_0(d), closed-island confinement, and fine Delta theta_align sampling.
    """
    rf_fid = ExternalRadiationField(Ldisk_46=2.0, xi_BLR=0.10, xi_DT=0.30,
                                    geometry='shell', n_mu=128, n_l=256, include_disk=True)

    d_kin_s = np.geomspace(0.03, 60.0, 22)
    g2f_s = []
    for fr in d_kin_s:
        d_cm = fr * rf_fid.R_BLR
        B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
        r_p = 0.06 * (1.0 / 18.0) * d_cm
        k = solve_flare_kinetics(rf_fid, d_cm, z=0.859, Gamma_tot=18.0, delta_tot=18.0, B_G=B_p,
                                 r_com_cm=r_p, p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                                 n_gamma=400, n_time=400, esc_factor=ESC_CLOSED, compute_lag=False)
        g2f_s.append(k['mean_g2_fkn'])
    g2f_s = np.array(g2f_s)

    def make_g2f_func(rf_obj, Gj_val):
        if (rf_obj is rf_fid) and abs(Gj_val - 18.0) < 1e-6:
            return lambda fr: float(np.interp(fr, d_kin_s, g2f_s))
        fr_kn = np.geomspace(0.10, 60.0, 14)
        g2_kn = []
        for fr in fr_kn:
            d_cm = fr * rf_obj.R_BLR
            B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
            r_p = 0.06 * (1.0 / Gj_val) * d_cm
            k = solve_flare_kinetics(rf_obj, d_cm, z=0.859, Gamma_tot=Gj_val, delta_tot=Gj_val, B_G=B_p,
                                     r_com_cm=r_p, p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                                     n_gamma=400, n_time=400, esc_factor=ESC_CLOSED, compute_lag=False)
            g2_kn.append(k['mean_g2_fkn'])
        g2_kn = np.array(g2_kn)
        return lambda fr: float(np.interp(fr, fr_kn, g2_kn))

    g2f_blr = float(np.interp(0.8, d_kin_s, g2f_s))
    g2f_dt = float(np.interp(12.5, d_kin_s, g2f_s))

    g2f_cache = {}; rf_cache = {2.0: rf_fid}; drag_table = []
    configs = [
        (15.0, 18.0,    1.0, 2.0, 90.0, 'pure_pair_mu1_th90'),
        (15.0, 18.0,   30.0, 2.0, 90.0, 'pair_rich_mu30_th90'),
        (10.0, 18.0,   60.0, 2.0, 90.0, 'fiducial_sig10_mu60_th90'),
        (15.0, 18.0,   60.0, 2.0, 90.0, 'fiducial_sig15_mu60_th90'),
        (30.0, 18.0,   60.0, 2.0, 90.0, 'fiducial_sig30_mu60_th90'),
        (15.0, 18.0,  100.0, 2.0, 90.0, 'mod_pair_mu100_th90'),
        (15.0, 18.0,  200.0, 2.0, 90.0, 'heavy_pair_mu200_th90'),
        (15.0, 18.0, 1836.0, 2.0, 90.0, 'pure_ep_mu1836_th90'),
        (15.0, 12.0,   60.0, 2.0, 90.0, 'low_G12_mu60_th90'),
        (15.0, 30.0,   60.0, 2.0, 90.0, 'high_G30_mu60_th90'),
        (15.0, 18.0,   60.0, 0.2, 90.0, 'low_LD_2e45_mu60_th90'),
        (15.0, 18.0,   60.0, 7.2, 90.0, 'high_LD_3C454_mu60_th90'),
        (15.0, 18.0,  200.0, 2.0,  0.0, 'headon_mu200_th0'),
        (15.0, 18.0, 1836.0, 2.0,  0.0, 'headon_ep_mu1836_th0'),
    ]
    for sig, Gj, mu_eff, ld46, th_deg, tag in configs:
        if ld46 not in rf_cache:
            rf_cache[ld46] = ExternalRadiationField(Ldisk_46=ld46, xi_BLR=0.10, xi_DT=0.30,
                                                    geometry='shell', n_mu=128, n_l=256, include_disk=True)
        rf_t = rf_cache[ld46]
        if (ld46, Gj) not in g2f_cache:
            g2f_cache[(ld46, Gj)] = make_g2f_func(rf_t, Gj)
        tr = find_drag_transition_radius(
            rf_t, Gamma_j=Gj, sigma=sig, f_p=0.06, mu_eff=mu_eff,
            theta_rec_rad=np.deg2rad(th_deg), g2f_func=g2f_cache[(ld46, Gj)]
        )
        drag_table.append(dict(
            tag=tag, sigma=sig, Gamma_j=Gj, mu_eff=mu_eff, Ldisk_46=ld46, theta_rec_deg=th_deg,
            R_BLR_pc=round(rf_t.R_BLR / PC_CM, 3),
            quenched_in_BLR=tr['quenched_in_BLR'],
            D_max_BLR=round(tr['D_max_BLR'], 3),
            D_at_05RDT=round(tr['D_at_05RDT'], 3),
            d_drag_pc=None if not np.isfinite(tr['d_drag_pc']) else round(tr['d_drag_pc'], 3),
            d_drag_over_RBLR=None if not np.isfinite(tr['d_drag_over_RBLR']) else round(tr['d_drag_over_RBLR'], 2),
            mu_crit_BLR=round(tr['mu_crit_BLR'], 1),
            mu_crit_05RDT=round(tr['mu_crit_05RDT'], 1),
        ))

    d_fr_grid = np.geomspace(0.03, 50.0, 28)
    z_fid = 0.859; Gj = 18.0; th_obs = 1.0 / Gj
    tau_mat = np.array([rf_fid.tau_gg(E_OBS_GRID * (1.0 + z_fid), fr * rf_fid.R_BLR, include_dt=True) for fr in d_fr_grid])
    cf_mat = [rf_fid.comoving_fields(fr * rf_fid.R_BLR, Gj) for fr in d_fr_grid]
    g2f_grid = np.interp(d_fr_grid, d_kin_s, g2f_s)

    def run_flux_phase_map(mu_eff_val, sigma_list, align_list):
        rows_out = []
        for sig in sigma_list:
            for dth_deg in align_list:
                th_rec_deg = 90.0 - dth_deg
                th_rec = np.deg2rad(th_rec_deg)
                F1, F30, F30_unatt, Gp_arr, dp_arr = [], [], [], [], []
                for ifr, fr in enumerate(d_fr_grid):
                    d_cm = fr * rf_fid.R_BLR
                    pk = plasmoid_terminal_kinematics(
                        rf_fid, d_cm, Gj, th_obs, th_rec,
                        sigma=sig, f_p=0.06, mu_eff=mu_eff_val,
                        g2_fkn_eff=float(g2f_grid[ifr]), cf_precomp=cf_mat[ifr]
                    )
                    B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
                    k = solve_flare_kinetics(
                        rf_fid, d_cm, z=z_fid, Gamma_tot=pk['Gamma_lab'], delta_tot=pk['delta_p'],
                        B_G=B_p, r_com_cm=pk['r_p_cm'], p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                        n_gamma=400, n_time=400, esc_factor=ESC_CLOSED,
                        tau_vec_precomp=tau_mat[ifr], compute_lag=False
                    )
                    beam_amp = ((pk['delta_p'] / pk['delta_j'])**4) * (
                        ((pk['delta_p'] / pk['Gamma_lab']) / (pk['delta_j'] / Gj))**2
                    ) / pk['Gamma_p']
                    F1.append(k['nuLnu_1GeV_int'] * beam_amp)
                    F30.append(k['nuLnu_30GeV_int'] * beam_amp)
                    F30_unatt.append(k['nuLnu_30GeV_unatt'] * beam_amp)
                    Gp_arr.append(pk['Gamma_p']); dp_arr.append(pk['minijet_boost'])
                F1 = np.array(F1); F30 = np.array(F30); F30_unatt = np.array(F30_unatt)
                m_blr_003 = d_fr_grid <= 2.2
                m_blr_015 = (d_fr_grid >= 0.15) & (d_fr_grid <= 2.2)
                m_dt = (d_fr_grid >= 3.0) & (d_fr_grid <= 45.0)
                pk_blr_1 = float(np.max(F1[m_blr_003])); pk_blr_1_015 = float(np.max(F1[m_blr_015]))
                d_blr_1 = float(d_fr_grid[m_blr_003][np.argmax(F1[m_blr_003])])
                pk_dt_1 = float(np.max(F1[m_dt])); d_dt_1 = float(d_fr_grid[m_dt][np.argmax(F1[m_dt])])

                pk_blr_30 = float(np.max(F30[m_blr_003])); d_blr_30 = float(d_fr_grid[m_blr_003][np.argmax(F30[m_blr_003])])
                pk_dt_30 = float(np.max(F30[m_dt])); d_dt_30 = float(d_fr_grid[m_dt][np.argmax(F30[m_dt])])

                pk_blr_30u = float(np.max(F30_unatt[m_blr_003])); pk_dt_30u = float(np.max(F30_unatt[m_dt]))

                rows_out.append(dict(
                    mu_eff=mu_eff_val, sigma=sig, dtheta_align_deg=dth_deg, theta_rec_deg=th_rec_deg,
                    Gamma_p_BLR=round(float(Gp_arr[np.argmin(np.abs(d_fr_grid - 0.8))]), 3),
                    Gamma_p_DT=round(float(Gp_arr[np.argmin(np.abs(d_fr_grid - 12.5))]), 3),
                    boost_BLR=round(float(dp_arr[np.argmin(np.abs(d_fr_grid - 0.8))]), 3),
                    boost_DT=round(float(dp_arr[np.argmin(np.abs(d_fr_grid - 12.5))]), 3),
                    d_peak_BLR_1GeV=round(d_blr_1, 3), d_peak_DT_1GeV=round(d_dt_1, 2),
                    d_peak_BLR_30GeV=round(d_blr_30, 3), d_peak_DT_30GeV=round(d_dt_30, 2),
                    R_DT_over_BLR_1GeV=round(pk_dt_1 / max(pk_blr_1, 1e-40), 3),
                    R_DT_over_BLR_1GeV_dmin015=round(pk_dt_1 / max(pk_blr_1_015, 1e-40), 3),
                    R_DT_over_BLR_30GeV=round(pk_dt_30 / max(pk_blr_30, 1e-40), 3),
                    R_DT_over_BLR_30GeV_KN_only=round(pk_dt_30u / max(pk_blr_30u, 1e-40), 3),
                    dominant_site_1GeV='DT' if pk_dt_1 > pk_blr_1 else 'BLR',
                    dominant_site_30GeV='DT' if pk_dt_30 > pk_blr_30 else 'BLR',
                ))
        return rows_out

    align_angles_deg = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0, 15.0, 20.0, 30.0, 45.0, 90.0]
    sigma_list = [5.0, 10.0, 15.0, 30.0]
    phase_map = run_flux_phase_map(60.0, sigma_list, align_angles_deg)

    # Also compute full alignment cone for pair-rich mu_eff=30 (sigma=15) alongside composition sweep
    mu30_cone_rows = run_flux_phase_map(30.0, [15.0], [0.0, 2.0, 5.0, 7.5, 10.0, 12.5, 15.0])
    comp_sensitivity = []
    for mu_s in [30.0, 60.0, 100.0, 200.0, 1836.0]:
        comp_sensitivity.extend(run_flux_phase_map(mu_s, [15.0], [0.0, 15.0]))

    def extract_crit_cones(pm_rows, sigs):
        c1, c30, c30u, peak30 = {}, {}, {}, {}
        for sig in sigs:
            rows = [r for r in pm_rows if r['sigma'] == sig]
            dths = np.array([r['dtheta_align_deg'] for r in rows])
            peak30[str(int(sig))] = round(float(np.max([r['R_DT_over_BLR_30GeV'] for r in rows])), 3)
            for key, out_d in [('R_DT_over_BLR_1GeV', c1), ('R_DT_over_BLR_30GeV', c30),
                               ('R_DT_over_BLR_30GeV_KN_only', c30u)]:
                rats = np.array([r[key] for r in rows])
                if np.max(rats) <= 1.0:
                    out_d[str(int(sig))] = 0.0
                elif np.min(rats) >= 1.0:
                    out_d[str(int(sig))] = 90.0
                else:
                    # Find outer falling crossing where rats drops from >=1 to <1
                    idx = np.where((rats[:-1] >= 1.0) & (rats[1:] < 1.0))[0]
                    if len(idx) > 0:
                        i0 = int(idx[-1])
                        val = np.interp(0.0, [np.log10(rats[i0 + 1]), np.log10(rats[i0])],
                                        [dths[i0 + 1], dths[i0]])
                        out_d[str(int(sig))] = round(float(val), 2)
                    else:
                        out_d[str(int(sig))] = 0.0
        return c1, c30, c30u, peak30

    crit_1, crit_30, crit_30_kn, peak_30 = extract_crit_cones(phase_map, sigma_list)
    _, crit_30_mu30, _, _ = extract_crit_cones(mu30_cone_rows, [15.0])
    max_bdy_diff = float(max(abs(r['R_DT_over_BLR_1GeV'] - r['R_DT_over_BLR_1GeV_dmin015']) for r in phase_map))

    return dict(
        fiducial_mu_eff=60.0,
        B_plasmoid_mult=round(B_PLASMOID_MULT, 4),
        esc_factor=ESC_CLOSED,
        self_consistent_g2fkn=dict(BLR_08RBLR=round(g2f_blr, 1), DT_05RDT=round(g2f_dt, 1)),
        lower_boundary_invariance_max_diff=round(max_bdy_diff, 6),
        drag_transition_table=drag_table,
        phase_map=phase_map,
        mu30_sig15_cone_scan=mu30_cone_rows,
        composition_sensitivity=comp_sensitivity,
        peak_R_DT_over_BLR_30GeV=peak_30,
        critical_dtheta_align_deg_1GeV=crit_1,
        critical_dtheta_align_deg_30GeV=crit_30,
        critical_dtheta_align_deg_30GeV_KN_only=crit_30_kn,
        critical_dtheta_align_deg_30GeV_mu30_sig15=crit_30_mu30['15'],
    )


# ---------------------------------------------------------------------------
# 8. Kundu+2025 Independent Kinetic Verification (400x400 & 128x256, Fixed Jones)
# ---------------------------------------------------------------------------
def verify_kundu25_kinetic():
    check_sources = [
        ('3C 454.3',     0.859, 1.20, 18.0, 18.0, 3.0, [0.14, 0.50, 1.00, 2.00, 4.00]),
        ('PKS 1510-089', 0.361, 0.42, 14.1, 14.1, 3.7, [0.06, 0.50, 1.50, 2.50, 4.00]),
        ('PKS 0454-234', 1.002, 0.20, 13.0, 13.0, 3.5, [0.04, 0.25, 0.50, 1.00, 2.00]),
        ('3C 279',       0.536, 0.10, 20.9, 23.7, 0.9, [0.03, 0.20, 0.50, 1.00, 2.00]),
    ]
    out = {}
    for src, z, ld46, G, d, B_ref, d_list_pc in check_sources:
        rf = ExternalRadiationField(Ldisk_46=ld46, xi_BLR=0.10, xi_DT=0.30, geometry='shell', n_mu=128, n_l=256)
        nu_R_com = 4.68e14 * (1.0 + z) / d
        gamma_R_nom = float(np.sqrt(nu_R_com / (1.5 * QE_CGS * B_ref / (2.0 * np.pi * ME_CGS * C_CGS))))
        gamma_R_pinch = float(np.sqrt(nu_R_com / (1.5 * QE_CGS * (10.0 * B_ref) / (2.0 * np.pi * ME_CGS * C_CGS))))
        rows = []
        for d_pc in d_list_pc:
            d_cm = d_pc * PC_CM
            tv = rf.tau_gg(E_OBS_GRID * (1.0 + z), d_cm)
            k_nom = solve_flare_kinetics(rf, d_cm, z, G, d, B_ref, r_com_cm=3e16, p_inj=2.5,
                                         gamma_min=20.0, gamma_max=5000.0, n_gamma=400, n_time=400,
                                         esc_factor=20.0, tau_vec_precomp=tv, compute_lag=False)
            k_pinch = solve_flare_kinetics(rf, d_cm, z, G, d, B_ref * 10.0, r_com_cm=3e15, p_inj=2.5,
                                           gamma_min=20.0, gamma_max=5000.0, n_gamma=400, n_time=400,
                                           esc_factor=20.0, tau_vec_precomp=tv, compute_lag=False)
            rows.append(dict(
                d_pc=d_pc, d_over_RBLR=round(d_pc / (rf.R_BLR / PC_CM), 2),
                d_over_RDT=round(d_pc / (rf.R_DT / PC_CM), 3),
                gamma_R_nom=round(gamma_R_nom, 1), gamma_R_pinch10=round(gamma_R_pinch, 1),
                R_gopt_nom=round(k_nom['R_gam_opt_ene'], 4),
                R_gopt_pinch10=round(k_pinch['R_gam_opt_ene'], 5),
                pinch_suppression_factor=round(k_nom['R_gam_opt_ene'] / max(k_pinch['R_gam_opt_ene'], 1e-30), 1),
            ))
        out[src] = rows
    return out


# ---------------------------------------------------------------------------
# 9. Extended Mechanism & Physics Audits (Exact 400x400)
# ---------------------------------------------------------------------------
def verify_6hr_lccf_growth_injection(base, n_gamma=400, n_time=400):
    """
    Point 2 audit using exact bin-boundary-integrated bin_average_lightcurve:
      (1) Variability-bound-consistent injection (sigma_{inj,obs} = tau_obs = tau_int*(1+z)),
          scaling r''_p = c delta_p tau_int / t_inj_factor across t''_inj in {1, 5.86, 10, 25} r''_p/c
          for BOTH closed islands (esc=1e6) and open shock escape (esc=3), explicitly reporting
          ALL 25-crossing cases.
      (2) Unconstrained fixed-f_p=0.05 diagnostic (t''_inj in {1, 10, 25} r''_p/c at fixed
          r''_p = 0.05 theta_j d) showing exact bin-boundary-integrated values (including 3C 454.3
          25-crossing cases!) alongside explicit sigma_{inj,obs} / tau_obs violation ratios.
    """
    out = []
    targets = [
        ('3C 454.3',     38.0, 1.47, '+11.5+/-3.3 (Dec 2009)'),
        ('3C 454.3',     50.0, 1.47, '+11.5+/-3.3 (Dec 2009)'),
        ('PKS 1502+106', 38.0, 0.86, '+10.6+/-4.1 (Feb 2009)'),
        ('PKS 1502+106', 50.0, 0.86, '+10.6+/-4.1 (Feb 2009)'),
        ('PKS 1510-089', 57.0, 1.79, '+17.5+/-2.4 (Nov 2011)'),
        ('PKS 1510-089', 64.0, 1.39, '+25.5+/-8.0 (Feb 2012)'),
    ]
    for src, fr, tau_int_hr, obs_str in targets:
        b = base[src]; rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        thj = 0.25 / Gj; th_obs, th_rec = source_viewing_angles(Gj, dj)
        d_cm = fr * rf.R_BLR; B0 = float(b_conical_G(d_cm))
        cf_j = rf.comoving_fields(d_cm, Gj)
        tv = rf.tau_gg(E_OBS_GRID * (1.0 + z), d_cm)
        k0 = solve_flare_kinetics(rf, d_cm, z, Gj, dj, B0, thj * d_cm,
                                  n_gamma=200, n_time=200, esc_factor=ESC_SHOCK,
                                  tau_vec_precomp=tv, cf_precomp=cf_j, compute_lag=False)
        pk = plasmoid_terminal_kinematics(rf, d_cm, Gj, th_obs, th_rec, sigma=15.0,
                                          f_p=F_P_FIDUCIAL, theta_j_rad=thj, mu_eff=60.0,
                                          g2_fkn_eff=k0['mean_g2_fkn'], cf_precomp=cf_j)
        cf_p = rf.comoving_fields(d_cm, pk['Gamma_lab'])
        tau_obs_hr = tau_int_hr * (1.0 + z)
        r_p_fix = F_P_FIDUCIAL * thj * d_cm
        t_lc_fix_hr = r_p_fix * (1.0 + z) / (C_CGS * pk['delta_p'] * 3600.0)

        var_consistent = {}
        for tag, tinj_f in [('tinj1', 1.0), ('tinj_pgs', PGS16_GROWTH_FAC), ('tinj10', 10.0), ('tinj25', 25.0)]:
            r_p_cons = C_CGS * pk['delta_p'] * (tau_int_hr * 3600.0) / tinj_f
            fp_eff = r_p_cons / (thj * d_cm)
            k_cl = solve_flare_kinetics(rf, d_cm, z, pk['Gamma_lab'], pk['delta_p'], B_PLASMOID_MULT * B0,
                                        r_p_cons, n_gamma=n_gamma, n_time=n_time,
                                        t_inj_factor=tinj_f, esc_factor=ESC_CLOSED,
                                        tau_vec_precomp=tv, cf_precomp=cf_p, compute_lag=False, compute_lccf_6hr=True)
            k_op = solve_flare_kinetics(rf, d_cm, z, pk['Gamma_lab'], pk['delta_p'], B_PLASMOID_MULT * B0,
                                        r_p_cons, n_gamma=n_gamma, n_time=n_time,
                                        t_inj_factor=tinj_f, esc_factor=ESC_SHOCK,
                                        tau_vec_precomp=tv, cf_precomp=cf_p, compute_lag=False, compute_lccf_6hr=True)
            var_consistent[tag] = dict(
                t_inj_crossings=round(tinj_f, 2), fp_eff=round(fp_eff, 4),
                sig_obs_hr=round(tau_obs_hr, 2),
                closed_cent_hr=round(k_cl['cent_lag_hr'], 2),
                closed_lccf_6hr_hr=round(k_cl['lccf_6hr_hr'], 2),
                open_cent_hr=round(k_op['cent_lag_hr'], 2),
                open_lccf_6hr_hr=round(k_op['lccf_6hr_hr'], 2),
            )

        fixed_fp05_diag = {}
        for key, tinj_f, esc_v in [
            ('closed_tinj1', 1.0, ESC_CLOSED),
            ('closed_tinj10', 10.0, ESC_CLOSED),
            ('closed_tinj25', 25.0, ESC_CLOSED),
            ('open_esc3_tinj10', 10.0, ESC_SHOCK),
            ('open_esc3_tinj25', 25.0, ESC_SHOCK),
        ]:
            k = solve_flare_kinetics(rf, d_cm, z, pk['Gamma_lab'], pk['delta_p'], B_PLASMOID_MULT * B0,
                                     r_p_fix, n_gamma=n_gamma, n_time=n_time,
                                     t_inj_factor=tinj_f, esc_factor=esc_v,
                                     tau_vec_precomp=tv, cf_precomp=cf_p, compute_lag=False, compute_lccf_6hr=True)
            sig_obs = tinj_f * t_lc_fix_hr
            fixed_fp05_diag[key] = dict(
                sig_obs_hr=round(sig_obs, 2),
                sig_over_tau_obs=round(sig_obs / tau_obs_hr, 2),
                cent_lag_hr=round(k['cent_lag_hr'], 2),
                lccf_6hr_hr=round(k['lccf_6hr_hr'], 2),
            )

        out.append(dict(
            source=src, d_over_RBLR=fr, tau_int_hr=tau_int_hr, tau_obs_hr=round(tau_obs_hr, 2),
            t_lc_fp05_obs_hr=round(t_lc_fix_hr, 2), obs_lag=obs_str,
            variability_bound_consistent=var_consistent,
            fixed_fp05_unconstrained_diag=fixed_fp05_diag,
        ))
    return out


def compute_centroid_to_lccf_calibration(flares, tauobs_vlba, profs_vlba):
    """Explicit calibration table comparing continuous centroid lag vs exact 6-hr Welsh LCCF peak."""
    rows = []
    for fl in flares:
        if not np.isfinite(fl['lag_hr']) or fl['lag_hr'] <= 6.0:
            continue
        src = fl['source']; fid = fl['id']
        tp = tauobs_vlba[fid]; mp = profs_vlba[src]
        for fr in (12.5, 25.0, 38.0, 58.0, 95.0):
            idr = int(np.argmin(np.abs(D_KIN_FR - fr)))
            c_cl = float(tp['C_cent']['C_fast_closed'][idr])
            l_cl = float(tp['C_l6']['C_fast_closed'][idr])
            l_cl_tlc = float(mp['C']['C_fast_closed']['l6'][idr])
            c_op = float(tp['C_cent']['C_fast_esc3'][idr])
            l_op = float(tp['C_l6']['C_fast_esc3'][idr])
            c_b20 = float(tp['B_cent'][3, idr])  # f=0.20
            l_b20 = float(tp['B_l6'][3, idr])
            rows.append(dict(
                flare_id=fid, source=src, obs_lag_hr=fl['lag_hr'], tau_obs_hr=tp['tau_obs_hr'],
                d_over_RBLR=fr,
                C_closed_cent_hr=round(c_cl, 2), C_closed_lccf6_tauobs_hr=round(l_cl, 2),
                C_closed_lccf6_tlc_hr=round(l_cl_tlc, 2),
                ratio_lccf6_over_cent_C=round(l_cl / max(c_cl, 1e-6), 3),
                C_open_cent_hr=round(c_op, 2), C_open_lccf6_tauobs_hr=round(l_op, 2),
                B_f020_cent_hr=round(c_b20, 2), B_f020_lccf6_tauobs_hr=round(l_b20, 2),
            ))
    return rows


def run_field_and_slope_robustness(df_src, flares, base, profs_vlba, tauobs_vlba, n_gamma=400, n_time=400):
    """
    Test VLBA 26-flare observed-only & CD>=2 separation at exact 400x400 (strict flare-matched
    opacity + exact 6-hr Welsh LCCF with variability-consistent injection) across:
      - B'_0(1 pc) in {0.1, 0.2, 0.8} G (64x span in u'_B)
      - B''_p/B'_0 in {1.0, 2.0}
      - p_inj in {2.0, 3.0}
    """
    global B_1PC_G, B_PLASMOID_MULT, F_GRID_B_KIN
    f_grid_rob = np.array([0.05, 0.13, 0.20, 0.45, 1.00])
    old_B1, old_Bm, old_fg = B_1PC_G, B_PLASMOID_MULT, F_GRID_B_KIN
    results = []

    def eval_point(tag, B1pc, Bmult, pinj, reuse_AB=False):
        global B_1PC_G, B_PLASMOID_MULT, F_GRID_B_KIN
        B_1PC_G = B1pc; B_PLASMOID_MULT = Bmult
        F_GRID_B_KIN = old_fg if reuse_AB else f_grid_rob
        profs = {}; tauobs_p = {}
        nd = len(D_KIN_FR); nf = len(F_GRID_B_KIN)
        m19_sources = {fl['source'] for fl in flares if fl['catalog'] == 'Meyer19'}
        lag_sources = {fl['source'] for fl in flares if np.isfinite(fl['lag_hr']) and fl['lag_hr'] >= -3.0}
        active_sources = m19_sources | lag_sources
        for src, b in base.items():
            rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
            thj = 0.25 / Gj; th_obs, th_rec = source_viewing_angles(Gj, dj)
            if reuse_AB:
                B_l6 = profs_vlba[src]['B_l6']; B_cent = profs_vlba[src]['B_cent']
                B_tdec = profs_vlba[src]['B_tdec']; B_cd = profs_vlba[src]['B_cd']
                g2f_A = profs_vlba[src]['g2f_jet']; cf_b_all = profs_vlba[src]['cf_b_all']
            else:
                B_l6 = np.zeros((nf, nd)); B_cent = np.zeros((nf, nd))
                B_tdec = np.zeros((nf, nd)); B_cd = np.zeros((nf, nd))
                g2f_A = np.zeros(nd); cf_b_all = []
                need_pde_src = src in active_sources
                for ifp, fp in enumerate(F_GRID_B_KIN):
                    dec = 0.75 + 0.25 * fp
                    cf_bl = b['cf_jet_kin'] if fp == 1.0 else [rf.comoving_fields(fr * rf.R_BLR, Gj * dec) for fr in D_KIN_FR]
                    cf_b_all.append(cf_bl)
                    for idd, fr in enumerate(D_KIN_FR):
                        d_cm = fr * rf.R_BLR; B0 = float(b_conical_G(d_cm)); tv = b['tau_kin_mat'][idd]
                        uB_b = ((B0 / fp)**2) / (8.0 * np.pi)
                        B_cd[ifp, idd] = cf_bl[idd]['u_tot_com'] / max(uB_b, 1e-30)
                        if need_pde_src and (src in m19_sources or fp == 1.0):
                            k = solve_flare_kinetics(rf, d_cm, z, Gj * dec, dj * dec, B0 / fp, max(fp * thj * d_cm, 1.0e14),
                                                     p_inj=pinj, n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_SHOCK,
                                                     tau_vec_precomp=tv, cf_precomp=cf_bl[idd],
                                                     compute_lag=False, compute_lccf_6hr=False)
                            B_cent[ifp, idd] = k['cent_lag_hr']
                            B_tdec[ifp, idd] = k['tau_decay_316_hr']
                            if fp == 1.0:
                                g2f_A[idd] = k['mean_g2_fkn']
                        elif fp == 1.0:
                            g2f_A[idd] = profs_vlba[src]['g2f_jet'][idd]
            C_d = {v: dict(l6=np.zeros(nd), cent=np.zeros(nd), tdec=np.zeros(nd), cd=np.zeros(nd), boost=np.ones(nd))
                   for v in ('C_fast_closed', 'C_fast_esc20', 'C_fast_esc3', 'C_b1_closed')}
            pk_list = []; cf_c_list = []
            need_m19_c = src in m19_sources
            for idd, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR; B0 = float(b_conical_G(d_cm)); tv = b['tau_kin_mat'][idd]
                r_p = max(F_P_FIDUCIAL * thj * d_cm, 1.0e14); B_p = Bmult * B0
                pk = plasmoid_terminal_kinematics(rf, d_cm, Gj, th_obs, th_rec, sigma=15.0,
                                                  f_p=F_P_FIDUCIAL, theta_j_rad=thj, mu_eff=60.0,
                                                  g2_fkn_eff=float(g2f_A[idd]), cf_precomp=b['cf_jet_kin'][idd])
                cf_p = rf.comoving_fields(d_cm, pk['Gamma_lab'])
                pk_list.append(pk); cf_c_list.append(cf_p)
                uB_p = (B_p * B_p) / (8.0 * np.pi)
                for vn, esc_v, G_v, d_v, cf_v, b_v in [
                    ('C_fast_closed', ESC_CLOSED, pk['Gamma_lab'], pk['delta_p'], cf_p, pk['minijet_boost']),
                    ('C_fast_esc3', ESC_SHOCK, pk['Gamma_lab'], pk['delta_p'], cf_p, pk['minijet_boost']),
                    ('C_b1_closed', ESC_CLOSED, Gj, dj, b['cf_jet_kin'][idd], 1.0),
                ]:
                    C_d[vn]['cd'][idd] = cf_v['u_tot_com'] / max(uB_p, 1e-30)
                    C_d[vn]['boost'][idd] = b_v
                    if need_m19_c:
                        k = solve_flare_kinetics(rf, d_cm, z, G_v, d_v, B_p, r_p,
                                                 p_inj=pinj, n_gamma=n_gamma, n_time=n_time, esc_factor=esc_v,
                                                 tau_vec_precomp=tv, cf_precomp=cf_v,
                                                 compute_lag=False, compute_lccf_6hr=False)
                        C_d[vn]['cent'][idd] = k['cent_lag_hr']
                        C_d[vn]['tdec'][idd] = k['tau_decay_316_hr']
                for kk in ('l6', 'cent', 'tdec', 'cd', 'boost'):
                    C_d['C_fast_esc20'][kk][idd] = C_d['C_fast_closed'][kk][idd]
            profs[src] = dict(thj=thj, cf_b_all=cf_b_all, pk_list=pk_list, cf_c_list=cf_c_list,
                              B_l6=B_l6, B_cent=B_cent, B_tdec=B_tdec, B_cd=B_cd, C=C_d)

        # Build tau_obs lag profiles for the 8 non-negative-lag flares at this sweep point
        for fl in flares:
            if not np.isfinite(fl['lag_hr']) or fl['lag_hr'] < -3.0:
                continue
            src = fl['source']; b = base[src]; mp = profs[src]
            rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
            thj = mp['thj']; tau_obs_hr = fl['tau_hr'] * (1.0 + z)
            if reuse_AB:
                Bl6 = tauobs_vlba[fl['id']]['B_l6']
            else:
                Bl6 = np.empty((nf, nd))
                for ifp, fp in enumerate(F_GRID_B_KIN):
                    dec = 0.75 + 0.25 * fp; Gb = Gj * dec; db = dj * dec
                    for idd, fr in enumerate(D_KIN_FR):
                        d_cm = fr * rf.R_BLR; B0 = float(b_conical_G(d_cm)); r_v = max(fp * thj * d_cm, 1.0e14)
                        tfac = max(tau_obs_hr / max(r_v * (1.0 + z) / (C_CGS * db * 3600.0), 1e-6), 0.05)
                        k = solve_flare_kinetics(rf, d_cm, z, Gb, db, B0 / fp, r_v,
                                                 p_inj=pinj, n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                                 esc_factor=ESC_SHOCK, tau_vec_precomp=b['tau_kin_mat'][idd],
                                                 cf_precomp=mp['cf_b_all'][ifp][idd], compute_lag=False, compute_lccf_6hr=True)
                        Bl6[ifp, idd] = k['lccf_6hr_hr']
            Cl6 = {v: np.empty(nd) for v in ('C_fast_closed', 'C_fast_esc20', 'C_fast_esc3', 'C_b1_closed')}
            for idd, fr in enumerate(D_KIN_FR):
                d_cm = fr * rf.R_BLR; B_p = Bmult * float(b_conical_G(d_cm)); r_p = max(F_P_FIDUCIAL * thj * d_cm, 1.0e14)
                pk = mp['pk_list'][idd]; cf_p = mp['cf_c_list'][idd]
                for vn, esc_v, G_v, d_v, cf_v in [
                    ('C_fast_closed', ESC_CLOSED, pk['Gamma_lab'], pk['delta_p'], cf_p),
                    ('C_fast_esc3', ESC_SHOCK, pk['Gamma_lab'], pk['delta_p'], cf_p),
                    ('C_b1_closed', ESC_CLOSED, Gj, dj, b['cf_jet_kin'][idd]),
                ]:
                    tfac = max(tau_obs_hr / max(r_p * (1.0 + z) / (C_CGS * d_v * 3600.0), 1e-6), 0.05)
                    k = solve_flare_kinetics(rf, d_cm, z, G_v, d_v, B_p, r_p,
                                             p_inj=pinj, n_gamma=n_gamma, n_time=n_time, t_inj_factor=tfac,
                                             esc_factor=esc_v, tau_vec_precomp=b['tau_kin_mat'][idd],
                                             cf_precomp=cf_v, compute_lag=False, compute_lccf_6hr=True)
                    Cl6[vn][idd] = k['lccf_6hr_hr']
                Cl6['C_fast_esc20'][idd] = Cl6['C_fast_closed'][idd]
            tauobs_p[fl['id']] = dict(B_l6=Bl6, B_abl_l6={}, C_l6=Cl6)

        ev = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs, tauobs_profs=tauobs_p,
                                                   n_mc=8000, seed=5791, opening_mode='vlba',
                                                   lag_mode='lccf_6hr_tauobs', opacity_mode='strict_matched')
        o = ev['observed_only']['tot_chi2_26']; c = ev['with_cd_prior']['tot_chi2_26']
        row = dict(
            tag=tag, B1pc_G=B1pc, B_plasmoid_mult=round(Bmult, 4), p_inj=pinj,
            obs26=dict(A=o['A_conical'], Bg=o['B_pinch_global'], Bpf=o['B_pinch_perflare'],
                       C=o['C_fast_closed'], C_b1=o['C_b1_closed'], C_esc3=o['C_fast_esc3'],
                       C_pgs16=o['C_fast_pgs16'], C_b1_pgs16=o['C_b1_pgs16']),
            cd26=dict(Bpf=c['B_pinch_perflare'], C=c['C_fast_closed'], C_b1=c['C_b1_closed']),
        )
        results.append(row)
        print(f"   [{tag:14s}] OBS-26 (6h-LCCF): A={o['A_conical']:5.2f}, Bg={o['B_pinch_global']:5.2f}, Bpf={o['B_pinch_perflare']:5.2f}, C={o['C_fast_closed']:5.2f}, Cb1={o['C_b1_closed']:5.2f}, Ce3={o['C_fast_esc3']:5.2f} | PGS:{o['C_fast_pgs16']:5.2f} vs {o['C_b1_pgs16']:5.2f} | CD2: Bpf={c['B_pinch_perflare']:6.2f}, C={c['C_fast_closed']:5.2f}, Cb1={c['C_b1_closed']:5.2f}", flush=True)

    try:
        eval_point('B1pc_0.1G', 0.10, old_Bm, 2.4, reuse_AB=False)
        eval_point('B1pc_0.2G', 0.20, old_Bm, 2.4, reuse_AB=False)
        eval_point('B1pc_0.8G', 0.80, old_Bm, 2.4, reuse_AB=False)
        eval_point('Bmult_1.0', 0.40, 1.00, 2.4, reuse_AB=True)
        eval_point('Bmult_2.0', 0.40, 2.00, 2.4, reuse_AB=True)
        eval_point('pinj_2.0', 0.40, old_Bm, 2.0, reuse_AB=False)
        eval_point('pinj_3.0', 0.40, old_Bm, 3.0, reuse_AB=False)
    finally:
        B_1PC_G, B_PLASMOID_MULT, F_GRID_B_KIN = old_B1, old_Bm, old_fg
    return results


def audit_beta_lp_curvature(df_a21, base, eval_vlba_obs, n_gamma=400, n_time=400):
    """Evaluate 400x400 kinetic beta_LP at best-fit distances vs Acharyya+21 Table 4 dAIC."""
    fl_map = {(f['source'], f['label']): f for f in eval_vlba_obs['flares'] if f['catalog'] == 'Acharyya21'}
    rows = []
    for _, r in df_a21.iterrows():
        src, lbl = r['source'], r['flare_label']
        b = base[src]; rf = b['rf']; z = b['z']; Gj = b['Gamma_j']; dj = b['delta_j']
        fl = fl_map[(src, lbl)]; thj = 0.25 / Gj; th_obs, th_rec = source_viewing_angles(Gj, dj)
        dC = fl['d_best_C'] * rf.R_BLR; B0C = float(b_conical_G(dC))
        cfC = rf.comoving_fields(dC, Gj)
        k0 = solve_flare_kinetics(rf, dC, z, Gj, dj, B0C, thj * dC, n_gamma=200, n_time=200, esc_factor=ESC_SHOCK, cf_precomp=cfC, compute_lag=False)
        pkC = plasmoid_terminal_kinematics(rf, dC, Gj, th_obs, th_rec, sigma=15.0, f_p=F_P_FIDUCIAL, theta_j_rad=thj, mu_eff=60.0, g2_fkn_eff=k0['mean_g2_fkn'], cf_precomp=cfC)
        kC = solve_flare_kinetics(rf, dC, z, pkC['Gamma_lab'], pkC['delta_p'], B_PLASMOID_MULT * B0C, F_P_FIDUCIAL * thj * dC, n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED, compute_lag=False)
        dCb1 = fl['d_best_C_b1'] * rf.R_BLR; B0b1 = float(b_conical_G(dCb1))
        kCb1 = solve_flare_kinetics(rf, dCb1, z, Gj, dj, B_PLASMOID_MULT * B0b1, F_P_FIDUCIAL * thj * dCb1, n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED, compute_lag=False)
        dB = fl['d_best_B'] * rf.R_BLR; fB = fl['f_pinch_best']; decB = 0.75 + 0.25 * fB; B0B = float(b_conical_G(dB))
        kB = solve_flare_kinetics(rf, dB, z, Gj * decB, dj * decB, B0B / fB, fB * thj * dB, n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_SHOCK, compute_lag=False)
        rows.append(dict(source=src, label=lbl, dAIC=float(r['dAIC']), spec_pref=r['spec_pref'],
                         bLP_C=round(kC['beta_LP'], 4), bLP_Cb1=round(kCb1['beta_LP'], 4), bLP_B=round(kB['beta_LP'], 4)))
    df_lp = pd.DataFrame(rows)
    lp_m = df_lp['spec_pref'] == 'LP'
    summary = {}
    for col in ('bLP_C', 'bLP_Cb1', 'bLP_B'):
        rsp, psp = stats.spearmanr(-df_lp['dAIC'], df_lp[col])
        summary[col] = dict(
            median_LP=round(float(df_lp.loc[lp_m, col].median()), 4),
            median_Neither=round(float(df_lp.loc[~lp_m, col].median()), 4),
            spearman_r_vs_neg_dAIC=round(float(rsp), 3),
            spearman_p=round(float(psp), 4),
        )
    return dict(summary=summary, flares=rows)


def compute_plasmoid_frame_kn_drag_relief(n_gamma=400, n_time=400):
    """
    Quantify self-consistent plasmoid-frame Klein-Nishina drag relief AND explicitly
    distinguish (Point 1):
      (a) True free-Alfven drag threshold mu_crit_at_uA where D_drag,pl(u_p = sqrt(sigma)) = 1
          (evaluated directly at u_A = sqrt(15), Gamma_p = 4.0, Gamma_lab = 72.0:
           13.955 / 5.672 at f_p = 0.05; 15.256 / 5.981 at f_p = 0.06), verified strictly
          monotonic across u_p in [0.05, sqrt(sigma)] (unique equilibrium root, no bistability).
      (b) Linear fixed-spectrum rescaling mu_rescaled_at_mu60 = 60 * D_pl(mu_eff = 60)
          evaluated at the slightly slower mu_eff = 60 equilibrium speed Gamma_p(60) < 4.0
          (15.5 / 6.0 at f_p = 0.05; 17.0 / 6.4 at f_p = 0.06).
    """
    rf_fid = ExternalRadiationField(Ldisk_46=2.0, xi_BLR=0.10, xi_DT=0.30,
                                    geometry='shell', n_mu=128, n_l=256, include_disk=True)
    Gj = 18.0; th_obs = 1.0 / Gj; th_rec = 0.5 * np.pi; sig = 15.0; mu_eff = 60.0; z = 0.859
    bj = float(np.sqrt(1.0 - 1.0 / (Gj * Gj)))
    u_grid = np.array([0.05, 0.25, 0.50, 1.00, 1.50, 2.00, 2.50, 3.00, 3.50, float(np.sqrt(sig))])

    def run_u_scan(fp_val):
        curves = {}
        for lbl, fr in [('BLR_08RBLR', 0.8), ('DT_05RDT', 12.5)]:
            d_cm = fr * rf_fid.R_BLR; B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
            r_p = fp_val * (1.0 / Gj) * d_cm; cf_j = rf_fid.comoving_fields(d_cm, Gj)
            ell_ext = SIGMA_T * cf_j['u_tot_com'] * r_p / ME_C2_ERG
            mub = cf_j['mu_bar_com']; mu2 = cf_j['mu2_bar_com']
            p_par = mu2 * (np.cos(th_rec)**2) + 0.5 * (1.0 - mu2) * (np.sin(th_rec)**2)
            pts = []
            for up in u_grid:
                Gp = float(np.sqrt(1.0 + up * up)); bp = up / Gp
                Glab = Gj * Gp * (1.0 + bj * bp * np.cos(th_rec))
                dp = Gj * Gp * (1.0 + bp)
                k = solve_flare_kinetics(rf_fid, d_cm, z=z, Gamma_tot=Glab, delta_tot=dp, B_G=B_p,
                                         r_com_cm=r_p, p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                                         n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED, compute_lag=False)
                F_proj = Gp * Gp * (bp * (1.0 + p_par) - (1.0 + bp * bp) * mub * np.cos(th_rec))
                drag_mu1 = (4.0 * (1.0 + (2.0 / 3.0) * k['mean_g2_fkn']) * ell_ext / (0.10 * sig)) * F_proj
                drag_mu1_g2m1 = (4.0 * (1.0 + (2.0 / 3.0) * max(k['mean_g2_fkn'] - 1.0, 0.0)) * ell_ext / (0.10 * sig)) * F_proj
                pts.append(dict(u_p=round(float(up), 3), Gamma_lab=round(float(Glab), 1),
                                g2f_pl=round(float(k['mean_g2_fkn']), 1),
                                drag_mu1=round(float(drag_mu1), 3),
                                drag_mu1_g2m1=round(float(drag_mu1_g2m1), 3)))
            vals = [p['drag_mu1'] for p in pts]
            curves[lbl] = dict(strictly_monotonic=bool(all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))),
                               mu_crit_at_uA=vals[-1],
                               mu_crit_at_uA_g2m1=pts[-1]['drag_mu1_g2m1'],
                               points=pts)
        return curves

    root_curves_fp05 = run_u_scan(0.05)
    root_curves_fp06 = run_u_scan(0.06)

    iterative = {}
    for fp_val, rc_map in [(0.06, root_curves_fp06), (0.05, root_curves_fp05)]:
        rows = []
        uA_lookup = {'0.8 R_BLR': rc_map['BLR_08RBLR']['mu_crit_at_uA'],
                     '0.5 R_DT': rc_map['DT_05RDT']['mu_crit_at_uA']}
        for lbl, fr in [('0.8 R_BLR', 0.8), ('1.4 R_BLR', 1.4), ('0.5 R_DT', 12.5), ('1.0 R_DT', 25.0)]:
            d_cm = fr * rf_fid.R_BLR; B_p = B_PLASMOID_MULT * float(b_conical_G(d_cm))
            r_p = fp_val * (1.0 / Gj) * d_cm; cf_j = rf_fid.comoving_fields(d_cm, Gj)
            k_j = solve_flare_kinetics(rf_fid, d_cm, z=z, Gamma_tot=Gj, delta_tot=Gj, B_G=B_p,
                                       r_com_cm=r_p, p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                                       n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED,
                                       cf_precomp=cf_j, compute_lag=False)
            pk_j = plasmoid_terminal_kinematics(rf_fid, d_cm, Gj, th_obs, th_rec, sigma=sig,
                                                f_p=fp_val, mu_eff=mu_eff, g2_fkn_eff=k_j['mean_g2_fkn'],
                                                cf_precomp=cf_j)
            pk = pk_j; g2f_cur = k_j['mean_g2_fkn']
            for it in range(6):
                k_p = solve_flare_kinetics(rf_fid, d_cm, z=z, Gamma_tot=pk['Gamma_lab'], delta_tot=pk['delta_p'],
                                           B_G=B_p, r_com_cm=r_p, p_inj=2.5, gamma_min=20.0, gamma_max=1.0e4,
                                           n_gamma=n_gamma, n_time=n_time, esc_factor=ESC_CLOSED, compute_lag=False)
                g2f_new = k_p['mean_g2_fkn']
                pk_new = plasmoid_terminal_kinematics(rf_fid, d_cm, Gj, th_obs, th_rec, sigma=sig,
                                                      f_p=fp_val, mu_eff=mu_eff, g2_fkn_eff=g2f_new,
                                                      cf_precomp=cf_j)
                if abs(pk_new['Gamma_p'] - pk['Gamma_p']) / max(pk['Gamma_p'], 1.0) < 1e-3:
                    pk = pk_new; g2f_cur = g2f_new; break
                pk = pk_new; g2f_cur = g2f_new
            rows.append(dict(
                location=lbl, d_over_RBLR=fr,
                g2f_jet=round(k_j['mean_g2_fkn'], 1), g2f_pl_at_mu60=round(g2f_cur, 1),
                D_jet_at_mu60=round(pk_j['D_drag'], 3), D_pl_at_mu60=round(pk['D_drag'], 3),
                mu_crit_jet=round(mu_eff * pk_j['D_drag'], 1),
                mu_rescaled_at_mu60=round(mu_eff * pk['D_drag'], 1),
                mu_crit_at_uA=uA_lookup.get(lbl, None),
                Gp_jet_at_mu60=round(pk_j['Gamma_p'], 3), Gp_pl_at_mu60=round(pk['Gamma_p'], 3),
                boost_jet_at_mu60=round(pk_j['minijet_boost'], 3), boost_pl_at_mu60=round(pk['minijet_boost'], 3),
                iterations=it + 1,
            ))
        iterative[f"fp_{fp_val:.2f}"] = rows
    return dict(
        root_uniqueness_curves_fp05=root_curves_fp05,
        root_uniqueness_curves_fp06=root_curves_fp06,
        iterative_plasmoid_frame_drag_at_mu60=iterative,
    )


def main():
    t0 = time.time()
    data_dir = os.path.join(ROOT, 'data')
    df_src = pd.read_csv(os.path.join(data_dir, 'fsrq_master_params.csv'))
    df_a21 = pd.read_csv(os.path.join(data_dir, 'acharyya21_flares.csv'))
    df_m19 = pd.read_csv(os.path.join(data_dir, 'meyer19_flares.csv'))
    df_k25 = pd.read_csv(os.path.join(data_dir, 'kundu25_flare_pairs.csv'))

    print("1. Precomputing exact 128x256 radiation fields & flare-matched opacity profiles...", flush=True)
    d_grid = np.geomspace(0.15, 100.0, 95)
    base = build_source_base(df_src, df_m19, d_grid, n_mu=128, n_l=256)
    flares = build_flare_list(df_src, df_a21, df_m19, base)
    print(f"   Done ({time.time()-t0:.1f} s).", flush=True)

    print("\n2. Reproducing legacy shared jet-scale baseline (with fixed Jones kernel, 400x400)...", flush=True)
    jet_profs = build_shared_jetscale_profiles(base, n_gamma=400, n_time=400)
    jetscale_ablation = evaluate_shared_jetscale_baseline(df_src, flares, base, jet_profs, n_mc=8000, seed=5791)
    print(f"   Legacy shared jet-scale VLBA ablations: {jetscale_ablation}", flush=True)

    print("\n3. Building mechanism-specific 400x400 profiles (native t_inj=r/c & variability-consistent tau_obs)...", flush=True)
    t_m = time.time()
    profs_vlba = build_mechanism_profiles(base, 'vlba', include_B_ablations=True, n_gamma=400, n_time=400)
    tauobs_vlba = build_flare_tauobs_lag_profiles(base, flares, profs_vlba, include_B_ablations=True, n_gamma=400, n_time=400)
    print(f"   VLBA (+ Model B ablations + tau_obs lags) built in {time.time()-t_m:.1f} s", flush=True)
    t_m2 = time.time()
    profs_invG = build_mechanism_profiles(base, 'invG', include_B_ablations=False, n_gamma=400, n_time=400)
    tauobs_invG = build_flare_tauobs_lag_profiles(base, flares, profs_invG, include_B_ablations=False, n_gamma=400, n_time=400)
    profs_canon = build_mechanism_profiles(base, 'canon', include_B_ablations=False, n_gamma=400, n_time=400)
    tauobs_canon = build_flare_tauobs_lag_profiles(base, flares, profs_canon, include_B_ablations=False, n_gamma=400, n_time=400)
    print(f"   invG & canon (+ tau_obs lags) built in {time.time()-t_m2:.1f} s", flush=True)

    print("\n4. Primary & companion equal-terms evaluations (strict flare-matched opacity + 6-hr Welsh LCCF, N_MC=8,000)...", flush=True)
    # Primary: strict flare-matched opacity + exact 6-hr Welsh LCCF with variability-consistent injection
    ev_vlba = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_vlba, tauobs_profs=tauobs_vlba,
                                                    n_mc=8000, seed=5791, opening_mode='vlba', include_B_ablations=True,
                                                    lag_mode='lccf_6hr_tauobs', opacity_mode='strict_matched')
    ev_invG = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_invG, tauobs_profs=tauobs_invG,
                                                    n_mc=8000, seed=5793, opening_mode='invG', include_B_ablations=False,
                                                    lag_mode='lccf_6hr_tauobs', opacity_mode='strict_matched')
    ev_canon = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_canon, tauobs_profs=tauobs_canon,
                                                     n_mc=8000, seed=5792, opening_mode='canon', include_B_ablations=False,
                                                     lag_mode='lccf_6hr_tauobs', opacity_mode='strict_matched')

    # Companion 1: native light-crossing injection (t'_inj = r'/c) on exact 6-hr Welsh LCCF (strict_matched opacity)
    ev_vlba_tlc = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_vlba, tauobs_profs=None,
                                                        n_mc=8000, seed=5791, opening_mode='vlba', include_B_ablations=True,
                                                        lag_mode='lccf_6hr_tlc', opacity_mode='strict_matched')
    ev_invG_tlc = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_invG, tauobs_profs=None,
                                                        n_mc=8000, seed=5793, opening_mode='invG', include_B_ablations=False,
                                                        lag_mode='lccf_6hr_tlc', opacity_mode='strict_matched')
    ev_canon_tlc = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_canon, tauobs_profs=None,
                                                         n_mc=8000, seed=5792, opening_mode='canon', include_B_ablations=False,
                                                         lag_mode='lccf_6hr_tlc', opacity_mode='strict_matched')

    # Companion 2: window-matched opacity sensitivity (10 M19 + 3 A21 multi-month-window photons)
    ev_vlba_win = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_vlba, tauobs_profs=tauobs_vlba,
                                                        n_mc=8000, seed=5791, opening_mode='vlba', include_B_ablations=False,
                                                        lag_mode='lccf_6hr_tauobs', opacity_mode='window_matched')
    ev_invG_win = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_invG, tauobs_profs=tauobs_invG,
                                                        n_mc=8000, seed=5793, opening_mode='invG', include_B_ablations=False,
                                                        lag_mode='lccf_6hr_tauobs', opacity_mode='window_matched')
    ev_canon_win = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_canon, tauobs_profs=tauobs_canon,
                                                         n_mc=8000, seed=5792, opening_mode='canon', include_B_ablations=False,
                                                         lag_mode='lccf_6hr_tauobs', opacity_mode='window_matched')

    # Companion 3: uncalibrated centroid proxy diagnostic (strict_matched opacity)
    ev_vlba_cent = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_vlba, tauobs_profs=None,
                                                         n_mc=8000, seed=5791, opening_mode='vlba', include_B_ablations=False,
                                                         lag_mode='cent_proxy_uncalibrated', opacity_mode='strict_matched')
    ev_invG_cent = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_invG, tauobs_profs=None,
                                                         n_mc=8000, seed=5793, opening_mode='invG', include_B_ablations=False,
                                                         lag_mode='cent_proxy_uncalibrated', opacity_mode='strict_matched')
    ev_canon_cent = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_canon, tauobs_profs=None,
                                                          n_mc=8000, seed=5792, opening_mode='canon', include_B_ablations=False,
                                                          lag_mode='cent_proxy_uncalibrated', opacity_mode='strict_matched')

    for tag, ev in [('VLBA (6h-LCCF tau_obs, strict op)', ev_vlba),
                    ('invG (6h-LCCF tau_obs, strict op)', ev_invG),
                    ('Canon (6h-LCCF tau_obs, strict op)', ev_canon),
                    ('VLBA (6h-LCCF t_lc, strict op)', ev_vlba_tlc)]:
        o = ev['observed_only']; c = ev['with_cd_prior']
        print(f"   [{tag}]:")
        print(f"     OBS (N={o['n_constraints']}/{o['n_constraints_26']}) 26-fl: A={o['tot_chi2_26']['A_conical']:.2f}, Bg={o['tot_chi2_26']['B_pinch_global']:.2f}, Bpf={o['tot_chi2_26']['B_pinch_perflare']:.2f}, C={o['tot_chi2_26']['C_fast_closed']:.2f}, C_b1={o['tot_chi2_26']['C_b1_closed']:.2f}, C_e20={o['tot_chi2_26']['C_fast_esc20']:.2f}, C_e3={o['tot_chi2_26']['C_fast_esc3']:.2f}, C_nc={o['tot_chi2_26']['C_fast_nocaus']:.2f} | PGS16: C={o['tot_chi2_26']['C_fast_pgs16']:.2f} vs C_b1={o['tot_chi2_26']['C_b1_pgs16']:.2f}")
        print(f"     CD2 (N={c['n_constraints']}/{c['n_constraints_26']}) 26-fl: A={c['tot_chi2_26']['A_conical']:.2f}, Bg={c['tot_chi2_26']['B_pinch_global']:.2f}, Bpf={c['tot_chi2_26']['B_pinch_perflare']:.2f}, C={c['tot_chi2_26']['C_fast_closed']:.2f}, C_b1={c['tot_chi2_26']['C_b1_closed']:.2f}")

    print("\n5. Model C sensitivity in mu_eff and f_p (VLBA, 400x400, 6h-LCCF tau_obs, strict op)...", flush=True)
    vlba_C_fid = dict(
        src={s: profs_vlba[s]['C']['C_fast_closed'] for s in profs_vlba},
        fl_l6={fid: tauobs_vlba[fid]['C_l6']['C_fast_closed'] for fid in tauobs_vlba},
    )
    modelC_mu_sens = {}
    for mu_s in [30.0, 60.0, 100.0, 200.0, 1836.0]:
        cb_use = vlba_C_fid if mu_s == 60.0 else build_modelC_only_profile(base, flares, profs_vlba, f_p_C=F_P_FIDUCIAL, mu_eff_C=mu_s, n_gamma=400, n_time=400)
        modelC_mu_sens[str(int(mu_s))] = eval_modelC_sensitivity_point(df_src, flares, base, cb_use, F_P_FIDUCIAL, seed=7000 + int(mu_s))
    modelC_fp_sens = {}
    for fp_s in [0.025, 0.05, 0.10]:
        cb_use = vlba_C_fid if abs(fp_s - F_P_FIDUCIAL) < 1e-9 else build_modelC_only_profile(base, flares, profs_vlba, f_p_C=fp_s, mu_eff_C=60.0, n_gamma=400, n_time=400)
        modelC_fp_sens[f"{fp_s:.3f}"] = eval_modelC_sensitivity_point(df_src, flares, base, cb_use, fp_s, seed=7500 + int(fp_s * 1000))
    print(f"   Model C mu_eff sensitivity: {modelC_mu_sens}", flush=True)
    print(f"   Model C f_p sensitivity   : {modelC_fp_sens}", flush=True)

    print("\n6. 4-level MC convergence ladder (VLBA, 6h-LCCF tau_obs, strict op)...", flush=True)
    mc_conv = []
    for n_c in [500, 2000, 8000, 16000]:
        ec = evaluate_28_flares_mechanism_specific(df_src, flares, base, profs_vlba, tauobs_profs=tauobs_vlba,
                                                   n_mc=n_c, seed=6000 + n_c, opening_mode='vlba',
                                                   include_B_ablations=False, lag_mode='lccf_6hr_tauobs',
                                                   opacity_mode='strict_matched')
        eo = ec['observed_only']
        fl26 = [f for f in eo['flares'] if not f['has_neg_lag']]
        mc_conv.append(dict(
            n_mc=n_c,
            mean_p_feas_A=round(float(np.mean([f['p_feas_A'] for f in fl26])), 5),
            mean_p_feas_B=round(float(np.mean([f['p_feas_B'] for f in fl26])), 5),
            mean_p_feas_C=round(float(np.mean([f['p_feas_C'] for f in fl26])), 5),
            tot_chi2_26_obs=dict(A=eo['tot_chi2_26']['A_conical'], Bg=eo['tot_chi2_26']['B_pinch_global'],
                                 Bpf=eo['tot_chi2_26']['B_pinch_perflare'], C=eo['tot_chi2_26']['C_fast_closed']),
            tot_chi2_28_obs=dict(A=eo['tot_chi2_28']['A_conical'], Bg=eo['tot_chi2_28']['B_pinch_global'],
                                 Bpf=eo['tot_chi2_28']['B_pinch_perflare'], C=eo['tot_chi2_28']['C_fast_closed']),
        ))
        print(f"   N_MC={n_c:5d}: mean P_feas(26) (A,B,C)=({mc_conv[-1]['mean_p_feas_A']:.4f}, {mc_conv[-1]['mean_p_feas_B']:.4f}, {mc_conv[-1]['mean_p_feas_C']:.4f}) | chi2_26={mc_conv[-1]['tot_chi2_26_obs']}", flush=True)

    print("\n7. Computed multi-plasmoid chain 6-hr LCCF negative-lag audit (400x400, fixed Jones + exact binning)...", flush=True)
    multi_plasmoid_neg_lag = {}
    for src, d_fr, obs_lag in [('4C 21.35', 8.0, -5.8), ('CTA 102', 10.0, -13.9)]:
        b = base[src]; d_cm = d_fr * b['R_BLR_cm']
        mp_res = simulate_multi_plasmoid_lccf(
            b['rf'], d_cm, b['z'], b['Gamma_j'], b['delta_j'], float(b_conical_G(d_cm)),
            0.25 / b['Gamma_j'], obs_lag, sigma=15.0, mu_eff=60.0, n_realizations=500,
            n_gamma=400, n_time=400, seed=5791 if src == '4C 21.35' else 5792
        )
        multi_plasmoid_neg_lag[src] = mp_res
        print(f"   {src:8s} (obs={obs_lag:+.1f} hr): common P(<-2h)={mp_res['same_site_common_inj']['frac_neg_below_minus2hr']:.3f}, scatter P(<-2h)={mp_res['same_site_random_spectral_scatter']['frac_neg_below_minus2hr']:.3f}, two-comp={mp_res['two_component_spectral_contrast']['lccf_lag_hr']:+.2f} hr", flush=True)

    print("\n8. Testing Model B intra-source power scaling (Acharyya+21 & Kundu+25)...", flush=True)
    recoll_test = test_recollimation_power_scaling(df_a21, df_k25, ev_vlba['observed_only']['flares'])
    print(f"   All 9 pairs: r={recoll_test['intra_source_corr_all9']['r']:+.3f} (p={recoll_test['intra_source_corr_all9']['p']:.3f}); distinct ({recoll_test['intra_source_corr_distinct']['n']}): r={recoll_test['intra_source_corr_distinct']['r']:+.3f}", flush=True)

    print("\n9. Computing Beloborodov (2017) drag phase diagram & 1/30 GeV dominance map (fixed Jones, 400x400)...", flush=True)
    drag_map = compute_compton_drag_phase_map()
    print(f"   Critical alignment cone (mu=60, DT wins): 1 GeV={drag_map['critical_dtheta_align_deg_1GeV']}, 30 GeV={drag_map['critical_dtheta_align_deg_30GeV']} (peak R30={drag_map['peak_R_DT_over_BLR_30GeV']}); mu=30 sig=15 cone={drag_map['critical_dtheta_align_deg_30GeV_mu30_sig15']} deg", flush=True)

    print("\n10. Kundu+2025 independent kinetic verification (400x400, 128x256, fixed Jones)...", flush=True)
    k25_kin = verify_kundu25_kinetic()

    print("\n11. Extended audits: 6-hr Welsh LCCF growth-injection check, centroid calibration, B/p_inj robustness, beta_LP & plasmoid-frame KN drag (400x400)...", flush=True)
    lccf_growth = verify_6hr_lccf_growth_injection(base, n_gamma=400, n_time=400)
    cent_calib = compute_centroid_to_lccf_calibration(flares, tauobs_vlba, profs_vlba)
    field_slope_rob = run_field_and_slope_robustness(df_src, flares, base, profs_vlba, tauobs_vlba, n_gamma=400, n_time=400)
    beta_lp_audit = audit_beta_lp_curvature(df_a21, base, ev_vlba['observed_only'], n_gamma=400, n_time=400)
    pl_kn_drag = compute_plasmoid_frame_kn_drag_relief(n_gamma=400, n_time=400)
    print(f"   beta_LP summary: {beta_lp_audit['summary']}", flush=True)
    print(f"   Plasmoid-frame KN drag u_A thresholds: fp=0.05 BLR={pl_kn_drag['root_uniqueness_curves_fp05']['BLR_08RBLR']['mu_crit_at_uA']}/DT={pl_kn_drag['root_uniqueness_curves_fp05']['DT_05RDT']['mu_crit_at_uA']} | fp=0.06 BLR={pl_kn_drag['root_uniqueness_curves_fp06']['BLR_08RBLR']['mu_crit_at_uA']}/DT={pl_kn_drag['root_uniqueness_curves_fp06']['DT_05RDT']['mu_crit_at_uA']}", flush=True)

    # Per-source mechanism-specific lag summary (BOTH 6-hr Welsh LCCF and centroid!)
    source_summary = {}
    for s, b in base.items():
        mp = profs_vlba[s]
        source_summary[s] = dict(
            R_BLR_pc=round(b['R_BLR_pc'], 3), R_DT_pc=round(b['R_DT_pc'], 3),
            Emax_GeV_8yr=b['Emax_GeV_8yr'], Emax_MJD_8yr=b['Emax_MJD_8yr'],
            lccf6_A_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['B_l6'][-1])), 2),
            lccf6_B08_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['B_l6'][1])), 2),
            lccf6_C_fast_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['C']['C_fast_closed']['l6'])), 2),
            lccf6_C_fast_2RDT_hr=round(float(np.interp(50.0, D_KIN_FR, mp['C']['C_fast_closed']['l6'])), 2),
            lccf6_C_b1_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['C']['C_b1_closed']['l6'])), 2),
            lccf6_C_esc3_2RDT_hr=round(float(np.interp(50.0, D_KIN_FR, mp['C']['C_fast_esc3']['l6'])), 2),
            cent_A_BLR_hr=round(float(np.interp(0.8, D_KIN_FR, mp['B_cent'][-1])), 2),
            cent_A_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['B_cent'][-1])), 2),
            cent_B08_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['B_cent'][1])), 2),
            cent_C_fast_BLR_hr=round(float(np.interp(0.8, D_KIN_FR, mp['C']['C_fast_closed']['cent'])), 2),
            cent_C_fast_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['C']['C_fast_closed']['cent'])), 2),
            cent_C_fast_2RDT_hr=round(float(np.interp(50.0, D_KIN_FR, mp['C']['C_fast_closed']['cent'])), 2),
            cent_C_b1_DT_hr=round(float(np.interp(12.5, D_KIN_FR, mp['C']['C_b1_closed']['cent'])), 2),
            cent_C_esc3_2RDT_hr=round(float(np.interp(50.0, D_KIN_FR, mp['C']['C_fast_esc3']['cent'])), 2),
        )

    out = dict(
        production_resolutions=dict(tau_gg=[128, 256], kinetic_pde=[400, 400], mc_draws=8000),
        model_definitions=dict(
            B_1pc_G=B_1PC_G, B_plasmoid_over_Bup=round(B_PLASMOID_MULT, 4),
            f_p_C=F_P_FIDUCIAL, esc_shock=ESC_SHOCK, esc_closed=ESC_CLOSED,
            pgs16_growth_factor=round(PGS16_GROWTH_FAC, 4),
            f_grid_B=[float(x) for x in F_GRID_B_KIN],
            primary_lag_estimator='lccf_6hr_tauobs',
            primary_opacity_matching='strict_matched_M19_only',
        ),
        source_mechanism_summary=source_summary,
        shared_jetscale_baseline_vlba=jetscale_ablation,
        eval_vlba=ev_vlba,
        eval_invG=ev_invG,
        eval_canon=ev_canon,
        eval_vlba_tlc=ev_vlba_tlc,
        eval_invG_tlc=ev_invG_tlc,
        eval_canon_tlc=ev_canon_tlc,
        eval_vlba_window_matched=ev_vlba_win,
        eval_invG_window_matched=ev_invG_win,
        eval_canon_window_matched=ev_canon_win,
        eval_vlba_cent_proxy=ev_vlba_cent,
        eval_invG_cent_proxy=ev_invG_cent,
        eval_canon_cent_proxy=ev_canon_cent,
        centroid_to_lccf6_calibration=cent_calib,
        modelC_mu_eff_sensitivity=modelC_mu_sens,
        modelC_fp_sensitivity=modelC_fp_sens,
        mc_convergence=mc_conv,
        multi_plasmoid_negative_lag_audit=multi_plasmoid_neg_lag,
        recollimation_power_test=recoll_test,
        compton_drag_phase_map=drag_map,
        kundu25_kinetic_check=k25_kin,
        lccf_6hr_growth_injection_check=lccf_growth,
        magnetic_field_and_slope_robustness=field_slope_rob,
        beta_lp_curvature_audit=beta_lp_audit,
        plasmoid_frame_kn_drag_relief=pl_kn_drag,
        runtime_sec=round(time.time() - t0, 2),
    )
    out_path = os.path.join(ROOT, 'analysis_results.json')
    with open(out_path, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(f"\nPC-005791 revised analysis completed in {out['runtime_sec']:.1f} s. Saved {out_path}.")


if __name__ == '__main__':
    main()
