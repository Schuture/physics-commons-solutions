#!/usr/bin/env python3
"""
Collider falsifiability tests and forward predictions for PC-005324:
  1. LHCf Arm2 13 TeV pp forward neutrons (arXiv:2003.02192 Table 4 & Sec. 5):
     - Differential energy flow dE_n/deta [GeV] and cross section dsigma_n/deta [mb]
       across all 6 pseudorapidity intervals eta in [8.65, >10.75]
     - Leading-neutron average inelasticity <1 - k_n> = 0.536 (+0.031 / -0.037)
  2. ATLAS 9.62 TeV p+O (arXiv:2604.05512):
     - Fiducial acceptance A_fid (N_ch >= 1 with p_T > 500 MeV, |eta| < 2.5)
     - Fiducial cross section sigma_fid^{pO} = 396 +- 6(exp) +- 9(lumi) mb
     - Central charged-particle density <dN_ch/deta>_{|eta|<2.5}
  3. Concrete falsifiable forward predictions for LHCf 9.62 TeV p+O:
     - Proton-going forward neutron & pi0 differential energy flows dE/deta (eta > 8.5)
     - Forward (eta > 8.5) <zeta_had>, <zeta_EM>, <alpha_had> distinguishing pure
       diffraction (M1), asymmetric ND forward hardening (M2), and joint mechanisms.

Evaluates both scale-invariant extrapolations and logarithmic energy-ramp
extrapolations (E_thr in {10^14, 10^15, 10^16} eV) from E_0 = 10^18.7 eV.
"""
import argparse
import json
import os
import time
import numpy as np
import chromo

HERE = os.path.dirname(os.path.abspath(__file__))

E0_AUGER_GEV = 10.0 ** (18.7 - 9.0)
M_P = 0.938272

# Exact LHCf Arm2 13 TeV pp Table 4 (arXiv:2003.02192, E > 0 GeV corrected & E > 500 GeV)
# Note from footnote 1 of 2003.02192: upper limit of eta > 10.75 is set to 13.0 for Delta_eta!
LHCF_REGIONS = [
    # (name, eta_lo, eta_hi, dE_deta_gt0, err_lo, err_hi, dsig_deta_gt0, s_lo, s_hi, dE_gt500)
    ("F_8.65_8.80",   8.65,  8.80, 181.8, 25.2, 27.0, 8.38, 1.23, 1.24, 179.6),
    ("E_8.80_8.99",   8.80,  8.99, 210.1, 27.1, 29.0, 8.38, 1.13, 1.15, 208.4),
    ("D_8.99_9.21",   8.99,  9.21, 244.0, 30.4, 31.7, 8.40, 1.05, 1.05, 242.7),
    ("C_9.65_10.06",  9.65, 10.06, 224.7, 27.7, 26.1, 5.57, 0.65, 0.56, 224.4),
    ("B_10.06_10.75",10.06, 10.75, 179.2, 21.0, 21.0, 3.85, 0.41, 0.38, 179.0),
    ("A_gt_10.75",   10.75, 13.00,  43.0,  4.3,  4.8, 0.80, 0.07, 0.08,  43.0),
]
LHCF_INEL_KN = (0.536, 0.037, 0.031)  # <1 - k_n> = 0.536 +0.031 -0.037
TOTEM_SIG_INEL_13TEV = 79.5           # mb (used by LHCf 2003.02192)

# Exact ATLAS 9.62 TeV p+O (arXiv:2604.05512): 6.8 TeV proton + 3.4 TeV/nucleon 16O
ATLAS_PO_SIGMA_FID = (396.0, np.hypot(6.0, 9.0))  # 396 +- 10.8 mb
ATLAS_PO_SIGMA_INEL = (438.0, np.sqrt(6.0**2 + 10.0**2 + 30.0**2))
STRANGE_BARYON_PIDS = np.array([3112, -3112, 3222, -3222, 3312, -3312, 3334, -3334], dtype=np.int64)

# Proposed LHCf 9.62 TeV p+O forward eta_lab bins (proton-going hemisphere, E_p = 6.8 TeV)
# Matches LHCf Arm2 acceptance eta_lab > 8.5 in the LHC laboratory frame!
PO_FWD_BINS = [
    ("8.50_9.00",   8.50,  9.00),
    ("9.00_9.50",   9.00,  9.50),
    ("9.50_10.00",  9.50, 10.00),
    ("10.00_10.75",10.00, 10.75),
    ("gt_10.75",   10.75, 13.00),
]

EM_PIDS = np.array([22, 11, -11, 111, 221], dtype=np.int64)
NU_PIDS = np.array([12, -12, 14, -14, 16, -16], dtype=np.int64)

MODEL_MAP = {
    "EposLHCR": chromo.models.EposLHCR,
    "EposLHC": chromo.models.EposLHC,
    "QGSJetII04": chromo.models.QGSJetII04,
    "Sibyll23e": chromo.models.Sibyll23e,
    "Sibyll23d": chromo.models.Sibyll23d,
}


def get_model_sigma(gen, model_name: str, fallback_mb: float, is_pp: bool = False) -> float:
    """
    Return the model's exact collision cross section in mb:
      - All pp collisions AND EPOS nuclear collisions (EposLHC, EposLHCR; ionudi=1,
        matching CORSIKA/CONEX and ATLAS 2604.05512 Fig. 1a) use .inelastic.
      - SIBYLL and QGSJET nuclear (pO) collisions sample particle-producing events from .prod.
    """
    use_inel = is_pp or model_name.startswith("Epos")
    order = ("inelastic", "prod", "total") if use_inel else ("prod", "inelastic", "total")
    try:
        cs = gen.cross_section()
        for attr in order:
            val = getattr(cs, attr, np.nan)
            if np.isfinite(val) and val > 0.0:
                return float(val)
    except Exception:
        pass
    return float(fallback_mb)


def ramp_factor_sqrt_s(sqrt_s_gev: float, e_thr_ev: float) -> float:
    """Logarithmic ramp evaluated at fixed-target equivalent energy E_lab = s / (2 m_p)."""
    if e_thr_ev <= 0.0:
        return 1.0
    e_lab_gev = (sqrt_s_gev ** 2) / (2.0 * M_P)
    e_thr_gev = e_thr_ev * 1e-9
    if e_lab_gev <= e_thr_gev:
        return 0.0
    return float(np.log10(e_lab_gev / e_thr_gev) / np.log10(E0_AUGER_GEV / e_thr_gev))


def run_lhcf_13tev(model_name: str, nev: int, seed: int, def_params: dict):
    """Simulate 13 TeV pp in chromo and evaluate baseline + deformed predictions vs LHCf Arm2."""
    kin = chromo.kinematics.CenterOfMass(13000.0, "proton", "proton")
    gen = MODEL_MAP[model_name](kin, seed=seed)
    if hasattr(gen, "_activate_decay_handler") and getattr(gen, "_decay_handler", None) is not None:
        try:
            gen._activate_decay_handler(on=False)
            gen._activate_decay_handler(on=True, seed=seed)
        except Exception:
            pass
    try:
        gen.set_stable(111, True)
    except Exception:
        pass
    sigma_inel = get_model_sigma(gen, model_name, TOTEM_SIG_INEL_13TEV, is_pp=True)
    e_beam = 6500.0

    # Store compact per-event forward-hemisphere (eta > 0) observables + neutron spectra in 6 bins
    n_reg = len(LHCF_REGIONS)
    # Per-event quantities for each hemisphere (both +eta and -eta count by symmetry -> 2x stats!)
    # Actually track +eta hemisphere cleanly (and symmetrize by counting both sides / 2 for statistics)
    is_diff_ev = []
    # Neutron energy & count in each of the 6 regions, plus leading-neutron elasticity k_n (when neutron is leading)
    # Store raw forward-hemisphere particles for exact ND deformation (M2a, M2b, M3)!
    ev_data = []

    t0 = time.time()
    for ev in gen(nev):
        fs = ev.final_state()
        pids = fs.pid
        en = fs.en
        eta = fs.eta
        pt = fs.pt
        mask = (np.abs(pids) < 100000000) & (~np.isin(pids, NU_PIDS)) & (np.abs(pids) != 13) & (en > 0.0)
        pids, en, eta, pt = pids[mask], en[mask], eta[mask], pt[mask]
        if len(en) == 0:
            continue

        # Identify diffraction via physical rapidity gap (Delta eta_max > 4.0) or leading |x_F| > 0.90
        fin = np.isfinite(eta) & (en > 0.5)
        et_s = np.sort(eta[fin])
        dgap = float(np.max(np.diff(et_s))) if len(et_s) >= 2 else 0.0

        # Process BOTH hemispheres (+eta and -eta) independently for 2x statistical precision!
        for sign in (1.0, -1.0):
            hmask = (eta * sign) > 0.0
            if not np.any(hmask):
                continue
            hp = pids[hmask]
            he = en[hmask]
            heta = eta[hmask] * sign
            hpt = pt[hmask]
            hx = he / e_beam
            sx = float(np.sum(hx))
            if sx <= 0.0:
                continue
            hx = hx / sx  # exact hemisphere energy conservation
            kel = float(np.max(hx))
            is_td = kel > 0.90
            is_d = (dgap > 4.0) or is_td
            ev_data.append((hp.astype(np.int32), hx.astype(np.float64), heta.astype(np.float32), hpt.astype(np.float32), is_d, is_td))

    dt = time.time() - t0
    n_hemi = len(ev_data)
    f_diff0 = float(np.mean([e[4] for e in ev_data]))
    f_td0 = float(np.mean([e[5] for e in ev_data]))

    def eval_lhcf(df_diff=0.0, df_td_only=0.0, gamma_nd=1.0, delta_lead=0.0, eps_swap=0.0):
        """Evaluate LHCf observables under given deformation parameters at 13 TeV."""
        f_d = np.clip(f_diff0 + df_diff, 0.0, 0.95)
        w_d = f_d / max(f_diff0, 1e-9)
        w_nd = (1.0 - f_d) / max(1.0 - f_diff0, 1e-9)
        f_t = np.clip(f_td0 + df_td_only, 0.0, 0.95)
        w_t = f_t / max(f_td0, 1e-9)
        w_r = (1.0 - f_t) / max(1.0 - f_td0, 1e-9)
        use_td = abs(df_td_only) > 1e-12

        dE_sum = np.zeros(n_reg, dtype=np.float64)
        dN_sum = np.zeros(n_reg, dtype=np.float64)
        w_tot = 0.0
        kn_num = 0.0
        kn_den = 0.0
        k_all_num = 0.0

        for hp, hx, heta, hpt, is_d, is_td in ev_data:
            w = (w_t if is_td else w_r) if use_td else (w_d if is_d else w_nd)
            x = hx
            eta_mod = heta
            if (not is_d) and abs(gamma_nd - 1.0) > 1e-12:
                lnx = np.log(np.maximum(x, 1e-300))
                mx = float(np.max(lnx))
                x = np.exp(gamma_nd * (lnx - mx))
                x /= np.sum(x)
                # At fixed p_T in the forward region, d(eta) = ln(E_new / E_old) = ln(x_new / x_old)
                eta_mod = heta + np.log(np.maximum(x / np.maximum(hx, 1e-300), 1e-12))
            elif (not is_d) and abs(delta_lead) > 1e-12:
                il = int(np.argmax(x))
                if hp[il] not in EM_PIDS:
                    x = (1.0 - delta_lead) * x
                    x[il] += delta_lead
                    eta_mod = heta + np.log(np.maximum(x / np.maximum(hx, 1e-300), 1e-12))

            w_tot += w
            il = int(np.argmax(x))
            k_all_num += w * float(x[il])
            # Leading neutron (n or nbar, pid = +-2112)
            if abs(int(hp[il])) == 2112:
                kn_num += w * float(x[il])
                kn_den += w

            # Neutrons + antineutrons in the 6 LHCf Arm2 regions
            mn = (np.abs(hp) == 2112)
            if np.any(mn):
                en_n = x[mn] * e_beam
                et_n = eta_mod[mn]
                for ir, (_, elo, ehi, *_rest) in enumerate(LHCF_REGIONS):
                    in_r = (et_n >= elo) & (et_n < ehi)
                    if np.any(in_r):
                        dE_sum[ir] += w * float(np.sum(en_n[in_r]))
                        dN_sum[ir] += w * float(np.sum(in_r))

        dE_deta = np.zeros(n_reg, dtype=np.float64)
        dsig_deta = np.zeros(n_reg, dtype=np.float64)
        chi2_dE = 0.0
        chi2_dsig = 0.0
        for ir, (_, elo, ehi, obs_dE, el, eh, obs_ds, sl, sh, _gt500) in enumerate(LHCF_REGIONS):
            deta = ehi - elo
            dE_deta[ir] = (dE_sum[ir] / w_tot) / deta
            dsig_deta[ir] = (dN_sum[ir] / w_tot) * sigma_inel / deta
            sig_e = eh if dE_deta[ir] >= obs_dE else el
            sig_s = sh if dsig_deta[ir] >= obs_ds else sl
            chi2_dE += ((dE_deta[ir] - obs_dE) / sig_e) ** 2
            chi2_dsig += ((dsig_deta[ir] - obs_ds) / sig_s) ** 2

        inel_kn = 1.0 - (kn_num / max(kn_den, 1e-12))
        inel_all = 1.0 - (k_all_num / w_tot)
        sig_kn = LHCF_INEL_KN[2] if inel_kn >= LHCF_INEL_KN[0] else LHCF_INEL_KN[1]
        z_kn = (inel_kn - LHCF_INEL_KN[0]) / sig_kn

        return {
            "dE_deta": [round(float(v), 2) for v in dE_deta],
            "dsig_deta": [round(float(v), 3) for v in dsig_deta],
            "inel_kn": round(float(inel_kn), 4),
            "inel_all": round(float(inel_all), 4),
            "z_inel_kn": round(float(z_kn), 2),
            "chi2_dE_6bins": round(float(chi2_dE), 2),
            "chi2_dsig_6bins": round(float(chi2_dsig), 2),
            "chi2_dE_5bins_exclA": round(float(chi2_dE - ((dE_deta[5] - LHCF_REGIONS[5][3]) / (LHCF_REGIONS[5][5] if dE_deta[5] >= LHCF_REGIONS[5][3] else LHCF_REGIONS[5][4])) ** 2), 2),
        }

    out = {
        "model": model_name,
        "nev_pp": nev,
        "n_hemispheres": n_hemi,
        "sigma_inel_13TeV_mb": round(sigma_inel, 2),
        "f_diff0_13TeV": round(f_diff0, 4),
        "gen_sec": round(dt, 2),
        "baseline": eval_lhcf(),
        "scenarios": {},
    }

    # Evaluate Auger-favored mechanisms at scale-invariant + ramp E_thr in {1e14, 1e15, 1e16} eV
    for sname, base_kw in def_params.items():
        out["scenarios"][sname] = {}
        for rname, ethr in [("scale_inv", 0.0), ("ramp_1e14", 1e14), ("ramp_1e15", 1e15), ("ramp_1e16", 1e16)]:
            rf = ramp_factor_sqrt_s(13000.0, ethr)
            kw = {
                "df_diff": rf * base_kw.get("df_diff", 0.0),
                "df_td_only": rf * base_kw.get("df_td_only", 0.0),
                "gamma_nd": 1.0 + rf * (base_kw.get("gamma_nd", 1.0) - 1.0),
                "delta_lead": rf * base_kw.get("delta_lead", 0.0),
                "eps_swap": rf * base_kw.get("eps_swap", 0.0),
            }
            res_sc = eval_lhcf(**kw)
            res_sc["ramp_factor"] = round(rf, 4)
            res_sc["eff_params"] = {k: round(v, 4) for k, v in kw.items()}
            out["scenarios"][sname][rname] = res_sc
    return out


def run_atlas_lhcf_pO_9p62tev(model_name: str, nev: int, seed: int, def_params: dict):
    """
    Simulate sqrt(s_NN) = 9.62 TeV p + O16 collisions in chromo:
      - Compare directly against ATLAS 2604.05512 fiducial cross section sigma_fid = 396 +- 10.8 mb
        and fiducial acceptance A_fid (N_ch >= 1 with p_T > 0.5 GeV, |eta| < 2.5)
      - Produce concrete falsifiable predictions for LHCf p+O forward neutron & pi0 energy flow
        dE/deta (eta > 8.5 in proton-going hemisphere) and forward zeta_had, zeta_EM.
    """
    kin = chromo.kinematics.CenterOfMass(9620.0, "proton", "O")
    gen = MODEL_MAP[model_name](kin, seed=seed)
    if hasattr(gen, "_activate_decay_handler") and getattr(gen, "_decay_handler", None) is not None:
        try:
            gen._activate_decay_handler(on=False)
            gen._activate_decay_handler(on=True, seed=seed)
        except Exception:
            pass
    try:
        gen.set_stable(111, True)
    except Exception:
        pass
    sigma_inel = get_model_sigma(gen, model_name, 440.0, is_pp=False)
    # Exact LHC pO lab-frame boost from NN CM frame (sqrt(s_NN)=9.62 TeV):
    # Proton beam E_p = 6.8 TeV (+z), 16O beam E_O/A = 3.4 TeV (-z) -> beta = 1/3, gamma = 3/sqrt(8), y_b = +0.5*ln(2)
    e_beam_lab = 6800.0
    beta_b = 1.0 / 3.0
    gamma_b = 3.0 / np.sqrt(8.0)

    ev_data = []
    t0 = time.time()
    for ev in gen(nev):
        fs = ev.final_state()
        pids = fs.pid
        en_cm = fs.en
        pz_cm = fs.pz
        pt = fs.pt
        chg = fs.charge
        mask = (np.abs(pids) < 100000000) & (~np.isin(pids, NU_PIDS)) & (np.abs(pids) != 13) & (en_cm > 0.0)
        pids, en_cm, pz_cm, pt, chg = pids[mask], en_cm[mask], pz_cm[mask], pt[mask], chg[mask]
        if len(en_cm) == 0:
            continue

        # Lorentz boost along +z (proton-going direction) into LHC lab frame
        en = gamma_b * (en_cm + beta_b * pz_cm)
        pz = gamma_b * (pz_cm + beta_b * en_cm)
        p_abs = np.sqrt(pz ** 2 + pt ** 2)
        eta = 0.5 * np.log(np.maximum(p_abs + pz, 1e-12) / np.maximum(p_abs - pz, 1e-12))

        # ATLAS fiducial selection (2604.05512): >= 1 primary charged particle with p_T > 0.5 GeV,
        # |eta_lab| < 2.5, strange baryons (Sigma+-, Xi-, Omega-) explicitly excluded
        m_atlas = (np.abs(chg) > 0.5) & (~np.isin(pids, STRANGE_BARYON_PIDS)) & (pt > 0.5) & (np.abs(eta) < 2.5)
        pass_atlas = bool(np.any(m_atlas))
        nch_atlas = int(np.sum(m_atlas))

        # Rapidity gap across central + proton-going phase space (eta_lab > -4.0)
        # Excluding eta_lab <= -4.0 removes free 16O spectator nucleons emitted at eta_lab ~ -8.9
        # in QGSJetII04 (while Sibyll/EPOS emit nuclear fragments |pid| >= 1e9 already filtered above).
        fin = np.isfinite(eta) & (en > 0.5) & (eta > -4.0)
        et_s = np.sort(eta[fin])
        dgap = float(np.max(np.diff(et_s))) if len(et_s) >= 2 else 0.0

        # Proton-going hemisphere in CM frame (pz_cm > 0, i.e., eta_lab > +0.3466)
        hmask = pz_cm > 0.0
        if not np.any(hmask):
            continue
        hp = pids[hmask]
        he = en[hmask]
        heta = eta[hmask]
        hpt = pt[hmask]
        hx = he / e_beam_lab
        sx = float(np.sum(hx))
        if sx <= 0.0:
            continue
        hx = hx / sx
        kel = float(np.max(hx))
        is_td = kel > 0.90
        is_d = (dgap > 4.0) or is_td
        ev_data.append((hp.astype(np.int32), hx.astype(np.float64), heta.astype(np.float32), hpt.astype(np.float32), is_d, is_td, pass_atlas, nch_atlas))

    dt = time.time() - t0
    f_diff0 = float(np.mean([e[4] for e in ev_data]))
    f_td0 = float(np.mean([e[5] for e in ev_data]))
    e_beam = e_beam_lab

    def eval_pO(df_diff=0.0, df_td_only=0.0, gamma_nd=1.0, delta_lead=0.0, eps_swap=0.0):
        f_d = np.clip(f_diff0 + df_diff, 0.0, 0.95)
        w_d = f_d / max(f_diff0, 1e-9)
        w_nd = (1.0 - f_d) / max(1.0 - f_diff0, 1e-9)
        f_t = np.clip(f_td0 + df_td_only, 0.0, 0.95)
        w_t = f_t / max(f_td0, 1e-9)
        w_r = (1.0 - f_t) / max(1.0 - f_td0, 1e-9)
        use_td = abs(df_td_only) > 1e-12

        n_bins = len(PO_FWD_BINS)
        dE_n = np.zeros(n_bins, dtype=np.float64)
        dE_pi0 = np.zeros(n_bins, dtype=np.float64)
        w_tot = 0.0
        w_atlas = 0.0
        nch_sum = 0.0
        z_had_fwd = 0.0
        z_em_fwd = 0.0
        a_had_fwd = 0.0
        a_em_fwd = 0.0

        for hp, hx, heta, hpt, is_d, is_td, pass_at, nch_at in ev_data:
            w = (w_t if is_td else w_r) if use_td else (w_d if is_d else w_nd)
            x = hx
            eta_mod = heta
            if (not is_d) and abs(gamma_nd - 1.0) > 1e-12:
                lnx = np.log(np.maximum(x, 1e-300))
                mx = float(np.max(lnx))
                x = np.exp(gamma_nd * (lnx - mx))
                x /= np.sum(x)
                eta_mod = heta + np.log(np.maximum(x / np.maximum(hx, 1e-300), 1e-12))
            elif (not is_d) and abs(delta_lead) > 1e-12:
                il = int(np.argmax(x))
                if hp[il] not in EM_PIDS:
                    x = (1.0 - delta_lead) * x
                    x[il] += delta_lead
                    eta_mod = heta + np.log(np.maximum(x / np.maximum(hx, 1e-300), 1e-12))

            w_tot += w
            if pass_at:
                w_atlas += w
                nch_sum += w * nch_at

            # Forward LHCf-accessible cone: eta > 8.5 in proton-going hemisphere
            is_em = np.isin(hp, EM_PIDS)
            mfwd = eta_mod >= 8.5
            if np.any(mfwd):
                xf = x[mfwd]
                emf = is_em[mfwd]
                pf = hp[mfwd]
                etf = eta_mod[mfwd]

                # Apply eps_swap on EM fraction in expectation (exact analytical expectation!)
                xh = xf[~emf]
                xe = xf[emf]
                ah_ev = float(np.sum(xh)) + eps_swap * float(np.sum(xe))
                ae_ev = (1.0 - eps_swap) * float(np.sum(xe))
                zh_ev = (float(-np.sum(xh * np.log(np.maximum(xh, 1e-300)))) if len(xh) else 0.0) + eps_swap * (float(-np.sum(xe * np.log(np.maximum(xe, 1e-300)))) if len(xe) else 0.0)
                ze_ev = (1.0 - eps_swap) * (float(-np.sum(xe * np.log(np.maximum(xe, 1e-300)))) if len(xe) else 0.0)
                a_had_fwd += w * ah_ev
                a_em_fwd += w * ae_ev
                z_had_fwd += w * zh_ev
                z_em_fwd += w * ze_ev

                mn = (np.abs(pf) == 2112)
                mpi0 = (pf == 111)
                for ib, (_, elo, ehi) in enumerate(PO_FWD_BINS):
                    in_b = (etf >= elo) & (etf < ehi)
                    if np.any(mn & in_b):
                        dE_n[ib] += w * float(np.sum(xf[mn & in_b] * e_beam))
                    if np.any(mpi0 & in_b):
                        dE_pi0[ib] += w * (1.0 - eps_swap) * float(np.sum(xf[mpi0 & in_b] * e_beam))

        a_fid = w_atlas / w_tot
        sig_fid = a_fid * sigma_inel
        z_atlas = (sig_fid - ATLAS_PO_SIGMA_FID[0]) / ATLAS_PO_SIGMA_FID[1]
        dE_n_deta = [round(float((dE_n[ib] / w_tot) / (PO_FWD_BINS[ib][2] - PO_FWD_BINS[ib][1])), 2) for ib in range(len(PO_FWD_BINS))]
        dE_pi0_deta = [round(float((dE_pi0[ib] / w_tot) / (PO_FWD_BINS[ib][2] - PO_FWD_BINS[ib][1])), 2) for ib in range(len(PO_FWD_BINS))]

        return {
            "A_fid_ATLAS": round(float(a_fid), 4),
            "sigma_fid_pO_mb": round(float(sig_fid), 1),
            "z_ATLAS_sig_fid": round(float(z_atlas), 2),
            "dNch_deta_fid": round(float((nch_sum / max(w_atlas, 1e-12)) / 5.0), 3),
            "fwd_eta_gt_8p5": {
                "a_had_fwd": round(float(a_had_fwd / w_tot), 4),
                "a_em_fwd": round(float(a_em_fwd / w_tot), 4),
                "z_had_fwd": round(float(z_had_fwd / w_tot), 4),
                "z_em_fwd": round(float(z_em_fwd / w_tot), 4),
                "dE_n_deta_GeV": dE_n_deta,
                "dE_pi0_deta_GeV": dE_pi0_deta,
                "ratio_n_to_pi0_E_gt8p5": round(float(np.sum(dE_n) / max(np.sum(dE_pi0), 1e-12)), 3),
            },
        }

    out = {
        "model": model_name,
        "nev_pO": nev,
        "sigma_inel_pO_mb": round(sigma_inel, 1),
        "f_diff0_pO": round(f_diff0, 4),
        "gen_sec": round(dt, 2),
        "baseline": eval_pO(),
        "scenarios": {},
    }
    for sname, base_kw in def_params.items():
        out["scenarios"][sname] = {}
        for rname, ethr in [("scale_inv", 0.0), ("ramp_1e15", 1e15), ("ramp_1e16", 1e16)]:
            rf = ramp_factor_sqrt_s(9620.0, ethr)
            kw = {
                "df_diff": rf * base_kw.get("df_diff", 0.0),
                "df_td_only": rf * base_kw.get("df_td_only", 0.0),
                "gamma_nd": 1.0 + rf * (base_kw.get("gamma_nd", 1.0) - 1.0),
                "delta_lead": rf * base_kw.get("delta_lead", 0.0),
                "eps_swap": rf * base_kw.get("eps_swap", 0.0),
            }
            r_sc = eval_pO(**kw)
            r_sc["ramp_factor"] = round(rf, 4)
            out["scenarios"][sname][rname] = r_sc
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=list(MODEL_MAP.keys()))
    ap.add_argument("--mode", required=True, choices=["pp", "pO"])
    ap.add_argument("--nev", type=int, default=15000)
    ap.add_argument("--seed", type=int, default=301)
    ap.add_argument("--def-json", default=os.path.join(HERE, "data", "deformations_summary.json"))
    ap.add_argument("--out-dir", default=os.path.join(HERE, "data", "collider"))
    args = ap.parse_args()

    # Load Auger-favored deformation parameters for this model (or Sibyll23d fallback for EposLHCR/Sibyll23e)
    if os.path.exists(args.def_json):
        with open(args.def_json) as f:
            def_data = json.load(f)
    else:
        def_data = {"models": {}}
    ref_m = args.model if args.model in def_data.get("models", {}) else "Sibyll23d"
    md = def_data.get("models", {}).get(ref_m, {})
    pm = md.get("pure_mechanisms", {})
    jm = md.get("joint_mechanisms", {})

    j2a = jm.get("M1a_plus_M2a", {}).get("best_params", {"df_diff": 0.12, "gamma_nd": 1.15})
    j2b = jm.get("M1a_plus_M2b", {}).get("best_params", {"df_diff": 0.15, "delta_lead": 0.15})
    def_params = {
        "M1_pure_diff": {"df_diff": pm.get("M1a_pure_diff", {}).get("best_corr_sc", {}).get("param", 0.22)},
        "M1b_pure_td90": {"df_td_only": pm.get("M1b_pure_td90", {}).get("best_corr_sc", {}).get("param", 0.08)},
        "M2a_pure_ND_gamma": {"gamma_nd": max(pm.get("M2a_pure_ND_gamma", {}).get("best_corr_sc", {}).get("param", 1.15), 1.15)},
        "M2b_pure_ND_lead": {"delta_lead": pm.get("M2b_pure_ND_lead", {}).get("best_corr_sc", {}).get("param", 0.15)},
        "Joint_M1_M2a": j2a,
        "Joint_M1_M2b": j2b,
        "Joint_M1_M2a_M3": {"df_diff": j2a["df_diff"], "gamma_nd": j2a["gamma_nd"], "eps_swap": 0.15},
    }

    os.makedirs(args.out_dir, exist_ok=True)
    if args.mode == "pp":
        print(f"=== Running LHCf 13 TeV pp for {args.model} (N={args.nev}) ===")
        res_pp = run_lhcf_13tev(args.model, args.nev, args.seed, def_params)
        out_p = os.path.join(args.out_dir, f"lhcf_pp_{args.model}.json")
        with open(out_p, "w") as f:
            json.dump(res_pp, f, indent=2, allow_nan=False)
        b_pp = res_pp["baseline"]
        print(f"  [13TeV pp] base: inel_kn={b_pp['inel_kn']} (LHCf 0.536), chi2_dE={b_pp['chi2_dE_6bins']}, dE/deta={b_pp['dE_deta']}")
        for sname, sdict in res_pp["scenarios"].items():
            r15 = sdict["ramp_1e15"]
            rsi = sdict["scale_inv"]
            print(f"    {sname:18s} | ramp1e15: inel_kn={r15['inel_kn']} (z={r15['z_inel_kn']:+.2f}), chi2_dE={r15['chi2_dE_6bins']:5.1f} | scale_inv: inel_kn={rsi['inel_kn']} (z={rsi['z_inel_kn']:+.2f}), chi2_dE={rsi['chi2_dE_6bins']:5.1f}")
    else:
        print(f"=== Running ATLAS/LHCf 9.62 TeV pO for {args.model} (N={args.nev}) ===")
        res_pO = run_atlas_lhcf_pO_9p62tev(args.model, args.nev, args.seed + 100, def_params)
        out_p = os.path.join(args.out_dir, f"atlas_lhcf_pO_{args.model}.json")
        with open(out_p, "w") as f:
            json.dump(res_pO, f, indent=2, allow_nan=False)
        b_pO = res_pO["baseline"]
        print(f"  [9.62TeV pO] base: A_fid={b_pO['A_fid_ATLAS']}, sig_fid={b_pO['sigma_fid_pO_mb']} mb (ATLAS 396+-11, z={b_pO['z_ATLAS_sig_fid']:+.2f}), n/pi0(>8.5)={b_pO['fwd_eta_gt_8p5']['ratio_n_to_pi0_E_gt8p5']}")
        for sname, sdict in res_pO["scenarios"].items():
            r15 = sdict["ramp_1e15"]
            print(f"    {sname:18s} | ramp1e15: A_fid={r15['A_fid_ATLAS']}, sig_fid={r15['sigma_fid_pO_mb']} (z={r15['z_ATLAS_sig_fid']:+.2f}), n/pi0={r15['fwd_eta_gt_8p5']['ratio_n_to_pi0_E_gt8p5']}, z_had_fwd={r15['fwd_eta_gt_8p5']['z_had_fwd']}")


if __name__ == "__main__":
    main()
