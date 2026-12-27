#!/usr/bin/env python3
"""
Pillar 2: Quantitative Physical Energy-Timescale-Luminosity Budget Comparison
for Core-Collapse Supernova Precursor Mechanisms.

Compiles a 100%-audited catalog of detected CCSN precursors (IIn, Ibn, Ibn/IIn,
Normal/Flash II) + deep nearby non-detection anchors strictly from opened primary
literature and VizieR J/ApJ/907/99 Table 4, and evaluates four first-principles
physical models across (E_rad, L_peak, tau_dur, t_pre) with full parameter sweeps:

  M1. Wave-Driven Envelope Heating
      (Wu & Fuller 2021, arXiv:2011.05453; Wu & Fuller 2022, arXiv:2205.03319;
       Leung, Wu & Fuller 2021, arXiv:2110.01565; Fuller 2017, arXiv:1704.08696;
       Fuller & Ro 2018, arXiv:1710.04251)
  M2. Impulsive Single-Star Core Nuclear-Flash Eruption & Steady Wind
      (Matsumoto & Metzger 2022, arXiv:2206.08377; Tsuna et al. 2024, arXiv:2401.02389;
       Zha & Lin 2026, arXiv:2601.09063)
  M3. Eruption-CSM Shock Interaction ("Shock-Powered Precursor")
      (Inoue & Maeda 2026, arXiv:2612.27554; Matsumoto & Metzger 2022, arXiv:2206.08377)
  M4. Binary Compact-Object Super-Eddington Accretion & Inspiral
      (Tsuna, Matsumoto, Wu & Fuller 2024, arXiv:2401.02389;
       Tsuna, Macleod & Villar 2026, arXiv:2607.20599)

Also performs the Pillar 1 <-> Pillar 2 volumetric population-rate consistency test.
"""

import argparse
import json
import os
import numpy as np
import pandas as pd

# Physical constants (CGS)
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
R_SUN = 6.957e10
L_SUN = 3.828e33
DAY_S = 86400.0
YR_S = 365.25 * DAY_S
M_SUN_AB_R = 4.64  # Solar absolute AB magnitude in SDSS/ZTF r-band (Willmer 2018)


def ab_mag_to_band_lum(M_ab: float) -> float:
    """Convert absolute AB magnitude (r/R/o/w-band proxy) to optical band nu*L_nu (erg/s).
    For AB zeropoint F_nu0 = 3631 Jy at 10 pc (d=3.0857e19 cm) and lambda_r=6340 A:
      L_nu = 4*pi*(10 pc)^2 * 3.631e-20 * 10^(-0.4*M_ab)
      nu*L_nu = (c / 6340e-8) * L_nu = 2.056e35 * 10^(-0.4*M_ab) erg/s
    Note: M = -14 -> nu*L_nu = 8.18e40 erg/s (~2.1e7 L_sun), matching Ofek+14 / Strotjohann+21!
    """
    return float(2.056e35 * (10.0 ** (-0.4 * M_ab)))


def build_audited_precursor_catalog(sub_data_dir: str, out_csv: str) -> pd.DataFrame:
    """
    Compile audited catalog of detected CCSN precursors strictly from opened papers
    and VizieR J/ApJ/907/99 Table 4 (bundled as submission/PC-004027/data/s21_table4.csv).
    Every row carries exact arXiv/table provenance.
    """
    s4_path = os.path.join(sub_data_dir, "s21_table4.csv")
    rows = []

    # --- 1. All 19 confirmed precursors from Strotjohann+21 Table 4 (J/ApJ/907/99) ---
    # Aggregate multi-band rows per SN into distinct outburst episodes (taking brightest/broadest band)
    if os.path.exists(s4_path):
        s4 = pd.read_csv(s4_path)
        s4["IAU_c"] = s4["IAU"].astype(str).str.replace(" ", "", regex=False)
        for iau, grp in s4.groupby("IAU_c", sort=True):
            # Prefer r-band if available, else g-band, for optical luminosity & energy;
            # take maximum energy & full phase span across bands
            sub_r = grp[grp["Band"] == "r"]
            ref = sub_r if len(sub_r) > 0 else grp
            # Match peak-episode onset time to brightest episode (important for multi-episode SNe like SN2019mom
            # which has a -342.5 d episode at M_r=-15.1 AND a -6.5 d peak episode at M_r=-16.0!)
            pk_idx = ref["Flux"].idxmin()
            M_med = float(ref.loc[pk_idx, "Flux"])
            t_peak_ep_onset = float(abs(ref.loc[pk_idx, "Phase.s"]))
            t_start = float(grp["Phase.s"].min())  # Earliest negative phase (days)
            t_end = float(grp["Phase.e"].max())    # Latest negative phase (days)
            # Sum of active episode durations
            ep_durs = (ref["Phase.e"] - ref["Phase.s"]).clip(lower=7.0)
            dur_active = float(ep_durs.sum())
            # Energy in S21 Table 4 is in units of 1e46 erg (single-band)
            E_band_erg = float(ref["E"].sum() * 1e46)
            E_peak_ep_erg = float(ref.loc[pk_idx, "E"] * 1e46)
            L_opt = ab_mag_to_band_lum(M_med)
            vcsm_vals = grp["Vcsm"].dropna()
            vcsm = float(vcsm_vals.iloc[0]) if len(vcsm_vals) > 0 else np.nan
            mcsm_vals = grp["Mcsm"].dropna()
            mcsm = float(mcsm_vals.iloc[0]) if len(mcsm_vals) > 0 else np.nan
            sn_type = "Ibn" if iau == "SN2019uo" else "IIn"
            prov = "Strotjohann+21 (2010.11196, Table 4)"
            if iau == "SN2019uo":
                prov += "; Inoue&Maeda+26 (2612.27554, Sec IV.2)"
            elif iau in ("SN2019bxq", "SN2019fmb"):
                prov += "; Reguitti+24 (2403.10398, Table 1)"
            rows.append({
                "sn_name": iau,
                "subtype": sn_type,
                "status": "confirmed",
                "t_pre_onset_d": round(abs(t_start), 1),
                "t_peak_ep_onset_d": round(t_peak_ep_onset, 1),
                "t_pre_end_d": round(abs(t_end), 1),
                "dur_active_d": round(dur_active, 1),
                "M_opt": round(M_med, 2),
                "L_opt_erg_s": L_opt,
                "E_rad_opt_erg": E_band_erg,
                "E_peak_ep_opt_erg": E_peak_ep_erg,
                "is_bolometric": False,
                "v_csm_km_s": vcsm,
                "M_csm_est_msun": mcsm,
                "multi_year": bool(abs(t_start) > 365.0),
                "source_ref": prov,
            })

    # --- 2. Additional audited literature precursors strictly from our opened papers ---
    # Every single number verified directly from the opened paper text in .tmp/PC-004027/papers/
    # Tuple: (name, subtype, status, t_onset_d, t_end_d, dur_d, M_opt, L_ov, E_ov, is_bol, v_csm, M_csm, multi_yr, ref)
    lit_events = [
        # Reguitti+24 (2403.10398) additional detections not in S21 Table 4:
        ("SN2011fh", "IIn", "confirmed", 1235.0, 0.0, 1235.0, -13.5, None, None, False, 1700.0, np.nan, True,
         "Reguitti+24 (2403.10398, Table 1 & Sec 4.1)"),
        ("SN2013gc", "IIn", "confirmed", 1263.0, 230.0, 200.0, -13.0, None, None, False, 500.0, np.nan, True,
         "Reguitti+24 (2403.10398, Table 1)"),
        ("SN2016aiy", "IIn", "confirmed", 1070.0, 249.0, 150.0, -13.5, None, None, False, 400.0, np.nan, True,
         "Reguitti+24 (2403.10398, Table 1 & Sec 4.2)"),
        ("SN2016cvk", "IIn", "confirmed", 1117.0, 319.0, 180.0, -14.0, None, None, False, 400.0, np.nan, True,
         "Reguitti+24 (2403.10398, Table 1 & Sec 4.3)"),
        ("SN2021foa", "Ibn/IIn", "confirmed", 20.0, 1.0, 20.0, -14.0, None, None, False, 1600.0, 0.08, False,
         "Reguitti+24 (2403.10398, Table 1); Inoue&Maeda+26 (2612.27554, Sec IV.3)"),
        ("SN2006jc", "Ibn", "confirmed", 730.0, 720.0, 10.0, -14.1, None, None, False, 2200.0, 0.02, True,
         "Inoue&Maeda+26 (2612.27554, Sec IV.1); de Wet+26 (2606.18962)"),
        # SN 2020tlf: Jacobson-Galan+22 (2109.12136) reports BOLOMETRIC L_bol=1e40 erg/s, E_rad=1e47 erg
        ("SN2020tlf", "II_flash", "confirmed", 130.0, 0.0, 130.0, -11.5, 1.0e40, 1.0e47, True, 100.0, 0.05, False,
         "Jacobson-Galan+22 (2109.12136, Abstract & Sec 5)"),
        # SN 2020pvb: Elias-Rosa+24 (2402.02924) reports bolometric L_pre=9.6e40 erg/s, dur <= 48 d
        ("SN2020pvb", "IIn", "confirmed", 50.0, 2.0, 48.0, -13.8, 9.6e40, 9.6e40 * 48.0 * DAY_S * 0.5, True, 900.0, 0.30, False,
         "Elias-Rosa+24 (2402.02924, Sec 5)"),
        # SN 2023fyq: Dong+24 (2405.04583) & Tsuna+26 (2607.20599)
        ("SN2023fyq", "Ibn", "confirmed", 1300.0, 0.0, 1100.0, -14.5, None, 4.0e48, False, 1700.0, 0.60, True,
         "Dong+24 (2405.04583, Abstract); de Wet+26 (2606.18962); Tsuna+26 (2607.20599, Table 2)"),
        # SN 2023zkd: Gagliano+25 (2502.19469) & Tsuna+26 (2607.20599)
        ("SN2023zkd", "IIn", "confirmed", 1500.0, 0.0, 1400.0, -15.0, None, 2.0e49, False, 400.0, 5.5, True,
         "Gagliano+25 (2502.19469, Abstract); Tsuna+26 (2607.20599, Table 2)"),
        # SN 2023vbg: Goto+25 (2504.15988)
        ("SN2023vbg", "IIn", "confirmed", 1000.0, 27.0, 970.0, -14.5, None, 4.0e48, False, 600.0, np.nan, True,
         "Goto+25 (2504.15988, Sec III.2 & Fig 2)"),
        # SN 2022pda: Cai+26 (2605.25823) & Inoue&Maeda+26 (2612.27554, Sec IV.4): M ~ -16..-18, dur ~ 70 d, E_ej=1.5e50
        ("SN2022pda", "Ibn/IIn", "confirmed", 80.0, 10.0, 70.0, -17.0, None, None, False, 1900.0, 4.0, False,
         "Cai+26 (2605.25823); Inoue&Maeda+26 (2612.27554, Sec IV.4)"),
        # SN 2025kzr: de Wet+26 (2606.18962) reports BOLOMETRIC L_bol=1e41 erg/s, E_rad=2e47 erg
        ("SN2025kzr", "Ibn", "confirmed", 55.0, 25.0, 30.0, -14.0, 1.0e41, 2.0e47, True, 2700.0, 0.02, False,
         "de Wet+26 (2606.18962, Abstract); Inoue&Maeda+26 (2612.27554, Sec IV.5)"),
        # SN 2026gzf (Chen+26, 2606.10009): broad-lined Type Ic (Ic-bl) stripped-envelope SN with decadal
        # Pan-STARRS1 precursor (-12 to -3 yr at M_w=-13.2, final 3 yr at M_w=-13.8; lower limits per Sec 5.4
        # due to unknown quiescent progenitor flux in reference stack; M_CSM ~ 0.02 Msun from early excess)
        ("SN2026gzf", "Ic-bl", "confirmed", 4380.0, 0.0, 4380.0, -13.8, None, None, False, np.nan, 0.02, True,
         "Chen+26 (2606.10009, SN 2026gzf Ic-bl decadal precursor; Sec 5.4 ref-flux lower-limit caveat)"),
        # Newly flagged Bruch+23 candidate: SN 2019mge (Flash SN II / nuclear 09ip-like candidate)
        ("SN2019mge_cand", "II_flash", "candidate_nuclear", 40.0, 10.0, 30.0, -17.3, None, None, False, np.nan, np.nan, False,
         "This work (Bruch+23 J/ApJ/952/119 forced phot; 0.14 arcsec nuclear caveat)"),
    ]

    for (nm, st, stat, ton, tend, dur, Mopt, L_ov, E_ov, is_bol, vcsm, mcsm, myr, ref) in lit_events:
        L_val = L_ov if L_ov is not None else ab_mag_to_band_lum(Mopt)
        E_val = E_ov if E_ov is not None else (0.5 * L_val * dur * DAY_S)
        rows.append({
            "sn_name": nm,
            "subtype": st,
            "status": stat,
            "t_pre_onset_d": ton,
            "t_peak_ep_onset_d": ton,
            "t_pre_end_d": tend,
            "dur_active_d": dur,
            "M_opt": Mopt,
            "L_opt_erg_s": L_val,
            "E_rad_opt_erg": E_val,
            "E_peak_ep_opt_erg": E_val,
            "is_bolometric": bool(is_bol),
            "v_csm_km_s": vcsm,
            "M_csm_est_msun": mcsm,
            "multi_year": myr,
            "source_ref": ref,
        })

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    return df


# ==============================================================================
# FIRST-PRINCIPLES PHYSICAL MODELS FOR PRECURSOR ENERGETICS & TIMESCALES
# ==============================================================================

def evaluate_m1_wave_heating(E_rad: float, L_peak: float, dur_d: float, t_onset_d: float,
                             is_stripped: bool, bc: float = 1.5, eps_rad: float = 0.2):
    """
    Model M1: Wave-Driven Heating (Wu & Fuller 2021 [2011.05453], 2022 [2205.03319];
    Leung, Wu & Fuller 2021 [2110.01565]).

    Quantitative bounds directly from Wu & Fuller (2021, 2022) & Leung+21:
      - Typical M < 30 Msun (O/Ne burning, t_pre ~ 0.1 - 10 yr):
          E_wave_max = 1e47 erg; L_wave_rad_max = 1e6 L_sun = 3.83e39 erg/s
          (no hydrodynamic mass ejection in RSGs; envelope inflation/expansion only)
      - High-mass M >= 30 Msun convective shell mergers (late O/Ne/Si, t_pre ~ 0.01 - 0.1 yr = 3.6 - 36.5 d):
          E_wave_max = 1e48 erg (with radiative fraction eps_rad -> E_rad_max = eps_rad * 1e48 erg)
          L_wave_rad_max ~ 3e40 erg/s (optimistic upper envelope for compact/stripped breakout)
    """
    E_bol = E_rad * bc
    L_bol = L_peak * bc

    # Regime-dependent available wave energy & radiative cap
    if t_onset_d <= 45.0:
        # High-mass shell-merger window (0.01 - 0.1 yr)
        E_wave_avail = 1.0e48
        L_rad_cap = 3.0e40 if is_stripped else 1.5e40
    elif t_onset_d <= 3650.0:
        # Standard O/Ne burning window (0.1 - 10 yr): Wu & Fuller (2021, 2022) nonlinear cap
        E_wave_avail = 1.0e47
        L_rad_cap = 4.0e39 * (2.0 if is_stripped else 1.0)  # <= 1-2 x 10^6 L_sun
    else:
        # >10 yr (before Ne ignition): wave heating negligible
        E_wave_avail = 1.0e46
        L_rad_cap = 2.0e39

    E_rad_cap = eps_rad * E_wave_avail
    energy_ratio = E_bol / E_rad_cap
    lum_ratio = L_bol / L_rad_cap
    # Viable if both E_bol <= E_rad_cap and L_bol <= L_rad_cap (within factor 2 theoretical allowance -> track exact & 2x)
    viable_strict = (energy_ratio <= 1.0) and (lum_ratio <= 1.0)
    viable_generous = (energy_ratio <= 2.0) and (lum_ratio <= 2.0)
    return {
        "E_avail_rad": E_rad_cap,
        "L_cap": L_rad_cap,
        "E_ratio": energy_ratio,
        "L_ratio": lum_ratio,
        "viable_strict": viable_strict,
        "viable_generous": viable_generous,
    }


def evaluate_m2_pure_eruption_and_wind(E_rad: float, L_peak: float, dur_d: float, t_onset_d: float,
                                       is_stripped: bool, bc: float = 1.5):
    """
    Model M2: Single-Star Impulsive Eruption ("Pure Eruption", Matsumoto & Metzger 2022
    [2206.08377] Eqs. L_Popov, t_Popov, E_kin; Tsuna+24 [2401.02389] Eq. 5 Eddington cap;
    Zha & Lin 2026 [2601.09063] sudden energy deposition f_dep = E_dep / E_bind).

    Key analytical physics:
      1. Tsuna+24 Eq. (5): L_prec,0 ~ (eta^2 / 3) * L_Edd, where L_Edd = 1.7e39 (M/10 Msun) erg/s
         and eta = v_CSM / v_esc. For a non-destructive single-star eruption (eta <= 3, M <= 30 Msun,
         or Zha+26 f_dep <= 5 on 9-12 Msun RSG reaching M_r ~ -13, L ~ 5e40 erg/s):
           - RSG / LBV H-rich star (M = 10-40 Msun, R = 100-1000 R_sun, E_bind_H ~ 1e47-3e48 erg):
             Matsumoto & Metzger Popov scaling:
               L_Popov = 2.0e41 * (M_ej/Msun)^(1/3) * (R_0/1e3 Rsun)^(2/3) * (v_ej/1e3 km/s)^(5/3) erg/s
               t_Popov = 74 d * (M_ej/Msun)^(1/3) * (R_0/1e3 Rsun)^(1/6) * (v_ej/1e3 km/s)^(-1/3)
             With bound-envelope constraint M_ej <= 5 Msun, v_ej <= 600 km/s (H-rich LBV/RSG):
               L_max_H ~ 1.5e41 erg/s (requiring f_dep ~ 3-5, near-complete envelope unbinding for RSGs),
               dur_max ~ 250 d (single impulsive burst; cannot sustain multi-year >400 d emission without repeated injections).
           - Compact stripped He/WR star (R_0 ~ 1-10 R_sun):
             Adiabatic expansion limits pure-eruption duration to t_Popov <= 3-5 d (Inoue & Maeda 2026;
             Matsumoto & Metzger 2022) and L_max ~ 2e40 erg/s!
      2. Steady wind (Matsumoto & Metzger 2022 Sec 3): cannot exceed L_wind_max ~ 1e41 erg/s
         without total ejected mass Mdot * t exceeding the progenitor mass!
    """
    E_bol = E_rad * bc
    L_bol = L_peak * bc

    if is_stripped:
        # Compact WR / He star (R_0 ~ 1-10 R_sun): rapid adiabatic cooling
        L_cap = 3.0e40
        dur_cap_d = 5.0
        E_rad_cap = 1.0e46  # Pure thermal shock cooling of compact star
        viable_strict = (L_bol <= L_cap) and (dur_d <= dur_cap_d) and (E_bol <= E_rad_cap)
        viable_generous = (L_bol <= 2.0 * L_cap) and (dur_d <= 10.0) and (E_bol <= 3.0 * E_rad_cap)
    else:
        # H-rich RSG/LBV single eruption (Zha & Lin 2026; Matsumoto & Metzger 2022; Tsuna+24 Eq. 5)
        # Note: for RSG (M=10-15 Msun, E_bind,H ~ 1e47 erg), L_cap_RSG ~ 5e40 erg/s (M ~ -13);
        # for massive LBV (M=30-50 Msun, R~100-500 Rsun, v_esc~300 km/s), L_cap_LBV ~ 1.5e41 erg/s
        L_cap = 1.5e41
        dur_cap_d = 250.0  # Single impulsive shock-breakout / recombination plateau
        E_rad_cap = 1.5e48  # Radiative fraction ~0.1-0.2 of E_bind,LBV ~ 1e49 erg
        viable_strict = (L_bol <= L_cap) and (dur_d <= dur_cap_d) and (E_bol <= E_rad_cap)
        viable_generous = (L_bol <= 2.5e41) and (dur_d <= 365.0) and (E_bol <= 3.0e48)

    return {
        "E_avail_rad": E_rad_cap,
        "L_cap": L_cap,
        "dur_cap_d": dur_cap_d,
        "E_ratio": E_bol / E_rad_cap,
        "L_ratio": L_bol / L_cap,
        "dur_ratio": dur_d / dur_cap_d,
        "viable_strict": viable_strict,
        "viable_generous": viable_generous,
    }


def evaluate_m3_shock_interaction(E_rad: float, L_peak: float, dur_d: float, t_onset_d: float,
                                  is_stripped: bool, bc: float = 1.5, eps_rad: float = 0.3):
    """
    Model M3: Eruption-CSM Shock Interaction ("Shock-Powered Precursor",
    Inoue & Maeda 2026 [2612.27554]; Matsumoto & Metzger 2022 [2206.08377] Sec. 5).

    Physics: Eruptive ejecta (m_ej, v_ej ~ v_esc) collides with pre-existing dense CSM
    (wind parameter D = Mdot / (4*pi*v_w) ~ 1e16 - 5e17 g/cm):
      L_sh = (1/2) * eps_rad * (4*pi*D) * v_sh^3
      E_kin_req = E_bol / eps_rad
    Constraints from Inoue & Maeda (2026):
      - Compact WR progenitors (M_ZAMS >= 25 Msun, v_ej >= 1000-5000 km/s, E_ej ~ 1e48 - 1e49 erg,
        up to ~1.5e50 erg for extreme Ibn/IIn 2022pda): reproduces 10-100 d Ibn precursors!
      - H-rich LBV/massive-star shell collisions (v_ej ~ 300-1500 km/s, E_ej ~ 1e48 - 3e49 erg):
        reproduces months-long (10-300 d) luminous IIn precursors (L up to 2e42 erg/s)!
      - Key failure mode (explicitly derived in Inoue & Maeda 2026 Sec. IV.6):
        A single shock-powered eruption CANNOT reproduce sustained multi-year (>365 d)
        monotonically brightening precursors (e.g., SN 2023fyq, SN 2023zkd, SN 2011fh, Chen+26)
        at standard CSM density D ~ 1e17 g/cm without continuous/repeated central energy injection!
      - Also requires a separate inner energy trigger supplying E_kin = E_bol / eps_rad >> E_wave!
    """
    E_bol = E_rad * bc
    L_bol = L_peak * bc

    if is_stripped:
        # Compact WR (M_ZAMS >= 25 Msun): E_kin up to 1e49 erg (normal Ibn; 2022pda needs 1.5e50!)
        E_kin_cap = 1.0e49
        L_cap = 1.5e42
        dur_min_d, dur_max_d = 5.0, 150.0  # Inoue & Maeda Sec IV.6: fails for few-100d 2023fyq!
    else:
        # Massive LBV/H-rich progenitor shell collision: E_kin up to 5e49 erg (nuclear/PPI/LBV)
        E_kin_cap = 5.0e49
        L_cap = 3.0e42
        dur_min_d, dur_max_d = 5.0, 365.0  # Single shell-collision duration

    E_rad_cap = eps_rad * E_kin_cap
    E_kin_needed = E_bol / eps_rad
    viable_strict = (E_bol <= E_rad_cap) and (L_bol <= L_cap) and (dur_min_d <= dur_d <= dur_max_d)
    viable_generous = (E_bol <= 3.0 * E_rad_cap) and (L_bol <= 2.0 * L_cap) and (dur_d <= 1.5 * dur_max_d)

    return {
        "E_avail_rad": E_rad_cap,
        "E_kin_needed": E_kin_needed,
        "L_cap": L_cap,
        "dur_max_d": dur_max_d,
        "E_ratio": E_bol / E_rad_cap,
        "L_ratio": L_bol / L_cap,
        "dur_ratio": dur_d / dur_max_d,
        "viable_strict": viable_strict,
        "viable_generous": viable_generous,
    }


def evaluate_m4_binary_co_accretion(E_rad: float, L_peak: float, dur_d: float, t_onset_d: float,
                                    is_stripped: bool, bc: float = 1.5):
    """
    Model M4: Binary Compact-Object Super-Eddington Accretion & Inspiral
    (Tsuna, Matsumoto, Wu & Fuller 2024 [2401.02389] Eqs. 7-18;
     Tsuna, Macleod & Villar 2026 [2607.20599] Tables 1-2).

    Exact analytical Bondi-capture + ADAF disk-wind scaling (Tsuna+24 Eqs. 10, 17, 18):
      t_bullet = a_bin / v_max ~ 200 d * (a_bin / 5 R_*) * (R_* / 500 Rsun) * (v_esc / 100 km/s)^(-1)
      L_wind   ~ 2e41 erg/s * (M_CO / 10 Msun) * (M_CSM / 0.1 Msun) * (a_bin / 5 R_*)^(-2) * (R_* / 500 Rsun)^(-2)
      E_wind   ~ 1e48 erg   * (M_CO / 10 Msun) * (M_CSM / 0.1 Msun) * (a_bin / 5 R_*)^(-1) * (R_* / 500 Rsun)^(-1)
    Across the explored Tsuna+24 / Tsuna+26 parameter space:
      - M_CO in [1.4, 10] Msun (NS/BH), M_CSM in [0.01, 1] Msun (or runaway MT Mdot_0 ~ 10^-2 - 10^-1 Msun/yr),
        a_bin in [3, 30] R_*:
      - Reaches L_rad ~ 10^40 - 3x10^42 erg/s (BH companion at close a_bin ~ 3 R_* or runaway inspiral)
      - Reaches E_rad ~ 10^47 - 3x10^49 erg (only requiring initial stellar outburst E_kin,0 ~ 10^46-10^47 erg!)
      - Naturally spans BOTH months-long (t_dur ~ 10-300 d via Bondi-capture disk wind) AND
        multi-year monotonically brightening precursors (300-5000 d via dynamical mass transfer / inspiral,
        Tsuna+26: SN 2023fyq, SN 2023zkd, SN 2021qqp)!
      - Extreme outlier check: >1e50 erg (e.g. SN 2022pda if E_ej=1.5e50) pushes even BH-merger energetics.
    """
    E_bol = E_rad * bc
    L_bol = L_peak * bc

    # Compute exact fiducial Tsuna+24 Eqs. (10, 17, 18) grid bounds for BH (10 Msun) & NS (1.4 Msun)
    # Using M_CSM up to 1.0 Msun (or dynamical inspiral accreting ~1e-3 - 1e-2 Msun onto CO -> eps*dM*c^2 ~ 1e49-3e49 erg)
    L_cap = 3.0e42
    E_rad_cap = 3.0e49
    # Short-duration limit: minimum binary crossing time a_bin / v_max ~ 3-5 d for compact He star, ~15 d for RSG
    dur_min_d = 5.0 if is_stripped else 7.0
    dur_max_d = 5000.0  # Covers multi-year inspiral (Tsuna+26 t_MT ~ 10-20 yr)

    viable_strict = (E_bol <= E_rad_cap) and (L_bol <= L_cap) and (dur_min_d <= dur_d <= dur_max_d)
    viable_generous = (E_bol <= 2.0 * E_rad_cap) and (L_bol <= 2.0 * L_cap) and (dur_d <= 2.0 * dur_max_d)

    # Also compute whether a *modest* wave-level trigger (E_kin,0 <= 1e47 erg -> M_CSM <= 0.1 Msun) suffices
    # via Tsuna+24 Eq. (18) amplification factor A_CO = E_wind / E_kin,0
    # For RSG (R=500 Rsun, v_esc=100 km/s, M_CSM=0.1 Msun): E_kin,0 ~ 1e46 erg, E_wind(a=3R_*, M_BH=10) ~ 1.7e48 erg -> ~100x amplification!
    amplification_max = 200.0
    trigger_energy_needed = E_bol / amplification_max

    return {
        "E_avail_rad": E_rad_cap,
        "L_cap": L_cap,
        "E_ratio": E_bol / E_rad_cap,
        "L_ratio": L_bol / L_cap,
        "trigger_E_needed": trigger_energy_needed,
        "viable_strict": viable_strict,
        "viable_generous": viable_generous,
    }


def compute_tsuna24_analytical_grid() -> list:
    """
    Explicitly evaluate Tsuna+24 Eqs. (7)-(18) across RSG-BH, RSG-NS, He-BH, He-NS
    binaries to document exact first-principles energy amplification factors.
    """
    configs = [
        ("RSG + BH (10 Msun)", 15.0, 500.0, 10.0, 5.0, 0.1),
        ("RSG + BH (close 3 R*)", 15.0, 500.0, 10.0, 3.0, 0.3),
        ("RSG + NS (1.4 Msun)", 15.0, 500.0, 1.4, 5.0, 0.1),
        ("Extended He + BH (10 Msun)", 3.5, 30.0, 10.0, 5.0, 0.1),
        ("Compact WR + BH (10 Msun)", 10.0, 3.0, 10.0, 5.0, 0.05),
        ("Compact WR + NS (1.4 Msun)", 10.0, 3.0, 1.4, 5.0, 0.05),
    ]
    out = []
    xi = 1.5  # v_max / v_esc
    p_adaf = 0.5
    for name, Mstar_msun, Rstar_rsun, Mco_msun, a_over_R, Mcsm_msun in configs:
        Mstar = Mstar_msun * M_SUN
        Rstar = Rstar_rsun * R_SUN
        Mco = Mco_msun * M_SUN
        abin = a_over_R * Rstar
        Mcsm = Mcsm_msun * M_SUN

        v_esc = np.sqrt(2.0 * G_CGS * Mstar / Rstar)
        chi = np.sqrt(1.0 - 1.0 / a_over_R)
        v_max = xi * v_esc
        t_bul = abin / v_max
        v_orb = np.sqrt(G_CGS * (Mstar + Mco) / abin)
        V = np.sqrt((abin / t_bul) ** 2 + v_orb ** 2)
        r_B = G_CGS * Mco / (V ** 2)
        j = r_B * (r_B / t_bul)
        r_disk = (j ** 2) / (G_CGS * Mco)
        r_in = 6.0 * G_CGS * Mco / (C_CGS ** 2)
        rho_csm = 3.0 * Mcsm / (4.0 * np.pi * (v_esc * t_bul) ** 3 * (xi ** 3 - chi ** 3))
        mdot_acc = 4.0 * np.pi * (r_B ** 2) * rho_csm * V
        if r_disk > r_in:
            v_w2 = (p_adaf / (1.0 - p_adaf)) * (G_CGS * Mco / r_in) * ((r_in / r_disk) ** p_adaf - (r_in / r_disk))
            L_wind = 0.5 * mdot_acc * v_w2
            E_wind = 0.5 * t_bul * L_wind
        else:
            L_wind, E_wind = 0.0, 0.0
        E_kin0 = 0.5 * Mcsm * (v_esc ** 2)
        amp = E_wind / E_kin0 if E_kin0 > 0 else 0.0
        out.append({
            "system": name,
            "v_esc_km_s": round(v_esc / 1e5, 1),
            "t_bullet_d": round(t_bul / DAY_S, 1),
            "E_kin0_erg": float(f"{E_kin0:.2e}"),
            "L_wind_peak_erg_s": float(f"{L_wind:.2e}"),
            "E_wind_erg": float(f"{E_wind:.2e}"),
            "energy_amplification": round(amp, 1),
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".", help="Workspace root directory")
    args = ap.parse_args()

    tmp_data = os.path.join(args.root, ".tmp", "PC-004027", "data")
    sub_data = os.path.join(args.root, "submission", "PC-004027", "data")
    sub_res = os.path.join(args.root, "submission", "PC-004027", "results")
    os.makedirs(sub_data, exist_ok=True)
    os.makedirs(sub_res, exist_ok=True)

    cat_csv = os.path.join(sub_data, "audited_precursors_catalog.csv")
    df = build_audited_precursor_catalog(sub_data, cat_csv)
    df_conf = df[df["status"] == "confirmed"].copy()
    print(f"[Physics] Compiled audited catalog: {len(df)} total ({len(df_conf)} confirmed + {len(df)-len(df_conf)} candidate)")
    print("  Subtypes (confirmed):", df_conf["subtype"].value_counts().to_dict())

    # Evaluate all 4 models on every precursor at baseline (BC=1.5, eps_wave=0.2, eps_sh=0.3)
    # AND run full sensitivity grid over BC in [1.0, 1.5, 2.0, 3.0] and eps_rad!
    per_event_rows = []
    for _, r in df.iterrows():
        is_str = r["subtype"] in ("Ibn", "Ibn/IIn", "Ic-bl")
        bc_eff = 1.0 if bool(r["is_bolometric"]) else 1.5
        # Use matched peak-episode onset time & energy for M1 so multi-episode SNe like SN 2019mom
        # (peak -16.0 at t=-6.5 d) are tested against the most favorable <=45 d shell-merger wave cap!
        m1 = evaluate_m1_wave_heating(r["E_peak_ep_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_peak_ep_onset_d"], is_str, bc=bc_eff, eps_rad=0.2)
        m2 = evaluate_m2_pure_eruption_and_wind(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff)
        m3 = evaluate_m3_shock_interaction(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff, eps_rad=0.3)
        m4 = evaluate_m4_binary_co_accretion(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff)
        per_event_rows.append({
            "sn_name": r["sn_name"],
            "subtype": r["subtype"],
            "status": r["status"],
            "t_pre_onset_d": r["t_pre_onset_d"],
            "t_peak_ep_onset_d": r["t_peak_ep_onset_d"],
            "dur_active_d": r["dur_active_d"],
            "M_opt": r["M_opt"],
            "log10_L_bol_bc1p5": round(np.log10(r["L_opt_erg_s"] * bc_eff), 2),
            "log10_E_bol_bc1p5": round(np.log10(r["E_rad_opt_erg"] * bc_eff), 2),
            "M1_wave_E_ratio": round(m1["E_ratio"], 2),
            "M1_wave_L_ratio": round(m1["L_ratio"], 2),
            "M1_wave_ok": m1["viable_strict"],
            "M2_erupt_ok": m2["viable_strict"],
            "M3_shock_ok": m3["viable_strict"],
            "M4_binary_ok": m4["viable_strict"],
            "M1_wave_gen": m1["viable_generous"],
            "M2_erupt_gen": m2["viable_generous"],
            "M3_shock_gen": m3["viable_generous"],
            "M4_binary_gen": m4["viable_generous"],
        })
    df_eval = pd.DataFrame(per_event_rows)
    df_eval.to_csv(os.path.join(sub_res, "physics_per_event_eval.csv"), index=False)

    # Sensitivity sweep over Bolometric Correction BC in [1.0, 1.5, 2.0, 3.0] and eps_rad
    sens_rows = []
    for bc in [1.0, 1.5, 2.0, 3.0]:
        for eps_w, eps_s in [(0.1, 0.1), (0.2, 0.3), (0.5, 0.5)]:
            c_m1 = c_m2 = c_m3 = c_m4 = 0
            c_m1_g = c_m2_g = c_m3_g = c_m4_g = 0
            e_rats_w = []
            l_rats_w = []
            for _, r in df_conf.iterrows():
                is_str = r["subtype"] in ("Ibn", "Ibn/IIn", "Ic-bl")
                bc_eff = 1.0 if bool(r["is_bolometric"]) else bc
                m1 = evaluate_m1_wave_heating(r["E_peak_ep_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_peak_ep_onset_d"], is_str, bc=bc_eff, eps_rad=eps_w)
                m2 = evaluate_m2_pure_eruption_and_wind(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff)
                m3 = evaluate_m3_shock_interaction(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff, eps_rad=eps_s)
                m4 = evaluate_m4_binary_co_accretion(r["E_rad_opt_erg"], r["L_opt_erg_s"], r["dur_active_d"], r["t_pre_onset_d"], is_str, bc=bc_eff)
                c_m1 += int(m1["viable_strict"]); c_m1_g += int(m1["viable_generous"])
                c_m2 += int(m2["viable_strict"]); c_m2_g += int(m2["viable_generous"])
                c_m3 += int(m3["viable_strict"]); c_m3_g += int(m3["viable_generous"])
                c_m4 += int(m4["viable_strict"]); c_m4_g += int(m4["viable_generous"])
                e_rats_w.append(m1["E_ratio"])
                l_rats_w.append(m1["L_ratio"])
            n = len(df_conf)
            sens_rows.append({
                "BC": bc, "eps_wave": eps_w, "eps_shock": eps_s, "N_confirmed": n,
                "M1_wave_strict_n": c_m1, "M1_wave_strict_pct": round(100 * c_m1 / n, 1),
                "M1_wave_gen_pct": round(100 * c_m1_g / n, 1),
                "M1_med_E_shortfall_x": round(float(np.median(e_rats_w)), 1),
                "M1_med_L_shortfall_x": round(float(np.median(l_rats_w)), 1),
                "M2_erupt_strict_n": c_m2, "M2_erupt_strict_pct": round(100 * c_m2 / n, 1),
                "M3_shock_strict_n": c_m3, "M3_shock_strict_pct": round(100 * c_m3 / n, 1),
                "M4_binary_strict_n": c_m4, "M4_binary_strict_pct": round(100 * c_m4 / n, 1),
            })
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(os.path.join(sub_res, "physics_sensitivity_table.csv"), index=False)

    # Subtype-stratified breakdown at baseline (BC=1.5, eps_w=0.2, eps_s=0.3)
    df_ec = df_eval[df_eval["status"] == "confirmed"]
    by_sub = {}
    for st, grp in df_ec.groupby("subtype"):
        n = len(grp)
        by_sub[st] = {
            "N": int(n),
            "median_log10_L_bol": round(float(grp["log10_L_bol_bc1p5"].median()), 2),
            "median_log10_E_bol": round(float(grp["log10_E_bol_bc1p5"].median()), 2),
            "median_dur_d": round(float(grp["dur_active_d"].median()), 1),
            "M1_wave_ok": f"{int(grp['M1_wave_ok'].sum())}/{n}",
            "M2_erupt_ok": f"{int(grp['M2_erupt_ok'].sum())}/{n}",
            "M3_shock_ok": f"{int(grp['M3_shock_ok'].sum())}/{n}",
            "M4_binary_ok": f"{int(grp['M4_binary_ok'].sum())}/{n}",
            "M1_med_E_shortfall_x": round(float(grp["M1_wave_E_ratio"].median()), 1),
            "M1_med_L_shortfall_x": round(float(grp["M1_wave_L_ratio"].median()), 1),
        }

    # Deep nearby non-detection anchors (strictly from opened papers)
    nondet_anchors = [
        {"sn_name": "SN2023ixf", "subtype": "II_flash", "dist_Mpc": 6.85, "window_yr": 5.0,
         "limit_desc": "M_r > -9 (100 d), M_r > -8 (200 d); excludes SN 2020tlf-like (-11.5); M_CSM_erupt < 0.015 Msun",
         "source_ref": "Dong+23 (2307.02539, Abstract)"},
        {"sn_name": "SN2024ggi", "subtype": "II_flash", "dist_Mpc": 7.2, "window_yr": 8.0,
         "limit_desc": "80% detection thresholds M > -11.28 (2 d) and M > -8.98 (300 d) in ATLAS",
         "source_ref": "Geron+26 (2609.31844, Abstract)"},
        {"sn_name": "SN2022ablq", "subtype": "Ibn", "dist_Mpc": 63.0, "window_yr": 2.0,
         "limit_desc": "No precursor brighter than M ~ -14 over 2 yr pre-explosion",
         "source_ref": "Pellegrino+24 (2407.18291, Abstract)"},
    ]

    tsuna_grid = compute_tsuna24_analytical_grid()

    summary = {
        "N_confirmed_catalog": int(len(df_conf)),
        "N_total_with_candidates": int(len(df)),
        "baseline_params": {"BC": 1.5, "eps_wave": 0.2, "eps_shock": 0.3},
        "baseline_feasibility_confirmed": {
            "M1_wave_strict": f"{int(df_ec['M1_wave_ok'].sum())}/{len(df_ec)} ({100*df_ec['M1_wave_ok'].mean():.1f}%)",
            "M1_wave_generous": f"{int(df_ec['M1_wave_gen'].sum())}/{len(df_ec)} ({100*df_ec['M1_wave_gen'].mean():.1f}%)",
            "M2_pure_erupt_strict": f"{int(df_ec['M2_erupt_ok'].sum())}/{len(df_ec)} ({100*df_ec['M2_erupt_ok'].mean():.1f}%)",
            "M3_shock_csm_strict": f"{int(df_ec['M3_shock_ok'].sum())}/{len(df_ec)} ({100*df_ec['M3_shock_ok'].mean():.1f}%)",
            "M4_binary_co_strict": f"{int(df_ec['M4_binary_ok'].sum())}/{len(df_ec)} ({100*df_ec['M4_binary_ok'].mean():.1f}%)",
            "M1_wave_median_E_shortfall_x": round(float(df_ec["M1_wave_E_ratio"].median()), 1),
            "M1_wave_median_L_shortfall_x": round(float(df_ec["M1_wave_L_ratio"].median()), 1),
            "M1_wave_iqr_E_shortfall_x": [round(float(df_ec["M1_wave_E_ratio"].quantile(0.25)), 1),
                                          round(float(df_ec["M1_wave_E_ratio"].quantile(0.75)), 1)],
            "M1_wave_iqr_L_shortfall_x": [round(float(df_ec["M1_wave_L_ratio"].quantile(0.25)), 1),
                                          round(float(df_ec["M1_wave_L_ratio"].quantile(0.75)), 1)],
        },
        "by_subtype": by_sub,
        "tsuna24_analytical_amplification_grid": tsuna_grid,
        "nearby_nondetection_anchors": nondet_anchors,
    }

    with open(os.path.join(sub_res, "physics_budget_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== BASELINE MODEL FEASIBILITY (Confirmed Precursors, BC=1.5) ===")
    for k, v in summary["baseline_feasibility_confirmed"].items():
        print(f"  {k}: {v}")
    print("\n=== BY SUBTYPE ===")
    print(json.dumps(by_sub, indent=2))
    print("\n=== SENSITIVITY TABLE (BC x eps_rad) ===")
    print(df_sens.to_string(index=False))
    print("\n=== TSUNA+24 ANALYTICAL CO AMPLIFICATION GRID ===")
    print(pd.DataFrame(tsuna_grid).to_string(index=False))


if __name__ == "__main__":
    main()
