#!/usr/bin/env python3
"""First-principles JWST/NIRSpec exposure-time & SNR calculator directly implementing
Jakobsen et al. (2022, A&A 661, A80, arXiv:2202.03305) Appendix A.1, Tables 5 & 6, Eqs. (1)-(8).

Validates against Jakobsen et al. (2022)'s two formal Level 2 benchmark requirements:
  - PRISM R=100, lambda=3 um, 132 nJy (m_AB=26.1), t_int=10067 s -> S/N ~ 16 (~60% margin over 10)
  - G235M R=1000, lambda=2 um, 5.72e-19 erg/s/cm^2 unresolved line, t_int=100671 s -> S/N ~ 20 (~100% margin over 10)

Computes exact on-source exposure times (hours) required to hit SNR_resel = 5, 10, 20, 30
per 2-pixel FWHM resolution element (n_pix=8 detector pixels: 2 disp x 4 spatial) at rest-UV
1500 A for z=6 (lambda_obs=1.05 um, G140M/H NRS1) and z=8.5 (lambda_obs=1.425 um, G140M/H NRS1)
across m_AB = 25, 26, 27, 27.7 (JADES-GS8-RL-1), 28, 29.
"""
import json
import numpy as np

# Constants
H_ERG_S = 6.62607015e-27
C_UM_S = 2.99792458e14
A_JWST_CM2 = 2.5e5           # Jakobsen+22 Table 5 (25 m^2 minimum required)
OMEGA_SH_ARCSEC2 = 9.17e-2   # 0.199" x 0.461" (Jakobsen+22 Table 5)
N_PIX_RESEL = 8.0            # 2 disp x 4 spatial (Jakobsen+22 Appendix A.1)
N_B = 2.0                    # 3-shutter nodding background frames (Jakobsen+22 Appendix A.1)
T_FRAME = 14.59              # NRSIRS2RAPID frame time [s]

# Table 6 detector noise parameters
DETECTORS = {
    "NRS1": {"r0": 6.8112, "p1": 0.9801, "p2": -0.2151, "dc": 0.007055},
    "NRS2": {"r0": 9.1075, "p1": 1.5403, "p2":  1.8992, "dc": 0.003989},
}

def fnu_nJy_to_flam_ph(f_nJy, lam_um):
    """Convert flux density [nJy] at lambda [um] to photon flux [ph s^-1 cm^-2 um^-1]."""
    # 1 nJy = 1e-32 erg/s/cm^2/Hz; f_lam = f_nu * c / lam^2; photon flux = f_lam / (h*c/lam) = f_nu / (h * lam)
    f_nu_cgs = f_nJy * 1e-32
    return f_nu_cgs / (H_ERG_S * lam_um)

def m_ab_to_nJy(m_ab):
    return 3631e9 * 10.0 ** (-0.4 * m_ab)

def snr_per_resel_jakobsen(f_nJy, lam_um, dlam_um, eps_pce, s_P, s_E, I_sky_MJy_sr,
                           n_sub, n_g=70, m=1, det="NRS1", master_sky=False):
    """Exact Jakobsen+22 Appendix A.1 SNR per 2-pixel resolution element (n_pix=8).
    master_sky=True corresponds to negligible background-subtraction noise term (1/n_B -> 0).
    """
    t_sub = (n_g - 1) * m * T_FRAME
    t_int = n_sub * t_sub
    f_ph = fnu_nJy_to_flam_ph(f_nJy, lam_um)
    # 1 MJy/sr = 1e6 Jy / (206264.8^2 arcsec^2) = 1e15 nJy / 4.2545e10 arcsec^2 = 23504.43 nJy/arcsec^2
    I_nJy_arcsec2 = I_sky_MJy_sr * 1e15 / (206264.806247 ** 2)
    I_ph = fnu_nJy_to_flam_ph(I_nJy_arcsec2, lam_um)

    S = f_ph * dlam_um * A_JWST_CM2 * s_P * eps_pce * t_sub
    B = I_ph * dlam_um * OMEGA_SH_ARCSEC2 * A_JWST_CM2 * s_E * eps_pce * t_sub

    d = DETECTORS[det]
    D = d["dc"] * t_sub
    # Up-the-ramp coefficients Eqs. (5)-(7)
    psi = (12.0 * (n_g - 1)) / ((n_g + 1) * m * n_g)
    phi = (6.0 * (n_g ** 2 + 1)) / (5.0 * n_g * (n_g + 1)) - (2.0 * (m ** 2 - 1)) / (n_g * (n_g + 1) * m ** 2)
    r2 = d["r0"] ** 2 + m * n_g * (d["p1"] ** 2 - (1.0 / 12.0) * ((n_g + 1) / (n_g - 1)) * d["p2"] / m)
    var_dark_read = N_PIX_RESEL * (phi * D + psi * r2)
    # 3-shutter nodding: var(S_est) = phi*S + (1 + 1/n_B) * (phi*B + var_dark_read)
    bg_fac = 1.0 if master_sky else (1.0 + 1.0 / N_B)
    var_sub = phi * S + bg_fac * (phi * B + var_dark_read)
    snr = np.sqrt(n_sub) * S / np.sqrt(var_sub)
    return float(snr), float(t_int), {"S_sub": S, "B_sub": B, "D_sub": D, "var_dr": var_dark_read, "phi": phi, "psi": psi}

def validate_benchmarks():
    # Benchmark 1: PRISM 3 um, 132 nJy (m_AB=26.1), 10 subexposures (10067 s)
    snr_p, t_p, info_p = snr_per_resel_jakobsen(
        f_nJy=132.0, lam_um=3.0, dlam_um=0.0265, eps_pce=0.59, s_P=0.68, s_E=0.86,
        I_sky_MJy_sr=0.094, n_sub=10, det="NRS2"
    )
    snr_p1, _, _ = snr_per_resel_jakobsen(
        f_nJy=132.0, lam_um=3.0, dlam_um=0.0265, eps_pce=0.59, s_P=0.68, s_E=0.86,
        I_sky_MJy_sr=0.094, n_sub=10, det="NRS1"
    )
    # Benchmark 2: G235M 2 um, unresolved line 5.72e-19 erg/s/cm^2 (=5.75e-7 ph/s/cm^2), 100 subexposures (100671 s)
    f_l_ph = 5.72e-19 / (H_ERG_S * C_UM_S / 2.0)
    f_nJy_eq = f_l_ph * (H_ERG_S * 2.0) / 0.00214 * 1e32
    snr_g, t_g, info_g = snr_per_resel_jakobsen(
        f_nJy=f_nJy_eq, lam_um=2.0, dlam_um=0.00214, eps_pce=0.46, s_P=0.71, s_E=0.90,
        I_sky_MJy_sr=0.149, n_sub=100, det="NRS1"
    )
    return {
        "PRISM_3um_132nJy_10ks_NRS2": snr_p,
        "PRISM_3um_132nJy_10ks_NRS1": snr_p1,
        "G235M_2um_line_100ks_NRS1": snr_g,
        "t_prism_s": t_p, "t_grating_s": t_g,
    }

def time_for_target_snr(target_snr, f_nJy, lam_um, R, eps_pce, s_P=0.70, s_E=0.88,
                        I_sky_MJy_sr=0.18, det="NRS1", master_sky=True, n_g=70):
    """Solve for n_sub (and total integration time in hours) giving target_snr per 2-pix resel.
    Note dlam = lam / R (exact FWHM resel).
    """
    dlam_um = lam_um / R
    # snr scales exactly as sqrt(n_sub)
    snr1, t1, _ = snr_per_resel_jakobsen(
        f_nJy=f_nJy, lam_um=lam_um, dlam_um=dlam_um, eps_pce=eps_pce,
        s_P=s_P, s_E=s_E, I_sky_MJy_sr=I_sky_MJy_sr, n_sub=1, n_g=n_g, det=det, master_sky=master_sky
    )
    n_sub = (target_snr / snr1) ** 2
    t_hr = n_sub * t1 / 3600.0
    return t_hr, snr1

def build_exposure_table():
    # Conservative total PCE estimates from Jakobsen+22 Sec 3.1 / Table 5:
    # PRISM/CLEAR at 1.05-1.5 um ~ 0.45-0.55; G140M/F100LP at 1.05-1.5 um ~ 0.35-0.42;
    # G140H/F100LP ~ 0.30-0.36; G235M ~ 0.46 (Table 5 at 2 um); G235H ~ 0.40
    # Sky brightness at 1.05-1.5 um (ecliptic pole min zodi): ~0.18 MJy/sr (cf. 0.149 at 2 um, Table 5)
    modes = [
        # (name, z, lam_rest_A, R, eps_pce, s_P, s_E, I_sky, det)
        ("PRISM_z6_1500A",  6.0, 1500.0,   35.0, 0.45, 0.65, 0.85, 0.18, "NRS1"),
        ("G140M_z6_1500A",  6.0, 1500.0, 1000.0, 0.38, 0.68, 0.88, 0.18, "NRS1"),
        ("G140H_z6_1500A",  6.0, 1500.0, 2700.0, 0.33, 0.68, 0.88, 0.18, "NRS1"),
        ("G140M_z85_1500A", 8.5, 1500.0, 1000.0, 0.42, 0.70, 0.89, 0.16, "NRS1"),
        ("G140H_z85_1500A", 8.5, 1500.0, 2700.0, 0.36, 0.70, 0.89, 0.16, "NRS1"),
    ]
    mags = [24.0, 24.5, 25.0, 26.0, 27.0, 27.72, 28.0, 29.0]  # 24.0 = brightest Gio+25 Table 4; 27.72 = JADES-GS8-RL-1 F150W = 29.59 nJy
    snrs = [3, 5, 10, 20, 30]
    table = {}
    for mname, z, lr, R, eps, sp, se, sky, det in modes:
        lam_um = lr * (1.0 + z) * 1e-4
        rows = []
        for mab in mags:
            fnjy = m_ab_to_nJy(mab)
            hrs = {}
            for snr in snrs:
                th_nod, _ = time_for_target_snr(snr, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=False)
                th_msb, _ = time_for_target_snr(snr, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=True)
                hrs[f"SNR{snr}_nod"] = round(th_nod, 2)
                hrs[f"SNR{snr}_msb"] = round(th_msb, 2)
            # Also compute achieved SNR_resel in 10, 30, 100 h (3-shutter nod & master-sky)
            _, snr1_nod = time_for_target_snr(1.0, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=False)
            _, snr1_msb = time_for_target_snr(1.0, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=True)
            # Note: time_for_target_snr returns (t_hr, snr1_per_1006.7s)
            for t_hr in (10, 30, 100):
                n_s = (t_hr * 3600.0) / 1006.71
                hrs[f"SNR_at_{t_hr}h_nod"] = round(snr1_nod * np.sqrt(n_s), 2)
                hrs[f"SNR_at_{t_hr}h_msb"] = round(snr1_msb * np.sqrt(n_s), 2)
            rows.append({"m_AB": mab, "f_nJy": round(fnjy, 2), **hrs})
        table[mname] = {"z": z, "lam_obs_um": lam_um, "R": R, "eps_pce": eps, "rows": rows}
    return table

if __name__ == "__main__":
    val = validate_benchmarks()
    print("=== Validation vs Jakobsen et al. (2022, A&A 661, A80) Appendix A.1 ===")
    for k, v in val.items():
        print(f"  {k}: {v:.3f}")
    tbl = build_exposure_table()
    print("\n=== Exposure Time [hours, 3-shutter nod] per 2-pix resel (master-sky in parens) ===")
    for mn, info in tbl.items():
        print(f"\n{mn} (lambda_obs={info['lam_obs_um']:.3f} um, R={info['R']:.0f}, PCE={info['eps_pce']}):")
        print(f"  {'m_AB':>5s} {'f[nJy]':>7s} {'SNR=3':>13s} {'SNR=5':>13s} {'SNR=10':>13s} {'SNR=20':>13s} {'@10h':>6s} {'@30h':>6s} {'@100h':>6s}")
        for r in info["rows"]:
            print(f"  {r['m_AB']:5.2f} {r['f_nJy']:7.1f} "
                  + " ".join(f"{r[f'SNR{s}_nod']:6.1f}({r[f'SNR{s}_msb']:4.1f})" for s in [3, 5, 10, 20])
                  + f" {r['SNR_at_10h_nod']:6.2f} {r['SNR_at_30h_nod']:6.2f} {r['SNR_at_100h_nod']:6.2f}")
    with open(".tmp/PC-010936/exposure_table.json", "w") as f:
        json.dump({"validation": val, "table": tbl}, f, indent=2)
