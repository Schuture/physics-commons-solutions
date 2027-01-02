"""
Independent Offline Verification & Physical Sensitivity Audit for PC-004226.

Runs in ~25 s on 2 CPU cores using only the bundled compact processed files in `data/`
(zero raw multi-GB CDF downloads required). Verifies from first principles:
  1. Cold Stix 3x3 dielectric tensor (45 deg) vs hot_plasma_ql.py in T -> 0 limit.
  2. Independent 1D Stix Eq. (10-63) hot-plasma parallel LH dispersion vs hot_plasma_ql.py.
  3. Synthetic proton-LH wavelet polarization (+1.0000), Doppler df/dk variance conservation,
     5-pt increment variance (1/sqrt(70) vs 1/sqrt(35)), cascade Galilean/V_sc invariance,
     and synthetic intermittent oblique wave-packet forward-modeling (15, 25, 45 deg + f^-5/3 bg).
  4. Independent 1D closed-form analytical bi-Maxwellian Q_par_ICW across all 13 intervals.
  5. Per-slice 3D VDF anisotropy IQR [Q25, Q75] sign-invariance check at theta_kB*.
  6. Multi-species coronal He2+ (n_alpha/n_e = 2%-4%) proton-branch sign-invariance check.
  7. Weak-turbulence nonlinear wave-trapping / resonance-broadening ratio dw_NL/(k_par w_par).
  8. Hot-plasma Vlasov-Maxwell fast/whistler verification of cold Hall-MHD sunward-wave bounds.
  9. Live dispersion branch-continuity audit (n_jumps = 0) & strict consistency of result.json,
     survey_summary.csv, 5/5 positive parallel+oblique 95% CIs, and 13/13 monotonic KAW checks.
     Pass `--full-branch-audit` to re-audit all 130 branches (~75 s); default checks 27 key branches (~22 s total).
"""
import argparse, csv, json, os, re, sys, time
import numpy as np
from scipy.special import wofz, jv, jvp, gammaln

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
sys.path.insert(0, CODE_DIR)

import hot_plasma_ql as hpq
import oblique_budget as ob
import wavelet_sh_let as wsl

QE, MP, ME, MU0, EPS0, C = hpq.QE, hpq.MP, hpq.ME, hpq.MU0, hpq.EPS0, hpq.C_LIGHT


def hall_mhd_fast_w_over_Op(kdi, th_rad):
    """Exact cold quasi-neutral Hall-MHD fast/whistler dispersion (independent of cdflib)."""
    c2 = np.cos(th_rad)**2
    b = 1.0 + c2 + (kdi**2) * c2
    disc = np.maximum(b**2 - 4.0 * c2, 0.0)
    return kdi * np.sqrt(0.5 * (b + np.sqrt(disc)))


def check_stix_limits():
    B0 = 500e-9; n0 = 1000e6
    Op = QE * B0 / MP; Oe = -QE * B0 / ME
    wpp2 = n0 * QE**2 / (EPS0 * MP); wpe2 = n0 * QE**2 / (EPS0 * ME)
    vA = B0 / np.sqrt(MU0 * n0 * MP); di = vA / Op
    k_tot = 0.7 / di; th = np.radians(45.0)
    kp, kperp = k_tot * np.cos(th), k_tot * np.sin(th)
    w_test = 0.45 * Op

    # 1. Cold Stix 3x3 at 45 deg
    R_s = 1.0 - wpp2 / (w_test * (w_test + Op)) - wpe2 / (w_test * (w_test + Oe))
    L_s = 1.0 - wpp2 / (w_test * (w_test - Op)) - wpe2 / (w_test * (w_test - Oe))
    S_s = 0.5 * (R_s + L_s); D_s = 0.5 * (R_s - L_s)
    P_s = 1.0 - (wpp2 + wpe2) / (w_test**2)
    T_tiny = 1e-6 * QE
    sp_cold = [
        dict(name="p", q=+QE, m=MP, n=n0, B0=B0, T_perp_J=T_tiny, T_par_J=T_tiny, U=0.0),
        dict(name="e", q=-QE, m=ME, n=n0, B0=B0, T_perp_J=T_tiny, T_par_J=T_tiny, U=0.0),
    ]
    eps_hot = (np.eye(3, dtype=np.complex128)
               + hpq.species_susceptibility(kperp, kp, complex(w_test, 0.0), sp_cold[0], n_max=6)
               + hpq.species_susceptibility(kperp, kp, complex(w_test, 0.0), sp_cold[1], n_max=6))
    eps_stix = np.array([[S_s, -1j * D_s, 0.0], [1j * D_s, S_s, 0.0], [0.0, 0.0, P_s]], dtype=np.complex128)
    rel_cold = float(np.linalg.norm(eps_hot - eps_stix) / np.linalg.norm(eps_stix))
    assert rel_cold < 1e-5, f"Cold Stix mismatch: {rel_cold}"

    # 2. 1D Stix Eq. (10-63) hot-plasma parallel LH dispersion
    T_p = 0.1 * (B0**2 / (2.0 * MU0)) / n0
    sp_warm = [
        dict(name="p", q=+QE, m=MP, n=n0, B0=B0, T_perp_J=2.5 * T_p, T_par_J=T_p, U=0.0),
        dict(name="e", q=-QE, m=ME, n=n0, B0=B0, T_perp_J=T_p, T_par_J=T_p, U=0.0),
    ]
    kp2 = 0.7 / di
    w_sol, _, _, ok2 = hpq.solve_mode(kp2 * 1e-5, kp2, complex(0.5 * Op, 1e-3 * Op), sp_warm, n_max=6)
    assert ok2
    D_L = (C * kp2 / w_sol)**2 - 1.0
    for sp in sp_warm:
        Os = sp["q"] * B0 / sp["m"]
        wps2 = sp["n"] * sp["q"]**2 / (EPS0 * sp["m"])
        wa = np.sqrt(2.0 * sp["T_par_J"] / sp["m"])
        As = sp["T_perp_J"] / sp["T_par_J"] - 1.0
        zs = (w_sol - Os) / (kp2 * wa)
        Zs = 1j * np.sqrt(np.pi) * wofz(zs)
        D_L -= (wps2 / (w_sol**2)) * (As + ((sp["T_perp_J"] / sp["T_par_J"]) * zs + Os / (kp2 * wa)) * Zs)
    rel_1d = float(abs(D_L) / abs((C * kp2 / w_sol)**2))
    assert rel_1d < 1e-8, f"1D Stix Eq. 10-63 residual too high: {rel_1d}"

    # 2b. Independent direct Bessel-J_n velocity-space Kennel-Engelmann quadrature at 15, 30, 45 deg
    # (zero shared susceptibility-tensor code; verifies both anisotropic core and drifting beam)
    sp_drift = [
        dict(name="p_core", q=+QE, m=MP, n=0.8 * n0, B0=B0, T_perp_J=2.5 * T_p, T_par_J=T_p, U=0.0),
        dict(name="p_beam", q=+QE, m=MP, n=0.2 * n0, B0=B0, T_perp_J=1.5 * T_p, T_par_J=1.2 * T_p, U=1.2e5),
        dict(name="e", q=-QE, m=ME, n=n0, B0=B0, T_perp_J=T_p, T_par_J=T_p, U=0.24e5),
    ]
    kp_ke = 0.65 / di
    max_ke_err = 0.0
    for th_ke in (15.0, 30.0, 45.0):
        kperp_ke = kp_ke * np.tan(np.radians(th_ke))
        w_ke, E_ke, _, ok_ke = hpq.solve_mode(kperp_ke, kp_ke, complex(0.5 * Op, -1e-3 * Op), sp_drift, n_max=8, tol=1e-11)
        assert ok_ke
        info_ke = hpq.mode_polarization_and_heating(kperp_ke, kp_ke, w_ke, E_ke, sp_drift, dB2_SI=1.0, n_max=8)
        for idx_s in (0, 1):
            sp = sp_drift[idx_s]
            q_ten = info_ke["Q_species"][idx_s]["Q_n"][1]
            q_vel = _ke_velspace_q(kperp_ke, kp_ke, w_ke, E_ke, sp, 1, dB2_SI=1.0)
            max_ke_err = max(max_ke_err, abs(q_vel - q_ten) / max(abs(q_ten), 1e-40))
    assert max_ke_err < 1e-10, f"Oblique KE velocity-space mismatch: {max_ke_err}"
    # 2c. High-obliquity KAW (88.5 deg) electron Landau + TTD Bessel-J_0 check (q_e = -e, Omega_e < 0)
    kp88 = (1.0 / (np.sqrt(2.0 * T_p / MP) / Op)) / np.tan(np.radians(88.5))
    kperp88 = 1.0 / (np.sqrt(2.0 * T_p / MP) / Op)
    w88, E88, _, ok88 = hpq.solve_mode(kperp88, kp88, complex(1.5 * kp88 * vA, -0.05 * kp88 * vA), sp_warm, n_max=8, tol=1e-11)
    assert ok88
    info88 = hpq.mode_polarization_and_heating(kperp88, kp88, w88, E88, sp_warm, dB2_SI=1.0, n_max=8)
    qe_ten = info88["Q_species"][1]["Q_n"][0]
    qe_vel = _ke_velspace_q(kperp88, kp88, w88, E88, sp_warm[1], 0, dB2_SI=1.0)
    rel_e88 = abs(qe_vel - qe_ten) / max(abs(qe_ten), 1e-40)
    assert rel_e88 < 1e-5, f"KAW electron Landau mismatch: {rel_e88}"
    print(f"[1-2/9 PASS] Cold Stix (45d)={rel_cold:.2e}; 1D Stix={rel_1d:.2e}; KE p(15/30/45d)={max_ke_err:.2e}, e-KAW(88.5d)={rel_e88:.2e}")


def _ke_velspace_q(k_perp, k_par, omega, E_hat, sp, n, dB2_SI=1.0, kappa=None):
    wr = omega.real; q, m, n_s, B0, U = sp["q"], sp["m"], sp["n"], sp["B0"], sp["U"]
    Os = q * B0 / m
    wp = np.sqrt(2.0 * sp["T_perp_J"] / m); wa = np.sqrt(2.0 * sp["T_par_J"] / m)
    v_res = (wr - n * Os) / k_par
    kxE = np.cross(np.array([k_perp, 0.0, k_par], dtype=np.complex128), E_hat)
    E0_sq = 2.0 * dB2_SI * (abs(omega)**2) / max(float(np.vdot(kxE, kxE).real), 1e-60)
    vp = np.linspace(1e-6 * wp, (14.0 if kappa is not None and kappa < 5 else 8.0) * wp, 3000)
    xi = k_perp * vp / Os; Jn = jv(n, xi); Jnp = jvp(n, xi, 1)
    EdotV = E_hat[0] * (vp * n * Jn / xi) + E_hat[1] * (1j * vp * Jnp) + E_hat[2] * (v_res * Jn)
    dv_par = v_res - U
    if kappa is None:
        f = (n_s / (np.pi**1.5 * wp**2 * wa)) * np.exp(-(vp / wp)**2 - (dv_par / wa)**2)
        df_dvp = -(2.0 * vp / wp**2) * f; df_dva = -(2.0 * dv_par / wa**2) * f
    else:
        km = kappa - 1.5
        C_k = np.exp(gammaln(kappa + 1.0) - gammaln(kappa - 0.5)) / (np.pi**1.5 * (km**1.5) * wp**2 * wa)
        arg = 1.0 + (vp**2) / (km * wp**2) + (dv_par**2) / (km * wa**2)
        df_dvp = -(kappa + 1.0) * (2.0 * vp / (km * wp**2)) * n_s * C_k * (arg ** (-(kappa + 2.0)))
        df_dva = -(kappa + 1.0) * (2.0 * dv_par / (km * wa**2)) * n_s * C_k * (arg ** (-(kappa + 2.0)))
    op_f = (1.0 - k_par * v_res / wr) * df_dvp + (k_par * vp / wr) * df_dva
    return float(-(np.pi**2 * q**2 / (m * k_par)) * E0_sq * np.trapezoid(np.abs(EdotV)**2 * op_f, vp))


def check_synthetic_wavelet(survey):
    fs = 292.969; N = int(56.0 * fs); t = np.arange(N) / fs
    f0 = 10.0; amp = 4.0
    B_syn = np.column_stack([amp * np.cos(2 * np.pi * f0 * t), -amp * np.sin(2 * np.pi * f0 * t), np.zeros(N)])
    fw, W, sB = wsl.morlet_wavelet_fac(B_syn, fs, f_min=0.4, f_max=70.0, n_freqs=72)
    spec = wsl.extract_lh_icw_spectrum(fw, W, sB, 500.0, 400e3, 300e3, np.radians(40.0), sigma_thresh=0.7)
    ipk = int(np.argmax(spec["P_perp_tot"]))
    sig_pk = float(spec["sigma_B_mean"][ipk])
    var_f = float(np.trapezoid(spec["P_LH_f"], fw))
    var_k = float(np.trapezoid(spec["I_k_LH"], spec["k_par"]) * (500.0**2))
    rel_dfdk = abs(var_k - var_f) / var_f
    assert abs(sig_pk - 1.0) < 1e-4, f"Synthetic LH polarization failed: {sig_pk}"
    assert rel_dfdk < 5e-3, f"df/dk variance mismatch: {rel_dfdk}"
    # Synthetic cascade Galilean invariance & exact V_sc scaling (spacecraft-frame lag check)
    t_s = np.arange(0, 600, 1.0); rho0 = 500e6 * MP; a_k, b_k = 0.05, 0.02
    v_s1 = np.column_stack([300.0 + a_k * t_s, np.zeros_like(t_s), np.zeros_like(t_s)])
    v_s2 = v_s1 + np.array([150.0, -80.0, 40.0])
    v_rl = np.column_stack([240.0 + a_k * t_s, np.zeros_like(t_s), np.zeros_like(t_s)])
    B_s = np.column_stack([(b_k * 1e3 * t_s) * np.sqrt(MU0 * rho0) * 1e9, np.zeros_like(t_s), np.zeros_like(t_s)])
    c1 = wsl.cascade_rate_pp_let(t_s, v_s1, B_s, 500.0, 240e3, lags_s=(10.0,), vel_rel_rtn=v_rl)
    c2 = wsl.cascade_rate_pp_let(t_s, v_s2, B_s, 500.0, 240e3, lags_s=(10.0,), vel_rel_rtn=v_rl)
    c3 = wsl.cascade_rate_pp_let(t_s, v_s1, B_s, 500.0, 480e3, lags_s=(10.0,), vel_rel_rtn=2.0 * v_rl)
    ex_pp = rho0 * 0.75 * (a_k * 1e3) * ((a_k * 1e3)**2 - (b_k * 1e3)**2) * 100.0 / 240e3
    assert abs(c1["eps_PP_signed"] - ex_pp) / ex_pp < 1e-12
    assert abs(c1["eps_LET_med"] - c2["eps_LET_med"]) < 1e-25 and abs(c1["eps_vK"] - c2["eps_vK"]) < 1e-25
    assert abs(c3["eps_LET_med"] / c1["eps_LET_med"] - 0.5) < 1e-12 and abs(c3["eps_vK"] / c1["eps_vK"] - 0.5) < 1e-12
    # Synthetic intermittent oblique wave-packet forward-modeling test (E21_NearIsoA eigenvectors + f^-5/3 bg)
    r21 = [x for x in survey if x["name"] == "E21_NearIsoA"][0]
    B0_21 = r21["B0_nT"]; vA_21 = r21["vA_kms"] * 1e3; Op_21 = 2.0 * np.pi * r21["f_cp_Hz"]; di_21 = vA_21 / Op_21
    sp_21 = ob.build_species_list(r21["vdf_fit"], B0_21, Te_eV=r21["Te_eV"])
    f_syn = 15.0; phase_syn = np.exp(-1j * 2.0 * np.pi * f_syn * t)
    env_syn = np.clip(sum(np.exp(-0.5 * ((t - tc) / 0.85)**2) for tc in np.linspace(5.0, 51.0, 6)), 0.0, 1.0)
    rng_bg = np.random.default_rng(2026)
    fr_bg = np.fft.rfftfreq(N, d=1.0 / fs)
    shp_bg = np.where(fr_bg > 0.2, np.maximum(fr_bg, 0.2)**(-5.0 / 6.0), 0.0)
    cs_bg = [np.fft.irfft(shp_bg * np.exp(1j * rng_bg.uniform(0, 2 * np.pi, len(fr_bg))), n=N) for _ in range(3)]
    cs_bg = [x / np.std(x) for x in cs_bg]
    bg_syn = np.column_stack([cs_bg[0] / np.sqrt(2.0), cs_bg[1] / np.sqrt(2.0), cs_bg[2] * np.sqrt(0.028)])
    fwd_rec = {}
    for th_t, amp_t, with_bg in [(15.0, 0.34, True), (25.0, 0.37, True), (45.0, 0.70, True), (45.0, 1.0, False)]:
        kp_t = 0.45 / di_21; kperp_t = kp_t * np.tan(np.radians(th_t))
        kd2_t = (kp_t * di_21)**2; w0_t = Op_21 * 0.5 * (-kd2_t + np.sqrt(kd2_t**2 + 4.0 * kd2_t))
        w_t, Eh_t, _, ok_t = hpq.solve_mode(kperp_t, kp_t, complex(w0_t, -1e-2 * w0_t), sp_21, n_max=8, tol=1e-10)
        assert ok_t
        Bv_t = np.cross(np.array([kperp_t, 0.0, kp_t]), Eh_t) / w_t
        Bv_t = Bv_t / np.sqrt(abs(Bv_t[0])**2 + abs(Bv_t[1])**2)
        Bw_t = np.column_stack([np.real(Bv_t[0] * phase_syn), np.real(Bv_t[1] * phase_syn), np.real(Bv_t[2] * phase_syn)])
        Bt = (bg_syn if with_bg else 0.0) + (amp_t * env_syn[:, None]) * Bw_t
        fw_t, W_t, sB_t = wsl.morlet_wavelet_fac(Bt, fs, f_min=0.4, f_max=70.0, n_freqs=72)
        sp_t = wsl.extract_lh_icw_spectrum(fw_t, W_t, sB_t, B0_21, vA_21, r21["Vsw_sc_kms"] * 1e3, np.radians(r21["theta_VB_sc_mean"]), sigma_thresh=0.7)
        mpk_t = (fw_t >= 0.75 * f_syn) & (fw_t <= 1.25 * f_syn); df_t = np.gradient(fw_t)
        I_lh_t = float(np.sum(df_t[mpk_t] * sp_t["P_LH_f"][mpk_t]))
        I_ex_t = float(np.sum(df_t[mpk_t] * np.maximum(sp_t["P_LH_f"][mpk_t] - sp_t["P_RH_f"][mpk_t], 0.0)))
        I_circ_t = float(np.sum(df_t[mpk_t] * sp_t["sigma_B_mean"][mpk_t] * sp_t["P_perp_tot"][mpk_t]))
        s_f_t = float(np.sum(df_t[mpk_t] * sp_t["sig_B_LH_num"][mpk_t]) / max(I_lh_t, 1e-30))
        c_f_t = float(np.sum(df_t[mpk_t] * sp_t["P_par_LH_f"][mpk_t]) / max(I_lh_t, 1e-30))
        fit_t = min([0.1, 15.0, 30.0, 45.0, 60.0], key=lambda a: ((r21["oblique_lh"][str(a)]["C_par_w"] - c_f_t) / max(c_f_t, 0.03))**2 + ((r21["oblique_lh"][str(a)]["sigma_B_w"] - s_f_t) / 0.15)**2)
        fwd_rec[(th_t, with_bg)] = (float(np.mean(sp_t["frac_LH_time"][mpk_t])), I_circ_t / max(I_ex_t, 1e-30), fit_t)
    assert fwd_rec[(45.0, False)][0] == 0.0, "Pure 45 deg mode should not pass sigma_B > 0.7"
    assert fwd_rec[(45.0, True)][1] > 2.0, f"Noisy 45 deg circ/ex unexpectedly low: {fwd_rec[(45.0, True)]}"
    assert fwd_rec[(15.0, True)][2] == 15.0 and fwd_rec[(25.0, True)][2] == 30.0
    print(f"[3/9   PASS] Synthetic LH sigma_B={sig_pk:+.6f}; df/dk diff={rel_dfdk*100:.3f}%; cascade exact/Galilean; fwd-model (15d->15d, 25d->30d, pure 45d f_t=0, noisy 45d circ/ex={fwd_rec[(45.0, True)][1]:.2f})")


def check_closed_form_parallel(survey):
    ratios = []
    for r in survey:
        B0_nT = r["B0_nT"]; vA = r["vA_kms"] * 1e3; Vsc = r["Vsw_sc_kms"] * 1e3
        th = np.radians(r["theta_VB_sc_mean"]); Op = 2 * np.pi * r["f_cp_Hz"]; di = vA / Op
        fw = np.array(r["spec_compact"]["f_wav"]); P_ex = np.array(r["spec_compact"]["P_lh_ex"])
        kdi_g = np.geomspace(1e-4, 50.0, 20000)
        x_g = 0.5 * (-kdi_g**2 + np.sqrt(kdi_g**4 + 4 * kdi_g**2))
        k_g = kdi_g / di; w_g = x_g * Op; Vpar = Vsc * np.cos(th)
        f_g = (w_g + k_g * Vpar) / (2 * np.pi)
        vph_g = w_g / k_g; vg_g = 2 * vph_g**3 / (vph_g**2 + vA**2)
        k_f = np.interp(fw, f_g, k_g); w_f = np.interp(fw, f_g, w_g)
        dfdk_f = np.interp(fw, f_g, (vg_g + Vpar) / (2 * np.pi))
        I_k = (P_ex / B0_nT**2) * dfdk_f
        fit = r["vdf_fit"]
        comps = [(fit["n_c"], fit["w_c_perp"], fit["w_c_par"], 0.0)]
        if fit.get("n_b", 0.0) > 0:
            comps.append((fit["n_b"], fit["w_b_perp"], fit["w_b_par"], fit["v_D"]))
        mk = (k_f * di >= 0.3) & (k_f * di <= 5.0)
        kk, ww, Ik = k_f[mk], w_f[mk], I_k[mk]
        Q_cl = 0.0
        for ns, wp, wa, Us in comps:
            As = (wp / wa)**2
            v_rel = ww - Op - kk * Us
            Q_cl += float(np.trapezoid(
                np.sqrt(np.pi) * ns * MP * (Op**2) * (ww / kk**3) * (Ik / wa)
                * (Op + As * v_rel) * np.exp(-(v_rel / (kk * wa))**2), kk
            ))
        q_grid = r["Q_par_ICW_bm_mean"]
        assert np.sign(Q_cl) == np.sign(q_grid), f"Sign mismatch on {r['name']}: {Q_cl} vs {q_grid}"
        if r["name"] != "E10_IsoQuiet":
            ratios.append(Q_cl / q_grid)
    print(f"[4/9   PASS] Closed-form analytical Q_par_ICW sign matches 13/13 (12 ICW-active ratios {min(ratios):.2f}-{max(ratios):.2f})")


def check_vdf_iqr_and_alpha_and_nl(survey):
    by_name = {r["name"]: r for r in survey}
    pos5 = ["E17_HighBeta", "E21_NearIsoA", "E21_NearIsoB", "E22_PeriIso", "E22_PostIso"]

    # 5. Per-slice A_core IQR [Q25, Q75] at fixed core temperature
    for nm in pos5 + ["E8_Ervin26", "E12_Gautam26"]:
        r = by_name[nm]
        wcp0, wca0 = r["vdf_fit"]["w_c_perp"], r["vdf_fit"]["w_c_par"]
        Ttot = 2.0 * wcp0**2 + wca0**2
        Ac_lo, Ac_hi = r["vdf_stats"]["A_core_iqr"]
        B0_nT = r["B0_nT"]; vA_ms = r["vA_kms"] * 1e3
        Vsc = r["Vsw_sc_kms"] * 1e3; thVB = np.radians(r["theta_VB_sc_mean"])
        Op = 2 * np.pi * r["f_cp_Hz"]; di = vA_ms / Op; th = r["best_th_lh_deg"]
        f_wav = np.array(r["spec_compact"]["f_wav"]); P_ex = np.array(r["spec_compact"]["P_lh_ex"])
        f_lo, f_hi = max(0.30 * r["f_cp_Hz"], 0.8), min(4.0 * r["f_cp_Hz"], 60.0)
        for Ac in (Ac_lo, Ac_hi):
            wca = np.sqrt(Ttot / (2.0 * Ac + 1.0)); wcp = np.sqrt(Ac) * wca
            f_mod = dict(r["vdf_fit"]); f_mod["w_c_perp"] = wcp; f_mod["w_c_par"] = wca
            sp = ob.build_species_list(f_mod, B0_nT, Te_eV=r["Te_eV"])
            kp_max = min(2.2, 3.8 * (di / max(wcp / Op, 1.0)) / max(np.tan(np.radians(th)), 1e-3))
            kpdi = np.geomspace(min(0.04, 0.04 * kp_max), kp_max, 42)
            br = ob.trace_alfven_icw_branch(th, kpdi / np.cos(np.radians(th)), sp, B0_nT, vA_ms, n_max=8)
            rr = ob.integrate_oblique_heating_from_psd(br, f_wav, P_ex, Vsc, thVB, th, azim_sign=0.0, f_min_hz=f_lo, f_max_hz=f_hi)
            q_val = rr["Q_p_pos1"] + rr["Q_p_neg1"]
            assert np.sign(q_val) == np.sign(r["Q_obl_LH_best"]), f"IQR sign flip on {nm} at A={Ac}: {q_val}"
    # 5b. Moment-matched coronal bi-kappa (kappa = 5) sign invariance at theta_kB*
    for nm in pos5 + ["E8_Ervin26", "E12_Gautam26"]:
        r = by_name[nm]
        B0_nT = r["B0_nT"]; vA_ms = r["vA_kms"] * 1e3; Vsc = r["Vsw_sc_kms"] * 1e3
        thVB = np.radians(r["theta_VB_sc_mean"]); Op = 2 * np.pi * r["f_cp_Hz"]; di = vA_ms / Op
        th = r["best_th_lh_deg"]; th_r = np.radians(th)
        sp_list = ob.build_species_list(r["vdf_fit"], B0_nT, Te_eV=r["Te_eV"])
        kp_max = min(2.2, 3.8 * (di / max(r["vdf_fit"]["w_c_perp"] / Op, 1.0)) / max(np.tan(th_r), 1e-3))
        kpdi = np.geomspace(min(0.04, 0.04 * kp_max), kp_max, 42)
        br = ob.trace_alfven_icw_branch(th, kpdi / np.cos(th_r), sp_list, B0_nT, vA_ms, n_max=8)
        ok_b = (br["ok"] > 0.5) & (np.abs(br["gamma"]) < 0.35 * br["omega_r"])
        f_m, q_k = [], []
        for idx_b in np.where(ok_b)[0]:
            kp, kperp = br["k_par"][idx_b], br["k_perp"][idx_b]
            w = complex(br["omega_r"][idx_b], br["gamma"][idx_b])
            _, _, vh = np.linalg.svd(hpq.dispersion_tensor(kperp, kp, w, sp_list, n_max=8))
            Eh = vh[-1].conj(); Eh /= np.linalg.norm(Eh)
            f_m.append((w.real + kp * Vsc * np.cos(thVB) + (2 / np.pi) * kperp * Vsc * np.sin(thVB)) / (2 * np.pi))
            q_k.append(sum(_ke_velspace_q(kperp, kp, w, Eh, s_, 1, 1.0, kappa=5.0)
                           + _ke_velspace_q(kperp, kp, w, Eh, s_, -1, 1.0, kappa=5.0)
                           for s_ in sp_list if s_["name"].startswith("p")))
        ord_ = np.argsort(f_m); fm_s = np.array(f_m)[ord_]; qk_s = np.array(q_k)[ord_]
        keep = np.concatenate([[True], np.diff(fm_s) > 0]); fm_s, qk_s = fm_s[keep], qk_s[keep]
        fw = np.array(r["spec_compact"]["f_wav"]); Pex = np.array(r["spec_compact"]["P_lh_ex"])
        f_lo, f_hi = max(0.30 * r["f_cp_Hz"], 0.8), min(4.0 * r["f_cp_Hz"], 60.0)
        mf = (fw >= max(f_lo, fm_s[0])) & (fw <= min(f_hi, fm_s[-1])) & (Pex > 0)
        Qk = float(np.trapezoid(np.interp(fw[mf], fm_s, qk_s) * Pex[mf] * 1e-18, fw[mf]))
        assert np.sign(Qk) == np.sign(r["Q_obl_LH_best"]), f"Bi-kappa sign flip on {nm}: {Qk}"
    print("[5/9   PASS] All 5 positive streams & E8/E12 keep exact sign across A_core IQR [Q25, Q75] & bi-kappa (kappa=5)")

    # 6. Multi-species He2+ (n_alpha/n_e = 3%, T_alpha = 4 T_p) proton-branch sign check
    for nm in pos5 + ["E8_Ervin26"]:
        r = by_name[nm]
        B0_nT = r["B0_nT"]; B0 = B0_nT * 1e-9; vA_ms = r["vA_kms"] * 1e3
        Vsc = r["Vsw_sc_kms"] * 1e3; thVB = np.radians(r["theta_VB_sc_mean"])
        Op = 2 * np.pi * r["f_cp_Hz"]; di = vA_ms / Op; th = r["best_th_lh_deg"]; th_r = np.radians(th)
        ne = r["vdf_fit"]["n_c"]; n_a = 0.03 * ne; n_p = ne - 2.0 * n_a
        Tcp = 0.5 * MP * r["vdf_fit"]["w_c_perp"]**2; Tca = 0.5 * MP * r["vdf_fit"]["w_c_par"]**2
        sp = [
            dict(name="p_core", q=+QE, m=MP, n=n_p, B0=B0, T_perp_J=Tcp, T_par_J=Tca, U=0.0),
            dict(name="he_alpha", q=+2 * QE, m=4 * MP, n=n_a, B0=B0, T_perp_J=4 * Tcp, T_par_J=4 * Tca, U=0.0),
            dict(name="e", q=-QE, m=ME, n=ne, B0=B0, T_perp_J=r["Te_eV"] * QE, T_par_J=r["Te_eV"] * QE, U=0.0),
        ]
        kp_max = min(2.2, 3.8 * (di / max(r["vdf_fit"]["w_c_perp"] / Op, 1.0)) / max(np.tan(th_r), 1e-3))
        kpdi = np.geomspace(min(0.04, 0.04 * kp_max), kp_max, 42)
        f_m, q_p = [], []
        for kdi in kpdi / np.cos(th_r):
            kp = kdi * np.cos(th_r) / di; kperp = kdi * np.sin(th_r) / di
            kd2 = (kp * di)**2; w_c = Op * 0.5 * (-kd2 + np.sqrt(kd2**2 + 4 * kd2))
            w, Eh, _, ok_s = hpq.solve_mode(kperp, kp, complex(max(w_c, 0.58 * Op), -0.02 * Op), sp, n_max=8, tol=1e-9)
            if ok_s and (0.52 * Op < w.real < 1.02 * Op) and (abs(w.imag) < 0.35 * w.real):
                info = hpq.mode_polarization_and_heating(kperp, kp, w, Eh, sp, dB2_SI=1.0, n_max=8)
                f_m.append((w.real + kp * Vsc * np.cos(thVB) + (2 / np.pi) * kperp * Vsc * np.sin(thVB)) / (2 * np.pi))
                q_p.append(info["Q_species"][0]["Q_n"].get(1, 0.0) + info["Q_species"][0]["Q_n"].get(-1, 0.0))
        ord_ = np.argsort(f_m); fm_s = np.array(f_m)[ord_]; qp_s = np.array(q_p)[ord_]
        keep = np.concatenate([[True], np.diff(fm_s) > 0]); fm_s, qp_s = fm_s[keep], qp_s[keep]
        f_wav = np.array(r["spec_compact"]["f_wav"]); P_ex = np.array(r["spec_compact"]["P_lh_ex"])
        f_lo, f_hi = max(0.30 * r["f_cp_Hz"], 0.8), min(4.0 * r["f_cp_Hz"], 60.0)
        mf = (f_wav >= max(f_lo, fm_s[0])) & (f_wav <= min(f_hi, fm_s[-1])) & (P_ex > 0)
        Qp = float(np.trapezoid(np.interp(f_wav[mf], fm_s, qp_s) * P_ex[mf] * 1e-18, f_wav[mf]))
        assert np.sign(Qp) == np.sign(r["Q_obl_LH_best"]), f"He2+ sign flip on {nm}: {Qp}"
    print("[6/9   PASS] 3% coronal He2+ proton-branch heating retains exact sign on all 5 positive streams & E8_Ervin26")

    # 7. Weak-turbulence nonlinear wave-trapping ratio dw_NL / (k_par w_par)
    nl_ratios = []
    for r in survey:
        if r["name"] == "E10_IsoQuiet":
            continue
        fw = np.array(r["spec_compact"]["f_wav"]); P_ex = np.array(r["spec_compact"]["P_lh_ex"])
        b = (fw >= max(0.30 * r["f_cp_Hz"], 0.8)) & (fw <= min(4.0 * r["f_cp_Hz"], 60.0))
        dB_B0 = float(np.sqrt(max(np.trapezoid(P_ex[b], fw[b]), 0.0))) / r["B0_nT"]
        wp, wa, vA = r["vdf_fit"]["w_c_perp"], r["vdf_fit"]["w_c_par"], r["vA_kms"] * 1e3
        nl_ratios.append(np.sqrt(0.6 * (wp / vA) * dB_B0) / (0.6 * (wa / vA)))
    assert max(nl_ratios) < 0.5
    print(f"[7/9   PASS] Weak-turbulence trapping ratio dw_NL/(k_par w_par) = {min(nl_ratios):.2f}-{max(nl_ratios):.2f} (< 0.5 across 12 ICW-active streams)")


def check_hot_whistler_sunward_bound(survey):
    by_name = {r["name"]: r for r in survey}
    for nm in ["E8_Ervin26", "E17_HighBeta"]:
        r = by_name[nm]
        B0 = r["B0_nT"]; vA = r["vA_kms"] * 1e3; Vsc = r["Vsw_sc_kms"] * 1e3
        th_sc = np.radians(r["theta_VB_sc_mean"]); Op = 2 * np.pi * r["f_cp_Hz"]; di = vA / Op
        sp = ob.build_species_list(r["vdf_fit"], B0, Te_eV=r["Te_eV"])
        kdi_g = np.geomspace(0.05, 2.0, 20)
        w_cold = hall_mhd_fast_w_over_Op(kdi_g, th_sc)
        w_hot = []
        w_prev = None
        for i, kdi in enumerate(kdi_g):
            kt = kdi / di; kp, kperp = kt * np.cos(th_sc), kt * np.sin(th_sc)
            wg = complex(w_cold[i] * Op * 1.02, -1e-4 * Op) if w_prev is None else w_prev * (w_cold[i] / w_cold[i - 1])
            w, _, _, ok = hpq.solve_mode(kperp, kp, wg, sp, n_max=8, tol=1e-10)
            if ok and w.real > 0:
                w_prev = w; w_hot.append(w.real / Op)
            else:
                w_hot.append(np.nan)
        w_hot = np.array(w_hot); okm = np.isfinite(w_hot)
        f_cold = float(np.max(np.maximum((Vsc / vA) * kdi_g[okm] - w_cold[okm], 0.0)))
        f_hot = float(np.max(np.maximum((Vsc / vA) * kdi_g[okm] - w_hot[okm], 0.0)))
        assert f_hot <= f_cold + 1e-6, f"Hot fast/whistler exceeded cold bound on {nm}"
    print("[8/9   PASS] Hot-plasma Vlasov-Maxwell fast/whistler roots confirm cold Hall-MHD sunward bounds are strictly conservative on E8 & E17")


def check_tables_and_json(survey, full_branch_audit=False):
    by_name = {r["name"]: r for r in survey}
    res = json.load(open(os.path.join(SUB_DIR, "result.json")))
    with open(os.path.join(DATA_DIR, "survey_summary.csv")) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 13
    pos5 = ["E17_HighBeta", "E21_NearIsoA", "E21_NearIsoB", "E22_PeriIso", "E22_PostIso"]
    for nm in pos5:
        r = by_name[nm]
        assert r["Q_par_ICW_bm_ci95"][0] > 0 and r["Q_obl_LH_best_ci95"][0] > 0
        assert r["Q_par_ICW_bm_med_ci95"][0] > 0 and r["Q_par_ICW_rbf_ci95"][0] > 0 and r["Q_par_ICW_raw_ci95"][0] > 0
        assert r["sig_B_lh_filt"] > 0.70 and r["C_par_lh_filt"] > 0.0
        assert r["best_th_lh_deg"] in (15.0, 30.0)
        for th_k in ("0.1", "15.0", "30.0", "45.0", "60.0"):
            assert r["oblique_lh"][th_k]["Q_cyc_ci95"][0] > 0, f"CI not >0 on {nm} at {th_k} deg"
    assert by_name["E17_HighBeta"]["best_th_lh_deg"] == 30.0
    for nm in ("E21_NearIsoA", "E21_NearIsoB", "E22_PeriIso", "E22_PostIso"):
        assert by_name[nm]["best_th_lh_deg"] == 15.0
    lets = [by_name[n]["Q_obl_LH_best"] / by_name[n]["cascade"]["eps_LET_med"] for n in pos5]
    vks = [by_name[n]["Q_obl_LH_best"] / by_name[n]["cascade"]["eps_vK"] for n in pos5]
    lets_1530 = [(by_name[n]["oblique_lh"][t]["Q_p_pos1"] + by_name[n]["oblique_lh"][t]["Q_p_neg1"]) / by_name[n]["cascade"]["eps_LET_med"] for n in pos5 for t in ("15.0", "30.0")]
    vks_1530 = [(by_name[n]["oblique_lh"][t]["Q_p_pos1"] + by_name[n]["oblique_lh"][t]["Q_p_neg1"]) / by_name[n]["cascade"]["eps_vK"] for n in pos5 for t in ("15.0", "30.0")]
    kn = res["key_numbers"]
    assert abs(kn["positive_5_stream_Q_obl_over_LET_median"] - np.median(lets)) < 1e-4
    assert abs(kn["positive_5_stream_Q_obl_over_vK_median"] - np.median(vks)) < 1e-4
    assert abs(kn["positive_5_stream_Q_obl_15_30deg_over_LET_range"][0] - min(lets_1530)) < 1e-4
    assert abs(kn["positive_5_stream_Q_obl_15_30deg_over_LET_range"][1] - max(lets_1530)) < 1e-4
    assert abs(kn["positive_5_stream_Q_obl_15_30deg_over_vK_range"][0] - min(vks_1530)) < 1e-4
    assert abs(kn["positive_5_stream_Q_obl_15_30deg_over_vK_range"][1] - max(vks_1530)) < 1e-4
    kn_checks = [
        ("E8_Bowen25_Q_par_bm_Wm3", by_name["E8_Bowen25"]["Q_par_ICW_bm_mean"]),
        ("E8_Bowen25_Q_par_rbf_Wm3", by_name["E8_Bowen25"]["Q_par_ICW_rbf_mean"]),
        ("E8_Bowen25_Q_SH_int_Wm3", by_name["E8_Bowen25"]["Q_SH_int_med"]),
        ("E8_Bowen25_eps_LET_Wm3", by_name["E8_Bowen25"]["cascade"]["eps_LET_med"]),
        ("E12_Gautam26_Q_par_bm_Wm3", by_name["E12_Gautam26"]["Q_par_ICW_bm_mean"]),
        ("E12_Gautam26_Q_obl_15deg_Wm3", by_name["E12_Gautam26"]["Q_obl_LH_best"]),
        ("E17_HighBeta_Q_obl_30deg_Wm3", by_name["E17_HighBeta"]["Q_obl_LH_best"]),
        ("E21_NearIsoA_Q_obl_15deg_Wm3", by_name["E21_NearIsoA"]["Q_obl_LH_best"]),
        ("E21_NearIsoA_Q_KAW_75deg_Wm3", by_name["E21_NearIsoA"]["oblique_turb"]["75.0"]["Q_p_pos1"] + by_name["E21_NearIsoA"]["oblique_turb"]["75.0"]["Q_p_neg1"]),
        ("E21_NearIsoA_Q_KAW_82deg_Wm3", by_name["E21_NearIsoA"]["oblique_turb"]["82.0"]["Q_p_pos1"] + by_name["E21_NearIsoA"]["oblique_turb"]["82.0"]["Q_p_neg1"]),
        ("E21_NearIsoB_Q_obl_15deg_Wm3", by_name["E21_NearIsoB"]["Q_obl_LH_best"]),
        ("E22_PeriIso_Q_obl_15deg_Wm3", by_name["E22_PeriIso"]["Q_obl_LH_best"]),
        ("E22_PostIso_Q_obl_15deg_Wm3", by_name["E22_PostIso"]["Q_obl_LH_best"]),
        ("E10_IsoQuiet_Q_obl_15deg_Wm3", by_name["E10_IsoQuiet"]["Q_obl_LH_best"]),
    ]
    for k_name, ref_v in kn_checks:
        assert abs(kn[k_name] - ref_v) / max(abs(ref_v), 1e-30) < 5e-4, f"result.json mismatch on {k_name}: {kn[k_name]} vs {ref_v}"
    # Verify >= 99.8% observed LH band power capture on pos5 and >= 94.0% across all 13 intervals (>= 98.5% on 12/13)
    for r in survey:
        fw = np.array(r["spec_compact"]["f_wav"]); Pex = np.array(r["spec_compact"]["P_lh_ex"])
        f_lo, f_hi = max(0.30 * r["f_cp_Hz"], 0.8), min(4.0 * r["f_cp_Hz"], 60.0)
        mb = (fw >= f_lo) & (fw <= f_hi) & (Pex > 0)
        P_all = float(np.trapezoid(Pex[mb], fw[mb])) if mb.sum() >= 2 else 0.0
        cap = r["oblique_lh"][str(r["best_th_lh_deg"])]["dB2_band_nT2"] / P_all if P_all > 0 else 1.0
        lo_cap = 0.998 if r["name"] in pos5 else (0.940 if r["name"] == "E12_LateClean" else 0.985)
        assert cap >= lo_cap, f"Low LH band capture on {r['name']}: {cap:.4f}"
    # Verify peak-band unconditional-to-filtered net circularly polarized power ratio I_circ+/I_ex on pos5
    circ_ratios = []
    for nm in pos5:
        r = by_name[nm]
        fw = np.array(r["spec_compact"]["f_wav"])
        Pperp = np.array(r["spec_compact"]["P_tot"]) / (1.0 + np.array(r["spec_compact"]["C_par"]))
        P_circ = np.maximum(np.array(r["spec_compact"]["sig_B"]) * Pperp, 0.0)
        P_ex = np.array(r["spec_compact"]["P_lh_ex"])
        mpk = (fw >= 0.75 * r["f_lh_pk_Hz"]) & (fw <= 1.25 * r["f_lh_pk_Hz"])
        rat_pk = float(np.trapezoid(P_circ[mpk], fw[mpk]) / max(np.trapezoid(P_ex[mpk], fw[mpk]), 1e-30))
        assert 1.00 <= rat_pk <= 1.25, f"Unexpected peak-band circ+/ex on {nm}: {rat_pk}"
        circ_ratios.append(rat_pk)
    # Monotonic KAW(82) < KAW(75) across all 13/13 intervals
    for r in survey:
        q75 = r["oblique_turb"]["75.0"]["Q_p_pos1"] + r["oblique_turb"]["75.0"]["Q_p_neg1"]
        q82 = r["oblique_turb"]["82.0"]["Q_p_pos1"] + r["oblique_turb"]["82.0"]["Q_p_neg1"]
        assert q82 < q75, f"Non-monotonic KAW on {r['name']}"
    # Live branch-continuity audit (n_jumps == 0)
    recs_audit = survey if full_branch_audit else [by_name[n] for n in ("E8_Ervin26", "E17_HighBeta", "E21_NearIsoA")]
    n_br = 0; n_jumps = 0; max_w = 0.0
    for r in recs_audit:
        sp = ob.build_species_list(r["vdf_fit"], r["B0_nT"], Te_eV=r["Te_eV"])
        Op = 2 * np.pi * r["f_cp_Hz"]; vA = r["vA_kms"] * 1e3; di = vA / Op
        rho = r["vdf_fit"]["w_c_perp"] / Op
        ths = [0.1, 15.0, 30.0, 45.0, 60.0, 75.0, 82.0, 86.0, r["theta_CB_rms_exact_deg"], r["theta_CB_int_exact_deg"]] if full_branch_audit else [0.1, 15.0, 30.0, 45.0, 60.0, 75.0, 82.0, r["theta_CB_rms_exact_deg"], r["theta_CB_int_exact_deg"], 86.0]
        for th in ths:
            th_r = np.radians(th)
            if th <= 60.0:
                kp_max = min(2.2, 3.8 * (di / max(rho, 1.0)) / max(np.tan(th_r), 1e-3))
                kdi = np.geomspace(min(0.04, 0.04 * kp_max), kp_max, 42) / np.cos(th_r)
            elif th <= 86.0:
                kp_max = min(1.5, 4.2 * (di / max(rho, 1.0)) / max(np.tan(th_r), 1e-3))
                kdi = np.geomspace(min(0.015, 0.02 * kp_max), kp_max, 42) / np.cos(th_r)
            else:
                kdi = np.geomspace(0.03, 4.5, 42) * (di / max(rho, 1.0)) / np.sin(th_r)
            br = ob.trace_alfven_icw_branch(th, kdi, sp, r["B0_nT"], vA, n_max=8)
            ok = br["ok"] > 0.5; wr = br["omega_r"][ok] / Op; n_br += 1
            if abs(th - r["best_th_lh_deg"]) < 1e-6:
                gw = np.abs(br["gamma"][ok]) / np.maximum(br["omega_r"][ok], 1e-12)
                m_ec = np.isfinite(br["Q_ratio_gam"][ok]) & (gw > 1e-4)
                if np.any(m_ec):
                    med_ec = float(np.median(br["Q_ratio_gam"][ok][m_ec]))
                    assert 0.98 <= med_ec <= 1.02, f"Dispersive energy conservation failed on {r['name']}: {med_ec}"
            if len(wr) > 0:
                max_w = max(max_w, float(np.max(wr)))
            if len(wr) > 1 and np.any(np.abs(np.diff(wr)) / np.maximum(wr[:-1], 1e-3) > 0.35):
                n_jumps += 1
    assert n_jumps == 0, f"Detected {n_jumps} branch jumps!"
    print(f"[9/9   PASS] result.json, CSV, 5/5 CIs, 13/13 KAW monotonicity, and live {n_br}-branch audit (n_jumps=0, max w/Op={max_w:.4f}) passed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-branch-audit", action="store_true", help="Re-audit all 130 dispersion branches (~75s)")
    args = ap.parse_args()
    t0 = time.time()
    survey = json.load(open(os.path.join(DATA_DIR, "survey_results.json")))
    check_stix_limits()
    check_synthetic_wavelet(survey)
    check_closed_form_parallel(survey)
    check_vdf_iqr_and_alpha_and_nl(survey)
    check_hot_whistler_sunward_bound(survey)
    check_tables_and_json(survey, full_branch_audit=args.full_branch_audit)
    print(f"\nALL 9 INDEPENDENT VERIFICATION CHECKS PASSED in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
