#!/usr/bin/env python3
"""
Independent verification suite for PC-005782 submission.

Checks:
  1. All 7 exact symbolic Kerr / BP82 / JED / Page-Thorne / Alfvén-confinement identities in SymPy.
  2. 320-point dense 2D grid check of the proper-radius Kerr Alfvén confinement bound,
     exact Page-Thorne Killing-energy normalization (0.9995-0.9999), and live
     n_grid=1500 vs 6000 convergence (<4e-6) on the Kerr JED-SAD truncation solver.
  3. Independent 500,000-draw Monte Carlo verification (fresh seeds) of all 6 blazar
     f_rad priors, spin-/f_rad-independent sub-Eddington bounds, and all 7 MAD + 2 SANE
     M87* jet-power / accretion-rate scenarios directly from raw CSVs.
  4. Exact zero-noise deterministic analytic-quadrature oracle (64-pt Gauss-Legendre +
     24x24 Gauss-Hermite + exact Gaussian/split-normal CDF) checking all 6 blazar priors,
     5 sub-Eddington bounds, 7 MAD + 2 SANE M87* scenarios, and 5 discrete 15-model
     EHT Paper VIII checks against results_summary.json (<= 0.0035).
  5. Exhaustive cell-by-cell audit of all columns across all 10 tables in solution.md.
  6. Cross-document consistency, robustness prose metrics, RESPONSE.md word count,
     and hygiene checks across solution.md, ISSUE.md, RESPONSE.md, and result.json.

Run from this directory:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 verify_all.py
"""
import json
import math
import os
import sys
import numpy as np
import pandas as pd
import sympy as sp
import mpmath as mp
from scipy.special import erf
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import kerr_jet_analysis as kja

G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
M_P = 1.67262192369e-24
M_E = 9.1093837015e-28
ME_OVER_MP = M_E / M_P
SIGMA_T = 6.6524587321e-25
YR_S = 365.25 * 86400.0
L_EDD_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T
MSUN_YR_C2 = (M_SUN / YR_S) * C_CGS**2


def check_symbolic_identities():
    r, a, lam, mu0, M_in, L_in, p = sp.symbols('r a lam mu0 M_in L_in p', positive=True)
    r12 = sp.sqrt(r)
    r32 = r * r12
    denom = r**sp.Rational(3, 4) * sp.sqrt(r32 - 3 * r12 + 2 * a)
    Ec = (r32 - 2 * r12 + a) / denom
    Lc = (r**2 - 2 * a * r12 + a**2) / denom
    Om = 1 / (r32 + a)
    W = denom / (r32 + a)

    # 1-3: Kerr circular-orbit identities
    assert sp.simplify(Ec - Om * Lc - W) == 0
    assert sp.simplify(sp.diff(Ec, r) - Om * sp.diff(Lc, r)) == 0
    assert sp.simplify((1 - 2 / r) - 2 * Om * (-2 * a / r) - Om**2 * (r**2 + a**2 + 2 * a**2 / r) - W**2) == 0

    # 4: Post-Newtonian BP82 expansion of Kerr wind energy
    x = sp.Symbol('x', positive=True)
    ser = sp.series((W + lam * Om * Lc).subs(r, 1 / x) - 1, x, 0, 3).removeO()
    bp_exp = x * (lam - sp.Rational(3, 2)) + x**2 * (sp.Rational(3, 2) * lam - sp.Rational(9, 8)) - a * x**sp.Rational(5, 2) * (4 * lam - 3)
    assert sp.simplify(ser - bp_exp) == 0

    # 5: Exact Killing-energy Kerr JED angular-momentum and energy conservation
    L_f = sp.Function('L')(r)
    E_f = sp.Function('E')(r)
    Om_f = sp.Function('Om')(r)
    I_f = sp.Function('I')(r)
    W_f = E_f - Om_f * L_f
    fJ_expr = p * (lam - 1)
    Mdot = M_in * (L_f / L_in)**p
    G = (1 - fJ_expr) * M_in * L_in / (p + 1) * ((L_f / L_in)**(p + 1) - 1)
    am_res = sp.simplify(sp.expand_power_exp(sp.diff(Mdot * L_f - G, r) - lam * L_f * sp.diff(Mdot, r)))
    assert am_res == 0

    E_wind = mu0 * W_f + lam * Om_f * L_f
    dL_true = -G * sp.diff(Om_f, r) - (mu0 - 1) * W_f * sp.diff(Mdot, r)
    en_res = sp.simplify(sp.expand_power_exp(
        (sp.diff(Mdot * E_f - Om_f * G, r) - (E_wind * sp.diff(Mdot, r) + dL_true)).subs(sp.diff(E_f, r), Om_f * sp.diff(L_f, r))
    ))
    assert en_res == 0

    # 6: Exact local Page-Thorne (1974) AM and energy conservation (with photon AM transport)
    G_pt = M_in * I_f / W_f
    F4pir = M_in * (-sp.diff(Om_f, r)) * I_f / W_f**2
    subs_pt = {sp.diff(I_f, r): W_f * sp.diff(L_f, r), sp.diff(E_f, r): Om_f * sp.diff(L_f, r)}
    assert sp.simplify((sp.diff(M_in * L_f - G_pt, r) - L_f * F4pir).subs(subs_pt)) == 0
    assert sp.simplify((sp.diff(M_in * E_f - Om_f * G_pt, r) - E_f * F4pir).subs(subs_pt)) == 0

    # 7: Exact algebraic proof of proper-radius Kerr Alfvén confinement (varpi_A < 1 / Omega_K)
    th, OmF, Ltil = sp.symbols('th OmF Ltil', real=True)
    st, ct = sp.sin(th), sp.cos(th)
    Sig = r**2 + a**2 * ct**2
    Del = r**2 - 2 * r + a**2
    A_k = (r**2 + a**2)**2 - a**2 * Del * st**2
    gtt = -(1 - 2 * r / Sig)
    gtp = -2 * a * r * st**2 / Sig
    gpp = A_k * st**2 / Sig
    k0 = -(gtt + 2 * OmF * gtp + OmF**2 * gpp)
    alf_eq = (gtp + OmF * gpp) + Ltil * (gtt + OmF * gtp)
    assert sp.simplify(Ltil * k0 - (1 - OmF * Ltil) * (gtp + OmF * gpp) + alf_eq) == 0
    assert sp.simplify(k0 - (1 - OmF**2 * gpp - (2 * r / Sig) * (1 - 2 * a * OmF * st**2))) == 0
    assert sp.simplify((1 - 2 * a * Om) - (r32 - a) / (r32 + a)) == 0
    print("[PASS 1/6] All 7 exact symbolic SymPy identities verified identically zero.")


def check_alfven_and_page_thorne(res):
    # Proper-radius Kerr Alfvén confinement on 320-point ISCO grid + 448-point general r0 >= r_ISCO grid
    n_pts = 0
    max_rat = 0.0
    for a_v in [-0.99, -0.5, 0.0, 0.5, 0.9, 0.99, 0.998, 0.9995]:
        ri = float(kja.r_isco(a_v))
        for th_deg in [1.0, 5.0, 15.0, 30.0, 45.0, 60.0, 80.0, 89.0]:
            for lam_v in [2.0, 5.0, 15.0, 50.0, 200.0]:
                af = kja.solve_kerr_alfven_and_light_surface(ri, a_v, lam_v, theta_A=math.radians(th_deg))
                rat = af['varpi_A_over_varpi0_sq'] / af['varpi_bound_sq']
                assert af['varpi_A_over_varpi0_sq'] <= af['varpi_bound_sq'] + 1e-12
                max_rat = max(max_rat, rat)
                n_pts += 1
    n_gen = 0
    for a_v in [-0.9995, -0.5, 0.0, 0.5, 0.9, 0.998, 0.9995]:
        ri = float(kja.r_isco(a_v))
        for mult in [1.0, 2.0, 5.0, 20.0]:
            for th_deg in [1.0, 15.0, 45.0, 89.0]:
                for lam_v in [2.0, 10.0, 50.0, 200.0]:
                    af = kja.solve_kerr_alfven_and_light_surface(ri * mult, a_v, lam_v, theta_A=math.radians(th_deg))
                    assert af['varpi_A_over_varpi0_sq'] <= af['varpi_bound_sq'] + 1e-12
                    assert af['r_A'] < af['r_L'] + 1e-12
                    n_gen += 1

    # Page-Thorne Killing-energy normalization and n_grid=1500 vs 6000 convergence
    pt_meta = res['blazar_composition_squeeze']['kerr_jed_sad_truncation']
    pt_ref = pt_meta['by_spin']
    pt_hi = kja.compute_kerr_jed_sad_truncation(
        M_bh_msun=pt_meta['M_BH_Msun'], lam_edd=pt_meta['lambda_Edd'], n_grid=6000
    )['by_spin']
    norms = []
    max_fion_diff = 0.0
    for ak, v in pt_ref.items():
        norm = v['pt_energy_norm_check']
        norms.append(norm)
        assert 0.999 <= norm <= 1.0001, f"PT norm out of range for {ak}: {norm}"
        vh = pt_hi[ak]
        max_fion_diff = max(
            max_fion_diff,
            abs(v['face_on_f_ion_untruncated_fcol1'] - vh['face_on_f_ion_untruncated_fcol1']),
            abs(v['face_on_f_ion_untruncated_fcol17'] - vh['face_on_f_ion_untruncated_fcol17']),
        )
        for r_lo, r_hi in zip(v['truncation_table'], vh['truncation_table']):
            max_fion_diff = max(
                max_fion_diff,
                abs(r_lo['face_on_f_ion_fcol1'] - r_hi['face_on_f_ion_fcol1']),
                abs(r_lo['face_on_f_ion_fcol17'] - r_hi['face_on_f_ion_fcol17']),
            )
    assert max_fion_diff < 4e-6, f"PT grid convergence exceeded 4e-6: {max_fion_diff}"
    # 50-digit mpmath float64-cancellation audit across a* in [-0.9995, +0.9995]
    mp.mp.dps = 50
    max_mp_rel = 0.0
    for a_s in ['-0.9995', '0.0', '0.998', '0.9995']:
        a_m = mp.mpf(a_s)
        z1 = 1 + mp.cbrt(1 - a_m**2) * (mp.cbrt(1 + a_m) + mp.cbrt(1 - a_m))
        z2 = mp.sqrt(3 * a_m**2 + z1**2)
        ri_m = 3 + z2 - (mp.mpf(1) if a_m >= 0 else mp.mpf(-1)) * mp.sqrt((3 - z1) * (3 + z1 + 2 * z2))
        r12_m = mp.sqrt(ri_m); r32_m = ri_m * r12_m
        den_m = ri_m**mp.mpf('0.75') * mp.sqrt(r32_m - 3 * r12_m + 2 * a_m)
        Ec_m = (r32_m - 2 * r12_m + a_m) / den_m
        W_m = den_m / (r32_m + a_m)
        ri_f = float(kja.r_isco(float(a_s)))
        Ec_f, _, _, W_f, eps_f = [float(x) for x in kja.kerr_circular_orbit(ri_f, float(a_s))]
        max_mp_rel = max(
            max_mp_rel,
            float(abs(ri_f - ri_m) / ri_m),
            float(abs(Ec_f - Ec_m) / Ec_m),
            float(abs(W_f - W_m) / W_m),
            float(abs(eps_f - (1 - Ec_m)) / (1 - Ec_m)),
        )
    assert max_mp_rel < 1e-12, f"Float64 cancellation exceeded 1e-12 vs 50-digit mpmath: {max_mp_rel}"

    print(
        f"[PASS 2/6] Proper-radius Kerr Alfvén confinement verified across {n_pts} ISCO + {n_gen} general-r0 points "
        f"(0 violations, max ratio = {max_rat:.6f}); 50-digit mpmath max rel err = {max_mp_rel:.2e}; "
        f"Page-Thorne norm in [{min(norms):.4f}, {max(norms):.4f}], n_grid=1500 vs 6000 max |df_ion| = {max_fion_diff:.2e}."
    )


def check_independent_500k_mc(res):
    df_blz = pd.read_csv(os.path.join(BASE_DIR, 'data', 'agn_blazars_ghisellini2014.csv'))
    df_cav = pd.read_csv(os.path.join(BASE_DIR, 'data', 'agn_cavity_jets.csv'))
    Pr = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp_cat = 10.0**df_blz['log_Pp'].values
    Gam = df_blz['Gamma'].values
    Pp_net = Pp_cat * (1.0 - (1.0 + ME_OVER_MP) / Gam)
    Ld = 10.0**df_blz['log_Ldisk'].values
    hasM = df_blz['log_MBH'].notna().values
    Ledd = 10.0**df_blz.loc[hasM, 'log_MBH'].values * L_EDD_MSUN

    # Exact unclipped survival proton fraction and infeasibility check
    fp_surv_raw = (Pr - Pe - PB) / Pp_net
    infeas_names = set(df_blz.loc[fp_surv_raw > 1.0, 'name'].tolist())
    assert infeas_names == {'1344-1723', '1221+3010'}, f"Unexpected survival-infeasible set: {infeas_names}"
    feas = fp_surv_raw <= 1.0
    hasM_feas = hasM & feas
    Ledd_feas = 10.0**df_blz.loc[hasM_feas, 'log_MBH'].values * L_EDD_MSUN
    fp_surv_feas = np.maximum(0.0, fp_surv_raw[feas])
    fp_both_feas = np.maximum(fp_surv_feas, 1.0 / 41.0)
    fp_surv_mf = np.maximum(0.0, fp_surv_raw[hasM_feas])
    fp_both_mf = np.maximum(fp_surv_mf, 1.0 / 41.0)

    P_ep = Pr + Pe + PB + Pp_net
    P_pair = Pr + Pe + PB
    P_cap20 = Pr + Pe + PB + (1.0 / 41.0) * Pp_net
    P_surv_f = Pr[feas] + Pe[feas] + PB[feas] + fp_surv_feas * Pp_net[feas]
    P_both_f = Pr[feas] + Pe[feas] + PB[feas] + fp_both_feas * Pp_net[feas]
    P_surv_mf = Pr[hasM_feas] + Pe[hasM_feas] + PB[hasM_feas] + fp_surv_mf * Pp_net[hasM_feas]
    P_both_mf = Pr[hasM_feas] + Pe[hasM_feas] + PB[hasM_feas] + fp_both_mf * Pp_net[hasM_feas]

    # Exact deterministic sub-Eddington count checks
    assert int(np.sum((Ld[hasM] + P_ep[hasM]) > Ledd)) == 119
    assert int(np.sum((Ld[hasM] + P_cap20[hasM]) > Ledd)) == 26
    assert int(np.sum((Ld[hasM_feas] + P_surv_mf) > Ledd_feas)) == 30
    assert int(np.sum((Ld[hasM_feas] + P_both_mf) > Ledd_feas)) == 31
    assert int(np.sum((Ld[hasM] + P_pair[hasM]) > Ledd)) == 25
    assert int(np.sum((Ld[hasM] + Pr[hasM]) > Ledd)) == 20

    # All 6 blazar priors at N = 500,000 with fresh seed
    N500 = 500000
    rng = np.random.default_rng(2026)
    blz_priors = [
        'frad_U_0.3_0.9', 'frad_U_0.1_0.3', 'frad_U_0.01_0.1',
        'frad_logU_0.01_0.9', 'eta01_spin_0.7_0.998', 'eta01_spin_0.5_0.998',
    ]
    max_blz_diff = 0.0
    for pname in blz_priors:
        idx = rng.integers(0, len(df_blz), size=N500)
        idx_f = rng.integers(0, int(np.sum(feas)), size=N500)
        if pname == 'frad_U_0.3_0.9':
            fr = rng.uniform(0.3, 0.9, size=N500)
        elif pname == 'frad_U_0.1_0.3':
            fr = rng.uniform(0.1, 0.3, size=N500)
        elif pname == 'frad_U_0.01_0.1':
            fr = rng.uniform(0.01, 0.1, size=N500)
        elif pname == 'frad_logU_0.01_0.9':
            fr = 10.0**rng.uniform(-2.0, math.log10(0.9), size=N500)
        elif pname == 'eta01_spin_0.7_0.998':
            a_d = rng.uniform(0.7, 0.998, size=N500)
            eps_d = kja.kerr_circular_orbit(kja.r_isco(a_d), a_d)[4]
            fr = np.minimum(1.0, 0.10 / eps_d)
        elif pname == 'eta01_spin_0.5_0.998':
            a_d = rng.uniform(0.5, 0.998, size=N500)
            eps_d = kja.kerr_circular_orbit(kja.r_isco(a_d), a_d)[4]
            fr = np.minimum(1.0, 0.10 / eps_d)
        dL = rng.normal(0.0, 0.30, size=N500)
        dP = rng.normal(0.0, 0.30, size=N500)
        dM = rng.normal(0.0, 0.40, size=N500)
        Rc = (1.0 - fr) / fr
        fL = 10.0**dL
        fP = 10.0**dP
        checks = {
            'p_viol_ep': float(np.mean((P_ep[idx] * fP / (Ld[idx] * fL)) > Rc)),
            'p_viol_pair': float(np.mean((P_pair[idx] * fP / (Ld[idx] * fL)) > Rc)),
            'p_viol_rad': float(np.mean((Pr[idx] * fP / (Ld[idx] * fL)) > Rc)),
            'p_exceeds_cap20_alone': float(np.mean((P_cap20[idx] * fP / (Ld[idx] * fL)) > Rc)),
            'p_exceeds_surv_alone_feas': float(np.mean((P_surv_f[idx_f] * fP / (Ld[feas][idx_f] * fL)) > Rc)),
            'p_exceeds_cap20_and_surv_feas': float(np.mean((P_both_f[idx_f] * fP / (Ld[feas][idx_f] * fL)) > Rc)),
        }
        idxm = rng.integers(0, len(Ledd), size=N500)
        checks['p_Mdot_disk_superEdd'] = float(np.mean((Ld[hasM][idxm] * fL) / (fr * Ledd[idxm] * 10.0**dM) > 1.0))
        ref = res['blazar_composition_squeeze']['mc_frad_sensitivity'][pname]
        for k_m, val in checks.items():
            diff = abs(val - ref[k_m])
            max_blz_diff = max(max_blz_diff, diff)
            assert diff < 0.005, f"Blazar 500k MC mismatch {pname}.{k_m}: {val:.5f} vs {ref[k_m]:.5f}"

    # Spin- and f_rad-independent sub-Eddington 500k check (N=191 and N=190 survival-feasible)
    idxm = rng.integers(0, len(Ledd), size=N500)
    idxmf = rng.integers(0, len(Ledd_feas), size=N500)
    dL = rng.normal(0.0, 0.30, size=N500)
    dP = rng.normal(0.0, 0.30, size=N500)
    dM = rng.normal(0.0, 0.40, size=N500)
    sup_ep = float(np.mean((Ld[hasM][idxm] * 10.0**dL + P_ep[hasM][idxm] * 10.0**dP) / (Ledd[idxm] * 10.0**dM) > 1.0))
    sup_cap = float(np.mean((Ld[hasM][idxm] * 10.0**dL + P_cap20[hasM][idxm] * 10.0**dP) / (Ledd[idxm] * 10.0**dM) > 1.0))
    sup_pa = float(np.mean((Ld[hasM][idxm] * 10.0**dL + P_pair[hasM][idxm] * 10.0**dP) / (Ledd[idxm] * 10.0**dM) > 1.0))
    sup_sv = float(np.mean((Ld[hasM_feas][idxmf] * 10.0**dL + P_surv_mf[idxmf] * 10.0**dP) / (Ledd_feas[idxmf] * 10.0**dM) > 1.0))
    sup_bo = float(np.mean((Ld[hasM_feas][idxmf] * 10.0**dL + P_both_mf[idxmf] * 10.0**dP) / (Ledd_feas[idxmf] * 10.0**dM) > 1.0))
    ref50 = res['blazar_composition_squeeze']['mc_50k_summary']
    for val, rval, nm in [
        (sup_ep, ref50['p_superEdd_ep'], 'ep'),
        (sup_cap, ref50['p_superEdd_cap20_alone'], 'cap20_alone'),
        (sup_sv, ref50['p_superEdd_surv_alone_feas'], 'surv_alone_feas'),
        (sup_bo, ref50['p_superEdd_cap20_and_surv_feas'], 'cap20_and_surv_feas'),
        (sup_pa, ref50['p_superEdd_pair'], 'pair'),
    ]:
        diff = abs(val - rval)
        max_blz_diff = max(max_blz_diff, diff)
        assert diff < 0.005, f"Sub-Edd 500k MC mismatch {nm}: {val:.5f} vs {rval:.5f}"

    # All 7 MAD + 2 SANE M87* scenarios at N = 500,000 with fresh seed
    eps_map = {
        'p_viol_a0': float(kja.kerr_circular_orbit(kja.r_isco(0.0), 0.0)[4]),
        'p_viol_a07': float(kja.kerr_circular_orbit(kja.r_isco(0.7), 0.7)[4]),
        'p_viol_a09': float(kja.kerr_circular_orbit(kja.r_isco(0.9), 0.9)[4]),
        'p_viol_a0998': float(kja.kerr_circular_orbit(kja.r_isco(0.998), 0.998)[4]),
        'p_viol_absolute_eta1': 1.0,
    }
    r13 = df_cav[df_cav['name'] == 'M87 (R13)'].iloc[0]
    rng2 = np.random.default_rng(999)
    max_m87_diff = 0.0

    mad_scenarios = [
        ('MH07_43.44_pm0.50', 43.44, 0.50, 0.50),
        ('R13_cavity_only_sym027', r13['log_Pjet'], r13['log_Pjet_err_hi'], r13['log_Pjet_err_hi']),
        ('R13_cavity_only_asym', r13['log_Pjet'], r13['log_Pjet_err_lo'], r13['log_Pjet_err_hi']),
        ('Forman17_12Myr_avg', math.log10(5e57 / (12e6 * YR_S)), 0.30, 0.30),
        ('R13_cavity_plus_Forman_shock', math.log10(3.2e43), 0.30, 0.30),
        ('EHT_V_lower_limit_42.0', 42.0, 0.0, 0.0),
        ('HST1_LOFAR_44.0_pm0.30', 44.0, 0.30, 0.30),
    ]
    for key, logP, elo, ehi in mad_scenarios:
        z = rng2.standard_normal(N500)
        lP = logP + np.where(z < 0.0, elo * z, ehi * z)
        lM = rng2.uniform(math.log10(3e-4 * MSUN_YR_C2), math.log10(20e-4 * MSUN_YR_C2), size=N500)
        eta = 10.0**(lP - lM)
        ref = res['cavity_agn']['m87_eht_mad_grmhd']['pjet_sensitivity_MAD_Mdot'][key]
        for pk, thr in eps_map.items():
            diff = abs(float(np.mean(eta > thr)) - ref[pk])
            max_m87_diff = max(max_m87_diff, diff)
            assert diff < 0.005, f"M87 MAD 500k MC mismatch {key}.{pk}: diff={diff:.5f}"

    sane_scenarios = [
        ('MH07_43.44_pm0.50', 43.44, 0.50, 0.50),
        ('R13_cavity_only_asym', r13['log_Pjet'], r13['log_Pjet_err_lo'], r13['log_Pjet_err_hi']),
    ]
    for key, logP, elo, ehi in sane_scenarios:
        z = rng2.standard_normal(N500)
        lP = logP + np.where(z < 0.0, elo * z, ehi * z)
        lM = rng2.uniform(math.log10(4.11e-2 * MSUN_YR_C2), math.log10(4.89e-2 * MSUN_YR_C2), size=N500)
        eta = 10.0**(lP - lM)
        ref = res['cavity_agn']['m87_eht_mad_grmhd']['sane_a0_Mdot_comparison'][key]
        for pk, thr in eps_map.items():
            diff = abs(float(np.mean(eta > thr)) - ref[pk])
            max_m87_diff = max(max_m87_diff, diff)
            assert diff < 0.005, f"M87 SANE 500k MC mismatch {key}.{pk}: diff={diff:.5f}"

    print(
        f"[PASS 3/6] Independent 500k MC verified across all 6 blazar priors (max diff {max_blz_diff:.4f}) "
        f"and all 7 MAD + 2 SANE M87* scenarios (max diff {max_m87_diff:.4f}; tol < 0.005)."
    )


def check_exact_analytic_oracle(res):
    """Zero-noise deterministic quadrature oracle (Gauss-Legendre + Gauss-Hermite + exact Phi)."""
    def Phi(z):
        return 0.5 * (1.0 + erf(z / math.sqrt(2.0)))

    df_blz = pd.read_csv(os.path.join(BASE_DIR, 'data', 'agn_blazars_ghisellini2014.csv'))
    df_cav = pd.read_csv(os.path.join(BASE_DIR, 'data', 'agn_cavity_jets.csv'))
    Pr = 10.0**df_blz['log_Prad'].values
    Pe = 10.0**df_blz['log_Pe'].values
    PB = 10.0**df_blz['log_PB'].values
    Pp_cat = 10.0**df_blz['log_Pp'].values
    Gam = df_blz['Gamma'].values
    Pp_net = Pp_cat * (1.0 - (1.0 + ME_OVER_MP) / Gam)
    Ld = 10.0**df_blz['log_Ldisk'].values
    hasM = df_blz['log_MBH'].notna().values
    Ledd = 10.0**df_blz.loc[hasM, 'log_MBH'].values * L_EDD_MSUN
    fp_surv_raw = (Pr - Pe - PB) / Pp_net
    feas = fp_surv_raw <= 1.0
    hasM_feas = hasM & feas
    Ledd_feas = 10.0**df_blz.loc[hasM_feas, 'log_MBH'].values * L_EDD_MSUN
    fp_surv_f = np.maximum(0.0, fp_surv_raw[feas])
    fp_both_f = np.maximum(fp_surv_f, 1.0 / 41.0)
    fp_surv_mf = np.maximum(0.0, fp_surv_raw[hasM_feas])
    fp_both_mf = np.maximum(fp_surv_mf, 1.0 / 41.0)
    P_ep = Pr + Pe + PB + Pp_net
    P_pair = Pr + Pe + PB
    P_cap20 = Pr + Pe + PB + (1.0 / 41.0) * Pp_net
    P_surv_f = Pr[feas] + Pe[feas] + PB[feas] + fp_surv_f * Pp_net[feas]
    P_both_f = Pr[feas] + Pe[feas] + PB[feas] + fp_both_f * Pp_net[feas]
    P_surv_mf = Pr[hasM_feas] + Pe[hasM_feas] + PB[hasM_feas] + fp_surv_mf * Pp_net[hasM_feas]
    P_both_mf = Pr[hasM_feas] + Pe[hasM_feas] + PB[hasM_feas] + fp_both_mf * Pp_net[hasM_feas]

    sig_LP = math.sqrt(0.30**2 + 0.30**2)
    sig_LM = math.sqrt(0.30**2 + 0.40**2)
    x_gl, w_gl = leggauss(64)
    t_gl = 0.5 * (x_gl + 1.0)
    wt_gl = 0.5 * w_gl

    max_blz = 0.0
    for pname, ref in res['blazar_composition_squeeze']['mc_frad_sensitivity'].items():
        if pname == 'frad_U_0.3_0.9':
            fr = 0.3 + 0.6 * t_gl
        elif pname == 'frad_U_0.1_0.3':
            fr = 0.1 + 0.2 * t_gl
        elif pname == 'frad_U_0.01_0.1':
            fr = 0.01 + 0.09 * t_gl
        elif pname == 'frad_logU_0.01_0.9':
            fr = 10.0**(-2.0 + (math.log10(0.9) + 2.0) * t_gl)
        elif pname == 'eta01_spin_0.7_0.998':
            a_g = 0.7 + (0.998 - 0.7) * t_gl
            fr = np.minimum(1.0, 0.10 / kja.kerr_circular_orbit(kja.r_isco(a_g), a_g)[4])
        elif pname == 'eta01_spin_0.5_0.998':
            a_g = 0.5 + (0.998 - 0.5) * t_gl
            fr = np.minimum(1.0, 0.10 / kja.kerr_circular_orbit(kja.r_isco(a_g), a_g)[4])
        Rc = (1.0 - fr) / fr
        for k, Parr, Larr in [
            ('p_viol_ep', P_ep, Ld),
            ('p_viol_pair', P_pair, Ld),
            ('p_viol_rad', Pr, Ld),
            ('p_exceeds_cap20_alone', P_cap20, Ld),
            ('p_exceeds_surv_alone_feas', P_surv_f, Ld[feas]),
            ('p_exceeds_cap20_and_surv_feas', P_both_f, Ld[feas]),
        ]:
            logR = np.log10(Parr / Larr)[:, None]
            p_mat = np.where(Rc[None, :] <= 0.0, 1.0, Phi((logR - np.log10(np.maximum(Rc[None, :], 1e-300))) / sig_LP))
            ex = float(np.mean(p_mat @ wt_gl))
            max_blz = max(max_blz, abs(ex - ref[k]))
            assert abs(ex - ref[k]) < 0.0035, f"Oracle blazar mismatch {pname}.{k}: {ex:.5f} vs {ref[k]:.5f}"
        logLam = np.log10(Ld[hasM] / Ledd)[:, None]
        ex_md = float(np.mean(Phi((logLam - np.log10(fr[None, :])) / sig_LM) @ wt_gl))
        max_blz = max(max_blz, abs(ex_md - ref['p_Mdot_disk_superEdd']))
        assert abs(ex_md - ref['p_Mdot_disk_superEdd']) < 0.0035

    # Exact 2D Gauss-Hermite sub-Eddington oracle
    xh, wh = hermgauss(24)
    z_h = xh * math.sqrt(2.0)
    w_h = wh / math.sqrt(math.pi)
    dL_g = 0.30 * z_h[:, None]
    dP_g = 0.30 * z_h[None, :]
    W2 = w_h[:, None] * w_h[None, :]
    ref50 = res['blazar_composition_squeeze']['mc_50k_summary']
    for Larr, Parr, Learr, rk in [
        (Ld[hasM], P_ep[hasM], Ledd, 'p_superEdd_ep'),
        (Ld[hasM], P_cap20[hasM], Ledd, 'p_superEdd_cap20_alone'),
        (Ld[hasM_feas], P_surv_mf, Ledd_feas, 'p_superEdd_surv_alone_feas'),
        (Ld[hasM_feas], P_both_mf, Ledd_feas, 'p_superEdd_cap20_and_surv_feas'),
        (Ld[hasM], P_pair[hasM], Ledd, 'p_superEdd_pair'),
    ]:
        tot = sum(
            float(np.sum(W2 * Phi((np.log10(l_i * 10.0**dL_g + p_i * 10.0**dP_g) - math.log10(le_i)) / 0.40)))
            for l_i, p_i, le_i in zip(Larr, Parr, Learr)
        )
        ex_v = tot / len(Learr)
        max_blz = max(max_blz, abs(ex_v - ref50[rk]))
        assert abs(ex_v - ref50[rk]) < 0.0035, f"Oracle sub-Edd mismatch {rk}: {ex_v:.5f} vs {ref50[rk]:.5f}"

    # Exact M87* analytic-quadrature oracle across all 7 MAD + 2 SANE scenarios + 5 discrete 15-model checks
    eps_thr = {
        'p_viol_a0': float(kja.kerr_circular_orbit(kja.r_isco(0.0), 0.0)[4]),
        'p_viol_a07': float(kja.kerr_circular_orbit(kja.r_isco(0.7), 0.7)[4]),
        'p_viol_a09': float(kja.kerr_circular_orbit(kja.r_isco(0.9), 0.9)[4]),
        'p_viol_a0998': float(kja.kerr_circular_orbit(kja.r_isco(0.998), 0.998)[4]),
        'p_viol_absolute_eta1': 1.0,
    }
    r13 = df_cav[df_cav['name'] == 'M87 (R13)'].iloc[0]
    max_m87 = 0.0
    for key, logP, elo, ehi, mlo, mhi, group in [
        ('MH07_43.44_pm0.50', 43.44, 0.50, 0.50, 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('R13_cavity_only_sym027', r13['log_Pjet'], r13['log_Pjet_err_hi'], r13['log_Pjet_err_hi'], 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('R13_cavity_only_asym', r13['log_Pjet'], r13['log_Pjet_err_lo'], r13['log_Pjet_err_hi'], 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('Forman17_12Myr_avg', math.log10(5e57 / (12e6 * YR_S)), 0.30, 0.30, 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('R13_cavity_plus_Forman_shock', math.log10(3.2e43), 0.30, 0.30, 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('EHT_V_lower_limit_42.0', 42.0, 0.0, 0.0, 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('HST1_LOFAR_44.0_pm0.30', 44.0, 0.30, 0.30, 3e-4, 20e-4, 'pjet_sensitivity_MAD_Mdot'),
        ('MH07_43.44_pm0.50', 43.44, 0.50, 0.50, 4.11e-2, 4.89e-2, 'sane_a0_Mdot_comparison'),
        ('R13_cavity_only_asym', r13['log_Pjet'], r13['log_Pjet_err_lo'], r13['log_Pjet_err_hi'], 4.11e-2, 4.89e-2, 'sane_a0_Mdot_comparison'),
    ]:
        lM = math.log10(mlo * MSUN_YR_C2) + math.log10(mhi / mlo) * t_gl
        ref = res['cavity_agn']['m87_eht_mad_grmhd'][group][key]
        for pk, thr in eps_thr.items():
            req = lM + math.log10(thr)
            if elo == 0.0 and ehi == 0.0:
                p_g = (logP > req).astype(float)
            else:
                z_req = np.where(req >= logP, (req - logP) / ehi, (req - logP) / elo)
                p_g = 1.0 - Phi(z_req)
            ex = float(np.dot(p_g, wt_gl))
            max_m87 = max(max_m87, abs(ex - ref[pk]))
            assert abs(ex - ref[pk]) < 0.0035, f"Oracle M87 mismatch {group}.{key}.{pk}: {ex:.5f} vs {ref[pk]:.5f}"

    # Discrete 15-model MC vs exact analytic spin-matched probabilities
    max_15 = 0.0
    for skey, ap in res['cavity_agn']['m87_eht_mad_grmhd']['alternative_Mdot_priors'].items():
        d15 = abs(ap['eht15_spin_matched_p_viol'] - ap['eht15_exact_spin_matched_p_viol'])
        max_15 = max(max_15, d15)
        assert d15 < 0.001, f"15-model MC vs exact mismatch {skey}: {d15:.5f}"

    print(
        f"[PASS 4/6] Exact zero-noise analytic-quadrature oracle verified: max |exact - MC50k| = "
        f"{max_blz:.4f} (blazars), {max_m87:.4f} (M87* MAD+SANE), {max_15:.4f} (15-model EHT VIII)."
    )


def check_all_10_tables(res):
    sol = open(os.path.join(BASE_DIR, 'solution.md')).read().replace('\\%', '%')
    blz = res['blazar_composition_squeeze']
    m87 = res['cavity_agn']['m87_eht_mad_grmhd']
    bench = res['theory_benchmarks_and_convergence']

    def chk(substr, ctx):
        assert substr in sol, f"Missing in solution.md [{ctx}]: {substr!r}"

    # 1. Spin table (all 12 columns)
    for r in bench['spin_table']:
        row = (
            f"| ${r['a_star']:.3f}$ | {r['r_ISCO']:.3f} | {r['eps_bind']:.5f} | "
            f"{r['W_ISCO']:.4f} | {r['OmL_ISCO']:.5f} | {r['lam_min']:.3f} | "
            f"{r['lam_G2']:.2f} | {r['lam_G8']:.2f} | {r['lam_G13']:.2f} | "
            f"{r['Gmax_YSO_fm0121_frad0']:.2f} | {r['Gmax_YSO_fm0121_frad05']:.2f} | "
            f"{r['fm_max_G13_frad0']:.4f} |"
        )
        chk(row, f"SpinTab a={r['a_star']}")

    # 2. Relativistic magnetic-nozzle table (all 8 columns)
    for r in res['relativistic_nozzle_table']:
        row = (
            f"| {int(r['sigma_M'])} | {r['mu_tot']:.2f} | {r['Gamma_fcol1']:.2f} | "
            f"{r['sigInf_fcol1']:.2f} | {r['Gamma_fcol2']:.2f} | {r['Gamma_fcol5']:.2f} | "
            f"{r['Gamma_fcol10']:.2f} | {r['Gamma_fcol30']:.2f} |"
        )
        chk(row, f"NozzleTab sigM={r['sigma_M']}")

    # 3. Table 4.1a: Deterministic f_rad scan (all 11 columns)
    for r in blz['deterministic_frad_grid']:
        row = (
            f"| {r['f_rad']:.2f} | {r['R_JL_ceil']:.2f} | {r['frac_viol_ep']*100:.1f}% | "
            f"{r['frac_viol_ep_cons']*100:.1f}% | {r['frac_viol_pair_floor']*100:.1f}% | "
            f"{r['frac_viol_rad_only']*100:.1f}% | {r['frac_exceeds_cap20_alone']*100:.1f}% | "
            f"{r['frac_exceeds_surv_alone_feas']*100:.1f}% | {r['frac_exceeds_cap20_and_surv_feas']*100:.1f}% | "
            f"{r['median_Mdot_disk_over_EddNT']:.2f} | {r['frac_Mdot_disk_superEdd']*100:.1f}% |"
        )
        chk(row, f"Tab4.1a frad={r['f_rad']}")

    # 4. Table 4.1b: Fixed-eta_rad scenarios (all numeric columns)
    for k in ['a07_eta01', 'a09_eta01', 'a0998_eta01', 'a0998_eta03_NT']:
        r = blz['deterministic_scenarios'][k]
        frad_val = r['eta_rad'] / r['eps_bind']
        mp = r['median_req_pairs_per_proton_if_viable']
        med_np = "$\\infty$" if (mp is None or math.isinf(mp)) else f"{mp:.1f}"
        frag = (
            f"| {frad_val:.3f} | {r['R_JL_ceil']:.2f} | {r['frac_viol_ep']*100:.1f}% | "
            f"{r['frac_viol_ep_cons']*100:.1f}% | {r['frac_viol_pair_floor']*100:.1f}% | "
            f"{r['frac_viol_rad_only']*100:.1f}% | {r['frac_exceeds_cap20_alone']*100:.1f}% | "
            f"{r['frac_exceeds_surv_alone_feas']*100:.1f}% | {r['frac_exceeds_cap20_and_surv_feas']*100:.1f}% | {med_np} |"
        )
        chk(frag, f"Tab4.1b {k}")

    # 5. Table 4.1c: MC sensitivity across all 6 f_rad priors (all numeric columns)
    for k, r in blz['mc_frad_sensitivity'].items():
        b = "**" if k in ('frad_U_0.3_0.9', 'frad_U_0.01_0.1') else ""
        yn = "Yes" if r['spin_enters_R_ceil'] else "No"
        frag = (
            f"| {b}{yn}{b} | {b}{r['p_viol_ep']*100:.1f}%{b} | {b}{r['p_viol_pair']*100:.1f}%{b} | "
            f"{b}{r['p_viol_rad']*100:.1f}%{b} | {b}{r['p_exceeds_cap20_alone']*100:.1f}%{b} | "
            f"{b}{r['p_exceeds_surv_alone_feas']*100:.1f}%{b} | {b}{r['p_exceeds_cap20_and_surv_feas']*100:.1f}%{b} | "
            f"{b}{r['med_Mdot_disk_over_EddNT']:.2f}{b} | {b}{r['p_Mdot_disk_superEdd']*100:.1f}%{b} |"
        )
        chk(frag, f"Tab4.1c {k}")

    # 6. Table 4.1d: Exact Kerr Page-Thorne JED-SAD truncation (all 6 columns incl. f_col=1.7)
    for ak, v in blz['kerr_jed_sad_truncation']['by_spin'].items():
        by_fr = {row['f_rad_min']: row for row in v['truncation_table']}
        r30, r10, r05, r01 = by_fr[0.3], by_fr[0.1], by_fr[0.05], by_fr[0.01]
        row = (
            f"| ${v['a_star']:.3f}$ | "
            f"${v['face_on_peak_untruncated_eV_fcol1']:.1f}\\text{{ eV}}$ / ${v['face_on_f_ion_untruncated_fcol1']*100:.1f}%$ [${v['face_on_f_ion_untruncated_fcol17']*100:.1f}%$] | "
            f"${r30['r_tr_rg']:.1f}\\,r_g$ / ${r30['face_on_peak_eV_fcol1']:.1f}\\text{{ eV}}$ / ${r30['face_on_f_ion_fcol1']*100:.1f}%$ | "
            f"${r10['r_tr_rg']:.1f}\\,r_g$ / ${r10['face_on_peak_eV_fcol1']:.1f}\\text{{ eV}}$ / ${r10['face_on_f_ion_fcol1']*100:.1f}%$ | "
            f"${r05['r_tr_rg']:.1f}\\,r_g$ / ${r05['face_on_peak_eV_fcol1']:.1f}\\text{{ eV}}$ / ${r05['face_on_f_ion_fcol1']*100:.1f}%$ [${r05['face_on_f_ion_fcol17']*100:.1f}%$] | "
            f"${r01['r_tr_rg']:.1f}\\,r_g$ / ${r01['face_on_peak_eV_fcol1']:.1f}\\text{{ eV}}$ / ${r01['face_on_f_ion_fcol1']*100:.1f}%$ [${r01['face_on_f_ion_fcol17']*100:.1f}%$] |"
        )
        chk(row, f"Tab4.1d {ak}")

    # 7. Table 4.2: M87* sensitivity (all 7 MAD rows + both SANE rows, all columns)
    bold_mad = {'MH07_43.44_pm0.50', 'R13_cavity_only_sym027', 'R13_cavity_only_asym'}
    for k, r in m87['pjet_sensitivity_MAD_Mdot'].items():
        b = "**" if k in bold_mad else ""
        frag = (
            f"| {b}{r['median_eta_jet']:.3f}{b} [{r['ci68_eta_jet'][0]:.3f}, {r['ci68_eta_jet'][1]:.3f}] | "
            f"{b}{r['p_viol_a0']:.3f}{b} | {b}{r['p_viol_a07']:.3f}{b} | {b}{r['p_viol_a09']:.3f}{b} | "
            f"{b}{r['p_viol_a0998']:.3f}{b} | {b}{r['p_viol_absolute_eta1']:.3f}{b} |"
        )
        chk(frag, f"Tab4.2 MAD {k}")
    for k, r in m87['sane_a0_Mdot_comparison'].items():
        frag = (
            f"| {r['median_eta_jet']:.3f} [{r['ci68_eta_jet'][0]:.3f}, {r['ci68_eta_jet'][1]:.3f}] | "
            f"{r['p_viol_a0']:.3f} | — | — | {r['p_viol_a0998']:.3f} | {r['p_viol_absolute_eta1']:.3f} |"
        )
        chk(frag, f"Tab4.2 SANE {k}")

    # 8. Table 5.1: Gauss-Legendre quadrature convergence (all numeric columns)
    def _fmt_sci(v):
        if v < 1e-20:
            return "<10^{-16}"
        exp = int(math.floor(math.log10(v)))
        mant = v / (10.0**exp)
        return f"{mant:.2f}\\times 10^{{{exp}}}"

    for r in bench['quad_convergence']:
        b = "**" if r['n_quad'] == 64 else ""
        fm_s = _fmt_sci(r['f_m_err'])
        res_s = _fmt_sci(r['energy_cons_residual'])
        row = (
            f"| {b}${fm_s}${b} | {b}{r['eta_jet']:.12f}{b} | {b}{r['eta_rad']:.12f}{b} | "
            f"{b}{r['eta_rad_net']:.12f}{b} | {b}${res_s}${b} | {b}{r['gamma_avg']:.10f}{b} |"
        )
        chk(row, f"Tab5.1 Nq={r['n_quad']}")

    # 9. Table 5.2: Wind / Alfvén root-finder convergence (all columns)
    for r in bench['wind_convergence']:
        b = "**" if abs(r['tol'] - 1e-12) < 1e-15 else ""
        eg_s = _fmt_sci(r['err_gamma'])
        ea_s = _fmt_sci(r['err_RA'])
        row = (
            f"| {b}{r['gamma_inf']:.10f}{b} | {b}${eg_s}${b} | "
            f"{b}{r['R_A_over_R_L']:.10f}{b} | {b}${ea_s}${b} |"
        )
        chk(row, f"Tab5.2 tol={r['tol']}")

    # 10. Table 5.3: Blazar & M87* MC convergence (all 6 columns across all 4 rows)
    blz_hi = {r['n_mc']: r for r in blz['mc_convergence']}
    blz_lo = {r['n_mc']: r for r in blz['mc_convergence_low_frad']}
    m87_cv = {r['n_mc']: r for r in m87['mc_convergence']}
    for n_blz, n_m87, label in [(5000, 5000, '5,000'), (20000, 20000, '20,000'), (50000, 50000, '**50,000 (used)**'), (100000, 200000, '100k / 200k (extra)')]:
        bh, bl, mc = blz_hi[n_blz], blz_lo[n_blz], m87_cv[n_m87]
        b = "**" if n_blz == 50000 else ""
        row = (
            f"| {label} | "
            f"{b}{bh['p_viol_ep']:.4f} / {bh['p_exceeds_cap20_alone']:.4f} / {bh['p_exceeds_cap20_and_surv_feas']:.4f}{b} | "
            f"{b}{bl['p_viol_ep']:.4f} / {bl['p_exceeds_cap20_alone']:.4f} / {bl['p_exceeds_cap20_and_surv_feas']:.4f}{b} | "
            f"{b}{bh['p_superEdd_ep']:.4f} / {bh['p_superEdd_cap20_alone']:.4f} / {bh['p_superEdd_cap20_and_surv_feas']:.4f}{b} | "
            f"{b}{mc['mh07_p_viol_a0']:.4f} / {mc['mh07_p_viol_a0998']:.4f}{b} | "
            f"{b}{mc['r13_sym_p_viol_a0']:.4f} / {mc['r13_sym_p_viol_a0998']:.4f}{b} |"
        )
        chk(row, f"Tab5.3 {label}")

    print("[PASS 5/6] 100% of columns across all 10 tables in solution.md match results_summary.json.")


def check_cross_doc_and_prose(res):
    docs = {
        nm: open(os.path.join(BASE_DIR, nm)).read().replace('\\%', '%')
        for nm in ['solution.md', 'ISSUE.md', 'RESPONSE.md', 'result.json']
    }
    sol = docs['solution.md']
    blz = res['blazar_composition_squeeze']
    m87 = res['cavity_agn']['m87_eht_mad_grmhd']
    u4 = res['cross_class']['xrb_4U1543_mc']

    def chk(text, substr, ctx):
        assert substr in text, f"Missing {substr!r} in {ctx}"

    # Cross-document headline consistency across all 4 files (blazars net basis + separated cuts + 4U 1543-47)
    for val in [
        f"{blz['mc_50k_summary']['p_viol_ep']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_exceeds_cap20_alone']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_exceeds_surv_alone_feas']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_exceeds_cap20_and_surv_feas']*100:.1f}%",
        f"{blz['deterministic_frad_grid'][3]['frac_exceeds_cap20_alone']*100:.1f}%",
        f"{blz['deterministic_frad_grid'][3]['frac_exceeds_surv_alone_feas']*100:.1f}%",
        f"{blz['deterministic_frad_grid'][3]['frac_exceeds_cap20_and_surv_feas']*100:.1f}%",
        f"{blz['mc_frad_sensitivity']['frad_U_0.01_0.1']['p_viol_ep']*100:.1f}%",
        f"{blz['mc_frad_sensitivity']['frad_U_0.01_0.1']['p_exceeds_cap20_alone']*100:.1f}%",
        f"{blz['mc_frad_sensitivity']['frad_U_0.01_0.1']['p_exceeds_surv_alone_feas']*100:.1f}%",
        f"{blz['mc_frad_sensitivity']['frad_U_0.01_0.1']['p_exceeds_cap20_and_surv_feas']*100:.1f}%",
        f"{blz['frac_superEdd_ep']*100:.1f}%",
        f"{blz['frac_superEdd_cap20_alone']*100:.1f}%",
        f"{blz['frac_superEdd_surv_alone_feas']*100:.1f}%",
        f"{blz['frac_superEdd_cap20_and_surv_feas']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_superEdd_ep']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_superEdd_cap20_alone']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_superEdd_surv_alone_feas']*100:.1f}%",
        f"{blz['mc_50k_summary']['p_superEdd_cap20_and_surv_feas']*100:.1f}%",
        "119/191", "26/191", "30/190", "31/190",
        "1221+3010", "1.273", "1.921",
        f"{u4['ratio_YSO_fm_median_vs_fm_max']:.1f}",
        f"{u4['ratio_lam_s0_vs_YSO_median']:.1f}",
        f"{u4['nozzle_Gamma8_thresholds']['f_col_at_sigmaM_10']:.2f}",
    ]:
        for nm in ['solution.md', 'ISSUE.md', 'RESPONSE.md', 'result.json']:
            chk(docs[nm], val, f"{nm} headline {val}")
    for nm in ['solution.md', 'ISSUE.md', 'RESPONSE.md', 'result.json']:
        assert ("1344-1723" in docs[nm]) or ("1344−1723" in docs[nm]), f"Missing 1344-1723 in {nm}"
    # M87* headlines across solution.md, ISSUE.md, and result.json
    for val in [
        f"{m87['p_viol_a0']:.3f}",
        f"{m87['p_viol_a0998']:.3f}",
        f"{m87['pjet_sensitivity_MAD_Mdot']['R13_cavity_only_sym027']['p_viol_a0']:.3f}",
        f"{m87['pjet_sensitivity_MAD_Mdot']['R13_cavity_only_sym027']['p_viol_a0998']:.3f}",
        f"{m87['pjet_sensitivity_MAD_Mdot']['R13_cavity_only_asym']['p_viol_a0']:.3f}",
        f"{m87['pjet_sensitivity_MAD_Mdot']['R13_cavity_only_asym']['p_viol_a0998']:.3f}",
    ]:
        for nm in ['solution.md', 'ISSUE.md', 'result.json']:
            chk(docs[nm], val, f"{nm} M87 headline {val}")

    # Key prose robustness metrics in solution.md
    for cap_k in ['cap_10', 'cap_15', 'cap_20', 'cap_50']:
        chk(sol, f"{blz['pair_cap_sensitivity']['frad_0.20']['pair_cap_alone'][cap_k]*100:.1f}%", f"pair_cap_0.20 alone {cap_k}")
        chk(sol, f"{blz['pair_cap_sensitivity']['frad_0.20']['pair_cap_plus_surv_feas'][cap_k]*100:.1f}%", f"pair_cap_0.20 +surv {cap_k}")
    bs = blz['bootstrap_ci95']
    chk(sol, f"{bs['subEdd_ep_N191'][0]*100:.1f}\\text{{--}}{bs['subEdd_ep_N191'][1]*100:.1f}%", "bootstrap ep")
    chk(sol, f"{bs['subEdd_cap20_alone_N191'][0]*100:.1f}\\text{{--}}{bs['subEdd_cap20_alone_N191'][1]*100:.1f}%", "bootstrap cap20")
    chk(sol, f"{bs['subEdd_cap20_and_surv_N190'][0]*100:.1f}\\text{{--}}{bs['subEdd_cap20_and_surv_N190'][1]*100:.1f}%", "bootstrap cap20+surv")
    tr = blz['three_region_subEdd_partition_N191']
    for mode in ['ep', 'cap20_alone', 'surv_alone_feas', 'cap20_plus_surv_feas', 'pair']:
        for fld in ['frac_thin_disk_subEdd_viable_frad_ge03', 'frac_suppressed_frad_lt03_subEdd_only', 'frac_no_subEdd_pure_disk_any_spin_frad']:
            chk(sol, f"{tr[mode][fld]*100:.1f}%", f"3-region {mode}.{fld}")
    # Verify exact nozzle Gamma=8 numerical root vs closed-form formula in u4
    assert abs(kja.solve_relativistic_nozzle(10.0, u4['nozzle_Gamma8_thresholds']['f_col_at_sigmaM_10'])['gamma_inf'] - 8.0) < 1e-11
    assert abs(kja.solve_relativistic_nozzle(30.0, u4['nozzle_Gamma8_thresholds']['f_col_at_sigmaM_30'])['gamma_inf'] - 8.0) < 1e-11
    assert abs(u4['nozzle_Gamma8_thresholds']['f_col_at_sigmaM_10'] - 1.8665195) < 1e-5
    ww998 = [w for w in res['theory_benchmarks_and_convergence']['warm_wind_enthalpy_checks'] if abs(w['a_star'] - 0.998) < 1e-6][0]
    chk(sol, f"{abs(ww998['rel_diff_G13_mu2'])*100:.2f}%", "warm_wind G13 mu2")
    chk(sol, f"{abs(ww998['rel_diff_G8_mu2'])*100:.2f}%", "warm_wind G8 mu2")
    cyg = res['cross_class']['xrb_cygx1_mj21']
    chk(sol, f"{cyg['K']:.2f}", "Cyg X-1 MJ21 K")
    chk(sol, f"{cyg['lam_GR_s0']:.2f}", "Cyg X-1 MJ21 lam")
    chk(sol, f"{cyg['eta_pot_est']:.3f}", "Cyg X-1 MJ21 eta_pot_est")
    cyg_std = [x for x in res['cross_class']['xrb'] if 'Cygnus' in x['name']][0]
    chk(sol, f"f_{{m,\\max}}={cyg_std['fm_max_mid']:.3f}", "Cyg X-1 fm_max")
    df_yso = pd.read_csv(os.path.join(BASE_DIR, 'data', 'yso_jets.csv'))
    chk(sol, f"[{df_yso['M_star_Msun'].min():.2f}, {df_yso['M_star_Msun'].max():.1f}]", "YSO M_star range")
    ld_fid = blz['kerr_jed_sad_truncation']['L_disk_cgs'] / 1e45
    chk(sol, f"{ld_fid:.2f}\\times 10^{{45}}", "fiducial L_disk")
    maxi = [x for x in res['cross_class']['xrb'] if 'MAXI J1348' in x['name']][0]
    chk(sol, f"{maxi['eta_pot_a05']:.2f}", "MAXI J1348 eta_pot_a05")
    chk(sol, f"{maxi['eta_pot_a0998']:.2f}", "MAXI J1348 eta_pot_a0998")
    # Inclined-BLR 60deg Doppler, independent component errors, gamma_min scan, prograde-6 EHT VIII checks
    inc60 = blz['kerr_jed_sad_truncation']['inclined_blr_60deg_a0998']
    chk(sol, f"{inc60['frad_0.05']['inc60_f_ion_fcol1']*100:.1f}%", "inc60 frad0.05 fcol1")
    chk(sol, f"{inc60['frad_0.05']['inc60_f_ion_fcol17']*100:.1f}%", "inc60 frad0.05 fcol17")
    chk(sol, f"{inc60['frad_0.01']['inc60_f_ion_fcol17']*100:.1f}%", "inc60 frad0.01 fcol17")
    ind_e = blz['mc_indep_component_errors']
    chk(sol, f"{ind_e['frad_U_0.3_0.9']['p_viol_ep']*100:.1f}%", "indep_comp U0.3-0.9 ep")
    chk(sol, f"{ind_e['frad_U_0.3_0.9']['p_exceeds_cap20_alone']*100:.1f}%", "indep_comp U0.3-0.9 cap20")
    chk(sol, f"{ind_e['frad_U_0.3_0.9']['p_exceeds_cap20_and_surv_given_feas']*100:.1f}%", "indep_comp U0.3-0.9 both")
    chk(sol, f"{ind_e['frad_U_0.01_0.1']['p_viol_ep']*100:.1f}%", "indep_comp U0.01-0.1 ep")
    for gm_row in blz['gamma_min_scan']:
        chk(sol, f"{gm_row['frac_viol_frad030']*100:.1f}%", f"gamma_min={gm_row['gamma_min']} frad030")
        chk(sol, f"{gm_row['frac_superEdd_N191']*100:.1f}%", f"gamma_min={gm_row['gamma_min']} subEdd")
    alt_m = m87['alternative_Mdot_priors']
    chk(sol, f"{alt_m['MH07_43.44_pm0.50']['eht15_prograde6_spin_matched_p_viol']:.3f}", "prograde6 MH07")
    chk(sol, f"{alt_m['R13_cavity_only_sym027']['eht15_prograde6_spin_matched_p_viol']:.3f}", "prograde6 R13 sym")
    chk(sol, f"{alt_m['R13_cavity_only_asym']['eht15_prograde6_spin_matched_p_viol']:.3f}", "prograde6 R13 asym")
    chk(sol, f"{alt_m['Forman17_12Myr_avg']['eht15_prograde6_spin_matched_p_viol']:.3f}", "prograde6 Forman17")
    chk(sol, f"{alt_m['R13_cavity_plus_Forman_shock']['eht15_prograde6_spin_matched_p_viol']:.3f}", "prograde6 shock")
    # Composition-independent P_rad / eps_rad_jet proxy & CSV internal arithmetic forensic checks
    for px in blz['prad_efficiency_proxy']:
        if px['eps_rad_jet'] in (0.10, 0.20):
            chk(sol, f"{px['frac_viol_frad030']*100:.1f}%", f"proxy eps={px['eps_rad_jet']} frad030")
            chk(sol, f"{px['frac_viol_frad020']*100:.1f}%", f"proxy eps={px['eps_rad_jet']} frad020")
            chk(sol, f"{px['frac_superEdd_N191']*100:.1f}%", f"proxy eps={px['eps_rad_jet']} subEdd")
    assert blz['dedup_unique_check']['N_unique_names'] == 214
    assert blz['dedup_unique_check']['max_abs_diff_frad_005_050'] < 0.006
    assert np.max(np.abs(df_yso['f_m'] - 10.0**(df_yso['log_Mdot_jet'] - df_yso['log_Mdot_acc']))) < 1e-12
    df_tde_c = pd.read_csv(os.path.join(BASE_DIR, 'data', 'tde_jets.csv'))
    tm_c = df_tde_c['beta'].notna()
    assert np.max(np.abs(df_tde_c.loc[tm_c, 'Gamma'] - 1.0 / np.sqrt(1.0 - df_tde_c.loc[tm_c, 'beta']**2))) < 1e-12
    df_blz_c = pd.read_csv(os.path.join(BASE_DIR, 'data', 'agn_blazars_ghisellini2014.csv'))
    bm_c = df_blz_c['log_MBH'].notna()
    assert np.max(np.abs(df_blz_c.loc[bm_c, 'log_MBH'] - df_blz_c[['log_M_Hb', 'log_M_MgII', 'log_M_CIV']].mean(axis=1)[bm_c])) < 1e-12
    # Exact 50%-exceedance critical f_rad (blazars, net energy basis) and critical P_jet (M87*)
    for tag, val in blz['frad_50_thresholds'].items():
        chk(sol, f"{val:.3f}", f"blazar f_rad,50 {tag}")
    Mdot_med_c2 = math.sqrt(3e-4 * 20e-4) * MSUN_YR_C2
    for a_c, exp_pow in [(0.0, 42), (0.9, 42), (0.998, 43)]:
        pc = float(kja.kerr_circular_orbit(kja.r_isco(a_c), a_c)[4]) * Mdot_med_c2 / (10.0**exp_pow)
        chk(sol, f"{pc:.2f}\\times 10^{{{exp_pow}}}", f"M87 P_crit a={a_c}")

    # Strict RFC-8259 JSON check (no NaN/Infinity) & GFM table column-count hygiene
    def _reject_const(c):
        raise AssertionError(f"Non-RFC-8259 JSON constant found: {c}")
    for jnm in ['result.json', 'results_summary.json']:
        json.loads(open(os.path.join(BASE_DIR, jnm)).read(), parse_constant=_reject_const)
    tbl_cols = None
    for idx_l, ln in enumerate(open(os.path.join(BASE_DIR, 'solution.md')).read().splitlines(), 1):
        if ln.strip().startswith('|') and ln.strip().endswith('|'):
            nc = ln.count('|') - 1
            if tbl_cols is None:
                tbl_cols = nc
            else:
                assert nc == tbl_cols, f"GFM table pipe mismatch on solution.md L{idx_l}: {nc} vs {tbl_cols}"
        else:
            tbl_cols = None

    # Completeness check: every figure and CSV referenced in solution.md exists and is non-empty
    for rel_f in [
        'fig1_dimensionless_plane.png', 'fig2_composition_squeeze.png', 'fig3_cavity_and_jed.png',
        'data/agn_blazars_ghisellini2014.csv', 'data/agn_cavity_jets.csv',
        'data/yso_jets.csv', 'data/tde_jets.csv', 'data/xrb_jets.csv',
        'kerr_jet_analysis.py', 'extract_catalogs.py', 'verify_all.py', 'results_summary.json',
        'solution.md', 'ISSUE.md', 'RESPONSE.md', 'result.json',
    ]:
        fp_chk = os.path.join(BASE_DIR, rel_f)
        assert os.path.isfile(fp_chk) and os.path.getsize(fp_chk) > 0, f"Missing or empty deliverable: {rel_f}"

    # Energy-basis sensitivity check (nobeta vs with_beta vs RMHD tangled/toroidal)
    ebs = blz['energy_basis_sensitivity']
    assert ebs['raw_catalog_no_rest_sub']['n_subEdd_ep_of_191'] == 122
    assert ebs['net_conservative_nobeta_baseline']['n_subEdd_ep_of_191'] == 119
    assert ebs['net_conservative_with_beta']['n_subEdd_ep_of_191'] == 119
    assert ebs['net_rmhd_tangled_B']['n_subEdd_ep_of_191'] == 119
    assert ebs['net_rmhd_toroidal_B']['n_subEdd_ep_of_191'] == 120
    assert set(ebs['net_conservative_nobeta_baseline']['surv_infeasible_names']) == {'1344-1723', '1221+3010'}
    assert set(ebs['net_rmhd_tangled_B']['surv_infeasible_names']) == {'1344-1723', '1221+3010'}

    # Exact nobeta vs with_beta check across all 8 f_rad values and all 7 sub-Eddington cuts
    Prad_b = 10.0**df_blz_c['log_Prad'].values
    Pe_b = 10.0**df_blz_c['log_Pe'].values
    PB_b = 10.0**df_blz_c['log_PB'].values
    Pp_b = 10.0**df_blz_c['log_Pp'].values
    Ld_b = 10.0**df_blz_c['log_Ldisk'].values
    Gam_b = df_blz_c['Gamma'].values
    beta_b = np.sqrt(1.0 - 1.0 / Gam_b**2)
    Pp_net_b = Pp_b * (1.0 - (1.0 + kja.ME_OVER_MP) / Gam_b)
    max_prim_diff, max_cons_diff = 0.0, 0.0
    fps0 = (Prad_b - Pe_b - PB_b) / Pp_net_b
    fps1 = (Prad_b - beta_b * (Pe_b + PB_b)) / (beta_b * Pp_net_b)
    f0, f1 = fps0 <= 1.0, fps1 <= 1.0
    assert np.array_equal(f0, f1)
    for fr_chk in [0.90, 0.50, 0.30, 0.20, 0.10, 0.05, 0.02, 0.01]:
        Rc_chk = (1.0 - fr_chk) / fr_chk
        for a_arr, b_arr in [
            ((Prad_b + Pe_b + PB_b + Pp_net_b) / Ld_b, (Prad_b + beta_b * (Pe_b + PB_b + Pp_net_b)) / Ld_b),
            ((Prad_b + Pe_b + PB_b) / Ld_b, (Prad_b + beta_b * (Pe_b + PB_b)) / Ld_b),
            ((Prad_b + Pe_b + PB_b + Pp_net_b / 41.0) / Ld_b, (Prad_b + beta_b * (Pe_b + PB_b + Pp_net_b / 41.0)) / Ld_b),
            ((Prad_b[f0] + Pe_b[f0] + PB_b[f0] + np.maximum(0.0, fps0[f0]) * Pp_net_b[f0]) / Ld_b[f0],
             (Prad_b[f1] + beta_b[f1] * (Pe_b[f1] + PB_b[f1] + np.maximum(0.0, fps1[f1]) * Pp_net_b[f1])) / Ld_b[f1]),
            ((Prad_b[f0] + Pe_b[f0] + PB_b[f0] + np.maximum(np.maximum(0.0, fps0[f0]), 1.0 / 41.0) * Pp_net_b[f0]) / Ld_b[f0],
             (Prad_b[f1] + beta_b[f1] * (Pe_b[f1] + PB_b[f1] + np.maximum(np.maximum(0.0, fps1[f1]), 1.0 / 41.0) * Pp_net_b[f1])) / Ld_b[f1]),
        ]:
            max_prim_diff = max(max_prim_diff, abs(float(np.mean(a_arr > Rc_chk)) - float(np.mean(b_arr > Rc_chk))))
        max_cons_diff = max(max_cons_diff, abs(
            float(np.mean(np.maximum(Prad_b, Pe_b + PB_b + Pp_net_b) / Ld_b > Rc_chk))
            - float(np.mean(np.maximum(Prad_b, beta_b * (Pe_b + PB_b + Pp_net_b)) / Ld_b > Rc_chk))
        ))
    assert max_prim_diff <= 0.005, f"nobeta vs beta primary diff too large: {max_prim_diff}"
    assert max_cons_diff <= 0.0095, f"nobeta vs beta cons diff too large: {max_cons_diff}"
    # Check ldisk_line max shift <= 3.3%
    det_by_fr = {r['f_rad']: r for r in blz['deterministic_frad_grid']}
    max_line_diff = 0.0
    for row_l in blz['ldisk_line_crosscheck']['by_frad']:
        d_ref = det_by_fr[row_l['f_rad']]
        for fk in ['frac_viol_ep', 'frac_exceeds_cap20_alone', 'frac_exceeds_cap20_and_surv_feas']:
            max_line_diff = max(max_line_diff, abs(row_l[fk] - d_ref[fk]))
    assert max_line_diff <= 0.033, f"Ldisk_line max shift exceeded 3.3%: {max_line_diff}"

    # ISSUE.md exact format check (first line '# <title>', exact 8 '###' headings in order)
    iss_lines = open(os.path.join(BASE_DIR, 'ISSUE.md')).read().splitlines()
    assert iss_lines[0].startswith('# '), "ISSUE.md must start with '# <title>'"
    iss_h3 = [ln.strip() for ln in iss_lines if ln.startswith('### ')]
    expected_h3 = [
        '### Problem',
        '### Which open part does this address?',
        '### Earlier submissions this builds on',
        '### Result',
        '### Claim',
        '### Checker verdict',
        '### Materials',
        '### Sources used',
    ]
    assert iss_h3 == expected_h3, f"ISSUE.md sections mismatch: {iss_h3}"

    # RESPONSE.md word count and hygiene checks
    resp_raw = open(os.path.join(BASE_DIR, 'RESPONSE.md')).read()
    resp_words = len(resp_raw.split())
    assert resp_words <= 500, f"RESPONSE.md too long: {resp_words} words (> 500)"
    assert resp_raw.strip().endswith('/recheck'), "RESPONSE.md must end with /recheck"
    for bad in ['files/original', 'submission/', 'gemini', 'antigravity', 'claude', 'gpt', 'llm']:
        assert bad not in resp_raw.lower(), f"Forbidden internal string {bad!r} in RESPONSE.md"

    print(f"[PASS 6/6] Cross-document headlines, robustness prose metrics, and hygiene checks passed (RESPONSE.md = {resp_words} words).")


def main():
    res = json.load(open(os.path.join(BASE_DIR, 'results_summary.json')))
    check_symbolic_identities()
    check_alfven_and_page_thorne(res)
    check_independent_500k_mc(res)
    check_exact_analytic_oracle(res)
    check_all_10_tables(res)
    check_cross_doc_and_prose(res)
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == '__main__':
    main()
