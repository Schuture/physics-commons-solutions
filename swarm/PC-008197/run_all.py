#!/usr/bin/env python3
"""
Master reproduction script for PC-008197:
Pairing and nearly linear resistivity in strained bilayer nickelate films.

Single-command end-to-end execution (~4 min on 1 CPU core, < 1 GB RAM):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_all.py

Runs 7 self-contained computational & verification modules:
  0. Analytical & numerical limiting-case verification suite (10 tests).
  1. Single-channel isotropic Eliashberg + Ziman-Holstein benchmark (fixed-spectrum coupling invariance & scale separation).
  2. Dataset A: Over-oxidation sweep (Zhou et al. 2512.04708; Liu et al. 2603.12196) + ablations.
  3. Dataset B: NAO vs SLAO gamma-Lifshitz decoupling at fixed delta_O=0 (Wang et al. 2608.01295), including the single-change ezs-only control (B0b).
  4. Dataset C: Hydrostatic pressure 0->20 GPa at fixed ezs=-0.165 eV (incl. 59 T FL) vs Ln substitution (Osada et al. 2608.17745).
  5. Decoupled controls: pure impurity pair breaking (Gamma_imp, eta_inter) & pure MIR saturation.
  6. 3-level convergence study (Coarse -> Production -> +1 Finer Grid Beyond Production)
     at both SLAO-optimal and NAO-incipient state points.

Outputs:
  summary_results.json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import bilayer_engine as be
import isotropic_benchmark as iso
import limiting_tests as lt

# =============================================================================
# UNIFIED FIXED MICROSCOPIC PARAMETERS (anchored to DFT+DMFT, RIXS, ARPES)
# =============================================================================
# Tight-binding baseline: Hu et al. (2503.17223, Table 3 Half-UC film on SLAO)
# DMFT orbital renormalization baseline: Jiang et al. (2512.00301, Table 1)
# Interlayer dimerization protection Z_perp = 0.65 (keeps upper antibonding dz2 > +200 meV above EF)
Z_PERP = 0.65
U_RPA = 0.482        # eV: fixed intra-orbital Kanamori RPA interaction (renormalized basis)
JH_RAT = 0.176       # J_H / U = 0.6 / 3.4 (Jiang et al. 2512.00301)
JPZ_RAT = 0.20       # J_perp^z / U_RPA (~0.096 eV bare interlayer superexchange at tpz=-0.503 eV)
TPZ_REF = -0.503     # eV: reference ambient SLAO interlayer dz2 hopping (Hu et al. 2503.17223 Table 3)
W_PM = 0.068         # eV: RIXS paramagnon energy (Zhang et al. 2604.14701: ~70 meV)
GAMMA_PM = 0.042     # eV: RIXS paramagnon damping (Chen et al. 2604.21899: ~40 meV)
G_PM_BASE = 1.48     # sqrt(eV): Hund-locked composite-spin (S=1) interlayer paramagnon amplitude at TPZ_REF
C_AFM = 0.45         # short-range AFM form factor modulation (BZ mean = 1)
ALPHA_CAP = 0.955    # 2D Mermin-Wagner / Moriya denominator guard (keeps U, JH, Jpz strictly fixed)
T_CHI_REAL_K = 75.0  # K: representative normal-state temperature for real-frequency chi0_R(q, w)

T_LIST = np.array([
    10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 48.0,
    56.0, 60.0, 65.0, 70.0, 75.0, 80.0, 88.0, 96.0,
    106.0, 118.0, 120.0, 134.0, 150.0, 166.0, 182.0, 200.0
], dtype=np.float64)

_CHI0_REAL_CACHE = {}


def evaluate_state(label, ezs=-0.165, tpz=TPZ_REF, tinp=1.00, dO=0.0,
                   Zx=0.45, Zz=0.28, g_pm_override=None, gx=0.010, gz=0.032,
                   eta_i=0.60, rsat=0.78, check_dwave=False,
                   Nq=24, Nk_fine=48, Nk_tr=144, nf_base=12, w_mode="fast",
                   eta_r=0.005, T_grid=(38.0, 62.0, 92.0)):
    """
    Evaluate full microscopic Eliashberg + real-frequency multiband transport at one state point.
    Uses universal Anderson superexchange scaling with interlayer hopping tpz:
      Jpz(tpz)  = JPZ_RAT * U_RPA * (tpz / TPZ_REF)^2
      g_pm(tpz) = G_PM_BASE * |tpz / TPZ_REF|  (so g_pm^2 scales as tpz^2, identical to Jpz!)
    """
    n_t = 3.0 - 2.0 * dO
    b_q = be.build_hamiltonian(Nq, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                               ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                               Zx_bare=Zx, Zz_bare=Zz, Z_perp=Z_PERP)
    b_f = be.build_hamiltonian(Nk_fine, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                               ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                               Zx_bare=Zx, Zz_bare=Zz, Z_perp=Z_PERP)
    b_tr = be.build_hamiltonian(Nk_tr, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                Zx_bare=Zx, Zz_bare=Zz, Z_perp=Z_PERP)
    tpz_ratio = abs(tpz / TPZ_REF)
    jpz_sc = tpz_ratio ** 2
    g_pm = (G_PM_BASE * tpz_ratio) if g_pm_override is None else float(g_pm_override)

    U = U_RPA
    JH = JH_RAT * U
    Jpz = JPZ_RAT * U * jpz_sc
    g_el = 0.5 * (gx + gz)

    el = be.find_Tc_unified(
        b_q, U, JH, Jpz, g_pm, g_el, eta_i,
        w_pm=W_PM, gamma_pm=GAMMA_PM, c_afm=C_AFM, alpha_cap=ALPHA_CAP,
        T_grid=T_grid, nf_base=nf_base, check_dwave=check_dwave, b_sub=b_f
    )

    w_grid = be.make_omega_grid(w_mode)
    cache_key = (ezs, tpz, tinp, dO, Zx, Zz, Nq, Nk_fine, w_mode, eta_r)
    if cache_key in _CHI0_REAL_CACHE:
        ce_r, co_r = _CHI0_REAL_CACHE[cache_key]
    else:
        ce_r, co_r = be.compute_chi0_real_submesh_c4v(b_f["E"], b_f["U"], Nq, w_grid, eta=eta_r, T=T_CHI_REAL_K * be.KB_EV)
        if len(_CHI0_REAL_CACHE) < 20:
            _CHI0_REAL_CACHE[cache_key] = (ce_r, co_r)

    rpa_r = be.build_rpa_spectral_real(ce_r, co_r, U=U, JH=JH, Jperp=Jpz, alpha_cap=ALPHA_CAP)
    rpa_r = be.add_local_paramagnon_real(rpa_r, w_grid, g_pm, w_pm=W_PM, gamma_pm=GAMMA_PM, c_afm=C_AFM)

    tr = be.compute_self_energy_and_transport_fft(
        b_f, rpa_r["B_e"], rpa_r["B_o"], w_grid, T_LIST,
        gamma_imp_x=gx, gamma_imp_z=gz, smear_fs=0.010,
        rho_sat_mOhm_cm=rsat, include_incipient_activation=True, bands_tr=b_tr
    )

    f65 = be.fit_power_law_exponent(T_LIST, tr["rho_tr"], 65.0, 200.0)
    f65fs = be.fit_power_law_exponent(T_LIST, tr["rho_tr_fs"], 65.0, 200.0)
    f65m = be.fit_power_law_exponent(T_LIST, tr["rho_tr_mir"], 65.0, 200.0)
    f70 = be.fit_power_law_exponent(T_LIST, tr["rho_tr_fs"], 70.0, 120.0)
    f60 = be.fit_power_law_exponent(T_LIST, tr["rho_tr_fs"], 60.0, 80.0)
    f10 = be.fit_power_law_exponent(T_LIST, tr["rho_tr_fs"], 10.0, 40.0)
    fmir = be.fit_mir_exponent(T_LIST, tr["rho_tr_mir"], 60.0, 200.0)
    i60 = int(np.argmin(np.abs(T_LIST - 60.0)))
    i200 = len(T_LIST) - 1
    sb60 = tr["sig_band_tr"][i60]
    sb60 = sb60 / (np.sum(sb60) + 1e-30)

    rec = dict(
        label=label,
        params=dict(ezs=ezs, tpz=tpz, tinp=tinp, dO=dO, Zx=Zx, Zz=Zz,
                    g_pm=round(float(g_pm), 4), gx=gx, gz=gz, eta_i=eta_i,
                    rsat=rsat, jpz_sc=round(float(jpz_sc), 4)),
        EgM_meV=round(float(b_f["EgM"] * 1e3), 2),
        b3_min_meV=round(float(b_f["E"][..., 3].min() * 1e3), 1),
        nx=round(float(b_f["nx"]), 4),
        nz=round(float(b_f["nz"]), 4),
        alpha_o_bare_100K=round(float(rpa_r["alpha_o"]), 4),
        alpha_o_eff_100K=round(float(rpa_r["alpha_o_eff"]), 4),
        Tc_K=round(float(el["Tc_K"]), 2),
        lams_spm=[round(x, 4) for x in el["lams"]],
        T_grid_K=[round(x, 1) for x in el["T_grid"]],
        diag_gap_ratio=round(float(el["diag_gap_ratio"]), 4),
        lam_dwave_midT=None if np.isnan(el["lam_dwave_60K"]) else round(float(el["lam_dwave_60K"]), 4),
        Z_x_midT=round(float(el["Z_x_60K"]), 3),
        Z_z_midT=round(float(el["Z_z_60K"]), 3),
        lam_tr_tot=round(float(tr["lam_tr_tot"]), 3),
        lam_qp_tot=round(float(tr["lam_qp_tot"]), 3),
        w_log_tr_meV=round(float(tr["w_log_tr_meV"]), 2),
        kink_energy_meV=round(float(tr["kink_energy_meV"]), 1),
        rho_60K_mOhm_cm=round(float(tr["rho_tr"][i60]), 4),
        rho_200K_mOhm_cm=round(float(tr["rho_tr"][i200]), 4),
        rho_mir_200K_mOhm_cm=round(float(tr["rho_tr_mir"][i200]), 4),
        RH_60K_1e3_cm3_C=round(float(tr["RH_tr"][i60]), 3),
        RH_200K_1e3_cm3_C=round(float(tr["RH_tr"][i200]), 3),
        sig_frac_60K=[round(float(x), 3) for x in sb60],
        a65_200_bare=round(float(f65["a"]), 3),
        a65_200_fs=round(float(f65fs["a"]), 3),
        a65_200_mir=round(float(f65m["a"]), 3),
        a70_120=round(float(f70["a"]), 3),
        a60_80=round(float(f60["a"]), 3),
        a10_40=round(float(f10["a"]), 3),
        A2_10_40_nOhm_cm_K2=round(float(f10["A2_nOhm_cm_K2"]), 2),
        n_mir_60_200=round(float(fmir["n"]), 3),
        r2_powerlaw_65_200=round(float(f65["r2"]), 5),
    )
    print(f"  {label:28s} | EgM={rec['EgM_meV']:+5.1f} ao={rec['alpha_o_bare_100K']:.3f} | "
          f"Tc={rec['Tc_K']:5.1f}K l={[round(x,2) for x in rec['lams_spm']]} d={rec['diag_gap_ratio']:.2f} | "
          f"wL={rec['w_log_tr_meV']:4.1f} k={rec['kink_energy_meV']:3.0f} | "
          f"RH={rec['RH_60K_1e3_cm3_C']:+.2f} | a65={rec['a65_200_bare']:.2f}(m:{rec['a65_200_mir']:.2f}) "
          f"a60={rec['a60_80']:.2f} a10={rec['a10_40']:.2f} nM={rec['n_mir_60_200']:.2f}", flush=True)
    return rec


def main():
    t_start = time.time()
    results = dict(
        meta=dict(
            problem_id="PC-008197",
            Z_perp=Z_PERP, U_RPA_eV=U_RPA, JH_over_U=JH_RAT, Jpz_over_U=JPZ_RAT,
            tpz_ref_eV=TPZ_REF, W_pm_eV=W_PM, Gamma_pm_eV=GAMMA_PM,
            G_pm_base_sqrt_eV=G_PM_BASE, c_afm=C_AFM, alpha_cap=ALPHA_CAP,
            T_chi_real_K=T_CHI_REAL_K,
            prod_grid=dict(Nq=24, Nk_sub=48, Nk_tr=144, nf_base=12, Nw=44, eta_eV=0.005),
        )
    )

    print("\n[0/6] Running 10 Analytical & Numerical Limiting-Case Tests...", flush=True)
    results["limiting_tests"] = lt.run_all_limiting_tests(verbose=True)

    print("\n[1/6] Running Single-Channel Isotropic Benchmark (Coupling Invariance & Scale Separation)...", flush=True)
    results["isotropic_benchmark"] = iso.run_isotropic_nogo_study()
    inv0 = results["isotropic_benchmark"]["coupling_invariance"]
    print(f"  Coupling invariance at w_sf=18 meV: a(lam=0.8)={inv0[0]['a65_200_ideal']:.6f} vs "
          f"a(lam=3.5)={inv0[-1]['a65_200_ideal']:.6f} (Tc: {inv0[0]['Tc_K']} -> {inv0[-1]['Tc_K']} K)", flush=True)

    print("\n[2/6] Dataset A: Over-Oxidation (2512.04708 & 2603.12196) + Ablations...", flush=True)
    ds_A = []
    for dO, Zx, Zz in [
        (0.000, 0.450, 0.280),
        (0.030, 0.460, 0.305),
        (0.070, 0.480, 0.340),
        (0.110, 0.500, 0.380),
        (0.150, 0.520, 0.420),
    ]:
        ds_A.append(evaluate_state(f"A: dO={dO:.3f}", ezs=-0.165, dO=dO, Zx=Zx, Zz=Zz, rsat=0.78, check_dwave=(dO == 0.0)))
    ds_A_abl = [
        evaluate_state("A-abl: dO=0.150 fixed Z", ezs=-0.165, dO=0.150, Zx=0.450, Zz=0.280, rsat=0.78),
        evaluate_state("A-abl: dO=0.000 pure RPA", ezs=-0.165, dO=0.000, Zx=0.450, Zz=0.280, g_pm_override=0.0, rsat=0.78),
        evaluate_state("A-abl: dO=0.150 pure RPA", ezs=-0.165, dO=0.150, Zx=0.520, Zz=0.420, g_pm_override=0.0, rsat=0.78),
    ]
    results["dataset_A_overoxidation"] = dict(main_sweep=ds_A, ablations=ds_A_abl)

    print("\n[3/6] Dataset B: NAO vs SLAO gamma-Lifshitz Decoupling (2608.01295)...", flush=True)
    ds_B = [
        evaluate_state("B0: SLAO opt (rsat=1.85)", ezs=-0.165, tpz=-0.503, tinp=1.00, rsat=1.85),
        evaluate_state("B0b: ezs=-0.020 only",     ezs=-0.020, tpz=-0.503, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032, check_dwave=True),
        evaluate_state("B1: Intermed (EgM=-25)",   ezs=-0.085, tpz=-0.490, tinp=1.02, rsat=1.85),
        evaluate_state("B2: NAO inc (same imp)",   ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.010, gz=0.032),
        evaluate_state("B3: NAO inc (apical gz)",  ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.012, gz=0.055, check_dwave=True),
        evaluate_state("B4: NAO inc (pure RPA)",   ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, g_pm_override=0.0, gx=0.012, gz=0.055),
    ]
    results["dataset_B_nao_decoupling"] = ds_B

    print("\n[4/6] Dataset C: Hydrostatic Pressure (fixed ezs=-0.165 eV) vs Ln Substitution (2608.17745)...", flush=True)
    ds_C1 = []
    for P, ezs, tpz, tinp, Zx, Zz in [
        (0,  -0.165, -0.503, 1.00, 0.470, 0.325),
        (8,  -0.165, -0.555, 1.03, 0.490, 0.340),
        (16, -0.165, -0.610, 1.06, 0.508, 0.355),
        (20, -0.165, -0.640, 1.08, 0.528, 0.385),
    ]:
        ds_C1.append(evaluate_state(
            f"C1: P={P:2d}GPa", ezs=ezs, tpz=tpz, tinp=tinp, dO=0.050,
            Zx=Zx, Zz=Zz, gx=0.014, gz=0.038, eta_i=0.70, rsat=0.85
        ))
    ds_C2_C3 = [
        evaluate_state("C2: Ln c-comp ONLY", ezs=-0.165, tpz=-0.545, tinp=1.00, dO=0.030,
                       Zx=0.465, Zz=0.310, gx=0.012, gz=0.034, eta_i=0.65, rsat=0.85),
        evaluate_state("C3: Ln=Pr baseline", ezs=-0.165, tpz=-0.503, tinp=1.00, dO=0.030,
                       Zx=0.460, Zz=0.305, gx=0.012, gz=0.034, eta_i=0.65, rsat=0.85),
        evaluate_state("C3: Ln=Sm (+imp,+dO)", ezs=-0.165, tpz=-0.525, tinp=1.00, dO=0.070,
                       Zx=0.480, Zz=0.340, gx=0.022, gz=0.055, eta_i=0.85, rsat=0.85),
        evaluate_state("C3: Ln=Eu (+imp,+dO)", ezs=-0.165, tpz=-0.545, tinp=1.00, dO=0.110,
                       Zx=0.500, Zz=0.380, gx=0.036, gz=0.085, eta_i=0.95, rsat=0.85),
    ]
    results["dataset_C_pressure_vs_ln"] = dict(C1_hydrostatic_pressure=ds_C1, C2_C3_ln_substitution=ds_C2_C3)

    print("\n[5/6] Decoupled Controls (Pure Impurity & Pure MIR at Fixed Spin Fluctuations)...", flush=True)
    imp_ctrl = []
    for gx_c, gz_c, et_c in [
        (0.006, 0.018, 0.60),
        (0.024, 0.072, 0.00),
        (0.024, 0.072, 0.60),
        (0.024, 0.072, 1.00),
    ]:
        imp_ctrl.append(evaluate_state(f"Ctrl: gx={gx_c:.3f} eta={et_c:.1f}", ezs=-0.165, gx=gx_c, gz=gz_c, eta_i=et_c, rsat=0.78))

    mir_ctrl = []
    b_f0 = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                ez_renorm_shift=-0.165, tpz_val=TPZ_REF, Zx_bare=0.45, Zz_bare=0.28, Z_perp=Z_PERP)
    b_tr0 = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                 ez_renorm_shift=-0.165, tpz_val=TPZ_REF, Zx_bare=0.45, Zz_bare=0.28, Z_perp=Z_PERP)
    wg0 = be.make_omega_grid("fast")
    ck0 = (-0.165, TPZ_REF, 1.00, 0.0, 0.45, 0.28, 24, 48, "fast", 0.005)
    ce0, co0 = _CHI0_REAL_CACHE[ck0]
    rpa0 = be.build_rpa_spectral_real(ce0, co0, U=U_RPA, JH=JH_RAT * U_RPA, Jperp=JPZ_RAT * U_RPA, alpha_cap=ALPHA_CAP)
    rpa0 = be.add_local_paramagnon_real(rpa0, wg0, G_PM_BASE, w_pm=W_PM, gamma_pm=GAMMA_PM, c_afm=C_AFM)
    for rsat_c in [None, 1.85, 0.78, 0.45]:
        tr_c = be.compute_self_energy_and_transport_fft(
            b_f0, rpa0["B_e"], rpa0["B_o"], wg0, T_LIST,
            gamma_imp_x=0.010, gamma_imp_z=0.032, smear_fs=0.010,
            rho_sat_mOhm_cm=rsat_c, include_incipient_activation=True, bands_tr=b_tr0
        )
        fc = be.fit_power_law_exponent(T_LIST, tr_c["rho_tr_mir"], 65.0, 200.0)
        mir_ctrl.append(dict(rho_sat_mOhm_cm=rsat_c, Tc_K=ds_A[0]["Tc_K"],
                             a65_200_mir=round(float(fc["a"]), 3),
                             rho_200K=round(float(tr_c["rho_tr_mir"][-1]), 4)))
    results["decoupled_controls"] = dict(impurity_controls=imp_ctrl, mir_controls=mir_ctrl)

    print("\n[6/6] 3-Level Convergence Study (+1 Finer Grid BEYOND Production!)...", flush=True)
    conv_out = dict(SLAO_opt=[], NAO_inc=[])
    kw_c = dict(Nq=16, Nk_fine=32, Nk_tr=96, nf_base=10, w_mode="coarse", eta_r=0.006)
    conv_out["SLAO_opt"].append(evaluate_state("Conv-SLAO (coarse)", ezs=-0.165, tpz=-0.503, tinp=1.00, rsat=0.78, **kw_c))
    conv_out["NAO_inc"].append(evaluate_state("Conv-NAO  (coarse)", ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.012, gz=0.055, **kw_c))
    prod_s = dict(ds_A[0]); prod_s["label"] = "Conv-SLAO (production)"
    b0b_state = next(x for x in ds_B if x["label"].startswith("B0b:"))
    b3_state = next(x for x in ds_B if x["label"].startswith("B3:"))
    prod_n = dict(b3_state); prod_n["label"] = "Conv-NAO  (production)"
    conv_out["SLAO_opt"].append(prod_s)
    conv_out["NAO_inc"].append(prod_n)
    kw_f = dict(Nq=32, Nk_fine=64, Nk_tr=192, nf_base=16, w_mode="standard", eta_r=0.004)
    conv_out["SLAO_opt"].append(evaluate_state("Conv-SLAO (finer_beyond_prod)", ezs=-0.165, tpz=-0.503, tinp=1.00, rsat=0.78, **kw_f))
    conv_out["NAO_inc"].append(evaluate_state("Conv-NAO  (finer_beyond_prod)", ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.012, gz=0.055, **kw_f))
    results["convergence_study"] = conv_out

    # Direct 6-temperature Tc-crossing verification on SLAO_opt (production & +1 finer)
    tc_diag = {}
    T_dense = (25.0, 38.0, 50.0, 62.0, 75.0, 92.0)
    for tag, Nq_d, Nkf_d, nfb_d in [("SLAO_opt_prod", 24, 48, 12), ("SLAO_opt_finer", 32, 64, 16)]:
        b_qd = be.build_hamiltonian(Nq_d, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                    ez_renorm_shift=-0.165, tpz_val=TPZ_REF, t_inplane_scale=1.0,
                                    Zx_bare=0.45, Zz_bare=0.28, Z_perp=Z_PERP)
        b_fd = be.build_hamiltonian(Nkf_d, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                    ez_renorm_shift=-0.165, tpz_val=TPZ_REF, t_inplane_scale=1.0,
                                    Zx_bare=0.45, Zz_bare=0.28, Z_perp=Z_PERP)
        el_d = be.find_Tc_unified(
            b_qd, U_RPA, JH_RAT * U_RPA, JPZ_RAT * U_RPA, G_PM_BASE, 0.5 * (0.010 + 0.032), 0.60,
            w_pm=W_PM, gamma_pm=GAMMA_PM, c_afm=C_AFM, alpha_cap=ALPHA_CAP,
            T_grid=T_dense, nf_base=nfb_d, check_dwave=False, b_sub=b_fd
        )
        tc_diag[tag] = dict(
            T_grid_K=[round(x, 1) for x in el_d["T_grid"]],
            lams_spm=[round(x, 4) for x in el_d["lams"]],
            alpha_o_bare_T=[round(x, 4) for x in el_d["alpha_o_bare_T"]],
            alpha_o_eff_T=[round(x, 4) for x in el_d["alpha_o_eff_T"]],
            Z_x_T=[round(x, 3) for x in el_d["Z_x_T"]],
            Z_z_T=[round(x, 3) for x in el_d["Z_z_T"]],
            Tc_K=round(float(el_d["Tc_K"]), 2),
        )
    results["tc_solver_diagnostics"] = tc_diag
    print(f"  Tc 6-pt check: prod={tc_diag['SLAO_opt_prod']['Tc_K']} K, finer={tc_diag['SLAO_opt_finer']['Tc_K']} K", flush=True)

    # Automated internal consistency assertions
    assert results["limiting_tests"]["all_passed"]
    all_states = ds_A + ds_A_abl + ds_B + ds_C1 + ds_C2_C3 + imp_ctrl + conv_out["SLAO_opt"] + conv_out["NAO_inc"]
    assert all(s["b3_min_meV"] > 180.0 for s in all_states), "Spurious band-3 crossing detected!"
    assert ds_A[0]["Tc_K"] > ds_A[-1]["Tc_K"] + 30.0, "Dataset A Tc suppression failed"
    assert ds_A[-1]["w_log_tr_meV"] > ds_A[0]["w_log_tr_meV"], "Dataset A w_log stiffening failed"
    assert ds_A[1]["a65_200_mir"] < ds_A[0]["a65_200_mir"] < ds_A[-1]["a65_200_mir"], "Dataset A non-monotonic exponent check failed"
    assert b0b_state["Tc_K"] > 50.0 and b0b_state["a65_200_bare"] > 2.0 and b0b_state["n_mir_60_200"] > 2.35, "Dataset B0b single-change NAO decoupling failed"
    assert b3_state["Tc_K"] > 50.0 and b3_state["a65_200_bare"] > 2.0, "Dataset B3 NAO decoupling failed"
    assert ds_C1[2]["Tc_K"] > ds_C1[0]["Tc_K"] + 15.0, "Dataset C1 hydrostatic pressure enhancement failed"
    assert ds_C1[3]["Tc_K"] > ds_C1[2]["Tc_K"] > ds_C1[1]["Tc_K"] > ds_C1[0]["Tc_K"], "Dataset C1 fixed-ezs monotonic enhancement failed"
    assert ds_C2_C3[0]["Tc_K"] > ds_C2_C3[1]["Tc_K"], "Dataset C2 c-compression counterfactual failed"
    assert ds_C2_C3[3]["lams_spm"][1] < ds_C2_C3[1]["lams_spm"][1], "Dataset C3 Ln lambda suppression failed"
    assert ds_C2_C3[3]["Tc_K"] <= ds_C2_C3[1]["Tc_K"], "Dataset C3 Ln Tc suppression failed"
    assert imp_ctrl[1]["Tc_K"] > imp_ctrl[3]["Tc_K"], "Impurity eta_inter=0 vs 1 pair-breaking check failed"
    assert mir_ctrl[-1]["a65_200_mir"] < mir_ctrl[0]["a65_200_mir"] - 0.20, "MIR saturation control failed"
    assert conv_out["SLAO_opt"][2]["Tc_K"] > 50.0, "Finer-grid SLAO Tc crossing check failed"

    results["total_elapsed_s"] = round(time.time() - t_start, 2)
    results["all_assertions_passed"] = True
    out_path = os.path.join(HERE, "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL ASSERTIONS PASSED! Saved {out_path} in {results['total_elapsed_s']:.1f} s!", flush=True)


if __name__ == "__main__":
    main()
