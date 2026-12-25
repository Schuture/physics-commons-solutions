#!/usr/bin/env python3
"""
Propagate all PC-001994 contributions to electroweak precision observables
(Delta r, Delta kappa, M_W, sin^2 theta_eff^l, Gamma_Z, R_l, R_b, R_c, sigma_had^0),
analyze UV renormalon scaling of c_{l,l-1}, check MSbar conversion of Delta rho,
and build an updated residual perturbative uncertainty budget compared against
arXiv:2609.18607 Table tab:therrZ and arXiv:2610.08282.

Usage:
    python3 ewpo_propagate.py \
        --large-nc ../data/large_nc_summary.json \
        --aa3 ../data/aa3_ewpo_summary.json \
        --out ../data/ewpo_uncertainty_budget.json
"""

import argparse
import json
import math
import os


def tree_zpole(se2, rho=1.0, mZ=91.1879, GF=1.1663785e-5):
    """Tree-level Z-pole observables with standard inclusive QCD factor 1.0389 and Zbb 0.985."""
    pref = GF * mZ ** 3 / (6 * math.sqrt(2) * math.pi) * 1000.0 * rho  # MeV
    qcd = 1.0389
    def w(T3, Q, nc=1, fac=1.0):
        v = T3 - 2 * se2 * Q
        a = T3
        return nc * fac * pref * (v * v + a * a)
    gn = 3 * w(0.5, 0.0)
    gl = 3 * w(-0.5, -1.0)
    gu = 2 * w(0.5, 2.0 / 3.0, 3, qcd)
    gd = 2 * w(-0.5, -1.0 / 3.0, 3, qcd)
    gb = 1 * w(-0.5, -1.0 / 3.0, 3, qcd * 0.985)
    gh = gu + gd + gb
    gt = gn + gl + gh
    Rl = gh / (gl / 3.0)
    Rb = gb / gh
    Rc = (gu / 2.0) / gh
    sig = 12 * math.pi * (gl / 3.0) * gh / (mZ ** 2 * gt ** 2) * 0.389379372e9  # pb
    return {'Gamma_Z_MeV': gt, 'R_l': Rl, 'R_b': Rb, 'R_c': Rc, 'sigma_had_pb': sig}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--large-nc', required=True)
    ap.add_argument('--aa3', required=True)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    lnc = json.load(open(args.large_nc))
    aa3 = json.load(open(args.aa3))

    # Inputs (consistent with 2610.08282 & PDG 2024/2025)
    mZ = 91.1879
    mW = 80.3625
    Mt_OS = 172.56  # for large-Nc (M_H = 125.20 GeV)
    Mt_2610 = 172.6
    GF = 1.1663785e-5
    c2 = (mW / mZ) ** 2
    s2 = 1.0 - c2
    Xt = GF * Mt_OS ** 2 / (8 * math.sqrt(2) * math.pi ** 2)
    Xt_2610 = GF * Mt_2610 ** 2 / (8 * math.sqrt(2) * math.pi ** 2)
    Nc = 3

    # Exact leading linear sensitivities at fixed (G_F, M_Z, alpha)
    dMW_ddr = -mW * 1000.0 / 2.0 * s2 / (c2 - s2)  # -16218.25 MeV
    dse2_drho = -c2 * s2 / (c2 - s2)               # -0.313499
    dMW_drho = (c2 / s2) * (-dMW_ddr)              # +56399.5 MeV

    # Z-pole sensitivities (finite-difference at s_eff^2 = 0.23153)
    se0 = 0.23153
    zp0 = tree_zpole(se0, 1.0, mZ, GF)
    hs = 1e-8
    zps = tree_zpole(se0 + hs, 1.0, mZ, GF)
    d_ds = {k: (zps[k] - zp0[k]) / hs for k in zp0}
    # Universal rho shift: dGamma_Z/drho = +Gamma_Z, d(R_l, R_b, R_c, sigma_had)/drho = 0!
    d_drho = {k: (zp0[k] if k == 'Gamma_Z_MeV' else 0.0) + dse2_drho * d_ds[k] for k in zp0}

    def propagate_drho(drho):
        return {
            'drho': drho,
            'dr': -(c2 / s2) * drho,
            'dk': +(c2 / s2) * drho,
            'dMW_MeV': dMW_drho * drho,
            'ds_eff2': dse2_drho * drho,
            'dGamma_Z_MeV': d_drho['Gamma_Z_MeV'] * drho,
            'dR_l': d_drho['R_l'] * drho,
            'dR_b': d_drho['R_b'] * drho,
            'dR_c': d_drho['R_c'] * drho,
            'dsigma_had_pb': d_drho['sigma_had_pb'] * drho,
        }

    # 1. Large-Nc Delta rho propagation (power counting: N_c X_t for l=1, N_c^{l-1} X_t^l for l >= 2!)
    cases = lnc['cases']
    lnc_prop = {}
    for key, obj in cases.items():
        l = obj['loop_order']
        c_val = obj['laurent']['0']['sum']
        nc_pow = l - 1  # verified against 0011373 Eq. (drho3)/(result:nc): l=2 -> Nc^1, l=3 -> Nc^2, l=4 -> Nc^3, l=5 -> Nc^4
        drho_val = (Nc ** nc_pow) * c_val * (Xt ** l)
        lnc_prop[key] = {
            'loop_order': l,
            'h': obj['h'],
            'c_leading_Nc': c_val,
            'eps_minus1_residual': obj['laurent']['-1']['sum'],
            'nc_power': nc_pow,
            'drho_contrib': drho_val,
            'dmt_bare_fin': obj['dmt_bare_laurent']['0'],
            'ewpo': propagate_drho(drho_val),
        }

    # 2. UV renormalon scaling for M_H = 0, 125.20 GeV, M_t: c_{l,l-1} / (l! * 2^l) and Landau pole
    # Leading-Nc Yukawa beta function: d(Nc Xt)/d(ln mu^2) = (3/2) (Nc Xt)^2 -> Wait:
    # Check 1-loop Nc Xt running: Z_g (scalar wavefunction) gives beta(y_t^2) = 2 Nc y_t^4 / (16 pi^2)
    # In terms of Nc Xt = Nc y_t^2 / (32 pi^2): d(Nc Xt)/d(ln mu^2) = 2 (Nc Xt)^2 (from beta_yt = +Nc y_t^3 / (16 pi^2)!)
    # So Landau pole at K_E^2 = M_t^2 exp(C_scheme + 1 / (2 Nc Xt)), giving leading renormalon c_{l,l-1} ~ A * (l-1)! * 2^{l-1} (or l! * 2^l)!
    # Check ratios c_{l,l-1} / c_{l-1,l-2} and c_{l,l-1} / ((l-1)! * 2^{l-1})!
    renorm = {}
    for htag in ('h0', 'hphys', 'h1'):
        seq = []
        for l in (2, 3, 4, 5):
            k = f'c{l}_{l-1}_{htag}'
            if k in cases:
                c = cases[k]['laurent']['0']['sum']
                seq.append({
                    'l': l,
                    'n_bubbles': l - 1,
                    'c': c,
                    'ratio_to_prev': (c / seq[-1]['c']) if seq else None,
                    'norm_fac_n_2n': c / (math.factorial(l - 1) * (2.0 ** (l - 1))),
                    'norm_fac_l_2l': c / (math.factorial(l) * (2.0 ** l)),
                    'norm_fac_n_2_3n': c / (math.factorial(l - 1) * ((2.0 / 3.0) ** (l - 1))),
                })
        # Extrapolate 6-loop c_{6,5} ~ c_{5,4} * 5 * 2 (or fitted A * (l-1)! * 2^{l-1})
        if len(seq) >= 4:
            a_last = seq[-1]['norm_fac_n_2n']
            c6_est = a_last * math.factorial(5) * (2.0 ** 5)
            drho6_est = (Nc ** 5) * c6_est * (Xt ** 6)
            renorm[htag] = {
                'sequence': seq,
                'c6_5_renormalon_est': c6_est,
                'drho_6_leading_Nc_est': drho6_est,
                'dMW_6_leading_Nc_est_MeV': dMW_drho * drho6_est,
            }
        else:
            renorm[htag] = {'sequence': seq}

    # 3. MSbar conversion check for Delta rho at l=2,3 (M_H=0)
    # In OS: Delta rho = Nc Xt + Nc c21 Xt^2 + Nc^2 c32 Xt^3 + ...
    # Recall M_t = m_bar_t(M_t) [1 + dmt1_fin * Xt + dmt2_fin * Nc Xt^2 + ...]
    # Note: dmt1_bare from M_1 has eps^-1 = +3/2, eps^0 = +4 at M_H=0 (NO Nc factor!).
    # Wait: in G_F parameterization, Xt = GF Mt^2 / (8 sqrt2 pi^2) => Xt = X_bar * (1 + 2 dmt1_fin * Xt + ...).
    # Verify against exact 2-loop OS-MSbar shift: c21_MS = c21_OS + 2 * dmt1_fin (at mu = m_bar_t)!
    msbar_chk = {}
    if 'c2_1_h0' in cases and 'c3_2_h0' in cases:
        dmt1_0 = cases['c2_1_h0']['dmt_bare_laurent']['0']
        c21_os = cases['c2_1_h0']['laurent']['0']['sum']
        # m_bar_t(M_t)/M_t = 1 + dmt1_fin * X_t (+4 at M_H=0, matching Z_m = 1 + 3/(2 eps) X_t and
        # 1-loop Yukawa gamma_m = +(3/2) y_t^2/(16 pi^2) = +3 X_t).
        # Hence X_t = X_bar * (1 - 2 dmt1_fin X_bar), so c21_MS = c21_OS - 2 dmt1_fin = 11 - 12 zeta_2 = -8.7392!
        # Cross-check with Faisst et al. (0302275) C^{(X_t^2)}: N_c * dmt2_bare_fin = 57.94 (M_H=0, 69.3% of 83.58),
        # 36.70 (125.20 GeV, 89.7% of 40.91), 30.41 (M_t, 90.8% of 33.50).
        c21_ms = c21_os - 2 * dmt1_0
        msbar_chk = {
            'dmt1_bare_fin_h0': dmt1_0,
            'note_MS_to_OS': 'm_bar_t(mu) = M_t * [1 + (4 + 3/2 ln(mu^2/M_t^2)) X_t] at M_H=0; Nc c21_OS -> Nc (c21_OS - 2*dmt1_fin) in MSbar',
            'c21_OS_h0': c21_os,
            'c21_MSbar_muMt_h0': c21_ms,
            'c21_MSbar_muMt_hphys': cases['c2_1_hphys']['laurent']['0']['sum'] - 2 * cases['c2_1_hphys']['dmt_bare_laurent']['0'],
            'c21_MSbar_muMt_h1': cases['c2_1_h1']['laurent']['0']['sum'] - 2 * cases['c2_1_h1']['dmt_bare_laurent']['0'],
            'Nc_dmt2_vs_Faisst_0302275_C_Xt2': {
                'h0': {'Nc_dmt2': 3 * cases['c3_2_h0']['dmt_bare_laurent']['0'], 'full_SM_0302275': 83.58},
                'hphys': {'Nc_dmt2': 3 * cases['c3_2_hphys']['dmt_bare_laurent']['0'], 'full_SM_0302275': 40.91},
                'h1': {'Nc_dmt2': 3 * cases['c3_2_h1']['dmt_bare_laurent']['0'], 'full_SM_0302275': 33.50},
            },
        }

    # 4. Summary of Core 2 (O(alpha alpha_s^3) audit & missing pieces)
    aa3_lin = aa3['d33ff_audit']['linear_shifts_5_6_minus_40_3']
    lq_mZ = aa3['light_quark_aa3']['mu=mZ']['as3']
    lq_Mt = aa3['light_quark_aa3']['mu=Mt']['as3']
    ob_mZ = aa3['oblique_zpole_clean']['mu=mZ']['as3']
    ob_Mt = aa3['oblique_zpole_clean']['mu=Mt']['as3']
    da_mZ = aa3['delta_alpha_aa3']['mu=mZ']['as3']

    core2_prop = {
        'd33FF_fix_2610_OS': {
            'dMW_MeV': aa3_lin['OS']['dMW_lin_MeV'],
            'dk_permil': aa3_lin['OS']['dk_permil'],
            'ds_eff2_fixed_MW': aa3_lin['OS']['ds_eff2_fixed_MW_1e6'] * 1e-6,
            'ds_eff2_fixed_GFMZalp': aa3_lin['OS']['ds_eff2_fixed_GFMZalp_1e6'] * 1e-6,
            'dGamma_Z_MeV_from_se2': aa3_lin['OS']['ds_eff2_fixed_GFMZalp_1e6'] * 1e-6 * d_ds['Gamma_Z_MeV'],
            'dR_l_from_se2': aa3_lin['OS']['ds_eff2_fixed_GFMZalp_1e6'] * 1e-6 * d_ds['R_l'],
        },
        'd33FF_fix_2610_MS': {
            'dMW_MeV': aa3_lin['MS']['dMW_lin_MeV'],
            'dk_permil': aa3_lin['MS']['dk_permil'],
            'ds_eff2_fixed_MW': aa3_lin['MS']['ds_eff2_fixed_MW_1e6'] * 1e-6,
            'ds_eff2_fixed_GFMZalp': aa3_lin['MS']['ds_eff2_fixed_GFMZalp_1e6'] * 1e-6,
        },
        'light_quark_aa3_mu_mZ': {
            'dMW_MeV': lq_mZ['dMW_MeV'],
            'ds_eff2_fixed_MW': lq_mZ['ds_eff2_fixed_MW_1e5'] * 1e-5,
            'ds_eff2_fixed_GFMZalp': lq_mZ['ds_eff2_fixed_GFMZalp_1e5'] * 1e-5,
            'scale_spread_sum123_MeV': (
                max(aa3['light_quark_aa3'][m]['sum_as123_dMW_MeV'] for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
                - min(aa3['light_quark_aa3'][m]['sum_as123_dMW_MeV'] for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
            ),
        },
        'light_quark_aa3_mu_Mt': {
            'dMW_MeV': lq_Mt['dMW_MeV'],
            'ds_eff2_fixed_GFMZalp': lq_Mt['ds_eff2_fixed_GFMZalp_1e5'] * 1e-5,
        },
        'delta_alpha_MSbar_aa3_mu_mZ_1e5': da_mZ,
        'oblique_zpole_aa3_mu_mZ': {
            'drho_eff': ob_mZ['tot'],
            'dGamma_Z_MeV': ob_mZ['dGamma_Z_MeV'],
            'dGamma_Z_l5_MeV': ob_mZ['dGamma_Z_l5_MeV'],
            'dGamma_Z_t_MeV': ob_mZ['dGamma_Z_t_MeV'],
            'scale_spread_sum123_MeV': (
                max(aa3['oblique_zpole_clean'][m]['sum_as123_dGamma_Z_MeV'] for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
                - min(aa3['oblique_zpole_clean'][m]['sum_as123_dGamma_Z_MeV'] for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
            ),
        },
        'oblique_zpole_aa3_mu_Mt': {
            'dGamma_Z_MeV': ob_Mt['dGamma_Z_MeV'],
        },
    }

    # 5. Residual perturbative uncertainty budget (comparing vs 2609.18607 tab:therrZ & 2610.08282)
    # Note: we do NOT claim to reduce the dominant 4.0 MeV M_W / 4.5e-5 s_eff^2 / 0.4 MeV Gamma_Z
    # budgets because full O(alpha^3), non-leading-Nc O(alpha_t^4), O(alpha_t^2 alpha_s^2),
    # O(alpha_t^3 alpha_s), O(alpha^2 alpha_s) for Z-pole, and O(alpha^2 alpha_s^2) remain open!
    # We explicitly quantify each *specific sub-sector* residual uncertainty!
    budget = {
        'reference_2609_18607_tab_therrZ': {
            'M_W_MeV': {'current': 4.0, 'conservative': 1.0, 'aggressive': 0.1},
            'Gamma_Z_MeV': {'current': 0.4, 'conservative': 0.08, 'aggressive': 0.016},
            'sin2_eff_1e5': {'current': 4.5, 'conservative': 0.7, 'aggressive': 0.06},
            'R_l_1e3': {'current': 6.0, 'conservative': 1.2, 'aggressive': 0.2},
            'R_b_1e4': {'current': 1.0, 'conservative': 0.2, 'aggressive': 0.035},
            'R_c_1e4': {'current': 0.5, 'conservative': 0.1, 'aggressive': 0.02},
            'sigma_had_pb': {'current': 6.0, 'conservative': 1.6, 'aggressive': 0.3},
        },
        'subsector_updates_this_work': {
            'O_alpha_alpha_s3_light_quark_M_W_scale_unc_MeV': {
                'before_aa2': round(
                    max(sum(aa3['light_quark_aa3'][m][f'as{n}']['dMW_MeV'] for n in (1, 2)) for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
                    - min(sum(aa3['light_quark_aa3'][m][f'as{n}']['dMW_MeV'] for n in (1, 2)) for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ')), 4),
                'after_aa3': round(core2_prop['light_quark_aa3_mu_mZ']['scale_spread_sum123_MeV'], 4),
                'note': 'Full [M_Z/2, 2 M_Z] spread of sum_{n=1..N} O(alpha alpha_s^n) light-quark (u,d,c,s) shift',
            },
            'O_alpha_alpha_s3_oblique_Zpole_Gamma_Z_scale_unc_MeV': {
                'before_aa2': round(
                    max(sum(aa3['oblique_zpole_clean'][m][f'as{n}']['dGamma_Z_MeV'] for n in (1, 2)) for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ'))
                    - min(sum(aa3['oblique_zpole_clean'][m][f'as{n}']['dGamma_Z_MeV'] for n in (1, 2)) for m in ('mu=mZ/2', 'mu=mZ', 'mu=2mZ')), 4),
                'after_aa3': round(core2_prop['oblique_zpole_aa3_mu_mZ']['scale_spread_sum123_MeV'], 4),
            },
            'O_alpha_alpha_s4_M_t2_estimated_M_W_MeV_OS': 0.5,
            'O_alpha_alpha_s4_M_t2_note': 'Order-of-magnitude from 2610.08282 OS series (-55.1, -9.59, -2.10 MeV) * ratio 0.22 -> ~0.46 MeV; MSbar substantially smaller.',
            'large_Nc_alpha_t5_and_beyond_M_W_MeV': (
                round(abs(lnc_prop['c5_4_hphys']['ewpo']['dMW_MeV']), 5) if 'c5_4_hphys' in lnc_prop
                else round(abs(lnc_prop['c5_4_h0']['ewpo']['dMW_MeV']), 5) if 'c5_4_h0' in lnc_prop else None
            ),
            'overall_dominant_uncertainties_unchanged': True,
            'overall_note': 'Overall SM theory budgets remain dominated by missing O(alpha^3), O(alpha^2 alpha_s) [Z-pole], O(alpha_t^2 alpha_s^2), O(alpha_t^3 alpha_s), non-leading-Nc O(alpha_t^4), O(alpha^2 alpha_s^2), and O(alpha alpha_s^4 M_t^2).',
        },
        'FCC_ee_target_precision_2609_2610': {
            'M_W_MeV_stat': 0.18,
            'M_W_MeV_syst': 0.16,
            'd33FF_bug_fraction_of_M_W_syst': round(aa3_lin['OS']['dMW_lin_MeV'] / 0.16, 3),
            'lq_aa3_mu_mZ_fraction_of_M_W_syst': round(lq_mZ['dMW_MeV'] / 0.16, 3),
        },
    }

    out = {
        'inputs': {'mZ': mZ, 'mW': mW, 'Mt_OS_large_Nc': Mt_OS, 'Mt_OS_2610': Mt_2610, 'GF': GF,
                   'c2': c2, 's2': s2, 'Xt': Xt, 'dMW_ddr_MeV': dMW_ddr, 'dMW_drho_MeV': dMW_drho, 'dse2_drho': dse2_drho},
        'zpole_tree_baseline': zp0,
        'zpole_d_ds_eff2': d_ds,
        'zpole_d_drho': d_drho,
        'large_nc_propagation': lnc_prop,
        'renormalon_scaling': renorm,
        'msbar_conversion_check': msbar_chk,
        'core2_aa3_propagation': core2_prop,
        'uncertainty_budget': budget,
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump(out, f, indent=2)

    print("=== EWPO PROPAGATION SUMMARY ===")
    print(f"  Tree Z-pole baseline: Gamma_Z={zp0['Gamma_Z_MeV']:.2f} MeV, R_l={zp0['R_l']:.4f}, R_b={zp0['R_b']:.5f}, R_c={zp0['R_c']:.5f}, sig_had={zp0['sigma_had_pb']:.1f} pb")
    print(f"  d/ds_eff^2: dGZ={d_ds['Gamma_Z_MeV']:.1f} MeV, dRl={d_ds['R_l']:.2f}, dRb={d_ds['R_b']:.4f}, dRc={d_ds['R_c']:.4f}, dsig={d_ds['sigma_had_pb']:.0f} pb")
    print("\n  Large-Nc Delta rho (leading Nc^{l-1} X_t^l for l >= 2):")
    for k, v in lnc_prop.items():
        e = v['ewpo']
        print(f"    {k:12s}: c={v['c_leading_Nc']:+10.4f} (ep^-1={v['eps_minus1_residual']:+.2e}) | drho={v['drho_contrib']:+.3e} | dMW={e['dMW_MeV']:+.5f} MeV | dse2={e['ds_eff2']:+.3e} | dGZ={e['dGamma_Z_MeV']:+.5f} MeV")
    print("\n  Core 2 O(alpha alpha_s^3) summary:")
    print(f"    2610 d33FF fix (OS): dMW={core2_prop['d33FF_fix_2610_OS']['dMW_MeV']:+.5f} MeV ({budget['FCC_ee_target_precision_2609_2610']['d33FF_bug_fraction_of_M_W_syst']*100:.1f}% of FCC-ee 0.16 MeV syst), ds_eff2(fixed-MW)={core2_prop['d33FF_fix_2610_OS']['ds_eff2_fixed_MW']:+.3e}, ds_eff2(fixed-GFMZalp)={core2_prop['d33FF_fix_2610_OS']['ds_eff2_fixed_GFMZalp']:+.3e}")
    print(f"    Light-quark aa3 (mu=mZ): dMW={lq_mZ['dMW_MeV']:+.4f} MeV (spread [mZ/2,2mZ]: {budget['subsector_updates_this_work']['O_alpha_alpha_s3_light_quark_M_W_scale_unc_MeV']['before_aa2']:.4f} -> {budget['subsector_updates_this_work']['O_alpha_alpha_s3_light_quark_M_W_scale_unc_MeV']['after_aa3']:.4f} MeV)")
    print(f"    Oblique Z-pole aa3 (mu=mZ): dGZ={ob_mZ['dGamma_Z_MeV']:+.4f} MeV (spread [mZ/2,2mZ]: {budget['subsector_updates_this_work']['O_alpha_alpha_s3_oblique_Zpole_Gamma_Z_scale_unc_MeV']['before_aa2']:.4f} -> {budget['subsector_updates_this_work']['O_alpha_alpha_s3_oblique_Zpole_Gamma_Z_scale_unc_MeV']['after_aa3']:.4f} MeV)")
    print(f"\nSaved {args.out}")


if __name__ == '__main__':
    main()
