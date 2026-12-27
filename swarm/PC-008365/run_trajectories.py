"""
Quantitative pressure, strain, Ln-substitution, and hole-doping trajectories
for Ruddlesden-Popper bilayer nickelates using published inputs and explicit
scenarios in a dynamical Schwinger boson (DSB) + Bethe-Salpeter + BKT calculation,
with Shapley parameter decomposition and head-to-head comparison against the
competing one-orbital Hund t-J_perp SBMF model.

Zero parameters are fitted to T_c.
Writes: trajectories_results.json
"""
from __future__ import annotations
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from dsb_solver import (  # noqa: E402
    make_kgrid, mu_for_nc, find_T_instability, compute_T_BKT, EV_TO_K,
)
from datasets import (  # noqa: E402
    YI25_TB_STRAIN, YI25_TB_STRAIN_U2, yi_strain_exchange,
    RIXS_BULK_AP_JPERP_S12, RIXS_STRAIN_RATIO,
    EXP_BULK_LI25_ONSET, EXP_BULK_LI25_MID, EXP_BULK_LI25_ZERO,
    EXP_FILM_OS26_SM_P, EXP_FILM_OS26_ND_P, EXP_FILM_OS26_LN_AP,
    EXP_FILM_LQ26_P_ONSET, EXP_FILM_LU26_DOPING,
    bilayer_tb_occupations, get_bulk_trajectory,
)
from hund_sbmf import solve_hund_sbmf  # noqa: E402


# Shared discretization. The bulk peak comparison needs a tighter root
# than the original surveys. Keep the film tolerance fixed to isolate J(eps).
# The 15 auxiliary bulk sensitivities are outside the 24-curve ranking.
NK_PROD = 24
NFREQ_PROD = 512  # verified <0.01% vs 2048 at T=0.025; Omega_max = 12.9t at T=0.004
M_WIN_PROD = 64
M_SUM_PROD = 256
T_MIN_PROD = 0.0035  # ~20 K resolution floor
N_TSCAN = 12
BULK_BISECTION = dict(tol_rel=1e-4, tol_abs=0.0, bkt_xtol_fraction=1e-6)
FILM_BISECTION = dict(tol_rel=0.05, tol_abs=2e-4, bkt_xtol_fraction=1e-4)
_DSB_CACHE: dict = {}


def _run_dsb_point(
    t_eV: float, V_eV: float, J_eV: float, U_eV: float | None,
    dz: float, mu: float, kgrid: dict,
    bs_thresh: float = 1.0, dilute_J: bool = False,
    compute_bkt: bool = True, gap_ratios=(8.0,),
    cache_tag: str = 'nn',
    tol_rel: float = FILM_BISECTION['tol_rel'],
    tol_abs: float = FILM_BISECTION['tol_abs'],
    bkt_xtol_fraction: float = FILM_BISECTION['bkt_xtol_fraction'],
    solver_tol: float = 4e-6,
) -> dict:
    """Solve one physical parameter point (eV -> units of t_eV) and return all T_c criteria in Kelvin."""
    V = V_eV / t_eV
    J_raw = J_eV / t_eV
    J = J_raw * ((1.0 - abs(dz)) ** 2) if dilute_J else J_raw
    U = (U_eV / t_eV) if (U_eV is not None) else None
    scale = t_eV * EV_TO_K
    if J <= 0.005:
        return {
            'T_pair_K': 0.0, 'T_Delta_K': 0.0, 'T_0p3_K': 0.0,
            'T_BKT_K': {str(g): 0.0 for g in gap_ratios},
            'T_BKT_bare_K': 0.0, 'Delta_ref': 0.0, 'n_c': 0.0, 'ImSig_c0': 0.0,
            'bs_eig_Tmin': 0.0, 'rho_s_low': 0.0,
        }
    key = (cache_tag, kgrid['nk'], t_eV, V, J, U, dz, mu, bs_thresh,
           bool(compute_bkt), tuple(gap_ratios), tol_rel, tol_abs,
           bkt_xtol_fraction, solver_tol)
    if key in _DSB_CACHE:
        return dict(_DSB_CACHE[key])
    r = find_T_instability(
        V=V, J=J, U=U, delta_d=(dz if U is not None else None), mu=mu,
        kgrid=kgrid, N_freq=NFREQ_PROD, bs_thresh=bs_thresh,
        T_min=T_MIN_PROD, T_max=0.18, tol_rel=tol_rel, tol_abs=tol_abs,
        max_iter=120, tol=solver_tol,
        M_win=M_WIN_PROD, M_sum=M_SUM_PROD, n_T_scan=N_TSCAN,
    )
    Tp = r['T_pair']
    out = {
        'T_pair_K': float(Tp * scale),
        'T_Delta_K': float(r['T_Delta'] * scale),
        'T_0p3_K': float(0.3 * Tp * scale),
        'Delta_ref': float(r['Delta_at_ref']),
        'n_c': float(r['n_c_at_ref']),
        'ImSig_c0': float(r['ImSig_c0']),
        'bs_eig_Tmin': r.get('bs_eig_Tmin'),
        'T_pair_bracket_K': [float(x*scale) for x in r['bracket']] if Tp else None,
        'bs_eig_lo': float(r['state']['bs_eig']) if Tp else None,
        'bs_eig_hi': r.get('bs_eig_hi'),
        'unconverged_steps': r['unconverged_steps'],
        'ref_converged': bool(r['state']['converged'] and r.get('hi_converged', True)),
        'ref_error': float(r['state']['err']),
    }
    if compute_bkt and Tp > 0.0:
        bkt_d = {}
        rho_low = 0.0
        for g in gap_ratios:
            bk = compute_T_BKT(r['state'], kgrid, Tp, gap_ratio=float(g), use_self_energy=True,
                               root_rtol=bkt_xtol_fraction)
            bkt_d[str(g)] = float(bk['T_BKT'] * scale)
            if abs(g - 8.0) < 1e-6:
                rho_low = float(bk['rho_s_low'] * scale)
                out['BKT_method_8'] = bk['method']
                out['xi2_max_fs'] = bk['xi2_max_fs']
        bk_bare = compute_T_BKT(r['state'], kgrid, Tp, gap_ratio=8.0, use_self_energy=False,
                                root_rtol=bkt_xtol_fraction)
        out['T_BKT_K'] = bkt_d
        out['T_BKT_bare_K'] = float(bk_bare['T_BKT'] * scale)
        out['rho_s_low'] = rho_low
    else:
        out['BKT_method_8'] = 'no_pair' if compute_bkt else 'not_computed'
        out['T_BKT_K'] = {str(g): 0.0 for g in gap_ratios}
        out['T_BKT_bare_K'] = 0.0
        out['rho_s_low'] = 0.0
    _DSB_CACHE[key] = dict(out)
    return out


def _metrics_vs_exp(P_grid: np.ndarray, Tc_pred: np.ndarray, exp_arr: np.ndarray, P_lo: float = 15.0) -> dict:
    """Compute peak pressure/magnitude, high-P ratio, and RMSE on P >= P_lo against exp curve."""
    mask_exp = exp_arr[:, 0] >= P_lo
    Pe = exp_arr[mask_exp, 0]
    Te = exp_arr[mask_exp, 1]
    Tp_at_e = np.interp(Pe, P_grid, Tc_pred)
    rmse = float(np.sqrt(np.mean((Tp_at_e - Te) ** 2)))
    idx_pk = int(np.argmax(Tc_pred))
    pk = float(Tc_pred[idx_pk])
    t80 = float(np.interp(80.0, P_grid, Tc_pred))
    return {
        'T_0_K': float(np.interp(0.0, P_grid, Tc_pred)),
        'T_peak_K': pk,
        'P_peak_GPa': float(P_grid[idx_pk]) if pk > 0 else None,
        'T_80_K': t80,
        'T80_over_Tpeak': float(t80 / pk) if pk > 0 else None,
        'RMSE_Pge15_K': rmse,
    }


def section_A_bulk_pressure(kg: dict, mu_q: float, *, core_only: bool = False) -> dict:
    """Main and sensitivity input combinations for bulk La3Ni2O7 under pressure."""
    P_grid = np.array([0.0, 15.0, 18.0, 22.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0])
    tr = get_bulk_trajectory(P_grid)
    Zx_inv = np.interp(P_grid, [0.0, 14.1, 90.0], [1.65, 1.60, 1.29])  # [Zh26] Fig. 11
    sqrt_Zx = 1.0 / np.sqrt(Zx_inv)
    V_map = {
        'V_txz': tr['V_tb'],
        'V_renorm': 2.0 * sqrt_Zx * tr['V_tb'],
        'V_2txz': 2.0 * tr['V_tb'],
    }

    # Core 3 (V) x 4 (J) x 2 (dz: dz_ch, dz_dmft_static) grid with U_zh and bs=1.0
    # Plus key cross-checks: dz_yi, dz_dmft_dyn, U_ve, U=inf, bs=0.625, dilute_J, t2-t3
    configs = []
    for V_key in ['V_txz', 'V_renorm', 'V_2txz']:
        for J_key in ['J_yi', 'J_zh8', 'J_zh4', 'J_se_ve']:
            for dz_key in ['dz_ch', 'dz_dmft_static']:
                configs.append((V_key, J_key, dz_key, 'U_zh', 1.0, False, f'{V_key}|{J_key}|{dz_key}|U_zh|bs1'))

    core_keys = [c[6] for c in configs]
    # Additional sensitivity curves
    for dz_key in ['dz_yi', 'dz_dmft_dyn']:
        configs.append(('V_txz', 'J_zh8', dz_key, 'U_zh', 1.0, False, f'V_txz|J_zh8|{dz_key}|U_zh|bs1'))
        configs.append(('V_renorm', 'J_zh8', dz_key, 'U_zh', 1.0, False, f'V_renorm|J_zh8|{dz_key}|U_zh|bs1'))
        configs.append(('V_txz', 'J_yi', dz_key, 'U_zh', 1.0, False, f'V_txz|J_yi|{dz_key}|U_zh|bs1'))
    # U sensitivity & U=inf
    configs.append(('V_txz', 'J_zh8', 'dz_ch', 'U_ve', 1.0, False, 'V_txz|J_zh8|dz_ch|U_ve|bs1'))
    configs.append(('V_renorm', 'J_zh8', 'dz_dmft_static', 'U_ve', 1.0, False, 'V_renorm|J_zh8|dz_dmft_static|U_ve|bs1'))
    configs.append(('V_txz', 'J_zh8', 'dz_ch', 'U_inf', 1.0, False, 'V_txz|J_zh8|dz_ch|U_inf|bs1'))
    # BS threshold 0.625 sensitivity (matching [WY25]/[WY26] calibration)
    configs.append(('V_txz', 'J_yi', 'dz_ch', 'U_zh', 0.625, False, 'V_txz|J_yi|dz_ch|U_zh|bs0625'))
    configs.append(('V_txz', 'J_zh8', 'dz_ch', 'U_zh', 0.625, False, 'V_txz|J_zh8|dz_ch|U_zh|bs0625'))
    configs.append(('V_renorm', 'J_zh8', 'dz_dmft_static', 'U_zh', 0.625, False, 'V_renorm|J_zh8|dz_dmft_static|U_zh|bs0625'))
    configs.append(('V_2txz', 'J_zh4', 'dz_ch', 'U_zh', 0.625, False, 'V_2txz|J_zh4|dz_ch|U_zh|bs0625'))
    # Diluted superexchange J*(1-|dz|)^2 sensitivity
    configs.append(('V_renorm', 'J_zh8', 'dz_dmft_static', 'U_zh', 1.0, True, 'V_renorm|J_zh8|dz_dmft_static|U_zh|bs1|dilJ'))
    configs.append(('V_renorm', 'J_zh8', 'dz_dmft_dyn', 'U_zh', 1.0, True, 'V_renorm|J_zh8|dz_dmft_dyn|U_zh|bs1|dilJ'))

    curves = {}
    if core_only:
        configs = configs[:len(core_keys)]
    for V_key, J_key, dz_key, U_key, bst, dilJ, label in configs:
        pts = []
        gap_rs = (4.3, 7.5, 8.0, 9.0) if label in (
            'V_txz|J_yi|dz_ch|U_zh|bs1',
            'V_renorm|J_zh8|dz_dmft_static|U_zh|bs1',
            'V_2txz|J_zh4|dz_ch|U_zh|bs1',
        ) else (8.0,)
        for i in range(len(P_grid)):
            t_eV = float(tr['t_x'][i])
            V_eV = float(V_map[V_key][i])
            J_eV = float(tr[J_key][i])
            U_eV = None if U_key == 'U_inf' else float(tr[U_key][i])
            dz = float(tr[dz_key][i])
            pt = _run_dsb_point(t_eV, V_eV, J_eV, U_eV, dz, mu_q, kg,
                                bs_thresh=bst, dilute_J=dilJ, compute_bkt=True, gap_ratios=gap_rs,
                                **BULK_BISECTION)
            pt['P'] = float(P_grid[i])
            pts.append(pt)
        Tp_arr = np.array([p['T_pair_K'] for p in pts])
        T03_arr = np.array([p['T_0p3_K'] for p in pts])
        Tbkt_arr = np.array([p['T_BKT_K']['8.0'] for p in pts])
        curves[label] = {
            'points': pts,
            'metrics_Tpair_vs_onset': _metrics_vs_exp(P_grid, Tp_arr, EXP_BULK_LI25_ONSET),
            'metrics_Tpair_vs_mid': _metrics_vs_exp(P_grid, Tp_arr, EXP_BULK_LI25_MID),
            'metrics_T0p3_vs_mid': _metrics_vs_exp(P_grid, T03_arr, EXP_BULK_LI25_MID),
            'metrics_TBKT_vs_zero': _metrics_vs_exp(P_grid, Tbkt_arr, EXP_BULK_LI25_ZERO),
            'metrics_TBKT_vs_mid': _metrics_vs_exp(P_grid, Tbkt_arr, EXP_BULK_LI25_MID),
        }
        print(f"  [A] {label:48s} Tp={np.round(Tp_arr[[0,2,4,6,9]]).astype(int).tolist()} TBKT={np.round(Tbkt_arr[[0,2,4,6,9]]).astype(int).tolist()}", flush=True)

    # Realistic t2, t3 check using [Ch26] Table 1 at P = [22, 30, 40, 60, 80] GPa
    P_t23 = np.array([22.0, 30.0, 40.0, 60.0, 80.0])
    tr23 = get_bulk_trajectory(P_t23)
    t23_pts = []
    for i, P in enumerate(P_t23):
        t = float(tr23['t_x_ch'][i])
        t2 = float(tr23['t2_ch'][i]) / t
        t3 = float(tr23['t3_ch'][i]) / t
        kg_r = make_kgrid(NK_PROD, t=1.0, t2=t2, t3=t3)
        mu_r = mu_for_nc(kg_r, float(tr23['nx_ch'][i]))
        pt = _run_dsb_point(t, float(tr23['V_tb'][i]), float(tr23['J_zh8'][i]),
                            float(tr23['U_zh'][i]), float(tr23['dz_ch'][i]), mu_r, kg_r,
                            cache_tag=f't23_{int(P)}', **BULK_BISECTION)
        pt['P'] = float(P)
        pt['t2_over_t'] = t2
        pt['t3_over_t'] = t3
        pt['nx_ch'] = float(tr23['nx_ch'][i])
        t23_pts.append(pt)
    print(f"  [A] t2-t3 check (V_txz, J_zh8, dz_ch): {[round(p['T_pair_K']) for p in t23_pts]}", flush=True)

    # Compute summary envelope across the core 24 ab-initio combinations (bs=1.0, U_zh)
    Tp_mat = np.array([[p['T_pair_K'] for p in curves[k]['points']] for k in core_keys])
    Tbkt_mat = np.array([[p['T_BKT_K']['8.0'] for p in curves[k]['points']] for k in core_keys])
    T03_mat = np.array([[p['T_0p3_K'] for p in curves[k]['points']] for k in core_keys])

    return {
        'P_grid': P_grid.tolist(),
        'inputs': {k: tr[k].tolist() for k in ['t_x', 'V_tb', 'U_zh', 'U_ve', 'J_yi', 'J_zh8', 'J_zh4', 'J_se_ve', 'dz_yi', 'dz_ch', 'dz_dmft_static', 'dz_dmft_dyn', 'nx_ch']},
        'sqrt_Zx': sqrt_Zx.tolist(),
        'core_keys': core_keys,
        'curves': curves,
        'realistic_t2t3_check': t23_pts,
        'core_24_envelope': {
            'T_pair_min_K': np.min(Tp_mat, axis=0).tolist(),
            'T_pair_med_K': np.median(Tp_mat, axis=0).tolist(),
            'T_pair_max_K': np.max(Tp_mat, axis=0).tolist(),
            'T_0p3_min_K': np.min(T03_mat, axis=0).tolist(),
            'T_0p3_med_K': np.median(T03_mat, axis=0).tolist(),
            'T_0p3_max_K': np.max(T03_mat, axis=0).tolist(),
            'T_BKT_min_K': np.min(Tbkt_mat, axis=0).tolist(),
            'T_BKT_med_K': np.median(Tbkt_mat, axis=0).tolist(),
            'T_BKT_max_K': np.max(Tbkt_mat, axis=0).tolist(),
        },
        'exp': {
            'onset': EXP_BULK_LI25_ONSET.tolist(),
            'mid': EXP_BULK_LI25_MID.tolist(),
            'zero': EXP_BULK_LI25_ZERO.tolist(),
        },
    }


def _shapley_decomp(p_a: dict, p_b: dict, mu_q: float, kg: dict) -> dict:
    """Enumerate the five-input Shapley sum for the calculated Delta T_pair.
    Players: ('dz', 'J', 't', 'V', 'U'). The sum identity holds up to roundoff.
    """
    players = ['dz', 'J', 't', 'V', 'U']
    n = len(players)
    cache = {}
    fact = [1, 1, 2, 6, 24, 120]

    for mask in range(1 << n):
        pars = {}
        for j, name in enumerate(players):
            pars[name] = p_b[name] if (mask & (1 << j)) else p_a[name]
        pt = _run_dsb_point(pars['t'], pars['V'], pars['J'], pars['U'], pars['dz'], mu_q, kg,
                            compute_bkt=False, **BULK_BISECTION)
        cache[mask] = pt['T_pair_K']

    phi = {name: 0.0 for name in players}
    for j, name in enumerate(players):
        bit = 1 << j
        for mask in range(1 << n):
            if mask & bit:
                continue
            s = bin(mask).count('1')
            w = fact[s] * fact[n - s - 1] / fact[n]
            phi[name] += w * (cache[mask | bit] - cache[mask])

    single_swap = {name: float(cache[1 << j] - cache[0]) for j, name in enumerate(players)}
    return {
        'T_a_K': float(cache[0]),
        'T_b_K': float(cache[(1 << n) - 1]),
        'Delta_T_K': float(cache[(1 << n) - 1] - cache[0]),
        'shapley_K': {k: float(v) for k, v in phi.items()},
        'sum_shapley_K': float(sum(phi.values())),
        'single_swap_from_a_K': single_swap,
        'players_lsb_first': players,
        'T_by_bitmask_K': [float(cache[m]) for m in range(1 << n)],
    }


def section_B_decomposition(kg: dict, mu_q: float) -> dict:
    """Shapley decomposition of Delta T_pair on the 15->30 and 30->80 GPa intervals."""
    Ps = np.array([15.0, 30.0, 80.0])
    tr = get_bulk_trajectory(Ps)
    Zx_inv = np.interp(Ps, [0.0, 14.1, 90.0], [1.65, 1.60, 1.29])
    sqrt_Zx = 1.0 / np.sqrt(Zx_inv)

    def make_state(i, V_mult_mode, J_key, dz_key):
        if V_mult_mode == 'V_txz':
            v = float(tr['V_tb'][i])
        elif V_mult_mode == 'V_renorm':
            v = float(2.0 * sqrt_Zx[i] * tr['V_tb'][i])
        else:
            v = float(2.0 * tr['V_tb'][i])
        return {'dz': float(tr[dz_key][i]), 'J': float(tr[J_key][i]),
                't': float(tr['t_x'][i]), 'V': v, 'U': float(tr['U_zh'][i])}

    cases = [
        ('V_txz', 'J_yi', 'dz_ch'),
        ('V_txz', 'J_zh8', 'dz_ch'),
        ('V_renorm', 'J_zh8', 'dz_dmft_static'),
        ('V_2txz', 'J_zh4', 'dz_ch'),
    ]
    out = {}
    for V_m, J_k, dz_k in cases:
        lbl = f'{V_m}|{J_k}|{dz_k}'
        r_rise = _shapley_decomp(make_state(0, V_m, J_k, dz_k), make_state(1, V_m, J_k, dz_k), mu_q, kg)
        r_fall = _shapley_decomp(make_state(1, V_m, J_k, dz_k), make_state(2, V_m, J_k, dz_k), mu_q, kg)
        out[lbl] = {'rise_15_to_30': r_rise, 'fall_30_to_80': r_fall}
        print(f"  [B] {lbl:35s} rise={r_rise['Delta_T_K']:+6.1f}K { {k:round(v,1) for k,v in r_rise['shapley_K'].items()} } | fall={r_fall['Delta_T_K']:+6.1f}K { {k:round(v,1) for k,v in r_fall['shapley_K'].items()} }", flush=True)
    return out


def section_C_strain_and_Ln(kg: dict, mu_q: float) -> dict:
    """Strained-film AP epitaxial strain trajectory and La2LnNi2O7 c-axis series ([Os26])."""
    # 1. AP epitaxial strain from [Yi25] Table 1 + [Zd25] RIXS ratio
    # Check exact TB delta_z for YI25_TB_STRAIN
    strain_tb = []
    for eps, sg, tx, tz, txz, tpz, exz in YI25_TB_STRAIN:
        occ = bilayer_tb_occupations(tx, tz, txz, tpz, exz, n_tot=1.5)
        J_yi = yi_strain_exchange(eps)
        # Use nearest/exact RIXS ratio where measured
        if eps in RIXS_STRAIN_RATIO:
            ratio, rerr = RIXS_STRAIN_RATIO[eps]
            J_rixs = RIXS_BULK_AP_JPERP_S12[0] * ratio
        else:
            J_rixs = None
        strain_tb.append({
            'strain_pct': eps, 'sg': sg, 't_x': abs(tx), 'V_tb': txz,
            'J_yi': J_yi, 'J_rixs': J_rixs, 'dz_tb': occ['delta_z'], 'nx_tb': occ['n_x'],
            'E_gamma_top_eV': occ['E_gamma_top'],
        })
    U_film_ap = 3.16  # [Zh26]/[Ve26] scaled AP U_z ~ 3.16 eV
    strain_results = []
    for row in strain_tb:
        t = row['t_x']
        res_row = dict(row)
        for J_lbl, J_val in [('J_yi', row['J_yi']), ('J_rixs', row['J_rixs'])]:
            if J_val is None:
                continue
            for dz_lbl, dz_val in [('dz0', 0.0), ('dz006', 0.06), ('dz014', 0.14)]:
                for V_lbl, V_val in [('V_txz', row['V_tb']), ('V_2txz', 2.0 * row['V_tb'])]:
                    pt = _run_dsb_point(t, V_val, J_val, U_film_ap, dz_val, mu_q, kg)
                    res_row[f'{J_lbl}|{V_lbl}|{dz_lbl}'] = {'Tp_K': pt['T_pair_K'], 'TBKT_K': pt['T_BKT_K']['8.0']}
        strain_results.append(res_row)
    print(f"  [C] Strain -2% RIXS (V_txz, dz=0/0.06/0.14): {[round(strain_results[2][f'J_rixs|V_txz|{d}']['Tp_K']) for d in ['dz0','dz006','dz014']]}", flush=True)
    print(f"  [C] Strain -2% Yi25 (V_txz, dz=0/0.06/0.14): {[round(strain_results[2][f'J_yi|V_txz|{d}']['Tp_K']) for d in ['dz0','dz006','dz014']]}", flush=True)

    # 2. [Os26] AP La2LnNi2O7 c-axis series (fixed a = 3.75 A, c: 20.73 -> 19.85 A)
    # Use -2% film baseline (t_x = 0.468, V_tb = 0.201, U = 3.16 eV) and scale J_perp(c) = J_0 * (c_0/c)^p
    # with p = 7 (Harrison t_pd ~ d^-3.5 => t_perp ~ d^-3.5 => J ~ t_perp^2 ~ d^-7) and p = 14 (V_pd^4).
    t_f, V_f, J0_sm = 0.468, 0.201, RIXS_BULK_AP_JPERP_S12[0] * RIXS_STRAIN_RATIO[-2.0][0]
    c0_sm = 20.51
    ln_results = []
    for ln, Tc_exp, c_A in EXP_FILM_OS26_LN_AP:
        row = {'Ln': ln, 'c_A': c_A, 'Tc_exp_onset_K': Tc_exp}
        for p_exp in [7, 14]:
            J_c = J0_sm * ((c0_sm / c_A) ** p_exp)
            row[f'J_p{p_exp}_eV'] = float(J_c)
            dz_list = [('dz002', 0.02), ('dz006', 0.06), ('dz014', 0.14)] if p_exp == 7 else [('dz006', 0.06)]
            for dz_lbl, dz_v in dz_list:
                for V_lbl, V_v in [('V_txz', V_f), ('V_2txz', 2.0 * V_f)]:
                    pt = _run_dsb_point(t_f, V_v, J_c, U_film_ap, dz_v, mu_q, kg, compute_bkt=False)
                    row[f'p{p_exp}|{V_lbl}|{dz_lbl}'] = float(pt['T_pair_K'])
        ln_results.append(row)
    print(f"  [C] Ln series (p=7, V_txz, dz=0.06): {[(r['Ln'], r['Tc_exp_onset_K'], round(r['p7|V_txz|dz006'])) for r in ln_results]}", flush=True)
    print(f"  [C] Ln series (p=7, V_2txz, dz=0.06): {[(r['Ln'], r['Tc_exp_onset_K'], round(r['p7|V_2txz|dz006'])) for r in ln_results]}", flush=True)
    return {'strain': strain_results, 'Ln_series': ln_results}


def section_D_film_pressure(kg: dict, mu_q: float) -> dict:
    """Strained-film hydrostatic pressure trajectory (P = 0..20 GPa), [Os26] & [Lq26].
    No direct pressurized-film (J, dz, U) table is used here.
    Construct non-fitted bracketed trajectories starting at AP -2% film (a=3.75, c=20.5 A)
    with bulk I4/mmm compression rates applied over 0..20 GPa.
    """
    P_f = np.array([0.0, 8.0, 12.0, 16.0, 20.0])
    # Starting AP -2% film TB ([Yi25] Table 1)
    t_ap, V_ap = 0.468, 0.201
    # Bulk I4/mmm relative compression rates from [Yi25] Table 1 (30 -> 50 GPa):
    # t_x: 0.522 -> 0.556 (+6.5% per 20 GPa); V_tb: 0.265 -> 0.286 (+7.9% per 20 GPa)
    t_P = t_ap * (1.0 + 0.065 * P_f / 20.0)
    V_P = V_ap * (1.0 + 0.079 * P_f / 20.0)
    # U_z(P) from [Ve26] bulk relative rise or fixed ~3.16 -> 3.85 eV
    U_P = 3.16 + (3.85 - 3.16) * (P_f / 20.0)
    J0_rixs = RIXS_BULK_AP_JPERP_S12[0] * RIXS_STRAIN_RATIO[-2.0][0]  # 0.1789 eV
    # 3 non-fitted J_perp(P) growth rates:
    # (1) [Ve26] bare 4t_z^2/U_z slope (+11% per 20 GPa in I4/mmm)
    # (2) [Zh26] TB2J slope (14.1->34.1 GPa: 0.226 -> 0.303 eV, +34% per 20 GPa)
    # (3) Illustrative fast rise motivated by the bulk [Yi25] pressure panel, anchored at RIXS J0.
    J_ve = J0_rixs * (1.0 + 0.11 * P_f / 20.0)
    J_zh = J0_rixs * (1.0 + 0.34 * P_f / 20.0)
    J_yi_f = J0_rixs * (1.0 + 1.15 * P_f / 20.0)  # approx I4/mmm slope 20->30 GPa / 15->25 GPa
    # 3 non-fitted dz(P) paths as gamma pocket approaches E_F:
    dz_paths = {
        'dz_const0': np.zeros_like(P_f),
        'dz_0_to_0065': 0.065 * (P_f / 20.0),
        'dz_006_to_014': 0.06 + 0.08 * (P_f / 20.0),
    }

    curves = {}
    for J_lbl, J_arr in [('J_ve', J_ve), ('J_zh', J_zh), ('J_yi_slope', J_yi_f)]:
        for dz_lbl, dz_arr in dz_paths.items():
            for V_lbl, V_mult in [('V_txz', 1.0), ('V_2txz', 2.0)]:
                lbl = f'{V_lbl}|{J_lbl}|{dz_lbl}'
                pts = []
                for i in range(len(P_f)):
                    pt = _run_dsb_point(float(t_P[i]), float(V_mult * V_P[i]), float(J_arr[i]),
                                        float(U_P[i]), float(dz_arr[i]), mu_q, kg)
                    pt['P'] = float(P_f[i])
                    pts.append(pt)
                curves[lbl] = pts
    for k in ['V_txz|J_zh|dz_0_to_0065', 'V_txz|J_zh|dz_006_to_014', 'V_2txz|J_ve|dz_0_to_0065', 'V_2txz|J_zh|dz_006_to_014']:
        print(f"  [D] {k:32s} Tp={[round(p['T_pair_K']) for p in curves[k]]} TBKT={[round(p['T_BKT_K']['8.0']) for p in curves[k]]}", flush=True)

    def experimental_rows(table):
        return [[float(x) if np.isfinite(x) else None for x in row] for row in table]

    return {
        'P_grid': P_f.tolist(),
        'inputs': {'t_P': t_P.tolist(), 'V_P': V_P.tolist(), 'U_P': U_P.tolist(),
                   'J_ve': J_ve.tolist(), 'J_zh': J_zh.tolist(), 'J_yi_slope': J_yi_f.tolist(),
                   **{k: a.tolist() for k, a in dz_paths.items()}},
        'curves': curves,
        'exp': {'Os26_Sm': experimental_rows(EXP_FILM_OS26_SM_P), 'Os26_Nd': experimental_rows(EXP_FILM_OS26_ND_P), 'Lq26_LaPr': EXP_FILM_LQ26_P_ONSET.tolist()},
    }


def section_E_film_doping(kg: dict) -> dict:
    """Strained-film hole doping trajectory ([Lu26] La2SmNi2O7+delta calibrated by Ca doping).
    Compare 3 orbital hole-partitioning models (re-solving exact Wannier two-orbital TB):
      1. TB no-gamma pocket ([Yi25] -2% strain U=4: eps_xz=1.138 eV, and U=2: eps_xz=0.947 eV)
      2. gamma-at-E_F (eps_xz lowered so E_gamma_top = 0 at dh=0)
      3. Linear delta_z = delta_z0 + dh (as assumed in [WY26])
    """
    deltas = EXP_FILM_LU26_DOPING[:, 0]  # [-0.16, -0.08, 0.00, 0.04, 0.16, 0.21]
    t_f, tz_f, V_f, tpz_f, exz_u4 = 0.468, -0.078, 0.201, -0.650, 1.138
    _, _, tx_u2, tz_u2, txz_u2, tpz_u2, exz_u2 = YI25_TB_STRAIN_U2
    # Find eps_xz putting gamma pocket top right at E_F at n_tot = 1.5
    exz_gamma = 0.35
    for exz_try in np.linspace(1.1, 0.0, 111):
        oc = bilayer_tb_occupations(-t_f, tz_f, V_f, tpz_f, float(exz_try), 1.5)
        if oc['E_gamma_top'] >= 0.0:
            exz_gamma = float(exz_try)
            break

    J_rixs = RIXS_BULK_AP_JPERP_S12[0] * RIXS_STRAIN_RATIO[-2.0][0]  # 0.1789 eV (0.382 t)
    J_yi = yi_strain_exchange(-2.0)  # ~0.284 eV
    J_wy = 0.10 * t_f  # 0.047 eV (assumed by [WY26])
    U_f = 3.16

    # Partitioning table
    part_models = {}
    for m_name, (tx_, tz_, txz_, tpz_, exz_) in [
        ('TB_no_gamma_U4', (-t_f, tz_f, V_f, tpz_f, exz_u4)),
        ('TB_no_gamma_U2', (tx_u2, tz_u2, txz_u2, tpz_u2, exz_u2)),
        ('TB_gamma_at_EF', (-t_f, tz_f, V_f, tpz_f, exz_gamma)),
    ]:
        rows = []
        for dh in deltas:
            oc = bilayer_tb_occupations(tx_, tz_, txz_, tpz_, exz_, n_tot=1.5 - float(dh))
            rows.append({'delta_O': float(dh), 'n_x': oc['n_x'], 'n_z': oc['n_z'],
                         'delta_z': oc['delta_z'], 'E_gamma_top': oc['E_gamma_top']})
        part_models[m_name] = rows
    # Print hole partitioning summary
    for mn, rows in part_models.items():
        print(f"  [E] Partition {mn:15s}: dz({rows[0]['delta_O']:+.2f}->{rows[-1]['delta_O']:+.2f}) = {rows[0]['delta_z']:+.3f} -> {rows[2]['delta_z']:+.3f} (0) -> {rows[-1]['delta_z']:+.3f}, n_x = {rows[0]['n_x']:.3f} -> {rows[2]['n_x']:.3f} -> {rows[-1]['n_x']:.3f}", flush=True)

    # Evaluate DSB along each partitioning + J model (adjusting mu_c to match n_x!)
    dsb_doping = {}
    for mn, rows in part_models.items():
        for J_lbl, J_val in [('J_rixs', J_rixs), ('J_yi', J_yi), ('J_wy01', J_wy)]:
            for V_lbl, V_mult in [('V_txz', 1.0), ('V_2txz', 2.0)]:
                if J_lbl == 'J_wy01' and V_lbl == 'V_2txz':
                    continue
                pts = []
                for r in rows:
                    mu_d = mu_for_nc(kg, r['n_x'])
                    pt = _run_dsb_point(t_f, V_mult * V_f, J_val, U_f, r['delta_z'], mu_d, kg)
                    pt['delta_O'] = r['delta_O']
                    pt['delta_z'] = r['delta_z']
                    pt['n_x'] = r['n_x']
                    pts.append(pt)
                dsb_doping[f'{mn}|{J_lbl}|{V_lbl}'] = pts

    # Also test [WY26] linear delta_z = dz0 + delta_O (for dz0 = 0.0, 0.10) with and without (1-|dz|)^2 dilution
    mu_050 = mu_for_nc(kg, 0.50)
    for dz0 in [0.0, 0.10]:
        for dilJ in [False, True]:
            for J_lbl, J_val in [('J_rixs', J_rixs), ('J_wy01', J_wy)]:
                pts = []
                for dh in deltas:
                    dz_v = dz0 + float(dh)
                    pt = _run_dsb_point(t_f, V_f, J_val, U_f, dz_v, mu_050, kg, dilute_J=dilJ)
                    pt['delta_O'] = float(dh)
                    pt['delta_z'] = dz_v
                    pts.append(pt)
                dsb_doping[f'linear_dz0_{dz0}|dil{int(dilJ)}|{J_lbl}|V_txz'] = pts

    for k in ['TB_no_gamma_U4|J_rixs|V_txz', 'TB_gamma_at_EF|J_rixs|V_txz', 'TB_no_gamma_U4|J_rixs|V_2txz',
              'linear_dz0_0.0|dil0|J_wy01|V_txz', 'linear_dz0_0.1|dil1|J_rixs|V_txz']:
        print(f"  [E] {k:38s}: {[round(p['T_pair_K']) for p in dsb_doping[k]]}", flush=True)

    return {
        'exz_gamma_at_EF_eV': exz_gamma,
        'exchange_eV': {'J_yi': J_yi, 'J_rixs': J_rixs, 'J_wy01': J_wy},
        'partitioning': part_models,
        'dsb_curves': dsb_doping,
        'exp_Lu26': EXP_FILM_LU26_DOPING.tolist(),
    }


def section_F_hund_sbmf_comparison(part_models: dict) -> dict:
    """Head-to-head comparison with competing one-orbital Hund t-J_perp SBMF ([Ch26b], arXiv:2603.14519v5)."""
    P_grid = np.array([0.0, 15.0, 18.0, 22.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0])
    tr = get_bulk_trajectory(P_grid)
    out = {'bulk_P': {}, 'strain': [], 'Ln_series': [], 'doping': {}}

    # Bulk pressure (pure SBMF & Gutzwiller check)
    for J_key in ['J_yi', 'J_zh8', 'J_zh4', 'J_se_ve']:
        for g_flag, g_lbl in [(False, 'pure'), (True, 'gutz')]:
            pts = []
            for i in range(len(P_grid)):
                t = float(tr['t_x'][i])
                J = float(tr[J_key][i])
                nx = float(tr['nx_ch'][i]) if P_grid[i] >= 15.0 else 0.50
                r = solve_hund_sbmf(J_perp=J / t, n_x=nx, t=1.0, nk=64, gutzwiller=g_flag)
                pts.append({
                    'P': float(P_grid[i]), 'n_x': nx, 'J_over_t': J / t,
                    'T_pair_K': float(r['T_pair'] * t * EV_TO_K),
                    'T_BEC_K': float(r['T_BEC'] * t * EV_TO_K),
                    'T_c_K': float(r['T_c'] * t * EV_TO_K),
                })
            out['bulk_P'][f'{J_key}|{g_lbl}'] = pts
            if g_lbl == 'pure':
                print(f"  [F] Hund bulk {J_key:8s}: {[round(p['T_pair_K']) for p in pts]}", flush=True)

    # Strain AP
    for eps, sg, tx, tz, txz, tpz, exz in YI25_TB_STRAIN:
        oc = bilayer_tb_occupations(tx, tz, txz, tpz, exz, 1.5)
        t = abs(tx)
        J_yi = yi_strain_exchange(eps)
        J_rx = RIXS_BULK_AP_JPERP_S12[0] * RIXS_STRAIN_RATIO[eps][0] if eps in RIXS_STRAIN_RATIO else None
        r_yi = solve_hund_sbmf(J_perp=J_yi / t, n_x=oc['n_x'], t=1.0, nk=64, gutzwiller=False)
        r_rx = solve_hund_sbmf(J_perp=J_rx / t, n_x=oc['n_x'], t=1.0, nk=64, gutzwiller=False) if J_rx else None
        out['strain'].append({
            'strain_pct': eps, 'n_x': oc['n_x'], 'J_yi_eV': J_yi, 'J_rixs_eV': J_rx,
            'Tp_Jyi_K': float(r_yi['T_pair'] * t * EV_TO_K),
            'Tp_Jrixs_K': float(r_rx['T_pair'] * t * EV_TO_K) if r_rx else None,
        })

    # Ln series (p=7)
    t_f, J0_sm, c0_sm = 0.468, RIXS_BULK_AP_JPERP_S12[0] * RIXS_STRAIN_RATIO[-2.0][0], 20.51
    for ln, Tc_exp, c_A in EXP_FILM_OS26_LN_AP:
        J_c = J0_sm * ((c0_sm / c_A) ** 7)
        r = solve_hund_sbmf(J_perp=J_c / t_f, n_x=0.50, t=1.0, nk=64, gutzwiller=False)
        out['Ln_series'].append({'Ln': ln, 'c_A': c_A, 'Tc_exp_K': Tc_exp, 'J_p7_eV': float(J_c), 'Tp_K': float(r['T_pair'] * t_f * EV_TO_K)})

    # Hole doping ([Lu26])
    J_yi_m2 = yi_strain_exchange(-2.0)
    for mn, rows in part_models.items():
        for J_lbl, J_val in [('J_rixs', J0_sm), ('J_yi', J_yi_m2), ('J_0p8t', 0.8 * t_f)]:
            pts = []
            for rr in rows:
                r = solve_hund_sbmf(J_perp=J_val / t_f, n_x=rr['n_x'], t=1.0, nk=64, gutzwiller=False)
                pts.append({'delta_O': rr['delta_O'], 'n_x': rr['n_x'], 'J_eV': J_val, 'T_pair_K': float(r['T_pair'] * t_f * EV_TO_K)})
            out['doping'][f'{mn}|{J_lbl}'] = pts
    print(f"  [F] Hund doping TB_no_gamma_U4|J_0p8t: {[round(p['T_pair_K']) for p in out['doping']['TB_no_gamma_U4|J_0p8t']]}", flush=True)
    print(f"  [F] Hund doping TB_no_gamma_U4|J_rixs: {[round(p['T_pair_K']) for p in out['doping']['TB_no_gamma_U4|J_rixs']]}", flush=True)
    return out


def main():
    t0 = time.time()
    kg = make_kgrid(NK_PROD, t=1.0)
    mu_q = mu_for_nc(kg, 0.56)  # realistic n_x ~ 0.56 ([Ch26])
    print(f"Starting PC-008365 full trajectory suite (nk={NK_PROD}, mu_q={mu_q:.4f})...", flush=True)

    print("\n--- Section A: Bulk La3Ni2O7 hydrostatic pressure ---", flush=True)
    secA = section_A_bulk_pressure(kg, mu_q)

    print("\n--- Section B: Shapley decomposition ---", flush=True)
    secB = section_B_decomposition(kg, mu_q)

    print("\n--- Section C: Strained films (AP strain & Ln series) ---", flush=True)
    secC = section_C_strain_and_Ln(kg, mu_q)

    print("\n--- Section D: Strained films under hydrostatic pressure ---", flush=True)
    secD = section_D_film_pressure(kg, mu_q)

    print("\n--- Section E: Strained films hole doping ([Lu26]) ---", flush=True)
    secE = section_E_film_doping(kg)

    print("\n--- Section F: Competing Hund t-J_perp SBMF baseline ---", flush=True)
    secF = section_F_hund_sbmf_comparison(secE['partitioning'])

    write_results(mu_q, secA, secB, secC, secD, secE, secF)
    print(f"Saved trajectories_results.json in {time.time()-t0:.1f}s", flush=True)


def write_results(mu_q, secA, secB, secC, secD, secE, secF):
    payload = {
        'meta': {'nk': NK_PROD, 'mu_q_bulk': mu_q, 'M_win': M_WIN_PROD,
                 'M_sum': M_SUM_PROD, 'T_min': T_MIN_PROD, 'N_freq': NFREQ_PROD,
                 'n_T_scan': N_TSCAN, 'T_max': 0.18, 'solver_tol': 4e-6,
                 'bulk_bisection': BULK_BISECTION, 'film_bisection': FILM_BISECTION,
                 'bulk_bisection_scope': 'all of sections A and B',
                 'T_units': 'K for outputs, hopping units for solver settings',
                 'zero_pair': 'No crossing detected in the scan',
                 'BKT_method_8': 'root = bracketed, low_T_estimate = pi*rho(0.1 Tp)/2, upper_cap = 0.995 Tp',
                 'hund_nk': 64},
        'A_bulk_pressure': secA,
        'B_shapley_decomposition': secB,
        'C_strain_and_Ln': secC,
        'D_film_pressure': secD,
        'E_film_doping': secE,
        'F_hund_sbmf': secF,
    }
    out_path = os.path.join(HERE, 'trajectories_results.json')
    with open(out_path, 'w') as f:
        json.dump(payload, f, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
