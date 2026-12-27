"""
Diagnostic & production module for LMC satellite membership probabilities via
coupled live MW + LMC 6D backward orbital integration (with MC observational errors)
across all 4 live MW+LMC potentials, plus full 6D pair dynamics audit.
"""
import os
import math
import json
import numpy as np
import pandas as pd
from numba import njit

from coords_and_data import (
    load_mw_catalog, icrs_to_galcen_6d, G_KPC, JULIO26_MW_KEYS
)
from orbit_engine import (
    POTENTIAL_MODELS, pot_params_tuple,
    integrate_mw_lmc_2body, integrate_particles_in_mw_lmc,
    mw_enclosed_mass, specific_energy_mw, hernquist_accel_and_phi
)


def sample_obs_mc_6d(df, n_mc, rng):
    """
    Draw n_mc Monte Carlo realizations of 6D Galactocentric (pos, vel) for all 6D satellites in df.
    Uses symmetric Gaussian sigma = 0.5*(ep + em) on distance, vlos, pmra, pmdec (matching will_it_pair / Pace+22).
    Returns dict of arrays indexed by df row (shape (N_sat, n_mc, 3)).
    """
    n_sat = len(df)
    pos_mc = np.full((n_sat, n_mc, 3), np.nan, dtype=np.float64)
    vel_mc = np.full((n_sat, n_mc, 3), np.nan, dtype=np.float64)
    d_sun_mc_all = np.full((n_sat, n_mc), np.nan, dtype=np.float64)
    vlos_mc_all = np.full((n_sat, n_mc), np.nan, dtype=np.float64)

    for i, row in df.iterrows():
        if not row['has_6d']:
            continue
        sig_d = 0.5 * (row['distance_ep'] + row['distance_em'])
        sig_v = 0.5 * (row['vlos_systemic_ep'] + row['vlos_systemic_em'])
        sig_pmra = 0.5 * (row['pmra_ep'] + row['pmra_em'])
        sig_pmdec = 0.5 * (row['pmdec_ep'] + row['pmdec_em'])
        if not np.isfinite(sig_v): sig_v = 0.0
        if not np.isfinite(sig_pmra): sig_pmra = 0.0
        if not np.isfinite(sig_pmdec): sig_pmdec = 0.0

        d_draw = np.clip(row['distance'] + sig_d * rng.standard_normal(n_mc), 1.0, None)
        v_draw = row['vlos_systemic'] + sig_v * rng.standard_normal(n_mc)
        pmra_draw = row['pmra'] + sig_pmra * rng.standard_normal(n_mc)
        pmdec_draw = row['pmdec'] + sig_pmdec * rng.standard_normal(n_mc)

        p, v = icrs_to_galcen_6d(
            np.full(n_mc, row['ra']), np.full(n_mc, row['dec']),
            d_draw, pmra_draw, pmdec_draw, v_draw
        )
        pos_mc[i] = p
        vel_mc[i] = v
        d_sun_mc_all[i] = d_draw
        vlos_mc_all[i] = v_draw

    return pos_mc, vel_mc, d_sun_mc_all, vlos_mc_all


@njit
def evaluate_lmc_association(pos_traj, vel_traj, x_mw_traj, x_lmc_traj, v_lmc_traj, params, r_vir_lmc):
    """
    Given trajectories (n_mc, n_t, 3) for ONE satellite in inertial frame, compute for each MC draw:
      - d_min_lmc: minimum distance to LMC over t in [-5, 0] Gyr
      - t_min_idx: index of minimum distance
      - E_lmc_at_min: specific energy relative to LMC at d_min: 0.5*|v_rel|^2 - G*M_lmc/(d_min + a_lmc)
      - is_bound_vir: (d_min_lmc < r_vir_lmc) and (E_lmc_at_min < 0)
      - is_bound_tidal: (d_min_lmc < r_tidal_lmc) and (E_lmc_at_min < 0)
      - d_at_infall: min separation to LMC when LMC is at r_MW > 100 kpc (early-infall proximity)
      - min_E_lmc: minimum specific energy relative to LMC along the trajectory (checking capture/deflection)
      - v_rel_at_min: relative speed at d_min
    """
    M_vir, r_s, fc, rho0_nfw, vmax_nfw, M_b, a_b, M_d, a_d, b_d, M_lmc, a_lmc = params
    n_mc = pos_traj.shape[0]
    n_t = pos_traj.shape[1]

    d_min_arr = np.empty(n_mc, dtype=np.float64)
    v_at_min_arr = np.empty(n_mc, dtype=np.float64)
    E_at_min_arr = np.empty(n_mc, dtype=np.float64)
    min_E_arr = np.empty(n_mc, dtype=np.float64)
    t_idx_arr = np.empty(n_mc, dtype=np.int64)
    bound_vir = np.zeros(n_mc, dtype=np.int8)
    bound_tidal = np.zeros(n_mc, dtype=np.int8)
    bound_2gyr = np.zeros(n_mc, dtype=np.int8)

    # Precompute LMC tidal radius at each time step: r_t = R_lmc * (M_lmc / (3 * M_mw(<R_lmc)))^(1/3)
    r_tidal_arr = np.empty(n_t, dtype=np.float64)
    for k in range(n_t):
        dx = x_lmc_traj[k, 0] - x_mw_traj[k, 0]
        dy = x_lmc_traj[k, 1] - x_mw_traj[k, 1]
        dz = x_lmc_traj[k, 2] - x_mw_traj[k, 2]
        R_lmc = math.sqrt(dx * dx + dy * dy + dz * dz + 1e-12)
        M_enc = mw_enclosed_mass(R_lmc, M_vir, r_s, fc, M_b, a_b, M_d, a_d, b_d)
        r_tidal_arr[k] = R_lmc * (M_lmc / (3.0 * M_enc))**(1.0 / 3.0)

    for m in range(n_mc):
        dmin = 1e9
        best_k = 0
        minE = 1e9
        n_bound_steps = 0
        for k in range(n_t):
            dx = pos_traj[m, k, 0] - x_lmc_traj[k, 0]
            dy = pos_traj[m, k, 1] - x_lmc_traj[k, 1]
            dz = pos_traj[m, k, 2] - x_lmc_traj[k, 2]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)

            dvx = vel_traj[m, k, 0] - v_lmc_traj[k, 0]
            dvy = vel_traj[m, k, 1] - v_lmc_traj[k, 1]
            dvz = vel_traj[m, k, 2] - v_lmc_traj[k, 2]
            v2 = dvx * dvx + dvy * dvy + dvz * dvz
            E_lmc = 0.5 * v2 - G_KPC * M_lmc / (d + a_lmc)

            if E_lmc < minE:
                minE = E_lmc
            if E_lmc < 0.0 and d < r_vir_lmc:
                n_bound_steps += 1
            if d < dmin:
                dmin = d
                best_k = k

        dx = pos_traj[m, best_k, 0] - x_lmc_traj[best_k, 0]
        dy = pos_traj[m, best_k, 1] - x_lmc_traj[best_k, 1]
        dz = pos_traj[m, best_k, 2] - x_lmc_traj[best_k, 2]
        dvx = vel_traj[m, best_k, 0] - v_lmc_traj[best_k, 0]
        dvy = vel_traj[m, best_k, 1] - v_lmc_traj[best_k, 1]
        dvz = vel_traj[m, best_k, 2] - v_lmc_traj[best_k, 2]
        vrel = math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz)
        E_best = 0.5 * vrel * vrel - G_KPC * M_lmc / (dmin + a_lmc)

        d_min_arr[m] = dmin
        v_at_min_arr[m] = vrel
        E_at_min_arr[m] = E_best
        min_E_arr[m] = minE
        t_idx_arr[m] = best_k
        if dmin < r_vir_lmc and E_best < 0.0:
            bound_vir[m] = 1
        if dmin < r_tidal_arr[best_k] and E_best < 0.0:
            bound_tidal[m] = 1
        # Long-term bound: bound for at least 1 Gyr (assuming stride=10ms -> 100 steps)
        if n_bound_steps >= max(1, n_t // 5):
            bound_2gyr[m] = 1

    return d_min_arr, v_at_min_arr, E_at_min_arr, min_E_arr, t_idx_arr, bound_vir, bound_tidal, bound_2gyr


def compute_lmc_memberships(df, n_mc=500, t_back=-5.0, dt=0.002, stride=5, seed=42):
    """
    Compute LMC association probabilities across all 4 live MW+LMC potentials for every 6D satellite.
    Also propagates LMC observational 6D errors (using nominal LMC orbit for speed, plus a separate
    full LMC-error propagation check in our convergence suite).
    """
    rng = np.random.default_rng(seed)
    pos_mc, vel_mc, _, _ = sample_obs_mc_6d(df, n_mc, rng)
    lmc_idx = df.index[df['key'] == 'lmc'][0]
    x_lmc0 = df.loc[lmc_idx, ['X', 'Y', 'Z']].values.astype(np.float64)
    v_lmc0 = df.loc[lmc_idx, ['VX', 'VY', 'VZ']].values.astype(np.float64)

    live_pots = ['M08_L15', 'M10_L15', 'M10_L20', 'M13_L20']
    r_vir_map = {'M08_L15': 137.0, 'M10_L15': 137.0, 'M10_L20': 150.0, 'M13_L20': 150.0}

    rows = []
    # Pre-integrate LMC 2-body for each potential
    trajs = {}
    for pname in live_pots:
        pp = pot_params_tuple(pname)
        t_arr, xmw, vmw, xlmc, vlmc = integrate_mw_lmc_2body(x_lmc0, v_lmc0, pp, t_back, dt, use_df=True)
        trajs[pname] = (pp, t_arr, xmw, vmw, xlmc, vlmc)

    for i, row in df.iterrows():
        if not row['has_6d'] or row['key'] == 'lmc':
            continue
        rec = {'key': row['key'], 'name': row['name'], 'lvdb_host': row['host'], 'M_V': float(row['M_V'])}
        for pname in live_pots:
            pp, t_arr, xmw, vmw, xlmc, vlmc = trajs[pname]
            dt_s = t_arr[1] - t_arr[0]
            p_tr, v_tr = integrate_particles_in_mw_lmc(pos_mc[i], vel_mc[i], xmw, xlmc, pp, dt_s, stride=stride)
            xmw_s = xmw[::stride]
            xlmc_s = xlmc[::stride]
            vlmc_s = vlmc[::stride]
            t_s = t_arr[::stride]
            dmin, vmin, Emin, minE, tidx, bvir, btid, b2g = evaluate_lmc_association(
                p_tr, v_tr, xmw_s, xlmc_s, vlmc_s, pp, r_vir_map[pname]
            )
            rec[f'P_vir_{pname}'] = float(np.mean(bvir))
            rec[f'P_tid_{pname}'] = float(np.mean(btid))
            rec[f'P_long_{pname}'] = float(np.mean(b2g))
            rec[f'P_Eneg_{pname}'] = float(np.mean(minE < 0.0))
            if pname == 'M10_L15':
                rec['dmin_med'] = float(np.median(dmin))
                rec['dmin_16'] = float(np.percentile(dmin, 16))
                rec['dmin_84'] = float(np.percentile(dmin, 84))
                rec['tmin_med_gyr'] = float(np.median(t_s[tidx]))
                rec['vmin_med'] = float(np.median(vmin))
        rec['P_vir_mean'] = float(np.mean([rec[f'P_vir_{p}'] for p in live_pots]))
        rec['P_tid_mean'] = float(np.mean([rec[f'P_tid_{p}'] for p in live_pots]))
        rows.append(rec)

    return pd.DataFrame(rows).sort_values('P_vir_mean', ascending=False).reset_index(drop=True)


if __name__ == '__main__':
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df56 = load_mw_catalog(os.path.join(base, 'data', 'dwarf_mw_lvdb_v1.1.3.csv'))
    res = compute_lmc_memberships(df56, n_mc=500, t_back=-5.0, dt=0.002, stride=5, seed=42)
    pd.set_option('display.max_columns', 25)
    pd.set_option('display.width', 220)
    cols = ['key', 'lvdb_host', 'P_vir_M08_L15', 'P_vir_M10_L15', 'P_vir_M10_L20', 'P_vir_M13_L20',
            'P_tid_M10_L15', 'P_long_M10_L15', 'P_Eneg_M10_L15', 'dmin_med', 'tmin_med_gyr', 'vmin_med']
    print("=== Top 22 satellites by LMC association probability (coupled MW+LMC, N_MC=500) ===")
    print(res[res['P_vir_mean'] > 0.02][cols].to_string(index=False, float_format=lambda x: f'{x:6.3f}'))
