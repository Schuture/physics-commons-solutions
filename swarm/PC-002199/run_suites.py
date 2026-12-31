"""
run_suites.py — Master reproducible driver for all 5 numerical experiment suites
of PC-002199 ("What causes slabs and mantle plumes to turn near 1,000 km depth?").

Usage:
  python3 run_suites.py --suite suite1       # Pure 1D viscosity step vs hill (parity asymmetry)
  python3 run_suites.py --suite suite2       # Wind refraction test + coupled simultaneous slab+plume box
  python3 run_suites.py --suite suite3       # Full co-deflection regime map (Delta_rho_LM x gamma_660 x r_eta x B_p)
  python3 run_suites.py --suite suite4       # Geographical variability (LVZ vs BEAMS) + Arrhenius/Non-Newtonian
  python3 run_suites.py --suite convergence      # Mesh (96x48..320x160), CFL halving, box-width, and MIC-ppc checks
  python3 run_suites.py --suite revision_checks  # Prescribed-depth (1500 km), linear wind, fixed-wind time, and same-time coupled checks
  python3 run_suites.py --suite all              # Run all suites sequentially
"""

import os
import sys
import json
import time
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mantle_models import run_simulation, background_viscosity, D_KM
from stokes2d import assemble_stokes_matrix, solve_stokes, harmonic_vertex_viscosity
from analytical_theory import solve_2d_plate_propagator, solve_2d_slab_propagator

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
SNAP_DIR = os.path.join(DATA_DIR, 'snapshots')
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(SNAP_DIR, exist_ok=True)


def _strip_snap(res, snap_name=None):
    """Save snapshot to compressed npz (if requested) and return JSON-clean dict."""
    if 'snapshot' in res:
        if snap_name:
            np.savez_compressed(os.path.join(SNAP_DIR, f'{snap_name}.npz'), **res['snapshot'])
        res = {k: v for k, v in res.items() if k != 'snapshot'}
    return res


def _clean_json(obj):
    if isinstance(obj, dict):
        return {k: _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean_json(v) for v in obj]
    if isinstance(obj, float) and (np.isnan(obj) or np.isinf(obj)):
        return None
    return obj


# ---------------------------------------------------------------------------
# SUITE 1: Pure 1D Viscosity Structure (Step vs Hill) — Parity Asymmetry
# ---------------------------------------------------------------------------
def run_suite1():
    print("=== SUITE 1: Pure 1D Viscosity Step vs Viscosity Hill (192x96) ===", flush=True)
    nx, nz = 192, 96
    out = {'step_const_alpha': [], 'step_earth_alpha': [], 'hill': []}

    # 1A: Pure 1D viscosity step at z_v = 1000 km, constant alpha (clean test of Analytical Law 1!)
    # Match plume t_end so conduit crosses 1000 km cleanly for every r_eta
    r_plume_times = [(1.0, 15.0), (3.0, 28.0), (10.0, 55.0), (30.0, 130.0), (100.0, 420.0)]
    for r_eta, t_p in r_plume_times:
        res_p = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, r_eta=r_eta, t_end_Myr=t_p,
            depth_alpha=False, cfl=0.40, max_steps=1800,
            save_snapshot=(r_eta in (1.0, 30.0))
        ))
        res_p = _strip_snap(res_p, f's1_plume_step_r{int(r_eta)}' if r_eta in (1.0, 30.0) else None)

        # Slab evaluated at t=35 Myr (transient interaction) and t=80 Myr (long-term sinking)
        res_s35 = run_simulation(dict(
            mode='slab', nx=nx, nz=nz, r_eta=r_eta, t_end_Myr=35.0,
            depth_alpha=False, cfl=0.40, max_steps=1200,
            save_snapshot=(r_eta in (1.0, 30.0))
        ))
        res_s35 = _strip_snap(res_s35, f's1_slab35_step_r{int(r_eta)}' if r_eta in (1.0, 30.0) else None)

        res_s80 = run_simulation(dict(
            mode='slab', nx=nx, nz=nz, r_eta=r_eta, t_end_Myr=80.0,
            depth_alpha=False, cfl=0.40, max_steps=1600
        ))

        row = {'r_eta': r_eta, 'plume': res_p['plume'], 'slab_35Myr': res_s35['slab'], 'slab_80Myr': res_s80['slab'],
               'wall_s': res_p['wall_s'] + res_s35['wall_s'] + res_s80['wall_s']}
        out['step_const_alpha'].append(row)
        p = res_p['plume']; s35 = res_s35['slab']; s80 = res_s80['slab']
        print(f"  Step(const-a) r={r_eta:5.1f} | Plume: aU/aL={p['width_ratio_aU_over_aL']:.3f}, wU/wL={p['vel_ratio_wU_over_wL']:.2f}, spread={p['LMPZ_spread_ratio']:.2f} ({p['regime']}) | "
              f"Slab35: z_cm={s35['z_cm_km']:.0f}, asp={s35['aspect_W_over_H']:.2f} | Slab80: z_cm={s80['z_cm_km']:.0f} ({s80['regime']})", flush=True)

    # 1B: Earth depth-dependent alpha(z) step at r_eta = 1, 10, 30, 100
    for r_eta, t_p in [(1.0, 18.0), (10.0, 75.0), (30.0, 190.0), (100.0, 520.0)]:
        res_p = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, r_eta=r_eta, t_end_Myr=t_p,
            depth_alpha=True, cfl=0.40, max_steps=2000
        ))
        res_s = run_simulation(dict(
            mode='slab', nx=nx, nz=nz, r_eta=r_eta, t_end_Myr=60.0,
            depth_alpha=True, cfl=0.40, max_steps=1400
        ))
        out['step_earth_alpha'].append({'r_eta': r_eta, 'plume': res_p['plume'], 'slab_60Myr': res_s['slab']})
        p = res_p['plume']; s = res_s['slab']
        print(f"  Step(Earth-a) r={r_eta:5.1f} | Plume: wU/wL={p['vel_ratio_wU_over_wL']:.2f}, aU/aL={p['width_ratio_aU_over_aL']:.3f} ({p['regime']}) | "
              f"Slab60: z_cm={s['z_cm_km']:.0f} ({s['regime']})", flush=True)

    # 1C: Non-monotonic Mid-Mantle Viscosity Hill (peak at 1400 km, sigma=320 km)
    for r_peak, t_p in [(30.0, 160.0), (100.0, 420.0)]:
        res_p = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, visc_model='hill', r_eta=r_peak,
            z_peak_km=1400.0, sigma_hill_km=320.0, t_end_Myr=t_p,
            depth_alpha=True, cfl=0.40, max_steps=2000,
            save_snapshot=(r_peak == 100.0)
        ))
        res_p = _strip_snap(res_p, 's1_plume_hill_r100' if r_peak == 100.0 else None)
        res_s = run_simulation(dict(
            mode='slab', nx=nx, nz=nz, visc_model='hill', r_eta=r_peak,
            z_peak_km=1400.0, sigma_hill_km=320.0, t_end_Myr=80.0,
            depth_alpha=True, cfl=0.40, max_steps=1500,
            save_snapshot=(r_peak == 100.0)
        ))
        res_s = _strip_snap(res_s, 's1_slab_hill_r100' if r_peak == 100.0 else None)
        # Also measure deep broadening on lower flank of hill (1600-2200 km vs 500-800 km)
        out['hill'].append({'r_peak': r_peak, 'plume': res_p['plume'], 'slab_80Myr': res_s['slab']})
        p = res_p['plume']; s = res_s['slab']
        print(f"  Hill(z=1400)  r={r_peak:5.1f} | Plume: z_top={p['z_top_km']:.0f}, W_LM={p['W_LM_eff_km']:.0f}, W_UM={p['W_UM_eff_km']:.0f}, wU/wL={p['vel_ratio_wU_over_wL']:.2f} ({p['regime']}) | "
              f"Slab80: z_cm={s['z_cm_km']:.0f}, asp={s['aspect_W_over_H']:.2f} ({s['regime']})", flush=True)

    path = os.path.join(DATA_DIR, 'suite1_viscosity.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


# ---------------------------------------------------------------------------
# SUITE 2: Ambient Wind Refraction Test & Coupled Simultaneous Slab+Plume Box
# ---------------------------------------------------------------------------
def run_suite2():
    print("=== SUITE 2: Wind Refraction & Coupled Slab+Plume Box ===", flush=True)
    out = {'plate_wind_thermal': [], 'plate_wind_fixed_U2': [], 'plate_wind_thermochem': [], 'coupled_box': []}

    # 2A: Plate-driven horizontal shear u(x,0) = U0*sin(pi*x/Lx) in Lx=5800 km (192x96)
    # Place plume at x = 2900 km (where sin(pi*x/Lx) = 1 => peak horizontal return flow right across plume!)
    # Scale U_plate with 1/r_eta^{0.5} or keep fixed Earth-like U_plate=3 cm/yr (so Pe_wind stays realistic!)
    # Actually: keep U_plate proportional to plume LM ascent speed so theta_L stays ~15-35 deg (cleanly measurable!)
    # Wait: better to keep FIXED U_plate (e.g., 4 cm/yr for r=1, 2.5 cm/yr for r=10..300) AND record exact theta_L, theta_U, and tan(theta_U)/tan(theta_L)!
    nx, nz = 192, 96
    wind_cases = [
        (1.0,   16.0,  12.0),
        (10.0,  60.0,   4.0),
        (30.0,  140.0,  2.0),
        (100.0, 380.0,  1.2),
        (300.0, 950.0,  1.0),
    ]
    for r_eta, t_p, U_pl in wind_cases:
        res = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, Lx_km=5800.0, r_eta=r_eta, t_end_Myr=t_p,
            depth_alpha=False, bc_top='plate_sin', U_plate_cm_yr=U_pl,
            cfl=0.40, max_steps=5000,
            save_snapshot=(r_eta in (30.0, 300.0))
        ))
        res = _strip_snap(res, f's2_wind_therm_r{int(r_eta)}' if r_eta in (30.0, 300.0) else None)
        p = res['plume']
        out['plate_wind_thermal'].append({'r_eta': r_eta, 'U_plate_cm_yr': U_pl, 't_end_Myr': res['t_end_Myr'], 'steps': res['steps'], 'plume': p})
        print(f"  Wind(thermal) r={r_eta:5.1f} U={U_pl:4.1f} | th_L={p['theta_L_deg']:.1f}deg, th_U={p['theta_U_deg']:.1f}deg, "
              f"Refr={p['refraction_tanU_over_tanL']:.2f}, uETZ/uLM={p['u_ETZ_over_u_LM']:.2f}, wU/wL={p['vel_ratio_wU_over_wL']:.2f} ({p['regime']})", flush=True)

    # 2A-fixed: Strictly constant plate speed U_plate = 2.0 cm/yr across r_eta in [1, 10, 30, 100, 300]
    for r_eta, t_p in [(1.0, 14.0), (10.0, 50.0), (30.0, 125.0), (100.0, 360.0), (300.0, 950.0)]:
        res = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, Lx_km=5800.0, r_eta=r_eta, t_end_Myr=t_p,
            depth_alpha=False, bc_top='plate_sin', U_plate_cm_yr=2.0,
            cfl=0.40, max_steps=5000
        ))
        p = res['plume']
        out['plate_wind_fixed_U2'].append({'r_eta': r_eta, 'U_plate_cm_yr': 2.0, 't_end_Myr': res['t_end_Myr'], 'steps': res['steps'], 'plume': p})
        print(f"  FixedU=2.0    r={r_eta:5.1f} (t={res['t_end_Myr']:5.1f}, {res['steps']:4d}st) | th_L={p['theta_L_deg']:.2f}deg, th_U={p['theta_U_deg']:.2f}deg, "
              f"uETZ/uLM={p['u_ETZ_over_u_LM']:.2f}, wU/wL={p['vel_ratio_wU_over_wL']:.3f} ({p['regime']})", flush=True)

    # 2B: Same plate wind at r_eta=30 with MODEST compositional density step (drho_LM=35 kg/m^3 -> plume slows at 1000 km!)
    for drho_lm, U_pl in [(25.0, 2.0), (40.0, 2.0), (50.0, 2.0)]:
        res = run_simulation(dict(
            mode='plume', nx=nx, nz=nz, Lx_km=5800.0, r_eta=30.0, t_end_Myr=200.0,
            depth_alpha=True, drho_LM_kg_m3=drho_lm, gamma_660=-1.5,
            bc_top='plate_sin', U_plate_cm_yr=U_pl, cfl=0.40, max_steps=2000,
            save_snapshot=(drho_lm == 40.0)
        ))
        res = _strip_snap(res, 's2_wind_tc_drho40' if drho_lm == 40.0 else None)
        p = res['plume']
        out['plate_wind_thermochem'].append({'drho_LM_kg_m3': drho_lm, 'U_plate_cm_yr': U_pl, 'plume': p})
        print(f"  Wind(TC) drho={drho_lm:4.0f} | z_top={p['z_top_km']:.0f}, th_L={p['theta_L_deg']}, th_U={p['theta_U_deg']}, "
              f"spread={p['LMPZ_spread_ratio']:.2f}, x_off={p['x_offset_km']} ({p['regime']})", flush=True)

    # 2C: Coupled Simultaneous Slab + Plume in ONE 8700 x 2900 km box (288x96, NO imposed plate velocity!)
    # Plume is strictly centered at x_plume_km = Lx/2 = 4350 km (eliminating side-wall reflection bias,
    # verified by explicit no-slab control giving theta_U = 0.000 deg!). Slab trench at x_trench_km = 1950 km
    # (2,400 km trench-to-plume separation).
    coupled_specs = [
        ('coupled_r30_noslab_ctrl', dict(mode='plume', r_eta=30.0, t_end_Myr=150.0, drho_LM_kg_m3=0.0,  gamma_660=0.0)),
        ('coupled_r1_thermal',      dict(mode='coupled', r_eta=1.0,  t_end_Myr=22.0,  drho_LM_kg_m3=0.0,  gamma_660=0.0)),
        ('coupled_r30_thermal',     dict(mode='coupled', r_eta=30.0, t_end_Myr=150.0, drho_LM_kg_m3=0.0,  gamma_660=0.0)),
        ('coupled_r30_g660',        dict(mode='coupled', r_eta=30.0, t_end_Myr=160.0, drho_LM_kg_m3=0.0,  gamma_660=-2.5)),
        ('coupled_r30_TC_LMPZ',     dict(mode='coupled', r_eta=30.0, t_end_Myr=180.0, drho_LM_kg_m3=50.0, gamma_660=-2.0)),
    ]
    for name, extra in coupled_specs:
        cfg = dict(
            nx=288, nz=96, Lx_km=8700.0,
            x_trench_km=1950.0, x_plume_km=4350.0,
            depth_alpha=True, cfl=0.40, max_steps=2000, save_snapshot=True
        )
        cfg.update(extra)
        res = run_simulation(cfg)
        res = _strip_snap(res, f's2_{name}')
        out['coupled_box'].append({'name': name, 'params': extra, 'slab': res.get('slab'), 'plume': res['plume'], 'wall_s': res['wall_s']})
        s = res.get('slab'); p = res['plume']
        s_str = f"z_cm={s['z_cm_km']:.0f}, asp={s['aspect_W_over_H']:.2f} ({s['regime']})" if s else "none (0-deg wall ctrl)"
        print(f"  {name:24s} ({res['wall_s']:.1f}s) | Slab: {s_str} | "
              f"Plume: z_top={p['z_top_km']:.0f}, spr={p['LMPZ_spread_ratio']:.2f}, thL={p['theta_L_deg']:.2f}, thU={p['theta_U_deg']:.2f}, xoff={p['x_offset_km']} ({p['regime']})", flush=True)

    path = os.path.join(DATA_DIR, 'suite2_wind_coupled.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


# ---------------------------------------------------------------------------
# SUITE 3: Full Co-Deflection Regime Map (Delta_rho_LM x gamma_660 x r_eta x B_p)
# ---------------------------------------------------------------------------
def run_suite3():
    print("=== SUITE 3: Joint Slab & Plume Regime Map (192x96) ===", flush=True)
    nx, nz = 192, 96
    drho_grid = [0.0, 20.0, 35.0, 50.0, 65.0]
    gamma_grid = [0.0, -1.5, -2.5, -3.5]

    grid_r30 = []
    for drho in drho_grid:
        for gam in gamma_grid:
            # Slab run (t=80 Myr to distinguish true compositional stagnation from transient viscous slowing!)
            res_s = run_simulation(dict(
                mode='slab', nx=nx, nz=nz, r_eta=30.0, t_end_Myr=80.0,
                drho_LM_kg_m3=drho, gamma_660=gam, depth_alpha=True, cfl=0.40, max_steps=1400,
                save_snapshot=(drho in (0.0, 50.0) and gam in (-1.5, -2.5))
            ))
            snap_s = f's3_slab_drho{int(drho)}_g{int(abs(gam)*10)}' if (drho in (0.0, 50.0) and gam in (-1.5, -2.5)) else None
            res_s = _strip_snap(res_s, snap_s)

            # Plume run (ambient-LM-composition plume rising from CMB, t=220 Myr)
            res_p = run_simulation(dict(
                mode='plume', nx=nx, nz=nz, r_eta=30.0, t_end_Myr=220.0,
                drho_LM_kg_m3=drho, gamma_660=gam, depth_alpha=True, cfl=0.40, max_steps=1800,
                save_snapshot=(drho in (0.0, 35.0, 50.0) and gam in (0.0, -1.5, -2.5))
            ))
            snap_p = f's3_plume_drho{int(drho)}_g{int(abs(gam)*10)}' if (drho in (0.0, 35.0, 50.0) and gam in (0.0, -1.5, -2.5)) else None
            res_p = _strip_snap(res_p, snap_p)

            s, p = res_s['slab'], res_p['plume']
            co_deflect = (s['regime'] in ('stagnant_1000', 'flattened_1000')) and (p['regime'] == 'LMPZ_ponded')
            grid_r30.append({
                'drho_LM_kg_m3': drho, 'gamma_660': gam, 'r_eta': 30.0,
                'slab': s, 'plume': p, 'co_deflect_1000': co_deflect
            })
            print(f"  r=30 drho={drho:4.0f} gam={gam:4.1f} | Slab: z={s['z_cm_km']:4.0f} ({s['regime']:16s}) | "
                  f"Plume: ztop={p['z_top_km']:4.0f} spr={p['LMPZ_spread_ratio']:4.2f} Fr={p['flux_ratio_600_over_1500']:4.2f} ({p['regime']:19s}) | CO={co_deflect}", flush=True)

    # Additional plume composition slices (fixing gamma_660 = -2.0, r_eta = 30):
    #   (a) Pure pyrolitic plume (plume_inherits_LM=False, drho_LM=50)
    #   (b) Extra-dense CMB thermochemical plume (drho_plume_extra in [15, 30, 45] with drho_LM=0 and drho_LM=35!)
    #   (c) Long-duration LMPZ (t=420 Myr, drho_LM=45, gamma=-1.5) to check secondary thermal plume spawning above 660 km!
    #   (d) Sensitivity to r_eta = 1 and r_eta = 10 at drho_LM = 50, gamma_660 = -2.0
    extra_tests = []
    extra_specs = [
        ('pyrolitic_plume_in_denseLM', dict(mode='plume', r_eta=30.0, t_end_Myr=220.0, drho_LM_kg_m3=50.0, gamma_660=-2.0, plume_inherits_LM=False)),
        ('cmb_extra30_in_pyroLM',      dict(mode='plume', r_eta=30.0, t_end_Myr=220.0, drho_LM_kg_m3=0.0,  gamma_660=-2.0, drho_plume_extra_kg_m3=30.0)),
        ('cmb_extra45_in_pyroLM',      dict(mode='plume', r_eta=30.0, t_end_Myr=220.0, drho_LM_kg_m3=0.0,  gamma_660=-2.0, drho_plume_extra_kg_m3=45.0)),
        ('cmb_extra20_in_drho35LM',    dict(mode='plume', r_eta=30.0, t_end_Myr=220.0, drho_LM_kg_m3=35.0, gamma_660=-2.0, drho_plume_extra_kg_m3=20.0)),
        ('long_LMPZ_secondary_plumes', dict(mode='plume', r_eta=30.0, t_end_Myr=450.0, drho_LM_kg_m3=45.0, gamma_660=-1.5, save_snapshot=True)),
        ('slab_r1_drho50_g20',         dict(mode='slab',  r_eta=1.0,  t_end_Myr=80.0,  drho_LM_kg_m3=50.0, gamma_660=-2.0)),
        ('plume_r1_drho50_g20',        dict(mode='plume', r_eta=1.0,  t_end_Myr=40.0,  drho_LM_kg_m3=50.0, gamma_660=-2.0)),
        ('slab_r10_drho50_g20',        dict(mode='slab',  r_eta=10.0, t_end_Myr=80.0,  drho_LM_kg_m3=50.0, gamma_660=-2.0)),
        ('plume_r10_drho50_g20',       dict(mode='plume', r_eta=10.0, t_end_Myr=120.0, drho_LM_kg_m3=50.0, gamma_660=-2.0)),
    ]
    for name, sp_cfg in extra_specs:
        cfg = dict(nx=nx, nz=nz, depth_alpha=True, cfl=0.40, max_steps=2200)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        res = _strip_snap(res, f's3_{name}' if sp_cfg.get('save_snapshot') else None)
        sub = res.get('plume') or res.get('slab')
        extra_tests.append({'name': name, 'params': sp_cfg, 'result': sub})
        print(f"  Extra {name:28s} | {sub}", flush=True)

    path = os.path.join(DATA_DIR, 'suite3_regime_map.json')
    with open(path, 'w') as f:
        json.dump(_clean_json({'grid_r30': grid_r30, 'extra_tests': extra_tests}), f, indent=2)
    print(f"Saved {path}", flush=True)


# ---------------------------------------------------------------------------
# SUITE 4: Geographical Variability (Sporadic LVZ vs BEAMS) + Nonlinear Rheology
# ---------------------------------------------------------------------------
def run_suite4():
    print("=== SUITE 4: Sporadic LVZ vs BEAMS & Arrhenius/Non-Newtonian Rheology ===", flush=True)
    nx, nz = 192, 96
    out = {'lvz': [], 'beams': [], 'nonlinear_rheology': []}

    # 4A: Sporadic grain-size-induced LVZ (660-1000 km, alpha_lvz=0.1, width 1600 km, Li et al. 2026)
    lvz_specs = [
        ('slab_inside_LVZ',   dict(mode='slab',  x_trench_km=2100.0, lvz_params={'x_center_km': 2700.0, 'half_width_km': 900.0, 'alpha_lvz': 0.1}, t_end_Myr=60.0, save_snapshot=True)),
        ('slab_outside_LVZ',  dict(mode='slab',  x_trench_km=2100.0, lvz_params={'x_center_km': 4800.0, 'half_width_km': 700.0, 'alpha_lvz': 0.1}, t_end_Myr=60.0)),
        ('plume_into_LVZ',    dict(mode='plume', x_plume_km=2900.0,  lvz_params={'x_center_km': 2900.0, 'half_width_km': 900.0, 'alpha_lvz': 0.1}, t_end_Myr=180.0, save_snapshot=True)),
        ('plume_offset_LVZ',  dict(mode='plume', x_plume_km=2900.0,  lvz_params={'x_center_km': 3600.0, 'half_width_km': 900.0, 'alpha_lvz': 0.1}, t_end_Myr=180.0)),
    ]
    for name, sp_cfg in lvz_specs:
        cfg = dict(nx=nx, nz=nz, visc_model='lvz', r_eta=30.0, gamma_660=-2.0, depth_alpha=True, cfl=0.40, max_steps=1600)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        res = _strip_snap(res, f's4_{name}' if sp_cfg.get('save_snapshot') else None)
        sub = res.get('slab') or res.get('plume')
        out['lvz'].append({'name': name, 'result': sub})
        print(f"  LVZ   {name:20s} | {sub}", flush=True)

    # 4B: Stiff, modestly dense BEAMS blocks (1000-2200 km, Phi=50, drho=25 kg/m^3, Ballmer et al. 2017)
    # Note: BEAMS uses dynamic viscosity -> use 128x64 for fast exact per-step solves (45 km res, ~25s each!)
    beams_blocks = [(500.0, 2400.0), (3400.0, 5300.0)]  # 1000-km pyrolitic gap at x in [2400, 3400]!
    beams_specs = [
        ('slab_hits_BEAMS',      dict(mode='slab',  x_trench_km=1100.0, t_end_Myr=60.0,  save_snapshot=True)),
        ('slab_enters_gap',      dict(mode='slab',  x_trench_km=2550.0, t_end_Myr=60.0)),
        ('plume_through_gap',    dict(mode='plume', x_plume_km=2900.0,  t_end_Myr=130.0, save_snapshot=True)),
        ('plume_beneath_BEAMS',  dict(mode='plume', x_plume_km=1650.0,  t_end_Myr=150.0, save_snapshot=True)),
        ('plume_flank_BEAMS',    dict(mode='plume', x_plume_km=2250.0,  t_end_Myr=140.0)),
    ]
    for name, sp_cfg in beams_specs:
        cfg = dict(nx=128, nz=64, visc_model='beams',
                   beams_params={'r_pyro': 5.0, 'Phi': 50.0, 'drho_beams_kg_m3': 25.0, 'blocks_x_km': beams_blocks},
                   gamma_660=-1.5, depth_alpha=True, cfl=0.45, max_steps=350)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        res = _strip_snap(res, f's4_{name}' if sp_cfg.get('save_snapshot') else None)
        sub = res.get('slab') or res.get('plume')
        out['beams'].append({'name': name, 'result': sub, 'wall_s': res['wall_s']})
        print(f"  BEAMS {name:20s} ({res['wall_s']:.1f}s) | {sub}", flush=True)

    # 4C: Realistic Arrhenius T-dependent (b_T = 3.0) + Non-Newtonian dislocation creep (n = 3)
    # Run at 128x64 (~30-60s per nonlinear run with Picard iteration!)
    nl_specs = [
        ('slab_step30_Arrhenius',   dict(mode='slab',  r_eta=30.0, t_end_Myr=60.0,  b_T=3.0, non_newtonian_n=1.0, drho_LM_kg_m3=0.0,  gamma_660=0.0)),
        ('plume_step30_Arrhenius',  dict(mode='plume', r_eta=30.0, t_end_Myr=100.0, b_T=3.0, non_newtonian_n=1.0, drho_LM_kg_m3=0.0,  gamma_660=0.0)),
        ('slab_LMPZ_Arrhenius',     dict(mode='slab',  r_eta=30.0, t_end_Myr=70.0,  b_T=3.0, non_newtonian_n=1.0, drho_LM_kg_m3=50.0, gamma_660=-2.0)),
        ('plume_LMPZ_Arrhenius',    dict(mode='plume', r_eta=30.0, t_end_Myr=140.0, b_T=3.0, non_newtonian_n=1.0, drho_LM_kg_m3=50.0, gamma_660=-2.0, save_snapshot=True)),
        ('slab_LMPZ_NonNewt_n3',    dict(mode='slab',  r_eta=30.0, t_end_Myr=70.0,  b_T=3.0, non_newtonian_n=3.0, eps_ref_dimless=1.5e-3, drho_LM_kg_m3=50.0, gamma_660=-2.0)),
        ('plume_LMPZ_NonNewt_n3',   dict(mode='plume', r_eta=30.0, t_end_Myr=140.0, b_T=3.0, non_newtonian_n=3.0, eps_ref_dimless=1.5e-3, drho_LM_kg_m3=50.0, gamma_660=-2.0)),
    ]
    for name, sp_cfg in nl_specs:
        cfg = dict(nx=128, nz=64, depth_alpha=True, cfl=0.45, max_steps=350)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        res = _strip_snap(res, f's4_{name}' if sp_cfg.get('save_snapshot') else None)
        sub = res.get('slab') or res.get('plume')
        out['nonlinear_rheology'].append({'name': name, 'params': sp_cfg, 'result': sub, 'wall_s': res['wall_s']})
        print(f"  NL    {name:24s} ({res['wall_s']:.1f}s) | {sub}", flush=True)

    path = os.path.join(DATA_DIR, 'suite4_heterogeneity_rheology.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


# ---------------------------------------------------------------------------
# CONVERGENCE SUITE: Mesh (96x48..320x160), CFL halving, Box-Width, MIC-ppc
# ---------------------------------------------------------------------------
def run_convergence():
    print("=== CONVERGENCE SUITE: Mesh (96x48..320x160), CFL, Box Width, MIC ===", flush=True)
    out = {'mesh_refinement': {}, 'cfl_refinement': {}, 'box_width': {}, 'mic_ppc': []}

    flagships = {
        'slab_1000_stagnant': dict(mode='slab',  r_eta=30.0, t_end_Myr=80.0,  drho_LM_kg_m3=50.0, gamma_660=-2.0, depth_alpha=True),
        'plume_step30_accel': dict(mode='plume', r_eta=30.0, t_end_Myr=130.0, drho_LM_kg_m3=0.0,  gamma_660=0.0,  depth_alpha=False),
        'plume_1000_LMPZ':    dict(mode='plume', r_eta=30.0, t_end_Myr=220.0, drho_LM_kg_m3=50.0, gamma_660=-2.0, depth_alpha=True),
    }

    # 1. Mesh refinement: 96x48, 128x64, 192x96 (production), 256x128, and 320x160 (beyond production!)
    grids = [(96, 48), (128, 64), (192, 96), (256, 128), (320, 160)]
    for fname, base in flagships.items():
        rows = []
        for nx, nz in grids:
            cfg = dict(base, nx=nx, nz=nz, cfl=0.40, max_steps=3000, ppc=3)
            res = run_simulation(cfg)
            sub = res.get('slab') or res.get('plume')
            rows.append({'grid': f'{nx}x{nz}', 'dx_km': 5800.0 / nx, 'steps': res['steps'],
                         'wall_s': res['wall_s'], 'div_max': res['div_max'], 'metrics': sub})
            print(f"  Mesh {fname:20s} {nx:3d}x{nz:3d} ({res['wall_s']:5.1f}s) | {sub}", flush=True)
        out['mesh_refinement'][fname] = rows

    # 2. CFL timestep halving at production grid 192x96: CFL = 0.50, 0.25, 0.125
    for fname, base in flagships.items():
        rows = []
        for cfl in (0.50, 0.25, 0.125):
            cfg = dict(base, nx=192, nz=96, cfl=cfl, max_steps=6000, ppc=3)
            res = run_simulation(cfg)
            sub = res.get('slab') or res.get('plume')
            rows.append({'cfl': cfl, 'steps': res['steps'], 'wall_s': res['wall_s'], 'metrics': sub})
            print(f"  CFL  {fname:20s} cfl={cfl:.3f} ({res['steps']:4d}st, {res['wall_s']:5.1f}s) | {sub}", flush=True)
        out['cfl_refinement'][fname] = rows

    # 3. Box-width check at fixed dx = dz = 30.2 km: Lx = 5800 (192x96), 8700 (288x96), 11600 (384x96)
    for fname, base in flagships.items():
        rows = []
        for Lx_km, nx in [(5800.0, 192), (8700.0, 288), (11600.0, 384)]:
            cfg = dict(base, nx=nx, nz=96, Lx_km=Lx_km,
                       x_trench_km=Lx_km * 0.5 - 700.0, x_plume_km=Lx_km * 0.5,
                       cfl=0.40, max_steps=2500, ppc=3)
            res = run_simulation(cfg)
            sub = res.get('slab') or res.get('plume')
            rows.append({'Lx_km': Lx_km, 'grid': f'{nx}x96', 'wall_s': res['wall_s'], 'metrics': sub})
            print(f"  Box  {fname:20s} Lx={Lx_km:6.0f} ({res['wall_s']:5.1f}s) | {sub}", flush=True)
        out['box_width'][fname] = rows

    # 4. MIC marker-density convergence check (ppc = 2, 3, 4 -> 4, 9, 16 markers/cell) on LMPZ plume & slab
    for ppc in (2, 3, 4):
        res_p = run_simulation(dict(flagships['plume_1000_LMPZ'], nx=192, nz=96, cfl=0.40, ppc=ppc, max_steps=2500))
        res_s = run_simulation(dict(flagships['slab_1000_stagnant'], nx=192, nz=96, cfl=0.40, ppc=ppc, max_steps=2000))
        out['mic_ppc'].append({'ppc': ppc, 'markers_per_cell': ppc*ppc, 'plume': res_p['plume'], 'slab': res_s['slab']})
        print(f"  MIC  ppc={ppc} ({ppc*ppc:2d}/cell) | Plume z_top={res_p['plume']['z_top_km']:.1f}, spr={res_p['plume']['LMPZ_spread_ratio']:.2f} | "
              f"Slab z_cm={res_s['slab']['z_cm_km']:.1f}, asp={res_s['slab']['aspect_W_over_H']:.2f}", flush=True)

    path = os.path.join(DATA_DIR, 'convergence.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


# ---------------------------------------------------------------------------
# REVISION CHECKS: Prescribed-Depth Shift (1,500 km), Linear Wind Verification,
#                  Fixed-Wind Time Sensitivity, and Same-Time Coupled Box Check
# ---------------------------------------------------------------------------
def _measure_step_band_metrics(snap, z_step_km, is_slab=False):
    """Measure slab concentration or plume bilateral spreading around an arbitrary step depth z_step_km."""
    xc = snap['xc_km']
    zc = snap['zc_km']
    T = snap['Theta']
    if is_slab:
        cold = np.maximum(-T - 0.10, 0.0)
        msum = float(np.sum(cold))
        if msum <= 1e-12:
            return {}
        band = (zc >= z_step_km - 340.0) & (zc <= z_step_km + 200.0)
        gt_step = zc > z_step_km + 200.0
        return {
            'z_step_km': float(z_step_km),
            'frac_near_step': float(np.sum(cold[:, band]) / msum),
            'frac_below_step_plus_200': float(np.sum(cold[:, gt_step]) / msum),
        }
    else:
        hot = np.maximum(T, 0.0)
        w_pond = []
        for j in np.where((zc >= z_step_km - 340.0) & (zc <= z_step_km + 150.0))[0]:
            row = hot[:, j]
            if np.max(row) >= 0.12:
                wr = np.maximum(row - 0.06, 0.0)
                xc_j = float(np.sum(wr * xc) / np.sum(wr))
                xstd = float(np.sqrt(np.sum(wr * (xc - xc_j)**2) / np.sum(wr)))
                w_pond.append(float(2.0 * np.sqrt(3.0) * xstd))
        w_stem = []
        z_s_lo = min(z_step_km + 400.0, 2200.0)
        z_s_hi = min(z_step_km + 1000.0, 2600.0)
        for j in np.where((zc >= z_s_lo) & (zc <= z_s_hi))[0]:
            row = hot[:, j]
            if np.max(row) >= 0.12:
                wr = np.maximum(row - 0.06, 0.0)
                xc_j = float(np.sum(wr * xc) / np.sum(wr))
                xstd = float(np.sqrt(np.sum(wr * (xc - xc_j)**2) / np.sum(wr)))
                w_stem.append(float(2.0 * np.sqrt(3.0) * xstd))
        W_pond = float(max(w_pond)) if w_pond else 0.0
        W_stem = float(np.median(w_stem)) if w_stem else np.nan
        return {
            'z_step_km': float(z_step_km),
            'W_pond_near_step_km': W_pond,
            'W_deep_stem_km': W_stem,
            'spread_near_step_ratio': float(W_pond / W_stem) if (np.isfinite(W_stem) and W_stem > 1.0) else 0.0,
        }


def _measure_plume_band_tilts(snap, x_origin_km, bands=((450.0, 950.0), (600.0, 950.0), (1000.0, 1450.0), (1350.0, 2200.0), (1750.0, 2400.0))):
    """Compute linear-fit plume centerline angles across multiple depth bands."""
    xc = snap['xc_km']
    zc = snap['zc_km']
    T = snap['Theta']
    xcent = np.full(len(zc), np.nan)
    for j in range(len(zc)):
        row = np.maximum(T[:, j], 0.0)
        if np.max(row) > 0.08:
            wr = np.maximum(row - 0.25 * np.max(row), 0.0)
            if np.sum(wr) > 0.0:
                xcent[j] = float(np.sum(wr * xc) / np.sum(wr))
    out = {}
    slopes = {}
    for zlo, zhi in bands:
        m = (zc >= zlo) & (zc <= zhi) & np.isfinite(xcent)
        key = f'{int(zlo)}_{int(zhi)}km'
        if int(np.sum(m)) >= 4:
            sl = float(np.polyfit(zc[m], xcent[m], 1)[0])
            th = float(np.rad2deg(np.arctan(abs(sl))))
            dx = xcent[m] - x_origin_km
            out[key] = {'theta_deg': th, 'dx_top_km': float(dx[0]), 'dx_bot_km': float(dx[-1])}
            slopes[key] = abs(sl)
        else:
            out[key] = {'theta_deg': None, 'dx_top_km': None, 'dx_bot_km': None}
    if '600_950km' in slopes and '1350_2200km' in slopes:
        out['tan_600_950_over_tan_1350_2200'] = float(slopes['600_950km'] / max(slopes['1350_2200km'], 1e-4))
    else:
        out['tan_600_950_over_tan_1350_2200'] = None
    return out


def run_revision_checks():
    print("=== REVISION CHECKS: Depth Shifts, Decoupled z_v/z_c, Linear Wind, Wind Audit, Coupled Factorial & 384x128 ===", flush=True)
    out = {
        'depth_shift_1500km': [],
        'depth_shift_decoupled_and_intermediate': [],
        'coupled_step_depth_comparison': [],
        'linear_plate_wind_verification': [],
        'zero_wind_vs_fixed_wind_proxy': [],
        'fixed_wind_time_sensitivity': [],
        'coupled_angle_same_time': [],
    }

    # 1. Prescribed-depth control: move BOTH z_jump_km and z_comp_km to 1,500 km (128x64 and 192x96)
    depth_specs = [
        ('slab_1500_drho35_g0_128x64',   None,                     dict(mode='slab',  nx=128, nz=64, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=35.0, gamma_660=0.0,  t_end_Myr=80.0)),
        ('slab_1500_drho35_g15_128x64',  None,                     dict(mode='slab',  nx=128, nz=64, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=35.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('plume_1500_drho50_g0_128x64',  None,                     dict(mode='plume', nx=128, nz=64, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=0.0,  t_end_Myr=220.0)),
        ('plume_1500_drho50_g15_128x64', None,                     dict(mode='plume', nx=128, nz=64, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=220.0)),
        ('slab_1500_drho35_g0_192x96',   's_rev_slab_1500_drho35', dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=35.0, gamma_660=0.0,  t_end_Myr=80.0)),
        ('slab_1500_drho35_g15_192x96',  None,                     dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=35.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('slab_1500_drho50_g15_192x96',  None,                     dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('plume_1500_drho50_g0_192x96',  None,                     dict(mode='plume', nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=0.0,  t_end_Myr=220.0)),
        ('plume_1500_drho50_g15_192x96', 's_rev_plume_1500_drho50',dict(mode='plume', nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=220.0)),
    ]
    for name, snap_name, sp_cfg in depth_specs:
        cfg = dict(depth_alpha=True, cfl=0.40, max_steps=2000, save_snapshot=True)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        step_m = _measure_step_band_metrics(res['snapshot'], 1500.0, is_slab=(sp_cfg['mode'] == 'slab'))
        res = _strip_snap(res, snap_name)
        sub = res.get('slab') or res.get('plume')
        out['depth_shift_1500km'].append({
            'name': name, 'params': sp_cfg, 'result': sub, 'step_band': step_m, 'wall_s': res['wall_s']
        })
        if sp_cfg['mode'] == 'slab':
            print(f"  Depth1500 {name:28s} ({res['wall_s']:4.1f}s) | z_cm={sub['z_cm_km']:.1f} km, z_tip90={sub['z_tip90_km']:.1f} km, asp={sub['aspect_W_over_H']:.2f}, near={step_m['frac_near_step']:.3f}", flush=True)
        else:
            print(f"  Depth1500 {name:28s} ({res['wall_s']:4.1f}s) | z_top={sub['z_top_km']:.1f} km, W_pond1500={step_m['W_pond_near_step_km']:.0f} km (spr={step_m['spread_near_step_ratio']:.2f}x)", flush=True)

    # 1B. Intermediate (1,250 km) and decoupled (z_v != z_c) depth controls at 192x96 (r_eta=30, gamma_660=-1.5)
    decoupled_specs = [
        ('slab_zv1250_zc1250_drho35_g15',  dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1250.0, z_comp_km=1250.0, drho_LM_kg_m3=35.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('plume_zv1250_zc1250_drho50_g15', dict(mode='plume', nx=192, nz=96, r_eta=30.0, z_jump_km=1250.0, z_comp_km=1250.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=220.0)),
        ('slab_zv1000_zc1500_drho35_g15',  dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1000.0, z_comp_km=1500.0, drho_LM_kg_m3=35.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('plume_zv1000_zc1500_drho50_g15', dict(mode='plume', nx=192, nz=96, r_eta=30.0, z_jump_km=1000.0, z_comp_km=1500.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=220.0)),
        ('slab_zv1500_zc1000_drho35_g15',  dict(mode='slab',  nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1000.0, drho_LM_kg_m3=35.0, gamma_660=-1.5, t_end_Myr=80.0)),
        ('plume_zv1500_zc1000_drho50_g15', dict(mode='plume', nx=192, nz=96, r_eta=30.0, z_jump_km=1500.0, z_comp_km=1000.0, drho_LM_kg_m3=50.0, gamma_660=-1.5, t_end_Myr=220.0)),
    ]
    for name, sp_cfg in decoupled_specs:
        cfg = dict(depth_alpha=True, cfl=0.40, max_steps=2000, save_snapshot=True)
        cfg.update(sp_cfg)
        res = run_simulation(cfg)
        step_m = _measure_step_band_metrics(res['snapshot'], sp_cfg['z_comp_km'], is_slab=(sp_cfg['mode'] == 'slab'))
        res = _strip_snap(res, None)
        sub = res.get('slab') or res.get('plume')
        out['depth_shift_decoupled_and_intermediate'].append({
            'name': name, 'params': sp_cfg, 'result': sub, 'step_band_at_zc': step_m, 'wall_s': res['wall_s']
        })
        if sp_cfg['mode'] == 'slab':
            print(f"  Decoupled {name:30s} ({res['wall_s']:4.1f}s) | z_cm={sub['z_cm_km']:.1f} km, asp={sub['aspect_W_over_H']:.2f}, near_zc={step_m['frac_near_step']:.3f}", flush=True)
        else:
            print(f"  Decoupled {name:30s} ({res['wall_s']:4.1f}s) | z_top={sub['z_top_km']:.1f} km, W_pond(zc)={step_m['W_pond_near_step_km']:.0f} km (spr={step_m['spread_near_step_ratio']:.2f}x)", flush=True)

    # 1C. Sense 1 coupled-box depth-shift check: compare z_v = 1,000 km vs z_v = 1,500 km (r_eta=30, drho=0, gamma=0, 150 Myr)
    p_s2_therm = os.path.join(SNAP_DIR, 's2_coupled_r30_thermal.npz')
    if os.path.exists(p_s2_therm):
        d1000 = dict(np.load(p_s2_therm))
        out['coupled_step_depth_comparison'].append({
            'name': 'coupled_zv1000_thermal_t150', 'z_jump_km': 1000.0,
            'band_tilts': _measure_plume_band_tilts(d1000, 4350.0)
        })
    res_zv1500 = run_simulation(dict(
        mode='coupled', nx=288, nz=96, Lx_km=8700.0, x_trench_km=1950.0, x_plume_km=4350.0,
        r_eta=30.0, z_jump_km=1500.0, z_comp_km=1500.0, drho_LM_kg_m3=0.0, gamma_660=0.0,
        depth_alpha=True, t_end_Myr=150.0, cfl=0.40, max_steps=2000, save_snapshot=True
    ))
    bt_1500 = _measure_plume_band_tilts(res_zv1500['snapshot'], 4350.0)
    res_zv1500 = _strip_snap(res_zv1500, None)
    out['coupled_step_depth_comparison'].append({
        'name': 'coupled_zv1500_thermal_t150', 'z_jump_km': 1500.0,
        'slab': res_zv1500['slab'], 'plume': res_zv1500['plume'],
        'band_tilts': bt_1500, 'wall_s': res_zv1500['wall_s']
    })
    print(f"  CoupledZv1500 ({res_zv1500['wall_s']:4.1f}s) | Slab z_cm={res_zv1500['slab']['z_cm_km']:.1f} | "
          f"Plume th(1750-2400)={bt_1500['1750_2400km']['theta_deg']:.2f}, th(1000-1450)={bt_1500['1000_1450km']['theta_deg']:.2f}", flush=True)

    # 2. Plume-free linear background plate-wind Stokes check (192x96, Lx=5800 km, fz=0)
    nx, nz, Lx_km = 192, 96, 5800.0
    Lx = Lx_km / D_KM
    dx, dz = Lx / nx, 1.0 / nz
    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    xv = np.arange(nx + 1) * dx
    Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
    u_top = np.sin(np.pi * xv / Lx)
    fz_zero = np.zeros((nx, nz - 1))
    z_km = zc * D_KM
    m_etz = (z_km >= 500.0) & (z_km <= 1000.0)
    m_lm = (z_km >= 1300.0) & (z_km <= 2500.0)
    k = np.pi / Lx
    for r_eta in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
        ue_a, ul_a, _, _ = solve_2d_plate_propagator(k, r_eta)
        rat_a = ue_a / ul_a
        eta_sharp = np.where(Zc * D_KM >= 1000.0, r_eta, 1.0)
        A_sh, rhs_sh, meta_sh = assemble_stokes_matrix(nx, nz, dx, dz, eta_sharp, harmonic_vertex_viscosity(eta_sharp), bc_top='velocity', u_top=u_top)
        u_sh, _, _ = solve_stokes(A_sh, rhs_sh, meta_sh, fz_zero)
        uc_sh = 0.5 * (u_sh[:-1, :] + u_sh[1:, :])
        rat_sh = float(np.sqrt(np.mean(uc_sh[:, m_etz]**2)) / np.sqrt(np.mean(uc_sh[:, m_lm]**2)))
        eta_sm = background_viscosity(Xc, Zc, model='step', r_eta=r_eta, z_jump_km=1000.0, h_jump_km=40.0)
        A_sm, rhs_sm, meta_sm = assemble_stokes_matrix(nx, nz, dx, dz, eta_sm, harmonic_vertex_viscosity(eta_sm), bc_top='velocity', u_top=u_top)
        u_sm, _, _ = solve_stokes(A_sm, rhs_sm, meta_sm, fz_zero)
        uc_sm = 0.5 * (u_sm[:-1, :] + u_sm[1:, :])
        rat_sm = float(np.sqrt(np.mean(uc_sm[:, m_etz]**2)) / np.sqrt(np.mean(uc_sm[:, m_lm]**2)))
        out['linear_plate_wind_verification'].append({
            'r_eta': r_eta, 'Lx_km': Lx_km,
            'analytical_uETZ_over_uLM': float(rat_a),
            'stokes_sharp_uETZ_over_uLM': rat_sh,
            'stokes_smooth40_uETZ_over_uLM': rat_sm,
            'analytical_Refr_2D': float(rat_a * r_eta**(-1.0 / 3.0)),
            'stokes_sharp_Refr_2D': float(rat_sh * r_eta**(-1.0 / 3.0)),
        })
        print(f"  LinWind   r={r_eta:5.1f} | Analyt uE/uL={rat_a:6.3f} | Stokes(sharp)={rat_sh:6.3f} | Stokes(h=40km)={rat_sm:6.3f}", flush=True)

    # 2B. Zero-wind (Suite 1A) vs Fixed-wind (Suite 2) normalized velocity-ratio proxy diagnostic
    p_s1 = os.path.join(DATA_DIR, 'suite1_viscosity.json')
    p_s2 = os.path.join(DATA_DIR, 'suite2_wind_coupled.json')
    if os.path.exists(p_s1) and os.path.exists(p_s2):
        s1_j = json.load(open(p_s1))
        s2_j = json.load(open(p_s2))
        pz = {d['r_eta']: d['plume'] for d in s1_j['step_const_alpha'] if d['r_eta'] in (1.0, 10.0, 30.0, 100.0)}
        pw = {d['r_eta']: d['plume'] for d in s2_j['plate_wind_fixed_U2'] if d['r_eta'] in (1.0, 10.0, 30.0, 100.0)}
        ref0 = pz[1.0]['u_ETZ_over_u_LM'] / pz[1.0]['vel_ratio_wU_over_wL']
        ref2 = pw[1.0]['u_ETZ_over_u_LM'] / pw[1.0]['vel_ratio_wU_over_wL']
        for r in (1.0, 10.0, 30.0, 100.0):
            d0, d2 = pz[r], pw[r]
            out['zero_wind_vs_fixed_wind_proxy'].append({
                'r_eta': r,
                'zero_wind_uETZ_rms': d0['u_ETZ_rms_cm_yr'],
                'zero_wind_uLM_rms': d0['u_LM_rms_cm_yr'],
                'zero_wind_uE_over_uL': d0['u_ETZ_over_u_LM'],
                'zero_wind_wU_over_wL': d0['vel_ratio_wU_over_wL'],
                'zero_wind_norm_proxy': float((d0['u_ETZ_over_u_LM'] / d0['vel_ratio_wU_over_wL']) / ref0),
                'fixed_wind_uETZ_rms': d2['u_ETZ_rms_cm_yr'],
                'fixed_wind_uLM_rms': d2['u_LM_rms_cm_yr'],
                'fixed_wind_uE_over_uL': d2['u_ETZ_over_u_LM'],
                'fixed_wind_wU_over_wL': d2['vel_ratio_wU_over_wL'],
                'fixed_wind_norm_proxy': float((d2['u_ETZ_over_u_LM'] / d2['vel_ratio_wU_over_wL']) / ref2),
                'fixed_wind_tanU_over_tanL': d2['refraction_tanU_over_tanL'],
            })

    # 3. Fixed-wind (U_plate=2.0 cm/yr) early-arrival & late-time sensitivity audit at 192x96
    #    Evaluates both standard (450-950 km) and tighter ETZ (600-950 km) fit windows.
    wind_time_specs = [
        ('early', 1.0, 7.0), ('late', 1.0, 30.0),
        ('early', 10.0, 30.0), ('late', 10.0, 100.0),
        ('early', 30.0, 75.0), ('late', 30.0, 200.0),
        ('early', 100.0, 175.0), ('mid', 100.0, 200.0),
    ]
    for stage, r_eta, t_end in wind_time_specs:
        res = run_simulation(dict(
            mode='plume', nx=192, nz=96, Lx_km=5800.0, r_eta=r_eta, t_end_Myr=t_end,
            depth_alpha=False, bc_top='plate_sin', U_plate_cm_yr=2.0, cfl=0.40, max_steps=5000,
            save_snapshot=True
        ))
        bt = _measure_plume_band_tilts(res['snapshot'], 2900.0, bands=((450.0, 950.0), (600.0, 950.0), (1350.0, 2200.0)))
        res = _strip_snap(res, None)
        p = res['plume']
        out['fixed_wind_time_sensitivity'].append({
            'stage': stage, 'r_eta': r_eta, 'U_plate_cm_yr': 2.0, 't_end_Myr': res['t_end_Myr'], 'steps': res['steps'],
            'plume': p,
            'theta_ETZ_600_950_deg': bt['600_950km']['theta_deg'],
            'tan_ETZ_600_950_over_tanL': bt['tan_600_950_over_tan_1350_2200'],
            'wall_s': res['wall_s']
        })
        print(f"  WindTime  [{stage:5s}] r={r_eta:5.1f} t={t_end:5.1f} ({res['wall_s']:4.1f}s) | thL={p['theta_L_deg']:5.2f} thU={p['theta_U_deg']:5.2f} tanU/L={p['refraction_tanU_over_tanL']:6.2f} | ETZ(600-950)={bt['600_950km']['theta_deg']:5.2f} rat={bt['tan_600_950_over_tan_1350_2200']:6.2f}", flush=True)

    # 4. Coupled-box 2x2 factorial, intermediate gamma_660=-1.5, same-time (150/160 Myr), and 384x128 mesh check
    coupled_check_specs = [
        ('coupled_r1_g660_t22',         dict(nx=288, nz=96,  r_eta=1.0,  t_end_Myr=22.0,  drho_LM_kg_m3=0.0, gamma_660=-2.5)),
        ('coupled_r30_thermal_t160',    dict(nx=288, nz=96,  r_eta=30.0, t_end_Myr=160.0, drho_LM_kg_m3=0.0, gamma_660=0.0)),
        ('coupled_r30_g15_t150',        dict(nx=288, nz=96,  r_eta=30.0, t_end_Myr=150.0, drho_LM_kg_m3=0.0, gamma_660=-1.5)),
        ('coupled_r30_g660_t150',       dict(nx=288, nz=96,  r_eta=30.0, t_end_Myr=150.0, drho_LM_kg_m3=0.0, gamma_660=-2.5)),
        ('coupled_r30_thermal_384x128', dict(nx=384, nz=128, r_eta=30.0, t_end_Myr=150.0, drho_LM_kg_m3=0.0, gamma_660=0.0)),
        ('coupled_r30_g660_384x128',    dict(nx=384, nz=128, r_eta=30.0, t_end_Myr=160.0, drho_LM_kg_m3=0.0, gamma_660=-2.5)),
    ]
    for name, extra in coupled_check_specs:
        cfg = dict(mode='coupled', Lx_km=8700.0, x_trench_km=1950.0, x_plume_km=4350.0,
                   depth_alpha=True, cfl=0.40, max_steps=3000)
        cfg.update(extra)
        res = run_simulation(cfg)
        out['coupled_angle_same_time'].append({
            'name': name, 'params': extra, 'slab': res['slab'], 'plume': res['plume'], 'steps': res['steps'], 'wall_s': res['wall_s']
        })
        s, p = res['slab'], res['plume']
        print(f"  CoupledEq {name:28s} ({res['wall_s']:5.1f}s) | Slab z_cm={s['z_cm_km']:.1f} | Plume thL={p['theta_L_deg']:.2f}, thU={p['theta_U_deg']:.2f}, xoff={p['x_offset_km']:.1f}, wU/L={p['vel_ratio_wU_over_wL']:.2f}, spr={p['LMPZ_spread_ratio']:.2f}", flush=True)

    path = os.path.join(DATA_DIR, 'revision_checks.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


def run_fast_diagnostics():
    """Fast (~12 s) linear Stokes + saved-snapshot centerline diagnostics for Requests 2 & 3."""
    print("=== FAST DIAGNOSTICS: Centerline Zero-Crossing/Ray, Slab-Forced Linear Stokes & Coupled Velocity Budget ===", flush=True)
    out = {
        'plate_centerline_ray_and_zero_crossing': [],
        'linear_slab_wind_verification': [],
        'coupled_centerline_velocity_budget': [],
    }
    nx, nz, Lx_km = 192, 96, 5800.0
    Lx = Lx_km / D_KM
    dx, dz = Lx / nx, 1.0 / nz
    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    xv = np.arange(nx + 1) * dx
    zw = np.arange(1, nz) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
    Xw, Zw = np.meshgrid(xc, zw, indexing='ij')
    u_top = np.sin(np.pi * xv / Lx)
    fz_zero = np.zeros((nx, nz - 1))
    z_km = zc * D_KM
    ip = nx // 2
    m_u_std = (z_km >= 450.0) & (z_km <= 950.0)
    m_u_etz = (z_km >= 600.0) & (z_km <= 950.0)
    m_l = (z_km >= 1350.0) & (z_km <= 2200.0)
    m_etz_rms = (z_km >= 500.0) & (z_km <= 1000.0)
    m_lm_rms = (z_km >= 1300.0) & (z_km <= 2500.0)
    k = np.pi / Lx

    # 1. Plume-free plate-driven centerline u_bg(x_p, z), zero-crossing z_0, and passive kinematic ray
    for r_eta in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
        eta = np.where(Zc * D_KM >= 1000.0, r_eta, 1.0)
        A, rhs, meta = assemble_stokes_matrix(nx, nz, dx, dz, eta, harmonic_vertex_viscosity(eta), bc_top='velocity', u_top=u_top)
        u, _, _ = solve_stokes(A, rhs, meta, fz_zero)
        uc = 0.5 * (u[:-1, :] + u[1:, :])
        u_prof = 0.5 * (uc[ip - 1, :] + uc[ip, :])
        s_idx = np.where(np.diff(np.sign(u_prof)) != 0)[0]
        z0_km = float(z_km[s_idx[0]] + (z_km[s_idx[0] + 1] - z_km[s_idx[0]]) * (-u_prof[s_idx[0]]) / (u_prof[s_idx[0] + 1] - u_prof[s_idx[0]])) if len(s_idx) else None
        w_plume = np.where(z_km < 1000.0, r_eta**(1.0 / 3.0), 1.0)
        dxdz = -u_prof / w_plume
        x_ray = np.zeros_like(z_km)
        for j in range(len(z_km) - 2, -1, -1):
            x_ray[j] = x_ray[j + 1] + 0.5 * (dxdz[j] + dxdz[j + 1]) * (z_km[j] - z_km[j + 1])
        sl_l = abs(float(np.polyfit(z_km[m_l], x_ray[m_l], 1)[0]))
        sl_u = abs(float(np.polyfit(z_km[m_u_std], x_ray[m_u_std], 1)[0]))
        sl_etz = abs(float(np.polyfit(z_km[m_u_etz], x_ray[m_u_etz], 1)[0]))
        out['plate_centerline_ray_and_zero_crossing'].append({
            'r_eta': r_eta, 'z0_zero_crossing_km': z0_km,
            'ray_tanU_over_tanL_450_950': float(sl_u / sl_l),
            'ray_tanU_over_tanL_600_950': float(sl_etz / sl_l),
            'u_min_600_950': float(np.min(u_prof[m_u_etz])),
            'u_max_600_950': float(np.max(u_prof[m_u_etz])),
            'u_mean_LM': float(np.mean(u_prof[m_l])),
        })
        print(f"  ZeroCross r={r_eta:5.1f} | z0={z0_km:6.1f} km | Ray(450-950)={sl_u/sl_l:.3f} | Ray(600-950)={sl_etz/sl_l:.3f}", flush=True)

    # 2. Plume-free slab-forced linear 2D Stokes verification against solve_2d_slab_propagator
    z_f = 725.0 / D_KM
    fz_slab = np.cos(k * Xw) * np.exp(-0.5 * ((Zw - z_f) / dz)**2)
    for r_eta in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0):
        ue_a, ul_a, _, _ = solve_2d_slab_propagator(k, r_eta)
        rat_a = float(ue_a / ul_a)
        eta = np.where(Zc * D_KM >= 1000.0, r_eta, 1.0)
        A, rhs, meta = assemble_stokes_matrix(nx, nz, dx, dz, eta, harmonic_vertex_viscosity(eta), bc_top='free_slip')
        u, _, _ = solve_stokes(A, rhs, meta, fz_slab)
        uc = 0.5 * (u[:-1, :] + u[1:, :])
        rat_sh = float(np.sqrt(np.mean(uc[:, m_etz_rms]**2)) / np.sqrt(np.mean(uc[:, m_lm_rms]**2)))
        out['linear_slab_wind_verification'].append({
            'r_eta': r_eta, 'Lx_km': Lx_km,
            'analytical_uETZ_over_uLM': rat_a,
            'stokes_sharp_uETZ_over_uLM': rat_sh,
            'rel_diff_pct': float((rat_sh - rat_a) / rat_a * 100.0),
        })
        print(f"  SlabLin   r={r_eta:6.1f} | Analyt={rat_a:6.3f} | Stokes={rat_sh:6.3f} ({(rat_sh-rat_a)/rat_a*100:+5.2f}%)", flush=True)

    # 3. Exact 450-950 km plume centerline velocity budget from saved coupled-box snapshots
    for snap_name, label in [('s2_coupled_r30_thermal', 'r30_gamma0_t150'),
                             ('s2_coupled_r30_g660',    'r30_gamma-2.5_t160')]:
        p_snap = os.path.join(SNAP_DIR, f'{snap_name}.npz')
        if not os.path.exists(p_snap):
            continue
        d = np.load(p_snap)
        xc_k, zc_k, T, uc_k, wc_k = d['xc_km'], d['zc_km'], d['Theta'], d['uc_cm_yr'], d['wc_cm_yr']
        u_c, w_c = [], []
        for j in range(len(zc_k)):
            if 450.0 <= zc_k[j] <= 950.0:
                row = np.maximum(T[:, j], 0.0)
                if np.max(row) > 0.08:
                    wr = np.maximum(row - 0.25 * np.max(row), 0.0)
                    xc_j = float(np.sum(wr * xc_k) / np.sum(wr))
                    u_c.append(float(np.interp(xc_j, xc_k, uc_k[:, j])))
                    w_c.append(float(-np.interp(xc_j, xc_k, wc_k[:, j])))
        u_c = np.array(u_c)
        w_c = np.array(w_c)
        rm = float(np.mean(np.abs(u_c)) / np.mean(w_c))
        out['coupled_centerline_velocity_budget'].append({
            'snapshot': snap_name, 'label': label,
            'mean_abs_u_cm_yr': float(np.mean(np.abs(u_c))),
            'mean_w_up_cm_yr': float(np.mean(w_c)),
            'ratio_mean_u_over_w': rm,
            'atan_ratio_deg': float(np.rad2deg(np.arctan(rm))),
        })
        print(f"  CoupledVel {label:20s} | mean|u_c|={np.mean(np.abs(u_c)):.3f} cm/yr | mean w_up={np.mean(w_c):.3f} cm/yr | atan={np.rad2deg(np.arctan(rm)):.2f} deg", flush=True)

    path = os.path.join(DATA_DIR, 'fast_diagnostics.json')
    with open(path, 'w') as f:
        json.dump(_clean_json(out), f, indent=2)
    print(f"Saved {path}", flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--suite', choices=['suite1', 'suite2', 'suite3', 'suite4', 'convergence', 'revision_checks', 'fast_diagnostics', 'all'], default='all')
    args = parser.parse_args()
    t0 = time.time()
    if args.suite in ('suite1', 'all'): run_suite1()
    if args.suite in ('suite2', 'all'): run_suite2()
    if args.suite in ('suite3', 'all'): run_suite3()
    if args.suite in ('suite4', 'all'): run_suite4()
    if args.suite in ('convergence', 'all'): run_convergence()
    if args.suite in ('revision_checks', 'all'): run_revision_checks()
    if args.suite in ('fast_diagnostics', 'all'): run_fast_diagnostics()
    print(f"=== Completed --suite {args.suite} in {time.time() - t0:.1f}s ===", flush=True)
