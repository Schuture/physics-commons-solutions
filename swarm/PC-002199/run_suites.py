"""
run_suites.py — Master reproducible driver for all 5 numerical experiment suites
of PC-002199 ("What causes slabs and mantle plumes to turn near 1,000 km depth?").

Usage:
  python3 run_suites.py --suite suite1       # Pure 1D viscosity step vs hill (parity asymmetry)
  python3 run_suites.py --suite suite2       # Wind refraction test + coupled simultaneous slab+plume box
  python3 run_suites.py --suite suite3       # Full co-deflection regime map (Delta_rho_LM x gamma_660 x r_eta x B_p)
  python3 run_suites.py --suite suite4       # Geographical variability (LVZ vs BEAMS) + Arrhenius/Non-Newtonian
  python3 run_suites.py --suite convergence  # Mesh (96x48..320x160), CFL halving, box-width, and MIC-ppc checks
  python3 run_suites.py --suite all          # Run all suites sequentially
"""

import os
import sys
import json
import time
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mantle_models import run_simulation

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


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--suite', choices=['suite1', 'suite2', 'suite3', 'suite4', 'convergence', 'all'], default='all')
    args = parser.parse_args()
    t0 = time.time()
    if args.suite in ('suite1', 'all'): run_suite1()
    if args.suite in ('suite2', 'all'): run_suite2()
    if args.suite in ('suite3', 'all'): run_suite3()
    if args.suite in ('suite4', 'all'): run_suite4()
    if args.suite in ('convergence', 'all'): run_convergence()
    print(f"=== Completed --suite {args.suite} in {time.time() - t0:.1f}s ===", flush=True)
