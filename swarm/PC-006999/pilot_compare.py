"""Pilot end-to-end comparison: CGMSE theory tiers T0-T6 vs 128^3 3D PM simulation
for BOTH Lagrangian-centered and Eulerian-selected spherical-underdensity voids.
"""
import os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology import FlatLCDM
from spherical_model import delta_E_to_delta_L_exact
from cgmse_theory import predict_void_profile, predict_eulerian_selected_profile
from pm3d_sim import (
    advect_centers,
    find_su_voids,
    measure_power_spectrum,
    run_pm_simulation,
    stack_mesh_profiles,
)

cosmo = FlatLCDM.from_name("planck18")
ng, box = 128, 500.0
dx = box / ng  # 3.90625 Mpc/h
R_g = 0.0  # pure top-hat? Use tiny mesh regularization R_g = 0.5*dx for finite Hessian sigma_2 in EST!
R_g_est = 0.5 * dx

t0 = time.time()
sim = run_pm_simulation(
    cosmo, ng=ng, box=box, z_init=49.0, z_outputs=(2.0, 1.0, 0.5, 0.0),
    n_steps=50, seed=42, use_2lpt=True, return_particles_at_z0=False, cic_deconv=True,
)
print(f"PM 128^3 finished in {time.time()-t0:.1f}s")

# Check P(k, z=0) vs linear P_L
kl, pkl, _ = measure_power_spectrum(sim["delta_L_z0"], box, 20)
kn, pkn, _ = measure_power_spectrum(sim["snapshots"][0.0]["delta"], box, 20)
print("PM z=0 P(k)/P_IC(k) at low k:", [(round(float(k),3), round(float(p/pl),3)) for k,p,pl in zip(kn[:6], pkn[:6], pkl[:6])])

u_edges = np.linspace(0.0, 3.0, 31)
u_mid = 0.5 * (u_edges[:-1] + u_edges[1:])

# 1. Test Population A: Lagrangian-selected SU voids (R_L in [11, 14] -> R_v(z=0) ~ 16-20 for dv=-0.7)
for dv in [-0.5, -0.7]:
    dL_z0, R_rat = delta_E_to_delta_L_exact(cosmo, dv, a_end=1.0)
    RL_grid = np.linspace(8.0, 30.0, 23)  # 1 Mpc/h steps
    t1 = time.time()
    c_L, r_L = find_su_voids(sim["delta_L_z0"], box, dL_z0, RL_grid, R_g=R_g_est, non_overlapping=True, mode="minima_crossing")
    print(f"\n=== Population A (Lagrangian EST, dv(z=0)={dv}, dL={dL_z0:.3f}, R/RL={R_rat:.3f}): found {len(r_L)} voids in {time.time()-t1:.1f}s ===")
    if len(r_L) == 0:
        continue
    # Select bin RL in [11.5, 15.5]
    sel = (r_L >= 11.5) & (r_L <= 15.5)
    print(f"  Bin RL in [11.5, 15.5]: N={sel.sum()}, <RL>={r_L[sel].mean():.2f}, <R_E_sph>={r_L[sel].mean()*R_rat:.2f}")
    if sel.sum() < 5:
        continue
    c_sel = c_L[sel]
    rL_sel = r_L[sel]
    rE_sel = rL_sel * R_rat
    Rv_mean = float(rE_sel.mean())
    d_z0 = sim["snapshots"][0.0]["delta"]
    dm_fix, sem_fix, Dm_fix, _ = stack_mesh_profiles(d_z0, c_sel, rE_sel, box, u_edges)
    # Advected center!
    c_adv = advect_centers(c_sel, sim["psi1"], 1.0, box, R_smooth=float(rL_sel.mean()))
    dm_adv, sem_adv, Dm_adv, _ = stack_mesh_profiles(d_z0, c_adv, rE_sel, box, u_edges)
    # Measure initial linear profile too!
    dm_L, sem_L, Dm_L, _ = stack_mesh_profiles(sim["delta_L_z0"], c_sel, rL_sel, box, u_edges)

    th = predict_void_profile(
        cosmo, z=0.0, R_v=Rv_mean, delta_v=dv, R_g=R_g_est,
        filter_type="tophat", c_mode="est", n_shells=160, q_max_fac=5.0,
        r_max_fac=3.0, n_rbins=30, n_mc=3000, n_steps=200,
        global_first_cross=True, seed=7,
    )
    print(f"  Theory accept_frac={th['accept_frac']:.3f} ({th['n_mc_accepted']}/{th['n_mc_tried']}), ESS_c={th['ess_constraints']:.1f}")
    print(f"  {'u':>4s} {'PM_fix':>7s} {'+-':>5s} {'T0':>7s} {'T2':>7s} {'T3':>7s} {'T4':>7s} {'PM_adv':>7s} {'T5':>7s} {'PM_L':>7s} {'dL_acc':>7s}")
    for i in range(0, 30, 2):
        u = u_mid[i]
        dL_acc_u = float(np.interp(u * Rv_mean / R_rat, th["q_grid"], th["dL_mean_accepted"]))
        # Convert enclosed dL_acc to shell approx for print
        dL_acc_sh = float(np.interp(u * Rv_mean / R_rat, th["q_grid"], th["dL_mean_accepted"] + (th["q_grid"]/3.0)*np.gradient(th["dL_mean_accepted"], th["q_grid"])))
        print(f"  {u:4.2f} {dm_fix[i]:+7.3f} {sem_fix[i]:5.3f} {th['delta_t0'][i]:+7.3f} {th['delta_t2'][i]:+7.3f} {th['delta_t3'][i]:+7.3f} {th['delta_t4'][i]:+7.3f} {dm_adv[i]:+7.3f} {th['delta_t5'][i]:+7.3f} {dm_L[i]:+7.3f} {dL_acc_sh:+7.3f}")
    for name, pred, ref in [("T0", th["delta_t0"], dm_fix), ("T1", th["delta_t1"], dm_fix), ("T2", th["delta_t2"], dm_fix), ("T3", th["delta_t3"], dm_fix), ("T4", th["delta_t4"], dm_fix), ("T4_vs_adv", th["delta_t4"], dm_adv), ("T5_vs_adv", th["delta_t5"], dm_adv)]:
        rmse = float(np.sqrt(np.mean((pred - ref) ** 2)))
        rmse_in = float(np.sqrt(np.mean((pred[:15] - ref[:15]) ** 2)))
        print(f"  RMSE({name:9s}): full(0..3)={rmse:.4f}, inner+wall(0..1.5)={rmse_in:.4f}")

# 2. Test Population B: Eulerian-selected SU voids (Banerjee & Dalal 2016 / Pylians3!)
for dv in [-0.5, -0.7]:
    R_grid = np.linspace(12.0, 38.0, 27)
    d_z0 = sim["snapshots"][0.0]["delta"]
    t1 = time.time()
    c_E, r_E = find_su_voids(d_z0, box, dv, R_grid, R_g=R_g_est, non_overlapping=True, mode="banerjee_dalal")
    print(f"\n=== Population B (Eulerian BD16/Pylians3, dv={dv}): found {len(r_E)} voids in {time.time()-t1:.1f}s ===")
    if len(r_E) < 5:
        continue
    # Choose a populated radius bin
    med_r = float(np.median(r_E))
    lo, hi = max(12.0, med_r - 2.0), med_r + 2.0
    sel = (r_E >= lo) & (r_E <= hi)
    if sel.sum() < 10:
        sel = np.ones(len(r_E), dtype=bool)
        lo, hi = float(r_E.min()), float(r_E.max())
    Rv_mean = float(r_E[sel].mean())
    print(f"  Bin [{lo:.1f}, {hi:.1f}] Mpc/h: N={sel.sum()}, <Rv>={Rv_mean:.2f}")
    dm_E, sem_E, Dm_E, _ = stack_mesh_profiles(d_z0, c_E[sel], r_E[sel], box, u_edges)
    # Also run minima_crossing on Eulerian field for comparison!
    c_Em, r_Em = find_su_voids(d_z0, box, dv, R_grid, R_g=R_g_est, non_overlapping=True, mode="minima_crossing")
    selm = (r_Em >= lo) & (r_Em <= hi)
    if selm.sum() >= 5:
        dm_Em, sem_Em, Dm_Em, _ = stack_mesh_profiles(d_z0, c_Em[selm], r_Em[selm], box, u_edges)
    else:
        dm_Em = np.full(30, np.nan)
    th_lag = predict_void_profile(
        cosmo, z=0.0, R_v=Rv_mean, delta_v=dv, R_g=R_g_est,
        filter_type="tophat", c_mode="est", n_shells=160, q_max_fac=5.0,
        r_max_fac=3.0, n_rbins=30, n_mc=3000, n_steps=200,
        global_first_cross=True, seed=7,
    )
    th_eul = predict_eulerian_selected_profile(
        cosmo, z=0.0, R_v=Rv_mean, delta_v=dv, R_g=R_g_est,
        Rv_bin_halfwidth_frac=0.15, n_shells=160, q_max_fac=5.0,
        r_max_fac=3.0, n_rbins=30, n_mc=6000, n_steps=200, seed=7,
    )
    print(f"  T6 selected {th_eul['n_selected']}/{th_eul['n_mc_total']} (ESS={th_eul['ess_selected']:.1f}, <Rv>={th_eul['mean_Rv_selected']:.2f})")
    print(f"  {'u':>4s} {'BD16':>7s} {'+-':>5s} {'MinX':>7s} {'T4':>7s} {'T5':>7s} {'T6':>7s} {'T6+d2':>7s} {'dE_BD':>7s} {'dE_T6':>7s}")
    for i in range(0, 30, 2):
        print(f"  {u_mid[i]:4.2f} {dm_E[i]:+7.3f} {sem_E[i]:5.3f} {dm_Em[i]:+7.3f} {th_lag['delta_t4'][i]:+7.3f} {th_lag['delta_t5'][i]:+7.3f} {th_eul['delta_t6'][i]:+7.3f} {th_eul['delta_t6_plus_d2'][i]:+7.3f} {Dm_E[i]:+7.3f} {th_eul['Delta_t6'][i]:+7.3f}")
    for name, pred in [("T0", th_lag["delta_t0"]), ("T2", th_lag["delta_t2"]), ("T4", th_lag["delta_t4"]), ("T5", th_lag["delta_t5"]), ("T6", th_eul["delta_t6"]), ("T6+d2", th_eul["delta_t6_plus_d2"])]:
        print(f"  RMSE({name:5s} vs BD16): full={np.sqrt(np.mean((pred-dm_E)**2)):.4f}, u<1.5={np.sqrt(np.mean((pred[:15]-dm_E[:15])**2)):.4f}")
