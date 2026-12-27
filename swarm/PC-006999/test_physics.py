"""Physics unit tests and limiting-case verifications for PC-006999."""
import os, sys, time
import numpy as np
from scipy import integrate

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology import FlatLCDM, compute_profile_covariance, top_hat_w
from spherical_model import (
    bernardeau_dL_to_dE,
    delta_E_to_delta_L_exact,
    eds_tophat_dL_to_dE,
    evolve_shells_batch,
    evolve_single_profile,
    evolve_tophat_exact,
    make_shell_grid,
)
from pm3d_sim import _k_vectors, generate_grf_delta_k, measure_power_spectrum, run_pm_simulation

print("=== 1. Growth factor ODE vs Heath integral ===")
cosmo = FlatLCDM.from_name("planck18")
def g_rhs(lna, y):
    a = np.exp(lna)
    om = cosmo.Omega_m_a(a)
    return [y[1], -(2.0 - 1.5 * om) * y[1] + 1.5 * om * y[0]]
sol = integrate.solve_ivp(g_rhs, (np.log(1e-4), 0.0), [1e-4, 1e-4], t_eval=np.log([0.1, 0.25, 0.5, 1.0]), rtol=1e-11, atol=1e-13)
D_ode = sol.y[0] / sol.y[0, -1]
f_ode = sol.y[1] / sol.y[0]
for a, do, fo in zip([0.1, 0.25, 0.5, 1.0], D_ode, f_ode):
    dh, fh = cosmo.growth_D(a), cosmo.growth_f(a)
    print(f"  a={a:.2f}: |D_ode-D_H|={abs(do-dh):.2e}, |f_ode-f_H|={abs(fo-fh):.2e}")
print(f"  sigma_8 check = {cosmo.sigma_r(8.0):.6f} (target {cosmo.sigma_8:.6f})")

# Check 2LPT EdS limit
eds = FlatLCDM.from_name("eds")
d2, f2 = eds.growth_D2_and_f2(0.5)
print(f"  EdS 2LPT a=0.5: D2/(-3/7 D1^2)={d2/(-3/7*0.25):.6f}, f2={f2:.6f} (target 2.0)")

print("\n=== 2. Exact spherical top-hat vs EdS cycloid & published Tables ===")
for dL in [-0.4, -0.87, -1.24, -1.80, -2.78, -4.0]:
    dE_ex, _ = evolve_tophat_exact(eds, dL, a_end=1.0)
    dE_cy = eds_tophat_dL_to_dE(dL)
    dE_be = bernardeau_dL_to_dE(dL)
    print(f"  EdS dL={dL:5.2f}: dE_ODE={dE_ex:+.6f}, dE_cyc={dE_cy:+.6f}, err={abs(dE_ex-dE_cy):.2e}, Bernardeau={dE_be:+.5f}")

# Compare with arXiv:2612.18086 Table 1 (Planck-like LCDM)
print("  Planck18 vs 2612.18086 Table 1 (Lapi et al. Dec 2026):")
tab_2612 = [(-0.3, -0.40, 1.13), (-0.4, -0.60, 1.19), (-0.5, -0.87, 1.26), (-0.6, -1.24, 1.36), (-0.7, -1.80, 1.49), (-0.8, -2.78, 1.71)]
for dv, dl_pub, rr_pub in tab_2612:
    dl, rr = delta_E_to_delta_L_exact(cosmo, dv, a_end=1.0)
    print(f"    dv={dv:+.1f}: dL_exact={dl:+.4f} (pub {dl_pub:+.2f}), R/RL={rr:.4f} (pub {rr_pub:.2f})")

# Compare with arXiv:2401.14451 Table 1 (Verza et al. 2024, Planck13)
p13 = FlatLCDM.from_name("planck13")
print("  Planck13 vs 2401.14451 Table 1 (Verza et al. 2024):")
tab_2401 = [(-2.786, -0.684, -0.800), (-1.812, -0.566, -0.702), (-1.253, -0.463, -0.603), (-0.858, -0.362, -0.497), (-0.623, -0.287, -0.409), (-0.388, -0.197, -0.294)]
for dL, de1_pub, de0_pub in tab_2401:
    de1, _ = evolve_tophat_exact(p13, dL, a_end=0.5)
    de0, _ = evolve_tophat_exact(p13, dL, a_end=1.0)
    print(f"    dL={dL:+.3f}: z=1 dE={de1:+.4f} (pub {de1_pub:+.3f}), z=0 dE={de0:+.4f} (pub {de0_pub:+.3f})")

print("\n=== 3. Multi-shell N_s solver tests ===")
# (a) Uniform top-hat inside R_L=20 with empty background outside? No, uniform sphere with delta=-1.8 inside, 0 outside -> wait, inner shells stay uniform!
q, dm3 = make_shell_grid(100.0, 200, spacing="linear")
dL_bar = np.where(q <= 20.0, -1.8, -1.8 * (20.0 / q) ** 3)  # compensated? No, step to delta=0 outside!
x_f, v_f = evolve_single_profile(cosmo, q, dm3, dL_bar, a_end=1.0, a_init=1e-2, n_steps=200)
dE_ref, y_ref = evolve_tophat_exact(cosmo, -1.8, a_end=1.0)
inner = q < 18.0
max_err_y = np.max(np.abs(x_f[inner] / q[inner] - y_ref))
print(f"  (a) Uniform inverse top-hat (dL=-1.8, z=0): max |x/q - y_exact| = {max_err_y:.2e} (y_exact={y_ref:.6f})")

# (b) Smooth compensated Gaussian profile: exact mass conservation & linear regime z=19
dL_comp = -2.5 * np.exp(-(q / 22.0) ** 2)  # enclosed! Since d_bar -> 0 as q^-3? No, exp(-(q/R)^2) drops faster than q^-3 -> total mass is 0!
# Verify mass at q_max: dL_comp[-1] ~ 0 -> exact compensation!
for zv in [19.0, 0.0]:
    av = 1.0 / (1.0 + zv)
    Dv = cosmo.growth_D(av)
    r_edges = np.linspace(0.0, 90.0, 31)
    dm_o = np.zeros(30); Dm_o = np.zeros(30); vr_o = np.zeros(30)
    xf_o = np.empty((1, 200)); vf_o = np.empty((1, 200))
    evolve_shells_batch(q, dm3, dL_comp[None, :], cosmo.Omega_m, cosmo.Omega_L,
                        cosmo.growth_D(1e-2), cosmo.growth_f(1e-2),
                        np.log(1e-2), np.log(av), 200, 0.05, r_edges, dm_o, Dm_o, vr_o, xf_o, vf_o)
    mass_int = np.sum(dm_o * np.diff(r_edges ** 3)) / (r_edges[-1] ** 3)
    if zv == 19.0:
        dL_lin = np.interp(r_edges[1:], q, dL_comp * Dv)
        lin_err = np.max(np.abs(Dm_o - dL_lin))
        print(f"  (b) Linear regime z=19: max |Delta_Ns - D*dL| = {lin_err:.2e}, mass_int = {mass_int:.2e}")
    else:
        n_cross = int(np.sum(np.diff(xf_o[0]) < 0))
        print(f"  (c) Compensated z=0 (shell-crossed pairs={n_cross}): peak delta={np.max(dm_o):+.3f}, min={np.min(dm_o):+.3f}, mass_int = {mass_int:.2e}")

print("\n=== 4. 3D PM simulation validation (N=64, L=500) ===")
t0 = time.time()
sim = run_pm_simulation(cosmo, ng=64, box=500.0, z_init=49.0, z_outputs=(5.0, 2.0, 1.0, 0.0), n_steps=40, seed=123, return_particles_at_z0=False)
print(f"  PM 64^3 finished in {time.time()-t0:.2f}s")
k_l, pk_l, _ = measure_power_spectrum(sim["delta_L_z0"], 500.0, n_bins=16)
for zv in [5.0, 2.0, 1.0, 0.0]:
    k_n, pk_n, _ = measure_power_spectrum(sim["snapshots"][zv]["delta"], 500.0, n_bins=16)
    Dv = cosmo.growth_D(1.0 / (1.0 + zv))
    lowk = k_n < 0.08
    ratio = np.mean(pk_n[lowk] / (pk_l[lowk] * Dv * Dv))
    print(f"  z={zv:.1f}: low-k P_PM / (D^2 P_IC) = {ratio:.4f} (target 1.0000), P_PM/P_L = {np.mean(pk_n[lowk]/(cosmo.P_L(k_n[lowk])*Dv*Dv)):.4f}")

# Single spherical void in 3D PM (L=400, N=64, smooth compensated void)
ng, box = 64, 400.0
x1 = (np.arange(ng) + 0.5) * (box / ng) - 0.5 * box
rx, ry, rz = np.meshgrid(x1, x1, x1, indexing="ij")
r3 = np.sqrt(rx**2 + ry**2 + rz**2)
d_ic_3d = -1.5 * np.exp(-(r3 / 35.0) ** 2)
d_ic_3d -= np.mean(d_ic_3d)
dk_sp = np.fft.rfftn(d_ic_3d.astype(np.float32), axes=(0, 1, 2))
sim_sp = run_pm_simulation(cosmo, ng=64, box=400.0, z_init=49.0, z_outputs=(0.0,), n_steps=40, delta_k_override=dk_sp, return_particles_at_z0=False)
# Compare with 1D N_s-shell exact solver!
q_sp, dm3_sp = make_shell_grid(180.0, 300, spacing="linear")
# Compute enclosed mean of d_ic_3d on q_sp
r_fine = np.linspace(0.0, 180.0, 2000)
d_fine = -1.5 * np.exp(-(r_fine / 35.0) ** 2) - float(np.mean(-1.5 * np.exp(-(r3 / 35.0) ** 2)))
cum_m = np.cumsum(d_fine * r_fine**2 * (r_fine[1] - r_fine[0])) * 3.0
dL_bar_sp = np.interp(q_sp, r_fine[1:], cum_m[1:] / (r_fine[1:] ** 3))
r_eb = np.linspace(0.0, 120.0, 16)
dm_1d = np.zeros(15); Dm_1d = np.zeros(15); vr_1d = np.zeros(15)
xf_1 = np.empty((1, 300)); vf_1 = np.empty((1, 300))
evolve_shells_batch(q_sp, dm3_sp, dL_bar_sp[None, :], cosmo.Omega_m, cosmo.Omega_L,
                    cosmo.growth_D(1e-2), cosmo.growth_f(1e-2),
                    np.log(1e-2), 0.0, 200, 0.05, r_eb, dm_1d, Dm_1d, vr_1d, xf_1, vf_1)
# Measure 3D PM radial profile
d_pm = sim_sp["snapshots"][0.0]["delta"]
dm_3d = np.array([float(np.mean(d_pm[(r3 >= r_eb[b]) & (r3 < r_eb[b+1])])) for b in range(15)])
print("  Isolated 3D void PM vs 1D N_s-shell (r_mid, PM, 1D, diff):")
for b in range(15):
    rm = 0.5 * (r_eb[b] + r_eb[b+1])
    print(f"    r={rm:5.1f}: PM={dm_3d[b]:+.4f}, 1D={dm_1d[b]:+.4f}, diff={dm_3d[b]-dm_1d[b]:+.4f}")
