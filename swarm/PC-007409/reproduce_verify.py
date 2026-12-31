"""Self-contained quick verification script for the PC-007409 submission.

Checks:
  1. Exact sharp-interface formulas (Bessel series C(Pe) vs 2D quadrature, Pe(theta), Rc,m, planar k_max).
  2. 2D NRCH ETDRK2 solver: exact linear dispersion (real + oscillatory), mass conservation, ETDRK2 vs CN-AB2 IMEX.
  3. Exact mass-conserving Smoluchowski PBE: analytical Rayleigh benchmark (K=const, B=b0*A, uniform split)
     + exact mass conservation + Gillespie finite-L MC cross-check.
  4. Consistency checks on summary_results.json (original [15k,45k] runs, extended multi-seed runs through
     t=135,000, per-unit-time merger/breakup rates in ic_D25, and crystal_kick_and_long perturbation/melting runs).
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from nrch2d import NRCH2D, NRCH2D_IMEX, linear_dispersion, gms_wave_speed
from sharp_interface import circle_drift_integral, circle_drift_quad, circle_peclet, circle_rc, planar_kmax, GAMMA
from pbe_solver import build_frag_matrix, gillespie_mc
from pbe_master import FastSmoluchowskiPBE

print("=== 1. Sharp-interface theory checks ===")
cs = circle_drift_integral(1.0)
cq = circle_drift_quad(1.0, M=512)
err_q = abs(cs - cq)
print(f"  C(Pe=1): series={cs:.8f}, quad(M=512)={cq:.8f}, diff={err_q:.3e} (expected 2*ln(2)/512={2*np.log(2)/512:.3e})")
assert abs(err_q - 2.0 * np.log(2.0) / 512.0) < 1e-4
for r in [1.5, 1.8, 2.0, 2.5]:
    th = -r * r
    print(f"  |Dt|/D22={r:.2f} (theta={th:.2f}): Pe={circle_peclet(th):.3f}, Rc2_h={circle_rc(th,2):.3f}, lmin_h={2*np.pi/planar_kmax(th):.3f}")

print("\n=== 2. 2D NRCH ETDRK2 solver checks ===")
L, N, D22, Dt, dt = 100.0, 64, 0.1, -0.2, 0.05
sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=Dt, dt=dt)
x = np.linspace(0, L, N, endpoint=False)
X, _ = np.meshgrid(x, x, indexing="ij")
for m, phi0_bg in [(4, 0.0), (17, 0.0), (4, 0.5)]:
    q = 2.0 * np.pi * m / L
    d11_e = -1.0 + 3.0 * phi0_bg * phi0_bg
    s1, _ = linear_dispersion(q, D22, Dt, D11=d11_e)
    v2 = (s1 - (-q * q * (d11_e + q * q))) / (-q * q * Dt)
    p0 = phi0_bg + 1e-6 * np.real(np.exp(1j * q * X))
    q0 = 1e-6 * np.real(v2 * np.exp(1j * q * X))
    p1, _ = sol.run(p0, q0, int(round(10.0 / dt)))
    c0 = np.mean(np.fft.fft(p0, axis=0)[m, :]) / N
    c1 = np.mean(np.fft.fft(p1, axis=0)[m, :]) / N
    err = abs(np.log(c1 / c0) / 10.0 - s1)
    print(f"  mode m={m:2d} phi0={phi0_bg:.1f}: |s_num - s_exact| = {err:.3e}")
    assert err < 5e-4

rng = np.random.default_rng(42)
p0 = -0.5 + 0.1 * rng.standard_normal((64, 64))
q0 = 0.1 * rng.standard_normal((64, 64))
p_e, q_e = NRCH2D(64, 64, 64.0, 64.0, D22=0.1, D_tilde=-0.2, dt=0.01).run(p0, q0, 1000)
p_i, _ = NRCH2D_IMEX(64, 64, 64.0, 64.0, D22=0.1, D_tilde=-0.2, dt=0.01).run(p0, q0, 1000)
dm_phi = abs(p_e.mean() - p0.mean())
dm_psi = abs(q_e.mean() - q0.mean())
diff_ei = float(np.max(np.abs(p_e - p_i)))
print(f"  mass_err(phi)={dm_phi:.2e}, mass_err(psi)={dm_psi:.2e}, Linf(ETDRK2 vs CN-AB2)={diff_ei:.3e}")
assert dm_phi < 1e-13 and dm_psi < 1e-13 and diff_ei < 1e-5

print("\n=== 3. Exact Smoluchowski PBE analytical Rayleigh + Gillespie MC check ===")
K0, b0, f = 1.0, 0.01, 0.25
A_star = np.sqrt(K0 * f / (2.0 * b0))
A_grid = np.linspace(0.05, 45.0, 150)
F = build_frag_matrix(A_grid, shape="uniform")
pbe = FastSmoluchowskiPBE(A_grid, K0 * np.ones((len(A_grid), len(A_grid))), b0 * A_grid, F, f_target=f)
n_ss, info = pbe.solve_steady(dt=0.5, max_steps=60000, tol=1e-11)
Nt = float(np.sum(n_ss))
A_m = float((A_grid @ n_ss) / Nt)
d_m = float((np.sqrt(A_grid) @ n_ss) / Nt)
d_ex = 0.5 * np.sqrt(np.pi * A_star)
mc_A = gillespie_mc(2000.0, f, lambda a1, a2: K0 * np.ones_like(a1 + a2),
                    lambda a: b0 * a, lambda r, a: r.uniform(0.0, 1.0),
                    T_burn=200.0, T_meas=600.0, sample_every=2.0, seed=0)
print(f"  PBE: <A>={A_m:.5f} (exact {A_star:.5f}), <sqrtA>={d_m:.5f} (exact {d_ex:.5f}), MC={np.sqrt(mc_A).mean():.5f}, mass_err={info['mass_err']:.2e}")
assert info["mass_err"] < 1e-13 and abs(A_m - A_star) / A_star < 0.01

print("\n=== 4. Summary results consistency check ===")
sr = json.load(open(os.path.join(HERE, "summary_results.json")))
pbe_s = sr["pbe_analysis"]
print("  Original [15k,45k] single-seed runs:")
for k in ["ss_D10_Dt18_p50", "ss_D10_Dt20_p50", "ss_D10_Dt22_p50", "ss_D10_Dt25_p50", "conv_L480", "si_D05_Dt125_p50_L576"]:
    r = pbe_s[k]; m = r["meta"]
    best = min(r["models"].items(), key=lambda kv: kv[1]["W1"])
    print(f"    {k:22s}: PDE <d>={m['d_mean']:5.2f}±{m['d_std']:5.2f} (N={m['N_mean']:4.1f}, KSh={m['ks_half']:.3f}) | best={best[0]} W1={best[1]['W1']:.2f} KS={best[1]['KS']:.3f}")

print("  Extended multi-seed runs through t=135,000:")
ls = sr["long_stationarity"]
for tag in ["Dt18", "Dt20", "Dt22", "Dt25"]:
    e = ls[tag]
    lp = e["late_pooled"]
    kshs = [r["ks_half"] for r in lp["per_run_summary"]]
    src = e["late_per_seed"]["s1"] if tag == "Dt22" else lp
    ck = src["models"]["constK_powB_disG"]
    print(f"    {tag} ({e['main_late_window']}): KSh={[round(x,3) for x in kshs]} inter-seed KS={lp['inter_seed_ks'][0]:.3f} | ConstK+disG W1={ck['W1']:.2f} KS={ck['KS']:.3f}")

ic = sr["ic_D25"]
rm_sp = ic["ss_D10_Dt25_p50"]["R_merge_bin"]
rm_c2 = ic["ic_D25_lattice_aligned_c2"]["R_merge_bin"]
rm_k10 = ic["ic_D25_lat6_kick10"]["R_merge_bin"]
assert abs(rm_sp / rm_c2 - 6.515) < 0.05 and abs(rm_sp / rm_k10 - 8.958) < 0.05
assert abs(ic["ic_D25_lattice_aligned_c2"]["ks_half"] - 0.199) < 0.002
assert abs(ic["ic_D25_lat6_kick10"]["ks_half"] - 0.197) < 0.002
print(f"  IC transient merger suppression: aligned_c2={rm_sp/rm_c2:.2f}x (KSh={ic['ic_D25_lattice_aligned_c2']['ks_half']:.3f}), "
      f"lat6_kick10={rm_sp/rm_k10:.2f}x (KSh={ic['ic_D25_lat6_kick10']['ks_half']:.3f})")

ck = sr["crystal_kick_and_long"]["trajectories"]
c2c_late = ck["c2_cont"]["windows"]["rel_30k_60k"]
k77_late = ck["c2_kick10_s77_cont2"]["windows"]["rel_0k_30k"]
k78_late = ck["c2_kick10_s78"]["windows"]["rel_30k_60k"]
l5_late = ck["lat5_cont"]["windows"]["rel_30k_60k"]
k10_re = sr["crystal_kick_and_long"]["lat6_kick10_reordered_120k_180k"]
assert c2c_late["gamma_alpha"] < 6.0 and k77_late["gamma_alpha"] < 5.0 and k78_late["gamma_alpha"] < 6.0 and l5_late["gamma_alpha"] < 5.0
assert k77_late["ks_vs_spinodal_75_135k"] < 0.05 and l5_late["ks_vs_spinodal_75_135k"] < 0.07
assert k10_re["ks_half"] < 0.08 and k10_re["ks_vs_spinodal_75_135k"] > 0.50
print(f"  Direct c2 kicks & continuations (crystal_kick_and_long):")
print(f"    c2_cont [95k,125k]         : alpha={c2c_late['gamma_alpha']:.2f}, RM={1e3*c2c_late['R_merge_bin']:.2f}e-3, KS_vs_spin75={c2c_late['ks_vs_spinodal_75_135k']:.3f}")
print(f"    c2_kick10_s77 [125k,155k]  : alpha={k77_late['gamma_alpha']:.2f}, RM={1e3*k77_late['R_merge_bin']:.2f}e-3, KS_vs_spin75={k77_late['ks_vs_spinodal_75_135k']:.3f}")
print(f"    c2_kick10_s78 [95k,125k]   : alpha={k78_late['gamma_alpha']:.2f}, RM={1e3*k78_late['R_merge_bin']:.2f}e-3, KS_vs_spin75={k78_late['ks_vs_spinodal_75_135k']:.3f}")
print(f"    lat5_cont [60k,90k]        : alpha={l5_late['gamma_alpha']:.2f}, RM={1e3*l5_late['R_merge_bin']:.2f}e-3, KS_vs_spin75={l5_late['ks_vs_spinodal_75_135k']:.3f}")
print(f"    lat6_kick10_cont [120,180k]: N={k10_re['N_mean']:.2f} (q25-75={k10_re['d_q25']:.1f}-{k10_re['d_q75']:.1f}), RM={1e3*k10_re['R_merge_bin']:.2f}e-3, KSh={k10_re['ks_half']:.3f}, KS_vs_spin75={k10_re['ks_vs_spinodal_75_135k']:.3f}")
sm = sr["crystal_kick_and_long"]["smooth_and_dt22_kicks"]
dc = sr["crystal_kick_and_long"]["damping_check_c2"]
assert dc["uniform"]["t10"]["rms_phi"] < 0.015 and dc["smooth"]["t200"]["rms_phi"] > 0.09
assert sm["c2_kick10_smooth_s77"]["windows"]["rel_15k_30k"]["gamma_alpha"] < 5.0
assert sm["c2_kick10_smooth_s78"]["windows"]["rel_15k_30k"]["gamma_alpha"] < 5.0
assert sm["dt22_s0_kick10_unif_s77"]["windows"]["rel_0k_30k"]["gamma_alpha"] > 18.0
assert sm["dt22_s0_kick10_smooth_s77"]["windows"]["rel_0k_30k"]["gamma_alpha"] > 15.0
print(f"  Smooth kicks & Dt22 positive control: c2_smooth a={sm['c2_kick10_smooth_s77']['windows']['rel_15k_30k']['gamma_alpha']:.2f}/{sm['c2_kick10_smooth_s78']['windows']['rel_15k_30k']['gamma_alpha']:.2f} (melted) | "
      f"Dt22 s0 unif/smooth a={sm['dt22_s0_kick10_unif_s77']['windows']['rel_0k_30k']['gamma_alpha']:.2f}/{sm['dt22_s0_kick10_smooth_s77']['windows']['rel_0k_30k']['gamma_alpha']:.2f} (survived)")
print("\nALL CHECKS PASSED (exit 0).")
