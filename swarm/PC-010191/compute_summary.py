#!/usr/bin/env python3
"""Quantitative statistical analysis & summary table generator for PC-010191."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ll_ghd_fast as base

FS = os.path.join(HERE, "data", "final_suite")
AB = np.load(os.path.join(HERE, "data", "ll_main_AB.npz"))


def load_case(name):
    p = os.path.join(FS, f"{name}.npz")
    if os.path.exists(p):
        d = np.load(p)
        return {tv: {"k": d[f"t{tv}_k"], "F": d[f"t{tv}_F"], "rhat": d[f"t{tv}_rhat"], "meta": d[f"t{tv}_meta"]}
                for tv in [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0] if f"t{tv}_k" in d}
    out = {}
    for tv in [0.0, 0.5, 1.0, 2.0, 3.0]:
        key = f"{name}_t{tv}_k"
        if key in AB:
            out[tv] = {"k": AB[key], "F": AB[f"{name}_t{tv}_F"], "rhat": AB[f"{name}_t{tv}_rhat"], "meta": AB[f"{name}_t{tv}_meta"]}
    return out


def env_slope(k, F, kmin, kmax, nbins=10):
    m = (k >= kmin) & (k <= kmax) & (F > 1e-13)
    if m.sum() < 6:
        return np.nan, np.nan
    lk, lf = np.log(k[m]), np.log(F[m])
    edges = np.linspace(lk.min(), lk.max(), nbins + 1)
    bx, by = [], []
    for i in range(nbins):
        bm = (lk >= edges[i]) & (lk < edges[i + 1] + (1e-12 if i == nbins - 1 else 0))
        if bm.any():
            bx.append(np.mean(lk[bm])); by.append(np.max(lf[bm]))
    if len(bx) < 4:
        return np.nan, np.nan
    bx, by = np.array(bx), np.array(by)
    sl, ic = np.polyfit(bx, by, 1)
    r2 = 1.0 - np.sum((by - (sl * bx + ic)) ** 2) / (np.sum((by - np.mean(by)) ** 2) + 1e-30)
    return float(-sl), float(r2)


def k_sink_interp(k, F, thresh=1e-4):
    """Smooth upper-envelope crossing wavenumber where env(|F(k)|)/F(0) = thresh."""
    F0 = F[0]
    ratio = F / F0
    # Running max from the right (monotone decreasing upper envelope!)
    env = np.maximum.accumulate(ratio[::-1])[::-1]
    idx = np.where(env >= thresh)[0]
    if len(idx) == 0:
        return 0.0
    i = idx[-1]
    if i >= len(k) - 1:
        return float(k[-1])
    # log-linear interpolation
    y0, y1 = np.log(env[i] + 1e-300), np.log(env[i + 1] + 1e-300)
    yt = np.log(thresh)
    if abs(y1 - y0) < 1e-15:
        return float(k[i])
    frac = (yt - y0) / (y1 - y0)
    return float(k[i] + frac * (k[i + 1] - k[i]))


def power_law_fit(xs, ys):
    lx, ly = np.log(np.array(xs, float)), np.log(np.array(ys, float))
    sl, ic = np.polyfit(lx, ly, 1)
    pred = sl * lx + ic
    r2 = 1.0 - np.sum((ly - pred) ** 2) / (np.sum((ly - np.mean(ly)) ** 2) + 1e-30)
    # standard error of slope
    dof = max(1, len(lx) - 2)
    s2 = np.sum((ly - pred) ** 2) / dof
    se = np.sqrt(s2 / np.sum((lx - np.mean(lx)) ** 2))
    return float(sl), float(se), float(r2), float(np.exp(ic))


print("=================================================================")
print("1. CONVERGENCE ERROR TABLE (LL c=0.5, ell=10, V0=1.0, sig=0.1)")
print("=================================================================")
ref = load_case("conv_192x384_dt0.01")
lam_ref = np.load(os.path.join(FS, "conv_192x384_dt0.01.npz"))["lam"]
dl_ref = lam_ref[1] - lam_ref[0]
for name in ["conv_64x128_dt0.01", "LL_c0.5_ell10", "conv_128x256_dt0.005", "conv_128x256_kdr1", "conv_128x256_specdiff", "conv_192x384_dt0.01"]:
    c = load_case(name)
    lam_c = np.load(os.path.join(FS, f"{name}.npz"))["lam"] if os.path.exists(os.path.join(FS, f"{name}.npz")) else np.linspace(-2.8, 2.8, 256, endpoint=False)
    for tv in [1.0, 3.0]:
        m = c[tv]["meta"]
        r_int = np.interp(lam_ref, lam_c, c[tv]["rhat"])
        l2 = np.linalg.norm(r_int - ref[tv]["rhat"]) / np.linalg.norm(ref[tv]["rhat"])
        dku = abs(m[0] - ref[tv]["meta"][0])
        dS = abs(m[1] - ref[tv]["meta"][1])
        # relative error in |F| at k in [5, 50]
        Fk = np.interp(ref[tv]["k"], c[tv]["k"], c[tv]["F"])
        mb = (ref[tv]["k"] >= 5) & (ref[tv]["k"] <= 50)
        l2F = np.linalg.norm(Fk[mb] - ref[tv]["F"][mb]) / np.linalg.norm(ref[tv]["F"][mb])
        print(f"  {name:24s} t={tv:.1f}: dKu={dku:.2e} dS={dS:.2e} relL2(rhat)={l2:.2e} relL2(F[5..50])={l2F:.2e} dE={m[10]:.1e} nyq_l={m[6]:.1e}")

print("\n=================================================================")
print("2. BATCHELOR SCALING: k_sink vs ell (LL c=0.5, V0=1.0, sig=0.1)")
print("=================================================================")
ells = [2.0, 5.0, 10.0, 20.0, 40.0, 80.0]
names_ell = ["LL_c0.5_ell2", "LL_c0.5_ell5", "LL_c0.5_ell10", "LL_c0.5_ell20", "LL_c0.5_ell40", "LL_c0.5_ell80_192x384"]
for tv in [0.5, 1.0, 2.0, 3.0]:
    ks3, ks4, ks5 = [], [], []
    for nm in names_ell:
        c = load_case(nm)[tv]
        ks3.append(k_sink_interp(c["k"], c["F"], 1e-3))
        ks4.append(k_sink_interp(c["k"], c["F"], 1e-4))
        ks5.append(k_sink_interp(c["k"], c["F"], 1e-5))
    b3 = power_law_fit(ells, ks3)
    b4 = power_law_fit(ells, ks4)
    b5 = power_law_fit(ells, ks5)
    print(f"  t={tv:.1f}: k(-3)={[round(x,1) for x in ks3]} exp={b3[0]:.3f}+/-{b3[1]:.3f}(R2={b3[2]:.4f})")
    print(f"         k(-4)={[round(x,1) for x in ks4]} exp={b4[0]:.3f}+/-{b4[1]:.3f}(R2={b4[2]:.4f})")
    print(f"         k(-5)={[round(x,1) for x in ks5]} exp={b5[0]:.3f}+/-{b5[1]:.3f}(R2={b5[2]:.4f})")

print("\n=================================================================")
print("3. BATCHELOR SCALING: k_sink vs d (Hard Rods, bar_rho=0.2, ell=40)")
print("=================================================================")
ds = [0.25, 0.5, 1.0]
for tv in [0.5, 1.0, 2.0, 3.0]:
    ks4 = [k_sink_interp(load_case(f"HR_d{d}_rho0.2_ell40")[tv]["k"], load_case(f"HR_d{d}_rho0.2_ell40")[tv]["F"], 1e-4) for d in ds]
    ks3 = [k_sink_interp(load_case(f"HR_d{d}_rho0.2_ell40")[tv]["k"], load_case(f"HR_d{d}_rho0.2_ell40")[tv]["F"], 1e-3) for d in ds]
    b4 = power_law_fit(ds, ks4)
    b3 = power_law_fit(ds, ks3)
    print(f"  t={tv:.1f}: k(-3)={[round(x,1) for x in ks3]} exp={b3[0]:.3f}+/-{b3[1]:.3f}(R2={b3[2]:.4f}) | k(-4)={[round(x,1) for x in ks4]} exp={b4[0]:.3f}+/-{b4[1]:.3f}(R2={b4[2]:.4f})")

print("\n=================================================================")
print("4. BATCHELOR SCALING: k_sink vs c and D_diag (LL ell=10, V0=1.0, sig=0.1)")
print("=================================================================")
cs = [0.1, 0.2, 0.5, 1.0, 2.0]
# Compute exact D_diag(1) for each c at t=0
lam0 = np.linspace(-2.8, 2.8, 512, endpoint=False); dl0 = lam0[1] - lam0[0]
D_vals = []
for cv in cs:
    K0 = base.build_kernel(lam0, dl0, "LL", cv)
    r0 = base.make_bragg_rho(1, lam0, dl0, K0, 1.0, 0.1, 0.7, "LL")
    kp, n, v, Kdr = base.tba_state(r0, lam0, dl0, K0, "LL", True)
    idx = np.argmin(np.abs(lam0 - 1.0))
    dv = np.abs(v[0, idx] - v[0])
    Dd = 0.5 * float(np.sum((2 * np.pi * Kdr[0, idx] / kp[0, idx]) ** 2 * r0[0] * (1 - n[0]) * dv)) * dl0
    D_vals.append(Dd)
print("  c =", cs, "D_diag(1) =", [f"{x:.4e}" for x in D_vals])
for tv in [0.5, 1.0, 2.0, 3.0]:
    ks4 = [k_sink_interp(load_case(f"LL_c{cv}_ell10")[tv]["k"], load_case(f"LL_c{cv}_ell10")[tv]["F"], 1e-4) for cv in cs]
    # Fit on c in [0.5, 1.0, 2.0] where k*c >> 1 (diagonal regime!)
    b_all = power_law_fit(D_vals, ks4)
    b_hi = power_law_fit(D_vals[2:], ks4[2:])
    print(f"  t={tv:.1f}: k(-4)={[round(x,1) for x in ks4]} exp_D(all)={b_all[0]:.3f} exp_D(c>=0.5)={b_hi[0]:.3f}+/-{b_hi[1]:.3f}(R2={b_hi[2]:.4f})")

print("\n=================================================================")
print("5. SPECTRAL EXPONENT alpha IN LL_c0.5_ell80_192x384 & LL_c0.2_ell80")
print("=================================================================")
for nm in ["LL_c0.5_ell80_192x384", "LL_c0.2_ell80_128x256", "LL_c0.5_ell40", "HR_d0.25_rho0.2_ell40"]:
    c = load_case(nm)
    print(f"  [{nm}]")
    for tv in [0.5, 1.0, 2.0, 3.0]:
        s1 = env_slope(c[tv]["k"], c[tv]["F"], 10, 60, nbins=8)
        s2 = env_slope(c[tv]["k"], c[tv]["F"], 15, 80, nbins=8)
        s3 = env_slope(c[tv]["k"], c[tv]["F"], 30, 100, nbins=8)
        print(f"    t={tv:.1f}: a[10-60]={s1[0]:.2f}(R2={s1[1]:.3f}) a[15-80]={s2[0]:.2f}(R2={s2[1]:.3f}) a[30-100]={s3[0]:.2f}(R2={s3[1]:.3f})")

print("\n=================================================================")
print("6. V0 DEPENDENCE (LL c=0.2, ell=20, sig=0.1)")
print("=================================================================")
for V0 in [0.1, 0.3, 1.0, 2.0]:
    c = load_case(f"LL_c0.2_V{V0}_ell20")
    vals = [(tv, round(float(c[tv]["meta"][0]), 3), round(float(c[tv]["meta"][1]), 5),
             round(k_sink_interp(c[tv]["k"], c[tv]["F"], 1e-4), 1)) for tv in [0.0, 0.5, 1.0, 2.0, 3.0]]
    print(f"  V0={V0:.1f}: " + "  ".join(f"t={t}:Ku={ku},S={s},k4={k4}" for t, ku, s, k4 in vals))
# Fit k(-4) vs V0 for V0 = 1.0, 2.0
for tv in [1.0, 2.0, 3.0]:
    k1 = k_sink_interp(load_case("LL_c0.2_V1.0_ell20")[tv]["k"], load_case("LL_c0.2_V1.0_ell20")[tv]["F"], 1e-4)
    k2 = k_sink_interp(load_case("LL_c0.2_V2.0_ell20")[tv]["k"], load_case("LL_c0.2_V2.0_ell20")[tv]["F"], 1e-4)
    print(f"  Separ. V0 exp (1->2) at t={tv:.1f}: log(k2/k1)/log(2) = {np.log(k2/k1)/np.log(2):.3f} (theory -0.25)")

print("\n=================================================================")
print("7. FIXED-DENSITY sig_lam DEPENDENCE (LL c=0.5, ell=10, V0=1.0, N0~0.063)")
print("=================================================================")
for nm, sig in [("LL_c0.5_sig0.05_ell10", 0.05), ("LL_c0.5_ell10", 0.1), ("LL_c0.5_sig0.2_fixrho_ell10", 0.2), ("LL_c0.5_sig0.4_fixrho_ell10", 0.4)]:
    c = load_case(nm)
    p = os.path.join(FS, f"{nm}.npz")
    n0 = float(np.load(p)["N0"]) if os.path.exists(p) else 0.0628
    print(f"  sig={sig:.2f} (N0={n0:.4f}): " + "  ".join(f"t={tv}:k4={k_sink_interp(c[tv]['k'],c[tv]['F'],1e-4):.1f},S={c[tv]['meta'][1]:.4f}" for tv in [0.0, 0.5, 1.0, 2.0, 3.0]))

print("\n=================================================================")
print("8. EXACT QUANTUM TG SCALING (L2_raw, L2_sm vs ell)")
print("=================================================================")
# From task-282 outputs:
ells_q = [40.0, 80.0, 160.0, 320.0, 640.0]
raw_1 = [0.32034, 0.15354, 0.12899, 0.059005, 0.039977]
sm_1  = [0.18607, 0.058009, 0.014310, 0.0035862, 0.00096420]
raw_2 = [0.49960, 0.29362, 0.20914, 0.11737, 0.061811]
sm_2  = [0.29126, 0.11911, 0.037031, 0.0080211, 0.0018653]
for lbl, arr in [("tau=1 L2_raw", raw_1), ("tau=1 L2_sm ", sm_1), ("tau=2 L2_raw", raw_2), ("tau=2 L2_sm ", sm_2)]:
    b = power_law_fit(ells_q, arr)
    b3 = power_law_fit(ells_q[1:], arr[1:])
    print(f"  {lbl}: exp(40..640)={b[0]:.3f}+/-{b[1]:.3f}(R2={b[2]:.4f}) | exp(80..640)={b3[0]:.3f}+/-{b3[1]:.3f}(R2={b3[2]:.4f})")

print("\n=================================================================")
print("9. LONG-TIME PHASE-SPACE & DIRECT BATCHELOR PREFACTOR CHECK")
print("=================================================================")
# In rescaled (y=x/ell, lam, tau=2 lam_B t/ell):
#   dy/dtau = lam/lam_B, dlam/dtau = (2 pi^2 V0 / lam_B) y => gamma_tau = pi sqrt(2 V0) / lam_B
#   dk_y = -(2 pi^2 V0 / lam_B) k_lam, dk_lam = -(1/lam_B) k_y => k_y = -gamma_tau lam_B k_lam = -pi sqrt(2 V0) k_lam
#   int_{-inf}^tau (D_eff/(2 lam_B ell)) k_y(s)^2 ds = (D_eff pi sqrt(2 V0) / (4 ell)) k_lam^2 = ln(1/eps)
#   => k_sink_th(eps) = sqrt(4 ell ln(1/eps) / (pi D_eff sqrt(2 V0)))  [independent of lam_B!]
lam_t = np.linspace(-2.8, 2.8, 512, endpoint=False); dl_t = lam_t[1] - lam_t[0]
K_05 = base.build_kernel(lam_t, dl_t, "LL", 0.5)
r_05 = base.make_bragg_rho(1, lam_t, dl_t, K_05, 1.0, 0.1, 0.7, "LL")
kp, n, v, Kdr = base.tba_state(r_05, lam_t, dl_t, K_05, "LL", True)
idx = np.argmin(np.abs(lam_t - 1.0))
D_05 = 0.5 * float(np.sum((2 * np.pi * Kdr[0, idx] / kp[0, idx]) ** 2 * r_05[0] * (1 - n[0]) * np.abs(v[0, idx] - v[0]))) * dl_t
idx0 = np.argmin(np.abs(lam_t - 0.0))
D_00 = 0.5 * float(np.sum((2 * np.pi * Kdr[0, idx0] / kp[0, idx0]) ** 2 * r_05[0] * (1 - n[0]) * np.abs(v[0, idx0] - v[0]))) * dl_t
for ell in [10.0, 40.0, 80.0]:
    k1_th = np.sqrt(4 * ell * np.log(1e4) / (D_05 * np.pi * np.sqrt(2.0)))
    k0_th = np.sqrt(4 * ell * np.log(1e4) / (D_00 * np.pi * np.sqrt(2.0)))
    k_obs = k_sink_interp(load_case('LL_c0.5_ell' + str(int(ell)) + ('_192x384' if ell == 80 else ''))[1.0]['k'],
                          load_case('LL_c0.5_ell' + str(int(ell)) + ('_192x384' if ell == 80 else ''))[1.0]['F'], 1e-4)
    print(f"  LL c=0.5 ell={ell:4.0f}: D(1)={D_05:.4f}, D(0)={D_00:.4f} | th k(-4)[D(1)]={k1_th:.1f}, th k(-4)[D(0)]={k0_th:.1f} | obs={k_obs:.1f} (obs/th[D1]={k_obs/k1_th:.3f})")
# Hard-rod check: bar_rho=0.2, ell=40, V0=1.0, D_HR = 0.5 * d^2 * bar_rho * <|dv^eff|> = 0.5 * d^2 * bar_rho * <|dv^bare|> / (1 - d bar_rho)
for d_hr in [0.25, 0.5, 1.0]:
    D_hr0 = 0.5 * (d_hr ** 2) * 0.2 * 2.0  # <|0 - 2 lam'|> = 2
    D_hr_eff = D_hr0 / (1.0 - 0.2 * d_hr)
    k_th = np.sqrt(4 * 40.0 * np.log(1e4) / (D_hr_eff * np.pi * np.sqrt(2.0)))
    k_obs = k_sink_interp(load_case(f"HR_d{d_hr}_rho0.2_ell40")[1.0]["k"], load_case(f"HR_d{d_hr}_rho0.2_ell40")[1.0]["F"], 1e-4)
    print(f"  HR d={d_hr:4.2f} ell=40: D_eff={D_hr_eff:.4f} | th k(-4)={k_th:.1f} vs obs={k_obs:.1f} (ratio obs/th={k_obs/k_th:.3f})")
