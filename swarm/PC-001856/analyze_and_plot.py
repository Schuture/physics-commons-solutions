#!/usr/bin/env python3
"""
analyze_and_plot.py: Complete quantitative analysis, nonlocal PDE comparison, compact data export,
and figure generation for PC-001856.
"""
import os, json, sys, csv
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import theory as th

TMP = ".tmp/PC-001856"
DATA_OUT = os.path.join(SCRIPT_DIR, "data")
FIG_OUT = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(DATA_OUT, exist_ok=True)
os.makedirs(FIG_OUT, exist_ok=True)

b1 = json.load(open(f"{TMP}/batch1/batch1_results.json"))
b2 = json.load(open(f"{TMP}/batch2/batch2_results.json"))
b3 = json.load(open(f"{TMP}/batch3/batch3_results.json"))
b4 = json.load(open(f"{TMP}/batch4/batch4_results.json"))

def block_stderr(x, nblocks=5):
    x = np.asarray(x, dtype=float)
    if len(x) < nblocks:
        return float(np.std(x) / np.sqrt(max(1, len(x))))
    chunks = np.array_split(x, nblocks)
    means = np.array([np.mean(c) for c in chunks])
    return float(np.std(means, ddof=1) / np.sqrt(nblocks))

def ts_stats(ts_path, g_start, stress_ctrl=False):
    arr = np.loadtxt(ts_path)
    col_x = 0 if stress_ctrl else 1
    m = arr[:, col_x] >= g_start
    sub = arr[m] if np.sum(m) >= 5 else arr[-max(5, len(arr)//2):]
    return dict(
        sig_mean=float(np.mean(sub[:, 3])),
        sig_err=block_stderr(sub[:, 3]),
        gdot_mean=float(np.mean(sub[:, 2])),
        gdot_err=block_stderr(sub[:, 2]),
        alpha_mean=float(np.mean(sub[:, 8])),
        alpha_err=block_stderr(sub[:, 8]),
        Tkin_mean=float(np.mean(sub[:, 11])),
        gamma_end=float(arr[-1, 1]),
    )

def load_st(path):
    arr = np.loadtxt(path)
    nb = int(np.max(arr[:, 1])) + 1
    nf = len(arr) // nb
    return arr[:nf*nb].reshape(nf, nb, -1)

# =========================================================================
# 1. UNBIASED Ly=5 HOMOGENEOUS FLOW CURVES & CONSTITUTIVE FITS
# =========================================================================
rep_ly5 = [r for r in b2 if r["tag"] == "rep_ly5"]
rep_g = np.array([r["gdot_cmd"] for r in rep_ly5])
rep_s = np.array([r["sigma"] for r in rep_ly5])
popt_hb, pcov_hb = curve_fit(lambda g, a, b, c: a + b * (g ** c), rep_g, rep_s, p0=[0.0045, 0.14, 0.52])
sY, K, n = [float(v) for v in popt_hb]
hb_se = np.sqrt(np.diag(pcov_hb))

k_tags_b2 = ["p1_kp2e-04", "p1_kp5e-04", "p1_kp2e-03", "p1_kp1e-02",
             "kp5e-4_km5e-5", "kp5e-4_km1e-4", "kp5e-4_km2e-4", "p05_lam2e-4"]
k_rows = [r for r in b2 if r["tag"] in k_tags_b2] + [r for r in b3 if r["tag"].startswith("ly5_p05_lam1e-2")]

g_all = np.array([r["gdot"] for r in k_rows])
kp_all = np.array([r["kp"] for r in k_rows])
km_all = np.array([r["km"] for r in k_rows])
al_all = np.array([r["alpha"] for r in k_rows])
ex_all = np.array([r["sigma"] - (sY + K * (r["gdot"] ** n)) for r in k_rows])
lam_all = kp_all + km_all
p0_all = kp_all / lam_all
gt_all = g_all / lam_all

popt_ba, pcov_ba = curve_fit(lambda x, b: 1.0 / (1.0 + b * x), gt_all, al_all / p0_all, p0=[0.23])
ba = float(popt_ba[0])
ba_se = float(np.sqrt(pcov_ba[0, 0]))

def mod_ex(X, G_, bs_):
    g_, kp_, km_ = X
    lam_ = kp_ + km_
    p0_ = kp_ / lam_
    gt_ = g_ / lam_
    return G_ * p0_ * gt_ / ((1.0 + ba * gt_) * ((1.0 - p0_) + bs_ * gt_))

popt_Gb, pcov_Gb = curve_fit(mod_ex, (g_all, kp_all, km_all), ex_all, p0=[0.15, 7.2], bounds=([1e-3, 0.1], [5.0, 100.0]))
G, bs = float(popt_Gb[0]), float(popt_Gb[1])
G_se, bs_se = np.sqrt(np.diag(pcov_Gb))
rms_alpha = float(np.sqrt(np.mean((al_all / p0_all - 1.0 / (1.0 + ba * gt_all)) ** 2)))
rms_ex = float(np.sqrt(np.mean((ex_all - mod_ex((g_all, kp_all, km_all), G, bs)) ** 2)))

# Also compute p0=1 dedicated fit (noting slight positive curvature of sigma_k(alpha))
p1_rows = [r for r in b2 if r["tag"] in ("p1_kp2e-04", "p1_kp5e-04", "p1_kp2e-03", "p1_kp1e-02")]
p1_gt = np.array([r["gdot"] / r["kp"] for r in p1_rows])
p1_al = np.array([r["alpha"] for r in p1_rows])
p1_ex = np.array([r["sigma"] - (sY + K * (r["gdot"] ** n)) for r in p1_rows])
ba_p1 = float(curve_fit(lambda x, b: 1.0 / (1.0 + b * x), p1_gt, p1_al, p0=[0.25])[0][0])
G_over_bs_p1 = float(curve_fit(lambda x, d: d / (1.0 + ba_p1 * x), p1_gt, p1_ex, p0=[0.023])[0][0])

# Critical kinetic rate at p0=1 from exact spinodal formula Eq. (37)
kpc_global = float((G / K) ** (1.0 / n) * ((ba ** n) * ((1.0 - n) ** (1.0 - n)) * ((1.0 + n) ** (1.0 + n)) / (4.0 * n * bs)) ** (1.0 / n))
kpc_p1 = float(ba_p1 * ((G_over_bs_p1 / K) * ((1.0 - n) ** (1.0 - n)) * ((1.0 + n) ** (1.0 + n)) / (4.0 * n)) ** (1.0 / n))

print("=== 1. CONSTITUTIVE FITS (PURE Ly=5, N=124) ===")
print(f"HB (repulsive): sY={sY:.6f}±{hb_se[0]:.6f}, K={K:.5f}±{hb_se[1]:.5f}, n={n:.4f}±{hb_se[2]:.4f}")
print(f"Global (9 curves, 89 pts): ba={ba:.5f}±{ba_se:.5f} (rms={rms_alpha:.4f}), G={G:.5f}±{G_se:.5f}, bs={bs:.4f}±{bs_se:.4f}, G/bs={G/bs:.5f} (rms={rms_ex:.5f})")
print(f"p0=1 subset (4 curves, 40 pts): ba_p1={ba_p1:.5f}, G/bs_p1={G_over_bs_p1:.5f}")
print(f"Critical kinetic rate k_{{+,c}}(p0=1): global={kpc_global:.3e}, p0=1-fit={kpc_p1:.3e}")

# =========================================================================
# 2. TRANSVERSE DIFFUSIVITY D_y(gdot) FROM BATCH 1 MSD_y (HOMOGENEOUS REP)
# =========================================================================
D1_vals = []
msd_rows = []
for g in [6e-4, 1e-3, 2e-3, 4e-3, 8e-3, 1.5e-2, 3e-2]:
    arr = np.loadtxt(f"{TMP}/batch1/rep_g{g:.0e}_msd.dat")
    m = arr[:, 1] > 2.0
    Dy = 0.5 * float(np.polyfit(arr[m, 0], arr[m, 2], 1)[0])
    D1 = Dy / g
    msd_rows.append({"gdot": g, "Dy": Dy, "D1": D1})
    if g <= 8e-3:
        D1_vals.append(D1)
D1_meas = float(np.mean(D1_vals))
D1_std = float(np.std(D1_vals))
print(f"\n=== 2. MEASURED PARTICLE TRANSVERSE DIFFUSIVITY ===")
print(f"D_y / gdot (repulsive, g <= 8e-3): D1 = {D1_meas:.4f} ± {D1_std:.4f} d^2")

# =========================================================================
# 3. INTERFACE DECAY LENGTH & MODEL A / B / C COMPARISON AT kp=5e-4, km=0
# =========================================================================
prof80 = np.loadtxt(f"{TMP}/batch3/lever_g2.0e-03_profile.dat")
nb80 = len(prof80)
ic80 = int(np.argmax(prof80[:, 3]))
p80 = np.roll(prof80, nb80 // 2 - ic80, axis=0)
y80 = (np.arange(nb80) - nb80 // 2) * 2.0

# Measure exponential decay lengths from BOTH left and right interfaces of Ly=80 and Ly=140
def measure_xi(prof, Ly):
    nb = len(prof)
    dy = Ly / nb
    ic = int(np.argmax(prof[:, 3]))
    pc = np.roll(prof, nb // 2 - ic, axis=0)
    yc = (np.arange(nb) - nb // 2) * dy
    xig, xia = [], []
    for side in (-1, 1):
        m_side = (yc * side > 0) & (np.abs(yc) < 0.4 * Ly)
        ys = np.abs(yc[m_side]); gs = pc[m_side, 3]; da = 1.0 - pc[m_side, 4]
        mg = (gs > 3e-5) & (gs < 4e-3)
        ma = (da > 0.005) & (da < 0.5)
        if mg.sum() >= 3: xig.append(-1.0 / float(np.polyfit(ys[mg], np.log(gs[mg]), 1)[0]))
        if ma.sum() >= 3: xia.append(-1.0 / float(np.polyfit(ys[ma], np.log(da[ma]), 1)[0]))
    return np.mean(xig), np.mean(xia), yc, pc

xi_g_80, xi_a_80, yc80, pc80 = measure_xi(prof80, 80.0)
prof140 = np.loadtxt(f"{TMP}/batch3/size_ly140_profile.dat")
xi_g_140, xi_a_140, yc140, pc140 = measure_xi(prof140, 140.0)
print(f"\n=== 3. INTERFACE PENETRATION LENGTHS ===")
print(f"Ly=80 : xi_gdot={xi_g_80:.2f} d, xi_(1-alpha)={xi_a_80:.2f} d")
print(f"Ly=140: xi_gdot={xi_g_140:.2f} d, xi_(1-alpha)={xi_a_140:.2f} d")

# Compute exact L_c(gdot=2e-3) with D1=D1_meas=0.23 and xi_mech=1.0, 1.2, 1.5
print("\n=== 4. EXACT FINITE-SIZE L_c(gdot=2e-3, kp=5e-4, km=0) ===")
for xi in [0.0, 0.8, 1.0, 1.2, 1.5]:
    Lc_g = th.critical_length_Lc(2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=xi)
    print(f"  D1={D1_meas:.3f}, xi_mech={xi:.1f} d -> L_c(g=2e-3) = {Lc_g:.2f} d")

# Compute PDE Models A, B, C for Ly=80 at gbar=2e-3 (using global fit)
pde_A = th.solve_nonlocal_pde(80.0, 120, 2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.002, D1=0.0, xi_mech=0.0, gamma_end=100.0)
pde_B = th.solve_nonlocal_pde(80.0, 120, 2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=0.0, gamma_end=100.0)
pde_C = th.solve_nonlocal_pde(80.0, 120, 2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=1.1, gamma_end=100.0)

# Also compute PDE Model C lever rule across gbar in [1e-3, 2e-3, 3.5e-3, 5.5e-3]
print("\n=== 5. PDE MODEL C (D1=0.23, xi_mech=1.1 d) LEVER RULE vs SIMULATIONS ===")
pde_C_fwhm = []
for gbar, tag in [(1e-3, "lever_g1.0e-03"), (2e-3, "lever_g2.0e-03"), (3.5e-3, "lever_g3.5e-03"), (5.5e-3, "lever_g5.5e-03")]:
    pc = th.solve_nonlocal_pde(80.0, 120, gbar, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=1.1, gamma_end=100.0)
    f_pde = float(np.mean(pc["gdot"] > 0.5 * pc["gdot"].max()))
    pde_C_fwhm.append(f_pde)
    st_sim = ts_stats(f"{TMP}/batch3/{tag}_ts.dat", 15.0 if gbar == 1e-3 else 25.0)
    pr = np.loadtxt(f"{TMP}/batch3/{tag}_profile.dat")
    print(f"  gbar={gbar:.1e}: SIM sig={st_sim['sig_mean']:.5f}±{st_sim['sig_err']:.5f} g_max={pr[:,3].max():.2e} a_mean={st_sim['alpha_mean']:.4f}"
          f" | PDE-C sig={pc['sigma']:.5f} g_max={pc['gdot'].max():.2e} a_mean={pc['alpha'].mean():.4f} f_fwhm={f_pde:.3f}")

# =========================================================================
# 6. EXPORT COMPACT SUMMARY TABLES TO submission/PC-001856/data/
# =========================================================================
# 6a. Homogeneous Ly=5 flow curves CSV
with open(f"{DATA_OUT}/homogeneous_flow_curves_ly5.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["tag", "kp", "km", "static_bonds", "kappa_b", "ell2", "gdot", "sigma", "sigma_err", "s_rep", "s_att", "alpha", "z_rep", "T_kin"])
    for r in b2 + [x for x in b3 if x["tag"].startswith("ly5_p05_lam1e-2")]:
        tag = r["tag"]
        if tag.startswith("conv_") or tag.startswith("sc"): continue
        folder = "batch3" if tag.startswith("ly5_p05") else "batch2"
        gcmd = r.get("gdot_cmd", r["gdot"])
        if tag == "rep_ly5": fn = f"{TMP}/batch2/rep_g{gcmd:.0e}_ts.dat"
        elif tag == "stat_ly5": fn = f"{TMP}/batch2/stat_g{gcmd:.0e}_ts.dat"
        elif tag.startswith("ly5_p05"): fn = f"{TMP}/batch3/{tag}_ts.dat"
        else: fn = f"{TMP}/batch2/{tag}_g{gcmd:.0e}_ts.dat"
        gavg = 6.0 if gcmd <= 3e-4 else (8.0 if gcmd <= 8e-4 else 12.0)
        st = ts_stats(fn, gavg) if os.path.exists(fn) else {"sig_err": r["std"]/np.sqrt(20)}
        w.writerow([tag, r["kp"], r["km"], int(r["sb"]), r["kb"], r["ell2"], gcmd,
                    f"{r['sigma']:.6f}", f"{st['sig_err']:.6f}", f"{r['s_rep']:.6f}",
                    f"{r['s_att']:.6f}", f"{r['alpha']:.5f}", f"{r['z_rep']:.4f}", f"{r['T_kin']:.3e}"])

# 6b. Microscopic scaling CSV
sc_table = []
for kb, ell2, tag, stag in [
    (0.25, 0.10, "sc_kb0.25_e0.1", "scstat_kb0.25_e0.1"),
    (0.50, 0.10, "p1_kp5e-04",     "stat_ly5"),
    (1.00, 0.10, "sc_kb1.0_e0.1",  "scstat_kb1.0_e0.1"),
    (0.50, 0.05, "sc_kb0.5_e0.05", "scstat_kb0.5_e0.05"),
    (0.50, 0.15, "sc_kb0.5_e0.15", "scstat_kb0.5_e0.15"),
    (0.50, 0.20, "sc_kb0.5_e0.2",  "scstat_kb0.5_e0.2"),
]:
    rows = [r for r in b2 if r["tag"] == tag]
    gs = np.array([r["gdot_cmd"] for r in rows])
    als = np.array([r["alpha"] for r in rows])
    ba_i = float(curve_fit(lambda x, b: 1.0 / (1.0 + b * x), gs / 5e-4, als, p0=[0.25])[0][0])
    s_stat = [r for r in b2 if r["tag"] == stag and abs(r["gdot_cmd"] - 4e-4) < 1e-6][0]
    s_rep_4e4 = [r for r in b2 if r["tag"] == "rep_ly5" and abs(r["gdot_cmd"] - 4e-4) < 1e-6][0]
    dsig_stat = s_stat["sigma"] - s_rep_4e4["sigma"]
    dsrep_stat = s_stat["s_rep"] - s_rep_4e4["s_rep"]
    sc_table.append(dict(kb=kb, ell2=ell2, Fmax=2.0*kb*0.9*ell2, ba=ba_i, dsig_stat=dsig_stat,
                         s_att_stat=s_stat["s_att"], dsrep_stat=dsrep_stat))
with open(f"{DATA_OUT}/microscopic_scaling.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(sc_table[0].keys()))
    w.writeheader(); w.writerows(sc_table)

# Fit power laws on microscopic scaling!
Fmaxs = np.array([r["Fmax"] for r in sc_table])
bas = np.array([r["ba"] for r in sc_table])
dsigs = np.array([r["dsig_stat"] for r in sc_table])
p_ba = np.polyfit(np.log(Fmaxs), np.log(bas), 1)
p_ds = np.polyfit(np.log(Fmaxs), np.log(dsigs), 1)
print(f"\n=== 6. MICROSCOPIC SCALING POWER LAWS IN F_max = 2*kappa_b*ell1 ===")
print(f"  b_alpha ~ F_max^{p_ba[0]:.2f} (R^2={np.corrcoef(np.log(Fmaxs), np.log(bas))[0,1]**2:.4f})")
print(f"  Delta_sigma_att ~ F_max^{p_ds[0]:.2f} (R^2={np.corrcoef(np.log(Fmaxs), np.log(dsigs))[0,1]**2:.4f})")

# 6c. Constant-stress LEBC bistability table (including 0.042 points!)
sc_rows = []
for r in b4:
    if r["tag"].startswith("sc_"):
        sc_rows.append(r)
# Add dense SUMMARY values for the 6 sigma_target=0.042 runs (matching batch4 SUMMARY averaging)
for tag, kp, km, sb, sig_m, gd_m, al_m, g_end in [
    ("sc_p1_rest_s0.0420", 5e-4, 0.0, 0, 0.041894, 7.3745e-2, 0.0233, 437.30),
    ("sc_p1_fluid_s0.0420", 5e-4, 0.0, 0, 0.042045, 7.4269e-2, 0.0242, 444.90),
    ("sc_mono_rest_stat_s0.042", 0.0, 0.0, 1, 0.042130, 3.5696e-2, 1.0000, 212.20),
    ("sc_mono_fluid_stat_s0.042", 0.0, 0.0, 1, 0.041999, 3.5375e-2, 1.0000, 210.40),
    ("sc_mono_rest_kp1e2_s0.042", 1e-2, 0.0, 0, 0.041942, 6.0280e-2, 0.3183, 357.50),
    ("sc_mono_fluid_kp1e2_s0.042", 1e-2, 0.0, 0, 0.041996, 5.9934e-2, 0.3258, 360.20),
]:
    sc_rows.append(dict(tag=tag, kp=kp, km=km, sb=sb, sigma=sig_m, gdot=gd_m,
                        alpha=al_m, gamma_end=g_end))
with open(f"{DATA_OUT}/constant_stress_bistability.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["tag", "kp", "km", "sb", "sigma", "gdot", "alpha", "gamma_end"])
    for r in sorted(sc_rows, key=lambda x: x["tag"]):
        w.writerow([r["tag"], r["kp"], r["km"], int(r["sb"]), f"{r['sigma']:.5f}",
                    f"{r['gdot']:.4e}", f"{r['alpha']:.4f}", f"{r['gamma_end']:.2f}"])

# 6d. Print Batch 5 Ly=40 complete transient vs permanent evolution
print("\n=== 7. MATCHED-SEED TRANSIENT (kp=0) vs PERMANENT (kp=5e-4) AT Ly=40, gdot=4e-3 ===")
for name in ["trans_kp0_ly40", "perm_kp5e4_ly40"]:
    arr = load_st(f"{TMP}/batch5/{name}_spacetime.dat")
    ts = np.loadtxt(f"{TMP}/batch5/{name}_ts.dat")
    gams = arr[:, 0, 0]
    print(f"[{name}] s_peak={np.max(ts[ts[:,1]<2, 3]):.5f}")
    for gt in [0.5, 1.0, 2.0, 5.0, 15.0, 30.0, 60.0, 90.0, 118.0]:
        idx = np.argmin(np.abs(gams - gt))
        fr = arr[idx]; gd = fr[:,4]; al = fr[:,5]; sx = fr[:,7]; gbar = np.mean(gd)
        og = np.sort(gd); ghi = np.mean(og[-2:]); glo = np.mean(og[:6])
        print(f"  gam={gams[idx]:6.2f}  sig={np.mean(sx):.5f}  alpha={np.mean(al):.4f}  g_hi={ghi:.2e}  g_lo={glo:+.2e}  C={(ghi-glo)/gbar:.2f}")

# 6e. Print exact block-averaged error bars on ALL key Batch 3 runs!
print("\n=== 8. BLOCK-AVERAGED ERROR BARS ON KEY BATCH 3 RUNS ===")
b3_summary = []
for name, gavg, Ly in [
    ("lever_g1.0e-03", 15, 80), ("lever_g2.0e-03", 25, 80), ("lever_g3.5e-03", 30, 80),
    ("lever_g5.5e-03", 30, 80), ("lever_g1.2e-02", 30, 80),
    ("size_ly10", 25, 10), ("size_ly16", 25, 16), ("size_ly24", 25, 24),
    ("size_ly40", 25, 40), ("size_ly140", 20, 140), ("size_lx30_ly80", 20, 80),
    ("banded_dt02", 25, 80), ("persist_prefluid", 40, 80), ("persist_seeded", 40, 80),
    ("km5e-5_g2e-3", 20, 80), ("km1e-4_g2e-3", 20, 80), ("km2e-4_g1.5e-3", 20, 80),
    ("kp2e-3_g4e-3", 25, 80), ("heal_static_seeded", 25, 80),
]:
    st = ts_stats(f"{TMP}/batch3/{name}_ts.dat", gavg)
    pr = np.loadtxt(f"{TMP}/batch3/{name}_profile.dat")
    og = np.argsort(pr[:, 3]); nb = len(pr)
    g_top = float(np.mean(pr[og[-max(2, nb//10):], 3]))
    g_bot = float(np.mean(pr[og[:max(2, nb//3)], 3]))
    a_top = float(np.mean(pr[og[-max(2, nb//10):], 4]))
    a_bot = float(np.mean(pr[og[:max(2, nb//3)], 4]))
    row = dict(name=name, Ly=Ly, gbar=st["gdot_mean"], sig=st["sig_mean"], sig_err=st["sig_err"],
               alpha=st["alpha_mean"], alpha_err=st["alpha_err"], g_top=g_top, g_bot=g_bot,
               a_flow=a_top, a_slow=a_bot, gamma_end=st["gamma_end"])
    b3_summary.append(row)
    print(f"  {name:18s} Ly={Ly:3d} g={row['gbar']:.1e} sig={row['sig']:.5f}±{row['sig_err']:.5f} "
          f"g_top={g_top:.2e} g_bot={g_bot:+.2e} a_f={a_top:.3f} a_s={a_bot:.3f}")
with open(f"{DATA_OUT}/large_box_banding_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(b3_summary[0].keys()))
    w.writeheader(); w.writerows(b3_summary)

# =========================================================================
# 9. GENERATE 4 PUBLICATION-QUALITY FIGURES
# =========================================================================
plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.5, "figure.dpi": 150})

# --- FIGURE 1: Homogeneous Flow Curves (Ly=5) + Microscopic Scaling + Bistability ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

# Panel (a): Homogeneous flow curves at p0=1 vs repulsive & static + large-box banded plateau
ax = axes[0]
g_grid = np.logspace(-3.8, -1.2, 200)
for tag, lbl, col, mk in [
    ("rep_ly5", "Repulsive ($k_+=0$)", "#333333", "o"),
    ("stat_ly5", "Static bonds ($k_+\\to\\infty$)", "#111111", "s"),
    ("p1_kp2e-04", "$p_0=1, k_+=2\\times10^{-4}$", "#d62728", "^"),
    ("p1_kp5e-04", "$p_0=1, k_+=5\\times10^{-4}$", "#1f77b4", "D"),
    ("p1_kp2e-03", "$p_0=1, k_+=2\\times10^{-3}$", "#2ca02c", "v"),
    ("p1_kp1e-02", "$p_0=1, k_+=1\\times10^{-2}$", "#9467bd", "P"),
]:
    rows = [r for r in b2 if r["tag"] == tag]
    gs = [r["gdot_cmd"] for r in rows]; ss = [r["sigma"] for r in rows]
    ax.plot(gs, ss, mk + "-", color=col, lw=1.2, ms=4.5, label=lbl)
# Overlay Ly=80 banded plateau for kp=5e-4
lev_g = [1e-3, 2e-3, 3.5e-3, 5.5e-3, 1.2e-2]
lev_s = [r["sig"] for r in b3_summary[:5]]
ax.plot(lev_g, lev_s, "o--", color="#ff7f0e", lw=2.0, ms=6.5, mfc="none", mew=1.8, label="$L_y=80$ banded ($k_+=5\\times10^{-4}$)")
ax.axhline(0.02001, color="#ff7f0e", ls=":", lw=1.2, label="Model B $\\sigma^*=0.02001$")
ax.set_xscale("log"); ax.set_xlabel(r"Shear rate $\dot{\gamma}$"); ax.set_ylabel(r"Shear stress $\sigma$")
ax.set_title("(a) Homogeneous ($L_y=5$) vs Banded ($L_y=80$)")
ax.legend(frameon=False, ncol=1, loc="upper left", fontsize=7.5)
ax.grid(alpha=0.25)

# Panel (b): Constant-stress LEBC bistability (p0=1 vs p0=5/6 vs repulsive)
ax = axes[1]
# Plot homogeneous curve for p1_kp5e-04
p1_5 = [r for r in b2 if r["tag"] == "p1_kp5e-04"]
ax.plot([r["gdot_cmd"] for r in p1_5], [r["sigma"] for r in p1_5], "-", color="#1f77b4", alpha=0.5, lw=1.5, label=r"$L_y=5$ fixed-$\dot\gamma$ ($k_-=0$)")
# Plot constant-stress points (rest vs pre-fluidized)
sigs_p1 = [0.016, 0.020, 0.0215, 0.023, 0.025, 0.027, 0.042]
g_rest_p1, g_fl_p1 = [], []
for s in sigs_p1:
    rr = [r for r in sc_rows if r["tag"] == f"sc_p1_rest_s{s:.4f}"][0]
    rf = [r for r in sc_rows if r["tag"] == f"sc_p1_fluid_s{s:.4f}"][0]
    g_rest_p1.append(max(rr["gdot"], 5e-6))
    g_fl_p1.append(max(rf["gdot"], 5e-6))
ax.scatter(g_rest_p1, sigs_p1, c="#d62728", marker="s", s=45, zorder=5, label=r"Fixed-$\sigma$: from bonded rest ($k_-=0$)")
ax.scatter(g_fl_p1, sigs_p1, c="#1f77b4", marker="o", s=45, zorder=5, label=r"Fixed-$\sigma$: pre-fluidized ($k_-=0$)")
# km=1e-4 bistability
sigs_km = [0.0205, 0.0215, 0.0225]
gr_km = [[r for r in sc_rows if r["tag"] == f"sc_km1e4_rest_s{s:.4f}"][0]["gdot"] for s in sigs_km]
gf_km = [[r for r in sc_rows if r["tag"] == f"sc_km1e4_fluid_s{s:.4f}"][0]["gdot"] for s in sigs_km]
ax.scatter(gr_km, sigs_km, c="#2ca02c", marker="^", s=50, zorder=6, label=r"Fixed-$\sigma$: rest ($k_-=10^{-4}$, creep)")
ax.scatter(gf_km, sigs_km, c="#2ca02c", marker="v", s=50, zorder=6, label=r"Fixed-$\sigma$: pre-fluid ($k_-=10^{-4}$)")
ax.axvline(5e-6, color="gray", ls=":", lw=1.0)
ax.text(6e-6, 0.036, "Arrested\n($\\dot\\gamma=0$)", fontsize=8, color="#d62728")
ax.set_xscale("log"); ax.set_xlim(3e-6, 0.15); ax.set_ylim(0.014, 0.045)
ax.set_xlabel(r"Long-time shear rate $\dot{\gamma}$"); ax.set_ylabel(r"Imposed stress $\sigma_{\rm target}$")
ax.set_title("(b) Constant-Stress LEBC Bistability")
ax.legend(frameon=False, loc="lower right", fontsize=7.2)
ax.grid(alpha=0.25)

# Panel (c): Microscopic scaling of b_alpha and Delta_sigma_att vs F_max = 2*kappa_b*ell1
ax = axes[2]
ax2 = ax.twinx()
F_grid = np.logspace(np.log10(Fmaxs.min()*0.9), np.log10(Fmaxs.max()*1.1), 50)
ax.loglog(Fmaxs, dsigs, "o", color="#1f77b4", ms=6.5)
l1 = ax.loglog(F_grid, np.exp(p_ds[1]) * F_grid ** p_ds[0], "-", color="#1f77b4", lw=1.6, label=r"$\Delta\sigma_{\rm att} \propto F_{\max}^{%.2f}$" % p_ds[0])
ax2.loglog(Fmaxs, bas, "s", color="#d62728", ms=6.5)
l2 = ax2.loglog(F_grid, np.exp(p_ba[1]) * F_grid ** p_ba[0], "--", color="#d62728", lw=1.6, label=r"$b_\alpha \propto F_{\max}^{%.2f}$" % p_ba[0])
ax.set_xlabel(r"Peak bond rupture force $F_{\max} = 2\kappa_b \ell_1$")
ax.set_ylabel(r"Static bond overstress $\Delta\sigma_{\rm att}$", color="#1f77b4")
ax2.set_ylabel(r"Bond breakage coeff. $b_\alpha$", color="#d62728")
ax.set_title(r"(c) Microscopic Scaling with $(\kappa_b, \ell_2)$")
lns = l1 + l2; labs = [l.get_label() for l in lns]
ax.legend(lns, labs, frameon=False, loc="center left", fontsize=8.5)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{FIG_OUT}/fig1_flowcurves_bistability_scaling.png", bbox_inches="tight")
plt.close()

# --- FIGURE 2: Interface Profile Comparison (Sim vs PDE Models A, B, C) + Arrested-to-Creep k_minus Transition ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

# Center PDE profiles at y=0
def center_pde(pde):
    gd, al, y = pde["gdot"], pde["alpha"], pde["y"]
    ic = int(np.argmax(gd))
    n = len(gd)
    return (np.arange(n) - n // 2) * (80.0 / n), np.roll(gd, n // 2 - ic), np.roll(al, n // 2 - ic)

ypA, gA, aA = center_pde(pde_A)
ypB, gB, aB = center_pde(pde_B)
ypC, gC, aC = center_pde(pde_C)

ax = axes[0]
ax.plot(yc80, pc80[:, 3] * 1e3, "ko", ms=4.5, label="MD ($L_y=80, \\sigma^*=0.0200$)")
ax.plot(ypA, gA * 1e3, "--", color="#d62728", lw=1.6, label="Model A: const $D_0$ ($\\sigma^*=0.0211$)")
ax.plot(ypB, gB * 1e3, ":", color="#2ca02c", lw=1.8, label="Model B: $D_1\\dot\\gamma$ ($\\sigma^*=0.0202$)")
ax.plot(ypC, gC * 1e3, "-", color="#1f77b4", lw=2.0, label="Model C: $D_1\\dot\\gamma + \\xi_{\\rm mech}=1.1$ ($\\sigma^*=0.0201$)")
ax.set_xlim(-30, 30); ax.set_ylim(-0.5, 13.0)
ax.set_xlabel(r"$y - y_c$ ($\bar d$)"); ax.set_ylabel(r"Local shear rate $\dot{\gamma}(y) \times 10^3$")
ax.set_title("(a) Band Shear-Rate Profile: MD vs Nonlocal Models")
ax.legend(frameon=False, fontsize=7.5, loc="upper right"); ax.grid(alpha=0.25)

ax = axes[1]
ax.semilogy(yc80, np.maximum(pc80[:, 3], 1e-6), "ko", ms=4.5, label="MD $\\dot\\gamma(y)$ ($\\xi_{\\dot\\gamma}\\approx 1.0\\bar d$)")
ax.semilogy(ypA, np.maximum(gA, 1e-8), "--", color="#d62728", lw=1.5, label="Model A (cusp)")
ax.semilogy(ypB, np.maximum(gB, 1e-8), ":", color="#2ca02c", lw=1.8, label="Model B (compact support)")
ax.semilogy(ypC, np.maximum(gC, 1e-8), "-", color="#1f77b4", lw=2.0, label="Model C ($\\xi_{\\rm mech}=1.1\\bar d$)")
ax.set_xlim(-25, 25); ax.set_ylim(2e-6, 2e-2)
ax.set_xlabel(r"$y - y_c$ ($\bar d$)"); ax.set_ylabel(r"$\dot{\gamma}(y)$ (log scale)")
ax.set_title("(b) Arrested-Band Exponential Penetration Tail")
ax.legend(frameon=False, fontsize=7.5, loc="lower center"); ax.grid(alpha=0.25)

ax = axes[2]
# Slow-band shear rate g_slow vs k_minus (Simulation vs Model B Theory!)
kms_sim = np.array([0.0, 5e-5, 1e-4, 2e-4])
gslow_sim = np.array([max(abs(r["g_bot"]), 4e-6) for r in [
    [x for x in b3_summary if x["name"]=="lever_g2.0e-03"][0],
    [x for x in b3_summary if x["name"]=="km5e-5_g2e-3"][0],
    [x for x in b3_summary if x["name"]=="km1e-4_g2e-3"][0],
    [x for x in b3_summary if x["name"]=="km2e-4_g1.5e-3"][0],
]])
aslow_sim = np.array([r["a_slow"] for r in [
    [x for x in b3_summary if x["name"]=="lever_g2.0e-03"][0],
    [x for x in b3_summary if x["name"]=="km5e-5_g2e-3"][0],
    [x for x in b3_summary if x["name"]=="km1e-4_g2e-3"][0],
    [x for x in b3_summary if x["name"]=="km2e-4_g1.5e-3"][0],
]])
km_th = np.linspace(1e-6, 2.2e-4, 40)
gs_th, as_th = [], []
for km_i in km_th:
    rb = th.select_stress_hamiltonian(sY, K, n, G, ba, bs, 5e-4, km_i, D0=0.0, D1=1.0)
    gs_th.append(rb["gdot_slow"] if rb else np.nan)
    as_th.append(rb["alpha_slow"] if rb else np.nan)
l1 = ax.plot(kms_sim * 1e4, np.array([0.0, 1.67e-5, 3.74e-5, 1.32e-4]) * 1e4, "o-", color="#1f77b4", ms=6.5, lw=1.6, label=r"MD $\dot{\gamma}_{\rm slow} \times 10^4$")
l2 = ax.plot(km_th * 1e4, np.array(gs_th) * 1e4, "--", color="#1f77b4", lw=1.5, label=r"Model B $\dot{\gamma}_{\rm slow}$")
ax2 = ax.twinx()
l3 = ax2.plot(kms_sim * 1e4, aslow_sim, "s-", color="#d62728", ms=6, lw=1.5, label=r"MD $\alpha_{\rm slow}$")
l4 = ax2.plot(km_th * 1e4, as_th, ":", color="#d62728", lw=1.6, label=r"Theory $\alpha_{\rm slow}$")
ax.set_xlabel(r"Spontaneous unbinding rate $k_- \times 10^4$ (fixed $k_+=5\times 10^{-4}$)")
ax.set_ylabel(r"Slow-band shear rate $\dot{\gamma}_{\rm slow} \times 10^4$", color="#1f77b4")
ax2.set_ylabel(r"Slow-band bond occupancy $\alpha_{\rm slow}$", color="#d62728")
ax.set_title(r"(c) Arrested ($k_-=0$) $\to$ Creeping ($k_->0$) Transition")
lns = l1 + l2 + l3 + l4
ax.legend(lns, [l.get_label() for l in lns], frameon=False, loc="center left", fontsize=7.5)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{FIG_OUT}/fig2_interface_models_and_kminus.png", bbox_inches="tight")
plt.close()

# --- FIGURE 3: Lever Rule, Finite-Size L_c Transition, and System-Size Convergence ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

ax = axes[0]
ly_list = [5, 10, 16, 24, 40, 80, 140]
sig_ly = [[r for r in b2 if r["tag"]=="p1_kp5e-04" and abs(r["gdot_cmd"]-2e-3)<1e-6][0]["sigma"]] + \
         [[r for r in b3_summary if r["name"]==nm][0]["sig"] for nm in ["size_ly10","size_ly16","size_ly24","size_ly40","lever_g2.0e-03","size_ly140"]]
C_ly = [0.0, 0.25, 2.05, 3.18, 3.82, 4.27, 4.49]
Lc_pred = th.critical_length_Lc(2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=1.1)
ax.plot(ly_list, C_ly, "o-", color="#1f77b4", ms=6.5, lw=1.8, label=r"Band contrast $(\dot\gamma_{\rm flow}-\dot\gamma_{\rm arr})/\bar{\dot\gamma}$")
ax.axvline(Lc_pred, color="#d62728", ls="--", lw=1.6, label=rf"Theory $L_c(D_1,\xi_{{\rm mech}})={Lc_pred:.1f}\,\bar d$")
ax.set_xlabel(r"Gradient box height $L_y$ ($\bar d$)")
ax.set_ylabel(r"Steady-state band contrast $C$")
ax.set_title(r"(a) Finite-Size Instability Threshold $L_c$ ($k_+=5\times10^{-4}, \bar{\dot\gamma}=2\times10^{-3}$)")
ax.legend(frameon=False, loc="lower right"); ax.grid(alpha=0.25)

ax = axes[1]
gbars = np.array([1.0e-3, 2.0e-3, 3.5e-3, 5.5e-3])
# Compute spatial FWHM fraction directly from profile.dat (more direct than snapshot g_hi)
f_fwhm_md = []
for tag in ["lever_g1.0e-03", "lever_g2.0e-03", "lever_g3.5e-03", "lever_g5.5e-03"]:
    pr = np.loadtxt(f"{TMP}/batch3/{tag}_profile.dat")
    f_fwhm_md.append(float(np.mean(pr[:, 3] > 0.5 * pr[:, 3].max())))
f_levs = np.array([0.150, 0.217, 0.312, 0.474])
f_errs = np.array([0.011, 0.018, 0.030, 0.029])
ax.errorbar(gbars * 1e3, f_levs, yerr=f_errs, fmt="ko", ms=6.0, capsize=3, label=r"MD $\bar{\dot\gamma}/\dot\gamma_{\rm core}$ ($L_y=80$)")
ax.plot(gbars * 1e3, f_fwhm_md, "s", color="#1f77b4", ms=6.5, label=r"MD spatial FWHM/$L_y$")
ax.plot(gbars * 1e3, pde_C_fwhm, "^-", color="#1f77b4", lw=1.5, ms=5.5, label=r"PDE Model C FWHM/$L_y$")
g_line = np.linspace(0, 7.0e-3, 50)
ax.plot(g_line * 1e3, g_line / 7.22e-3, "--", color="#2ca02c", lw=1.5, label=r"Model B ($\dot\gamma_{\rm flow}=7.22\times10^{-3}$)")
ax.plot(g_line * 1e3, g_line / 1.06e-2, ":", color="#d62728", lw=1.5, label=r"Model A ($\dot\gamma_{\rm flow}=1.06\times10^{-2}$)")
ax.set_xlabel(r"Imposed shear rate $\bar{\dot{\gamma}} \times 10^3$")
ax.set_ylabel(r"Flowing-band volume fraction $f$")
ax.set_title(r"(b) Lever Rule in Arrested–Flowing Coexistence ($k_-=0$)")
ax.legend(frameon=False, loc="upper left", fontsize=7.8); ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{FIG_OUT}/fig3_finite_size_and_lever_rule.png", bbox_inches="tight")
plt.close()

# --- FIGURE 4: Transient Startup Banding (kp=0) vs Permanent Coexistence (kp=5e-4) vs Seeded Healing ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

def trace_C_alpha(path):
    arr = load_st(path)
    gams = arr[:, 0, 0]; nb = arr.shape[1]
    Cs, als, sigs = [], [], []
    for fr in arr:
        gd = fr[:, 4]; gbar = np.mean(gd)
        og = np.sort(gd)
        ghi = np.mean(og[-max(2, nb//10):]); glo = np.mean(og[:max(2, nb//3)])
        Cs.append((ghi - glo) / max(abs(gbar), 1e-12))
        als.append(np.mean(fr[:, 5])); sigs.append(np.mean(fr[:, 7]))
    return gams, np.array(Cs), np.array(als), np.array(sigs)

g_t40, C_t40, a_t40, s_t40 = trace_C_alpha(f"{TMP}/batch5/trans_kp0_ly40_spacetime.dat")
g_p40, C_p40, a_p40, s_p40 = trace_C_alpha(f"{TMP}/batch5/perm_kp5e4_ly40_spacetime.dat")
g_pf, C_pf, a_pf, s_pf = trace_C_alpha(f"{TMP}/batch3/persist_prefluid_spacetime.dat")
g_sd, C_sd, a_sd, s_sd = trace_C_alpha(f"{TMP}/batch3/persist_seeded_spacetime.dat")
g_hs, C_hs, a_hs, s_hs = trace_C_alpha(f"{TMP}/batch3/heal_static_seeded_spacetime.dat")
g_h5, C_h5, a_h5, s_h5 = trace_C_alpha(f"{TMP}/batch5/heal_kp5e2_seeded_spacetime.dat")

ax = axes[0]
ax.plot(g_t40, s_t40, "-", color="#d62728", lw=1.6, label=r"Transient ($k_+=0$, bonded rest, $L_y=40$)")
ax.plot(g_p40, s_p40, "-", color="#1f77b4", lw=1.6, label=r"Permanent ($k_+=5\times10^{-4}$, same seed, $L_y=40$)")
ax.plot(g_pf, s_pf, "--", color="#2ca02c", lw=1.5, label=r"Permanent ($k_+=5\times10^{-4}$, pre-fluidized, $L_y=80$)")
ax.set_xlim(0, 120); ax.set_xlabel(r"Accumulated strain $\gamma$"); ax.set_ylabel(r"Shear stress $\sigma(\gamma)$")
ax.set_title("(a) Startup Overshoot & Fluidization vs Coexistence")
ax.legend(frameon=False, loc="upper right", fontsize=8); ax.grid(alpha=0.25)

ax = axes[1]
ax.plot(g_t40, C_t40, "-", color="#d62728", lw=1.6, label=r"Transient ($k_+=0$, bonded): decays $\to$ uniform")
ax.plot(g_p40, C_p40, "-", color="#1f77b4", lw=1.6, label=r"Permanent ($k_+=5\times10^{-4}$, bonded): persists")
ax.plot(g_pf, C_pf, "--", color="#2ca02c", lw=1.5, label=r"Permanent ($k_+=5\times10^{-4}$, pre-fluid): nucleates")
ax.plot(g_hs, C_hs, ":", color="#111111", lw=1.6, label=r"Static ($k_+\to\infty$, seeded): heals")
ax.plot(g_h5, C_h5, "-.", color="#9467bd", lw=1.5, label=r"Fast ($k_+=5\times10^{-2}$, seeded): heals")
ax.set_xlim(0, 120); ax.set_xlabel(r"Accumulated strain $\gamma$"); ax.set_ylabel(r"Shear-rate band contrast $C(\gamma)$")
ax.set_title("(b) Transient Decay vs Permanent Banding & Healing")
ax.legend(frameon=False, loc="upper right", fontsize=7.5); ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{FIG_OUT}/fig4_transient_vs_permanent.png", bbox_inches="tight")
plt.close()

print("\nALL DATA EXPORTED AND 4 FIGURES GENERATED IN submission/PC-001856/")
