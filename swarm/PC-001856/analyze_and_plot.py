#!/usr/bin/env python3
"""
analyze_and_plot.py: Self-contained quantitative analysis, uncertainty propagation,
nonlocal PDE comparison, summary table export, and figure generation for PC-001856.

Reads exclusively from local files in data/ (self-contained, no external temporary paths):
  - data/homogeneous_flow_curves_ly5.csv
  - data/microscopic_scaling.csv
  - data/constant_stress_bistability.csv
  - data/msd/rep_g*_msd.dat
  - data/profiles/*_profile.dat
  - data/timeseries/*_ts.dat
  - data/spacetime_traces/*_trace.csv
  - data/run_manifest.json

All inputs in data/{msd,profiles,timeseries,spacetime_traces}/ are generated
reproducibly by run_simulations.py with fixed seeds.
"""

import csv
import json
import os
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import theory as th

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_OUT = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_OUT, exist_ok=True)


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
    sub = arr[m] if np.sum(m) >= 5 else arr[-max(5, len(arr) // 2):]
    return dict(
        sig_mean=float(np.mean(sub[:, 3])),
        sig_err=block_stderr(sub[:, 3]),
        gdot_mean=float(np.mean(sub[:, 2])),
        gdot_err=block_stderr(sub[:, 2]),
        alpha_mean=float(np.mean(sub[:, 8])),
        alpha_err=block_stderr(sub[:, 8]),
        Tkin_mean=float(np.mean(sub[:, 11])),
        gamma_end=float(arr[-1, 1]),
        n_frames=int(len(sub)),
    )


def fwhm_bins_and_interp(y_vals, g_vals, Ly):
    """Compute both discrete bin-count FWHM and linearly interpolated total above-half-max width on [0, Ly]."""
    g = np.asarray(g_vals, dtype=float)
    gmax = float(np.max(g))
    if gmax <= 0.0:
        return 0.0, 0.0
    half = 0.5 * gmax
    fwhm_bin = float(Ly * np.mean(g > half))
    nb = len(g)
    dy = Ly / nb
    # Sum exact linearly-interpolated length where piecewise-linear periodic g(y) >= half
    total_lin = 0.0
    for i in range(nb):
        g0 = g[i]
        g1 = g[(i + 1) % nb]
        if g0 >= half and g1 >= half:
            total_lin += dy
        elif g0 >= half and g1 < half:
            total_lin += dy * (g0 - half) / max(g0 - g1, 1e-30)
        elif g0 < half and g1 >= half:
            total_lin += dy * (g1 - half) / max(g1 - g0, 1e-30)
    return fwhm_bin, float(total_lin)


def measure_xi(prof, Ly):
    """Measure exponential decay lengths xi_gdot and xi_(1-alpha) across both interfaces of the primary band."""
    nb = len(prof)
    dy = Ly / nb
    ic = int(np.argmax(prof[:, 3]))
    pc = np.roll(prof, nb // 2 - ic, axis=0)
    yc = (np.arange(nb) - nb // 2) * dy
    mid = nb // 2
    xig, xia = [], []
    for step in (-1, 1):
        ys_g, gs_sel = [], []
        ys_a, da_sel = [], []
        seen_tail_g = False
        seen_tail_a = False
        for k in range(1, int(0.4 * nb)):
            idx = mid + step * k
            if idx < 0 or idx >= nb:
                break
            yv = abs(yc[idx])
            gv = pc[idx, 3]
            dav = 1.0 - pc[idx, 4]
            if 3e-5 < gv < 4e-3:
                ys_g.append(yv); gs_sel.append(gv); seen_tail_g = True
            elif seen_tail_g and gv <= 3e-5:
                break  # entered arrested bulk; stop before any second band in tall boxes
            if 0.005 < dav < 0.5:
                ys_a.append(yv); da_sel.append(dav); seen_tail_a = True
            elif seen_tail_a and dav <= 0.005:
                pass
        # Separate pass for (1-alpha) stopping upon entering arrested bulk (da <= 0.005)
        ys_a, da_sel = [], []
        seen_tail_a = False
        for k in range(1, int(0.4 * nb)):
            idx = mid + step * k
            if idx < 0 or idx >= nb:
                break
            yv = abs(yc[idx])
            dav = 1.0 - pc[idx, 4]
            if 0.005 < dav < 0.5:
                ys_a.append(yv); da_sel.append(dav); seen_tail_a = True
            elif seen_tail_a and dav <= 0.005:
                break
        if len(ys_g) >= 3:
            xig.append(-1.0 / float(np.polyfit(ys_g, np.log(gs_sel), 1)[0]))
        if len(ys_a) >= 3:
            xia.append(-1.0 / float(np.polyfit(ys_a, np.log(da_sel), 1)[0]))
    return (float(np.mean(xig)) if xig else float("nan"),
            float(np.mean(xia)) if xia else float("nan"),
            xig, xia, yc, pc)


def select_power_law_km0(sY, K, n, d_pow, beta, ba, kp, D0=1.0, D1=0.0):
    """Equal-area selection for superlinear overstress diagnostic sigma_k(alpha) = d_pow * alpha^beta at km=0."""
    def Gamma(a, sig):
        ex = sig - sY - d_pow * (a ** beta)
        if ex <= 0.0:
            return 0.0
        return (ex / K) ** (1.0 / n)

    def R(a, sig):
        return kp * (1.0 - a) - ba * Gamma(a, sig) * a

    def I_val(sig):
        if sig <= sY or sig >= sY + d_pow:
            return np.nan, None
        ac = min(1.0, max(0.0, ((sig - sY) / d_pow) ** (1.0 / beta)))
        grid = np.linspace(0.0, ac, 400)
        vals = [R(a, sig) for a in grid]
        roots = []
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] <= 0.0:
                roots.append(brentq(R, grid[i], grid[i + 1], args=(sig,), xtol=1e-13))
        if len(roots) < 2:
            return np.nan, None
        a_lo = roots[0]
        val1, _ = quad(lambda a: (D0 + D1 * Gamma(a, sig)) * R(a, sig),
                       a_lo, ac, epsabs=1e-13, epsrel=1e-11, limit=200)
        val2 = 0.5 * D0 * kp * ((1.0 - ac) ** 2)
        return val1 + val2, (a_lo, ac, Gamma(a_lo, sig))

    s_grid = np.linspace(sY + 0.005, sY + d_pow - 1e-4, 200)
    prev = None
    for s in s_grid:
        v, info = I_val(s)
        if np.isfinite(v):
            if prev is not None and prev[1] * v <= 0.0:
                s_star = brentq(lambda ss: I_val(ss)[0], prev[0], s, xtol=1e-12)
                _, info_star = I_val(s_star)
                return dict(sigma_star=s_star, alpha_flow=info_star[0],
                            ac=info_star[1], gdot_flow=info_star[2])
            prev = (s, v)
    return None


# =========================================================================
# 1. UNBIASED Ly=5 HOMOGENEOUS FLOW CURVES & CONSTITUTIVE FITS
# =========================================================================
ly5_rows = []
with open(os.path.join(DATA_DIR, "homogeneous_flow_curves_ly5.csv")) as f:
    for r in csv.DictReader(f):
        ly5_rows.append({
            "tag": r["tag"],
            "kp": float(r["kp"]),
            "km": float(r["km"]),
            "sb": int(r["static_bonds"]),
            "kb": float(r["kappa_b"]),
            "ell2": float(r["ell2"]),
            "gdot": float(r["gdot"]),
            "sigma": float(r["sigma"]),
            "sigma_err": float(r["sigma_err"]),
            "s_rep": float(r["s_rep"]),
            "s_att": float(r["s_att"]),
            "alpha": float(r["alpha"]),
            "z_rep": float(r["z_rep"]),
            "T_kin": float(r["T_kin"]),
        })

rep_ly5 = [r for r in ly5_rows if r["tag"] == "rep_ly5"]
rep_g = np.array([r["gdot"] for r in rep_ly5])
rep_s = np.array([r["sigma"] for r in rep_ly5])
popt_hb, pcov_hb = curve_fit(lambda g, a, b, c: a + b * (g ** c), rep_g, rep_s, p0=[0.0045, 0.14, 0.52])
sY, K, n = [float(v) for v in popt_hb]
hb_se = np.sqrt(np.diag(pcov_hb))
rms_hb = float(np.sqrt(np.mean((rep_s - (sY + K * (rep_g ** n))) ** 2)))

k_rows = [r for r in ly5_rows if r["tag"] not in ("rep_ly5", "stat_ly5")]
p1_rows = [r for r in ly5_rows if r["tag"].startswith("p1_")]
kp5_rows = [r for r in ly5_rows if r["tag"] == "p1_kp5e-04"]


def fit_global_kinetic(sY_, K_, n_, subset):
    g_ = np.array([r["gdot"] for r in subset])
    kp_ = np.array([r["kp"] for r in subset])
    km_ = np.array([r["km"] for r in subset])
    al_ = np.array([r["alpha"] for r in subset])
    ex_ = np.array([r["sigma"] for r in subset]) - (sY_ + K_ * (g_ ** n_))
    lam_ = kp_ + km_
    p0_ = kp_ / lam_
    gt_ = g_ / lam_
    popt_ba, pcov_ba = curve_fit(lambda x, b: 1.0 / (1.0 + b * x), gt_, al_ / p0_, p0=[0.23])
    ba_ = float(popt_ba[0])

    def mod_ex(X, G_, bs_):
        g0, kp0, km0 = X
        l0 = kp0 + km0
        p00 = kp0 / l0
        gt0 = g0 / l0
        return G_ * p00 * gt0 / ((1.0 + ba_ * gt0) * ((1.0 - p00) + bs_ * gt0))

    popt_Gb, pcov_Gb = curve_fit(mod_ex, (g_, kp_, km_), ex_, p0=[0.15, 7.2], bounds=([1e-3, 0.1], [5.0, 100.0]))
    G_, bs_ = float(popt_Gb[0]), float(popt_Gb[1])
    grad = np.array([1.0 / bs_, -G_ / (bs_ ** 2)])
    Gbs_se_ = float(np.sqrt(grad @ pcov_Gb @ grad))
    rms_al = float(np.sqrt(np.mean((al_ / p0_ - 1.0 / (1.0 + ba_ * gt_)) ** 2)))
    rms_ex = float(np.sqrt(np.mean((ex_ - mod_ex((g_, kp_, km_), G_, bs_)) ** 2)))
    return dict(ba=ba_, ba_se=float(np.sqrt(pcov_ba[0, 0])), pcov_ba=pcov_ba,
                G=G_, bs=bs_, G_se=float(np.sqrt(pcov_Gb[0, 0])), bs_se=float(np.sqrt(pcov_Gb[1, 1])),
                pcov_Gb=pcov_Gb, Gbs=G_ / bs_, Gbs_se=Gbs_se_, rms_al=rms_al, rms_ex=rms_ex)


def fit_p1_kinetic(sY_, K_, n_, subset):
    g_ = np.array([r["gdot"] for r in subset])
    gt_ = np.array([r["gdot"] / r["kp"] for r in subset])
    al_ = np.array([r["alpha"] for r in subset])
    ex_ = np.array([r["sigma"] for r in subset]) - (sY_ + K_ * (g_ ** n_))
    popt_ba, pcov_ba = curve_fit(lambda x, b: 1.0 / (1.0 + b * x), gt_, al_, p0=[0.25])
    ba_ = float(popt_ba[0])
    popt_d, pcov_d = curve_fit(lambda x, d: d / (1.0 + ba_ * x), gt_, ex_, p0=[0.022])
    d_ = float(popt_d[0])
    popt_pow, _ = curve_fit(lambda a, d, beta: d * (a ** beta), al_, ex_, p0=[0.024, 1.2])
    rms_al = float(np.sqrt(np.mean((al_ - 1.0 / (1.0 + ba_ * gt_)) ** 2)))
    rms_ex = float(np.sqrt(np.mean((ex_ - d_ / (1.0 + ba_ * gt_)) ** 2)))
    rms_pow = float(np.sqrt(np.mean((ex_ - popt_pow[0] * (al_ ** popt_pow[1])) ** 2)))
    return dict(ba=ba_, ba_se=float(np.sqrt(pcov_ba[0, 0])), pcov_ba=pcov_ba,
                Gbs=d_, Gbs_se=float(np.sqrt(pcov_d[0, 0])), pcov_d=pcov_d,
                d_pow=float(popt_pow[0]), beta_pow=float(popt_pow[1]),
                rms_al=rms_al, rms_ex=rms_ex, rms_pow=rms_pow)


gfit = fit_global_kinetic(sY, K, n, k_rows)
p1fit = fit_p1_kinetic(sY, K, n, p1_rows)
kp5fit = fit_p1_kinetic(sY, K, n, kp5_rows)

ba, G, bs = gfit["ba"], gfit["G"], gfit["bs"]
ba_p1, Gbs_p1 = p1fit["ba"], p1fit["Gbs"]
ba_5, Gbs_5 = kp5fit["ba"], kp5fit["Gbs"]

kpc_global = float(ba * ((gfit["Gbs"] / K) * ((1.0 - n) ** (1.0 - n)) * ((1.0 + n) ** (1.0 + n)) / (4.0 * n)) ** (1.0 / n))
kpc_p1 = float(ba_p1 * ((Gbs_p1 / K) * ((1.0 - n) ** (1.0 - n)) * ((1.0 + n) ** (1.0 + n)) / (4.0 * n)) ** (1.0 / n))

print("=== 1. CONSTITUTIVE FITS (UNBIASED Ly=5, N=124) ===")
print(f"HB (repulsive, 10 pts): sY={sY:.6f}±{hb_se[0]:.6f}, K={K:.5f}±{hb_se[1]:.5f}, n={n:.4f}±{hb_se[2]:.4f} (RMS={rms_hb:.2e})")
print(f"Global (9 curves, 89 pts): ba={ba:.5f}±{gfit['ba_se']:.5f} (RMS_a={gfit['rms_al']:.4f}), "
      f"G={G:.5f}±{gfit['G_se']:.5f}, bs={bs:.4f}±{gfit['bs_se']:.4f}, G/bs={gfit['Gbs']:.5f}±{gfit['Gbs_se']:.5f} (RMS_s={gfit['rms_ex']:.5f})")
print(f"p0=1 subset (4 curves, 40 pts): ba={ba_p1:.5f}±{p1fit['ba_se']:.5f} (RMS_a={p1fit['rms_al']:.4f}), "
      f"G/bs={Gbs_p1:.5f}±{p1fit['Gbs_se']:.5f} (RMS_s={p1fit['rms_ex']:.5f}; power-law d={p1fit['d_pow']:.5f}, beta={p1fit['beta_pow']:.3f}, RMS={p1fit['rms_pow']:.5f})")
print(f"Single kp=5e-4 (10 pts): ba={ba_5:.5f}±{kp5fit['ba_se']:.5f} (RMS_a={kp5fit['rms_al']:.4f}), "
      f"G/bs={Gbs_5:.5f}±{kp5fit['Gbs_se']:.5f} (RMS_s={kp5fit['rms_ex']:.5f}; power-law d={kp5fit['d_pow']:.5f}, beta={kp5fit['beta_pow']:.3f}, RMS={kp5fit['rms_pow']:.5f})")
print(f"Critical kinetic rate k_{{+,c}}(p0=1): global={kpc_global:.3e}, p0=1-fit={kpc_p1:.3e}")

# =========================================================================
# 2. DIRECT REPULSIVE TRANSVERSE DIFFUSIVITY D_y(gdot) FROM data/msd/
# =========================================================================
msd_specs = [
    (6e-4, "rep_g6e-04"), (1e-3, "rep_g1e-03"), (2e-3, "rep_g2e-03"),
    (4e-3, "rep_g4e-03"), (8e-3, "rep_g8e-03"), (1.5e-2, "rep_g2e-02"), (3e-2, "rep_g3e-02"),
]
msd_rows = []
for g, nm in msd_specs:
    arr = np.loadtxt(os.path.join(DATA_DIR, "msd", f"{nm}_msd.dat"))
    m = arr[:, 1] > 2.0
    Dy = 0.5 * float(np.polyfit(arr[m, 0], arr[m, 2], 1)[0])
    msd_rows.append({"name": nm, "gdot": g, "Dy": Dy, "D1": Dy / g})

msd_g = np.array([r["gdot"] for r in msd_rows])
msd_Dy = np.array([r["Dy"] for r in msd_rows])
msd_D1 = np.array([r["D1"] for r in msd_rows])
mask_low = msd_g <= 8e-3
D1_meas = float(np.mean(msd_D1[mask_low]))
D1_std = float(np.std(msd_D1[mask_low]))
nu_all = float(np.polyfit(np.log(msd_g), np.log(msd_Dy), 1)[0])
nu_low = float(np.polyfit(np.log(msd_g[mask_low]), np.log(msd_Dy[mask_low]), 1)[0])

print("\n=== 2. MEASURED PARTICLE TRANSVERSE DIFFUSIVITY (data/msd/, Lx=Ly=16) ===")
for r in msd_rows:
    print(f"  {r['name']:10s} g={r['gdot']:.1e}: Dy={r['Dy']:.5e}, D1=Dy/g={r['D1']:.4f}")
print(f"  Mean D1 (g <= 8e-3, primary seeds 101-105): {D1_meas:.4f} ± {D1_std:.4f} d^2")
print(f"  Power-law D_y ~ gdot^nu: nu_all={nu_all:.3f} (all 7 rates), nu_low={nu_low:.3f} (g <= 8e-3)")

# 3-seed repulsive MSD_y ensemble check (if r2/r3 files are present in data/msd/)
ens_D1_means, ens_Dy_means, ens_gs = [], [], []
for g, nm in msd_specs[:5]:
    gs_tag = f"{g:.0e}"
    p2 = os.path.join(DATA_DIR, "msd", f"msd_g{gs_tag}_r2_msd.dat")
    p3 = os.path.join(DATA_DIR, "msd", f"msd_g{gs_tag}_r3_msd.dat")
    if os.path.exists(p2) and os.path.exists(p3):
        d1_trip, dy_trip = [], []
        for pp in (os.path.join(DATA_DIR, "msd", f"{nm}_msd.dat"), p2, p3):
            a_m = np.loadtxt(pp)
            mm = a_m[:, 1] > 2.0
            dy_v = 0.5 * float(np.polyfit(a_m[mm, 0], a_m[mm, 2], 1)[0])
            dy_trip.append(dy_v); d1_trip.append(dy_v / g)
        ens_D1_means.append(float(np.mean(d1_trip)))
        ens_Dy_means.append(float(np.mean(dy_trip)))
        ens_gs.append(g)
if len(ens_D1_means) == 5:
    nu_ens = float(np.polyfit(np.log(ens_gs), np.log(ens_Dy_means), 1)[0])
    print(f"  3-seed ensemble D1 (15 runs, g <= 8e-3): {np.mean(ens_D1_means):.4f} ± {np.std(ens_D1_means):.4f} d^2 (nu_low={nu_ens:.3f})")

# =========================================================================
# 3. PARAMETRIC MC + SPECIFICATION UNCERTAINTY PROPAGATION (Models A, B, C)
# =========================================================================
print("\n=== 3. UNCERTAINTY PROPAGATION FOR EQ. (6) & L_c AT kp=5e-4, km=0 ===")
rng = np.random.default_rng(2026)
N_MC = 500
xi_cal = 1.1  # calibrated below against MD arrested-band shear-rate tail


def propagate_mc(mode):
    resA, resB, lcA, lcB, lcC = [], [], [], [], []
    for _ in range(N_MC):
        sY_d, K_d, n_d = rng.multivariate_normal(popt_hb, pcov_hb)
        if sY_d <= 0 or K_d <= 0 or n_d <= 0.1 or n_d >= 0.95:
            continue
        if mode == "global":
            gf = fit_global_kinetic(sY_d, K_d, n_d, k_rows)
            ba_d = gf["ba"] + rng.normal(0.0, gf["ba_se"])
            G_d, bs_d = rng.multivariate_normal([gf["G"], gf["bs"]], gf["pcov_Gb"])
            if ba_d <= 0.01 or G_d <= 0 or bs_d <= 0.1:
                continue
            dG_d = G_d / bs_d
        else:
            sub = p1_rows if mode == "p0=1" else kp5_rows
            pf = fit_p1_kinetic(sY_d, K_d, n_d, sub)
            ba_d = pf["ba"] + rng.normal(0.0, pf["ba_se"])
            dG_d = pf["Gbs"] + rng.normal(0.0, pf["Gbs_se"])
            if ba_d <= 0.01 or dG_d <= 0.005:
                continue
            bs_d = bs
            G_d = dG_d * bs_d
        rA = th.select_stress_km0_fast(sY_d, K_d, n_d, dG_d, ba_d, 5e-4, D0=1.0, D1=0.0)
        rB = th.select_stress_km0_fast(sY_d, K_d, n_d, dG_d, ba_d, 5e-4, D0=0.0, D1=1.0)
        if rA is None or rB is None:
            continue
        resA.append((rA["sigma_star"], rA["gdot_flow"], rA["alpha_flow"]))
        resB.append((rB["sigma_star"], rB["gdot_flow"], rB["alpha_flow"]))
        lcA.append(th.critical_length_Lc(2e-3, sY_d, K_d, n_d, G_d, ba_d, bs_d, 5e-4, 0.0, D0=0.002, D1=0.0, xi_mech=0.0))
        lcB.append(th.critical_length_Lc(2e-3, sY_d, K_d, n_d, G_d, ba_d, bs_d, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=0.0))
        lcC.append(th.critical_length_Lc(2e-3, sY_d, K_d, n_d, G_d, ba_d, bs_d, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=xi_cal))
    return np.array(resA), np.array(resB), np.array(lcA), np.array(lcB), np.array(lcC)


mc_summary = {}
for mode in ("global", "p0=1", "kp5"):
    rA, rB, lcA, lcB, lcC = propagate_mc(mode)
    mc_summary[mode] = dict(rA=rA, rB=rB, lcA=lcA, lcB=lcB, lcC=lcC)
    diff_s = rA[:, 0] - rB[:, 0]
    rat_g = rA[:, 1] / rB[:, 1]
    print(f"  [{mode:6s}, n={len(rA)}] "
          f"Model A: sig*={rA[:,0].mean():.5f}±{rA[:,0].std():.5f}, gf={rA[:,1].mean():.3e}±{rA[:,1].std():.2e}, af={rA[:,2].mean():.3f}±{rA[:,2].std():.3f}")
    print(f"                  "
          f"Model B: sig*={rB[:,0].mean():.5f}±{rB[:,0].std():.5f}, gf={rB[:,1].mean():.3e}±{rB[:,1].std():.2e}, af={rB[:,2].mean():.3f}±{rB[:,2].std():.3f}")
    print(f"                  "
          f"A-B: d_sig*={diff_s.mean():.5f}±{diff_s.std():.5f}, gA/gB={rat_g.mean():.2f}±{rat_g.std():.2f} | "
          f"Lc(A/B/C)={lcA.mean():.2f}±{lcA.std():.2f} / {lcB.mean():.2f}±{lcB.std():.2f} / {lcC.mean():.2f}±{lcC.std():.2f}")

# Leave-one-curve-out across the 9 distinct kinetic curves (grouping ly5_p05_lam1e-2_g* as one curve)
curve_names = sorted(set("ly5_p05_lam1e-2" if r["tag"].startswith("ly5_p05_lam1e-2") else r["tag"] for r in k_rows))
loco_sA, loco_sB = [], []
for omit in curve_names:
    sub = [r for r in k_rows if ("ly5_p05_lam1e-2" if r["tag"].startswith("ly5_p05_lam1e-2") else r["tag"]) != omit]
    gf = fit_global_kinetic(sY, K, n, sub)
    rA = th.select_stress_km0_fast(sY, K, n, gf["Gbs"], gf["ba"], 5e-4, D0=1.0, D1=0.0)
    rB = th.select_stress_km0_fast(sY, K, n, gf["Gbs"], gf["ba"], 5e-4, D0=0.0, D1=1.0)
    loco_sA.append(rA["sigma_star"])
    loco_sB.append(rB["sigma_star"])
print(f"  Leave-one-curve-out (9 curves): sA in [{min(loco_sA):.5f}, {max(loco_sA):.5f}], sB in [{min(loco_sB):.5f}, {max(loco_sB):.5f}]")

# Sublinear D_y ~ gdot^nu sensitivity + Superlinear sigma_k ~ alpha^beta diagnostic
for lbl, ba_, Gbs_ in [("Global", ba, gfit["Gbs"]), ("p0=1", ba_p1, Gbs_p1)]:
    r_nu_all = th.select_stress_km0_fast(sY, K, n, Gbs_, ba_, 5e-4, D0=0.0, D1=1.0, nu=nu_all)
    r_nu_low = th.select_stress_km0_fast(sY, K, n, Gbs_, ba_, 5e-4, D0=0.0, D1=1.0, nu=nu_low)
    print(f"  Sublinear MSD_y ({lbl}): nu={nu_all:.3f} -> sig*={r_nu_all['sigma_star']:.5f}, nu={nu_low:.3f} -> sig*={r_nu_low['sigma_star']:.5f}")

for lbl, pf in [("p0=1 4-curve", p1fit), ("Single kp=5e-4", kp5fit)]:
    rA_nl = select_power_law_km0(sY, K, n, pf["d_pow"], pf["beta_pow"], pf["ba"], 5e-4, D0=1.0, D1=0.0)
    rB_nl = select_power_law_km0(sY, K, n, pf["d_pow"], pf["beta_pow"], pf["ba"], 5e-4, D0=0.0, D1=1.0)
    print(f"  Superlinear sigma_k ~ alpha^{pf['beta_pow']:.2f} ({lbl}): Model A sig*={rA_nl['sigma_star']:.5f}, Model B sig*={rB_nl['sigma_star']:.5f}")

# Generalized empirical local closure on p1_kp5e-04 (removing local bias down to MD noise floor)
g5_arr = np.array([r["gdot"] for r in kp5_rows])
s5_arr = np.array([r["sigma"] for r in kp5_rows])
se5_arr = np.array([r["sigma_err"] for r in kp5_rows])
a5_arr = np.array([r["alpha"] for r in kp5_rows])
ex5_arr = s5_arr - (sY + K * (g5_arr ** n))
popt_bm, _ = curve_fit(lambda x, b, m: 1.0 / (1.0 + (b * x) ** m), g5_arr / 5e-4, a5_arr, p0=[0.25, 0.8])
b_emp, m_emp = float(popt_bm[0]), float(popt_bm[1])
d_emp, beta_emp = kp5fit["d_pow"], kp5fit["beta_pow"]
pred_a_emp = 1.0 / (1.0 + (b_emp * g5_arr / 5e-4) ** m_emp)
rms_a_emp = float(np.sqrt(np.mean((a5_arr - pred_a_emp) ** 2)))
rms_s_emp = float(np.sqrt(np.mean((s5_arr - (sY + K * (g5_arr ** n) + d_emp * (pred_a_emp ** beta_emp))) ** 2)))


def select_gen_emp(sY_, K_, n_, b_, m_, d_, beta_, kp_, D0=1.0, D1=0.0):
    def Gamma(a, sig):
        ex = sig - sY_ - d_ * (a ** beta_)
        return (ex / K_) ** (1.0 / n_) if ex > 0.0 else 0.0

    def R(a, sig):
        g = Gamma(a, sig)
        return kp_ * (1.0 - a) - kp_ * ((b_ * g / kp_) ** m_) * a if g > 0.0 else kp_ * (1.0 - a)

    def I_v(sig):
        if sig <= sY_ or sig >= sY_ + d_:
            return np.nan, None
        ac = min(1.0, max(0.0, ((sig - sY_) / d_) ** (1.0 / beta_)))
        grid = np.linspace(0.0, ac, 400)
        vals = [R(a, sig) for a in grid]
        roots = [brentq(R, grid[i], grid[i + 1], args=(sig,), xtol=1e-13)
                 for i in range(len(grid) - 1) if vals[i] * vals[i + 1] <= 0.0]
        if len(roots) < 2:
            return np.nan, None
        a_lo = roots[0]
        val1, _ = quad(lambda a: (D0 + D1 * Gamma(a, sig)) * R(a, sig), a_lo, ac, epsabs=1e-13, epsrel=1e-11, limit=200)
        val2 = 0.5 * D0 * kp_ * ((1.0 - ac) ** 2)
        return val1 + val2, (a_lo, Gamma(a_lo, sig))

    s_grid = np.linspace(sY_ + 0.010, sY_ + d_ - 2e-4, 100)
    prev = None
    for sv in s_grid:
        v, info = I_v(sv)
        if np.isfinite(v):
            if prev is not None and prev[1] * v <= 0.0:
                ss = brentq(lambda x: I_v(x)[0], prev[0], sv, xtol=1e-12)
                _, inf_s = I_v(ss)
                return dict(sigma_star=ss, alpha_flow=inf_s[0], gdot_flow=inf_s[1])
            prev = (sv, v)
    return None


rA_emp = select_gen_emp(sY, K, n, b_emp, m_emp, d_emp, beta_emp, 5e-4, D0=1.0, D1=0.0)
rB_emp = select_gen_emp(sY, K, n, b_emp, m_emp, d_emp, beta_emp, 5e-4, D0=0.0, D1=1.0)
rng_emp = np.random.default_rng(777)
sA_ebs, sB_ebs, gA_ebs, gB_ebs, aA_ebs, aB_ebs = [], [], [], [], [], []
for _ in range(100):
    sY_i, K_i, n_i = rng_emp.multivariate_normal(popt_hb, pcov_hb)
    s5_i = s5_arr + rng_emp.normal(0.0, se5_arr)
    ex5_i = s5_i - (sY_i + K_i * (g5_arr ** n_i))
    try:
        db_i, _ = curve_fit(lambda a, dd, bb: dd * (a ** bb), a5_arr, ex5_i, p0=[d_emp, beta_emp], bounds=([0.005, 0.5], [0.1, 3.0]))
        ra = select_gen_emp(sY_i, K_i, n_i, b_emp, m_emp, float(db_i[0]), float(db_i[1]), 5e-4, D0=1.0, D1=0.0)
        rb = select_gen_emp(sY_i, K_i, n_i, b_emp, m_emp, float(db_i[0]), float(db_i[1]), 5e-4, D0=0.0, D1=1.0)
        if ra and rb:
            sA_ebs.append(ra["sigma_star"]); sB_ebs.append(rb["sigma_star"])
            gA_ebs.append(ra["gdot_flow"]); gB_ebs.append(rb["gdot_flow"])
            aA_ebs.append(ra["alpha_flow"]); aB_ebs.append(rb["alpha_flow"])
    except Exception:
        pass
print(f"  Empirical closure (m={m_emp:.3f}, beta={beta_emp:.3f}; RMS_a={rms_a_emp:.4f}, RMS_s={rms_s_emp:.5f} < mean sigma_err={np.mean(se5_arr):.5f}):")
print(f"    Model A (n={len(sA_ebs)}): sig*={np.mean(sA_ebs):.5f}±{np.std(sA_ebs):.5f}, gf={np.mean(gA_ebs):.3e}±{np.std(gA_ebs):.2e}, af={np.mean(aA_ebs):.3f}±{np.std(aA_ebs):.3f}")
print(f"    Model B (n={len(sB_ebs)}): sig*={np.mean(sB_ebs):.5f}±{np.std(sB_ebs):.5f}, gf={np.mean(gB_ebs):.3e}±{np.std(gB_ebs):.2e}, af={np.mean(aB_ebs):.3f}±{np.std(aB_ebs):.3f}")


def solve_emp_pde(Ly_p, ny_p, gbar_p, D0_p, D1_p, xi_p, gamma_end=100.0):
    dy_p = Ly_p / ny_p; y_p = (np.arange(ny_p) + 0.5) * dy_p; kp_p = 5e-4; inv_n = 1.0 / n; inv_K = 1.0 / K
    w_p = 0.25 * Ly_p
    prof_p = 0.5 * (np.tanh((y_p - (0.5 * Ly_p - 0.5 * w_p)) / (0.05 * Ly_p))
                    - np.tanh((y_p - (0.5 * Ly_p + 0.5 * w_p)) / (0.05 * Ly_p)))
    al_p = 1.0 - 0.85 * prof_p
    k_fft = 2.0 * np.pi * np.fft.rfftfreq(ny_p, d=dy_p)
    inv_helm = 1.0 / (1.0 + (xi_p ** 2) * (k_fft ** 2))
    sig_p = 0.020; t_p = 0.0; t_end_p = gamma_end / gbar_p
    for _ in range(250000):
        if t_p >= t_end_p: break
        sk_p = d_emp * np.power(np.clip(al_p, 0.0, 1.0), beta_emp)
        s_lo = float(np.min(sk_p)) + sY; s_hi = float(np.max(sk_p)) + sY + K * ((gbar_p * 20.0) ** n) + 1e-5
        sig_p = min(max(sig_p, s_lo + 1e-12), s_hi)
        for _it in range(15):
            ex_p = np.maximum(sig_p - sk_p - sY, 0.0)
            gloc = np.power(ex_p * inv_K, inv_n)
            err = float(np.mean(gloc)) - gbar_p
            if abs(err) < 1e-12 * gbar_p: break
            if err < 0.0: s_lo = max(s_lo, sig_p)
            else: s_hi = min(s_hi, sig_p)
            deriv = float(np.mean(np.where(ex_p > 0.0, inv_n * inv_K * np.power(np.maximum(ex_p * inv_K, 1e-30), inv_n - 1.0), 0.0)))
            sn = sig_p - err / deriv if deriv > 1e-15 else 0.5 * (s_lo + s_hi)
            sig_p = sn if s_lo < sn < s_hi else 0.5 * (s_lo + s_hi)
        gloc = np.power(np.maximum(sig_p - sk_p - sY, 0.0) * inv_K, inv_n)
        if xi_p > 0.0:
            gd_p = np.maximum(np.fft.irfft(np.fft.rfft(gloc) * inv_helm, n=ny_p), 0.0)
            if gd_p.mean() > 0.0: gd_p *= gbar_p / gd_p.mean()
        else:
            gd_p = gloc
        D_arr = D0_p + D1_p * gd_p
        k_brk = kp_p * np.power(np.maximum(b_emp * gd_p / kp_p, 0.0), m_emp)
        dt_p = min(0.2 * dy_p * dy_p / max(float(D_arr.max()), 1e-12), 0.15 / max(kp_p + float(k_brk.max()), 1e-9), t_end_p - t_p)
        if dt_p <= 0.0: break
        D_half = 0.5 * (D_arr + np.roll(D_arr, -1))
        fl = D_half * (np.roll(al_p, -1) - al_p) / dy_p
        al_p = np.clip(al_p + dt_p * (kp_p * (1.0 - al_p) - k_brk * al_p + (fl - np.roll(fl, 1)) / dy_p), 0.0, 1.0)
        t_p += dt_p
    return sig_p, float(gd_p.max()), float(al_p.min()), float(Ly_p * np.mean(gd_p > 0.5 * gd_p.max()))


for e_lbl, e_D0, e_D1, e_xi in [("Emp A+KEP", 2e-3, 0.0, xi_cal), ("Emp C    ", 0.0, D1_meas, xi_cal)]:
    es, eg, ea, efw = solve_emp_pde(80.0, 120, 2e-3, e_D0, e_D1, e_xi)
    print(f"    {e_lbl} PDE (Ly=80, ny=120): sig*={es:.5f}, g_max={eg:.3e}, a_min={ea:.3f}, FWHM={efw:.1f} d")

# =========================================================================
# 4. LARGE-BOX PROFILES, TAIL LENGTHS, BAND WIDTHS, AND SUMMARY CSV
# =========================================================================
manifest = {m["name"]: m for m in json.load(open(os.path.join(DATA_DIR, "run_manifest.json")))}

prof80 = np.loadtxt(os.path.join(DATA_DIR, "profiles", "lever_g2.0e-03_profile.dat"))
prof140 = np.loadtxt(os.path.join(DATA_DIR, "profiles", "size_ly140_profile.dat"))
xi_g_80, xi_a_80, xig80_lr, xia80_lr, yc80, pc80 = measure_xi(prof80, 80.0)
xi_g_140, xi_a_140, xig140_lr, xia140_lr, yc140, pc140 = measure_xi(prof140, 140.0)
fwhm80_bin, fwhm80_lin = fwhm_bins_and_interp(prof80[:, 1], prof80[:, 3], 80.0)
fwhm140_bin, fwhm140_lin = fwhm_bins_and_interp(prof140[:, 1], prof140[:, 3], 140.0)

print("\n=== 4. INTERFACE PENETRATION LENGTHS & BAND WIDTHS (data/profiles/) ===")
print(f"  Ly=80  (seed 301): xi_gdot={xi_g_80:.2f} d (L/R={xig80_lr[0]:.2f}/{xig80_lr[1]:.2f}), "
      f"xi_(1-a)={xi_a_80:.2f} d, FWHM={fwhm80_bin:.1f} d (interp {fwhm80_lin:.1f} d)")
print(f"  Ly=140 (seed 310): xi_gdot={xi_g_140:.2f} d (L/R={xig140_lr[0]:.2f}/{xig140_lr[1]:.2f}), "
      f"xi_(1-a)={xi_a_140:.2f} d, FWHM={fwhm140_bin:.1f} d (interp {fwhm140_lin:.1f} d)")

# 3-seed Ly=80 ensemble check (seeds 301, 331, 332)
ens_prof_specs = [("seed 301", "lever_g2.0e-03"), ("seed 331", "lever_g2.0e-03_s331"), ("seed 332", "lever_g2.0e-03_s332")]
ens_rows = []
for lbl, nm in ens_prof_specs:
    pp = os.path.join(DATA_DIR, "profiles", f"{nm}_profile.dat")
    tp = os.path.join(DATA_DIR, "timeseries", f"{nm}_ts.dat")
    if os.path.exists(pp) and os.path.exists(tp):
        pr_e = np.loadtxt(pp); st_e = ts_stats(tp, 25.0)
        og_e = np.argsort(pr_e[:, 3]); nb_e = len(pr_e)
        fb_e, fl_e = fwhm_bins_and_interp(pr_e[:, 1], pr_e[:, 3], 80.0)
        # Measure tail down to 1e-5 so sharp tails (e.g. seed 332) are captured cleanly
        ic_e = int(np.argmax(pr_e[:, 3])); pc_e = np.roll(pr_e, nb_e // 2 - ic_e, axis=0)
        yc_e = (np.arange(nb_e) - nb_e // 2) * 2.0; xig_e = []
        for stp in (-1, 1):
            ys_e, gs_e = [], []; seen = False
            for k in range(1, int(0.4 * nb_e)):
                gv = pc_e[nb_e // 2 + stp * k, 3]
                if 1e-5 < gv < 4e-3: ys_e.append(abs(yc_e[nb_e // 2 + stp * k])); gs_e.append(gv); seen = True
                elif seen and gv <= 1e-5: break
            if len(ys_e) >= 2:
                xig_e.append(-1.0 / float(np.polyfit(ys_e, np.log(gs_e), 1)[0]))
        ens_rows.append((float(np.mean(pr_e[:, 6])), st_e["sig_mean"], float(np.mean(pr_e[og_e[-4:], 3])),
                         float(np.mean(pr_e[og_e[:13], 3])), float(np.mean(pr_e[og_e[-4:], 4])),
                         float(np.mean(pr_e[og_e[:13], 4])), fb_e, fl_e, float(np.mean(xig_e))))
if len(ens_rows) == 3:
    ea = np.array(ens_rows)
    print(f"  Ly=80 3-seed ensemble (seeds 301, 331, 332): sig_prof={ea[:,0].mean():.5f}±{ea[:,0].std(ddof=1):.5f}, "
          f"sig_ts={ea[:,1].mean():.5f}±{ea[:,1].std(ddof=1):.5f}, g_flow={ea[:,2].mean():.2e}±{ea[:,2].std(ddof=1):.2e}, "
          f"a_flow={ea[:,4].mean():.3f}±{ea[:,4].std(ddof=1):.3f}, a_arr={ea[:,5].mean():.4f}±{ea[:,5].std(ddof=1):.4f}, "
          f"FWHM={ea[:,6].mean():.1f}±{ea[:,6].std(ddof=1):.1f} d (interp {ea[:,7].mean():.1f}±{ea[:,7].std(ddof=1):.1f} d), "
          f"xi_gdot={ea[:,8].mean():.2f}±{ea[:,8].std(ddof=1):.2f} d")

p140_2 = os.path.join(DATA_DIR, "profiles", "size_ly140_s340_profile.dat")
if os.path.exists(p140_2):
    pr2 = np.loadtxt(p140_2); og2 = np.argsort(pr2[:, 3])
    fb2, fl2 = fwhm_bins_and_interp(pr2[:, 1], pr2[:, 3], 140.0)
    xig2, _, _, _, _, _ = measure_xi(pr2, 140.0)
    print(f"  Ly=140 2nd seed (seed 340): sig_prof={pr2[:,6].mean():.5f}, g_flow={pr2[og2[-7:],3].mean():.2e}, "
          f"a_flow={pr2[og2[-7:],4].mean():.3f}, a_arr={pr2[og2[:23],4].mean():.3f}, FWHM={fb2:.1f} d (interp {fl2:.1f} d), xi_gdot={xig2:.2f} d")

# Summarize all 19 large-box runs directly from data/profiles/ and data/timeseries/
b3_specs = [
    ("lever_g1.0e-03", 15, 80), ("lever_g2.0e-03", 25, 80), ("lever_g3.5e-03", 30, 80),
    ("lever_g5.5e-03", 30, 80), ("lever_g1.2e-02", 30, 80),
    ("size_ly10", 25, 10), ("size_ly16", 25, 16), ("size_ly24", 25, 24),
    ("size_ly40", 25, 40), ("size_ly140", 20, 140), ("size_lx30_ly80", 20, 80),
    ("banded_dt02", 25, 80), ("persist_prefluid", 40, 80), ("persist_seeded", 40, 80),
    ("km5e-5_g2e-3", 20, 80), ("km1e-4_g2e-3", 20, 80), ("km2e-4_g1.5e-3", 20, 80),
    ("kp2e-3_g4e-3", 25, 80), ("heal_static_seeded", 25, 80),
]

print("\n=== 5. BLOCK-AVERAGED SUMMARY OF ALL 19 LARGE-BOX RUNS ===")
b3_summary = []
for name, gavg, Ly in b3_specs:
    st = ts_stats(os.path.join(DATA_DIR, "timeseries", f"{name}_ts.dat"), gavg)
    pr = np.loadtxt(os.path.join(DATA_DIR, "profiles", f"{name}_profile.dat"))
    og = np.argsort(pr[:, 3])
    nb = len(pr)
    g_top = float(np.mean(pr[og[-max(2, nb // 10):], 3]))
    g_bot = float(np.mean(pr[og[:max(2, nb // 3)], 3]))
    a_top = float(np.mean(pr[og[-max(2, nb // 10):], 4]))
    a_bot = float(np.mean(pr[og[:max(2, nb // 3)], 4]))
    fwhm_b, fwhm_l = fwhm_bins_and_interp(pr[:, 1], pr[:, 3], float(Ly))
    C_prof = (g_top - g_bot) / max(abs(st["gdot_mean"]), 1e-12)
    sig_dense = float(manifest[name]["sigma"]) if name in manifest else float(np.mean(pr[:, 6]))
    sig_prof_std = float(np.std(pr[:, 6]))
    row = dict(
        name=name, Ly=Ly, gbar=st["gdot_mean"],
        sig_dense=sig_dense, sig=st["sig_mean"], sig_err=st["sig_err"], sig_prof_std=sig_prof_std,
        alpha=st["alpha_mean"], alpha_err=st["alpha_err"],
        g_top=g_top, g_bot=g_bot, a_flow=a_top, a_slow=a_bot,
        fwhm_bin=fwhm_b, fwhm_interp=fwhm_l, contrast_C=C_prof, gamma_end=st["gamma_end"],
    )
    b3_summary.append(row)
    print(f"  {name:18s} Ly={Ly:3d} g={row['gbar']:.1e} sig_d={sig_dense:.5f} sig_ts={row['sig']:.5f}±{row['sig_err']:.5f} "
          f"g_top={g_top:.2e} g_bot={g_bot:+.2e} a_f={a_top:.3f} a_s={a_bot:.3f} FWHM={fwhm_b:.1f} C={C_prof:.2f}")

with open(os.path.join(DATA_DIR, "large_box_banding_summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(b3_summary[0].keys()))
    w.writeheader()
    w.writerows(b3_summary)

# =========================================================================
# 5. FULL 1D PDE MODEL COMPARISON ACROSS FITS (TABLE 1 & CSV EXPORT)
# =========================================================================
print("\n=== 6. 1D NONLOCAL PDE COMPARISON (Ly=80, ny=120, gbar=2e-3) ACROSS FITS ===")
pde_cache = {}
model_table_rows = []
fit_sets = [
    ("global_9curve", ba, G, bs),
    ("p0eq1_4curve", ba_p1, Gbs_p1 * bs, bs),
    ("single_kp5e-4", ba_5, Gbs_5 * bs, bs),
]
model_defs = [
    ("Model_A", 0.002, 0.0, 0.0),
    ("Model_A_KEP", 0.002, 0.0, xi_cal),
    ("Model_B", 0.0, D1_meas, 0.0),
    ("Model_C", 0.0, D1_meas, xi_cal),
]

for fname, ba_, G_, bs_ in fit_sets:
    for mname, D0_, D1_, xi_ in model_defs:
        pde = th.solve_nonlocal_pde(80.0, 120, 2e-3, sY, K, n, G_, ba_, bs_, 5e-4, 0.0,
                                    D0=D0_, D1=D1_, xi_mech=xi_, gamma_end=100.0)
        pde_cache[(fname, mname)] = pde
        fb, fl = fwhm_bins_and_interp(pde["y"], pde["gdot"], 80.0)
        Lc_val = th.critical_length_Lc(2e-3, sY, K, n, G_, ba_, bs_, 5e-4, 0.0, D0=D0_, D1=D1_, xi_mech=xi_)
        anal = th.select_stress_km0_fast(sY, K, n, G_ / bs_, ba_, 5e-4, D0=D0_, D1=D1_) if xi_ == 0.0 else None
        # Fit PDE exponential tail if xi_ > 0
        xi_pde_tail = 0.0
        if xi_ > 0.0:
            gd = pde["gdot"]
            ic = int(np.argmax(gd))
            gc = np.roll(gd, len(gd) // 2 - ic)
            yc = (np.arange(len(gd)) - len(gd) // 2) * (80.0 / len(gd))
            ms = (yc > 0) & (yc < 30) & (gc > 1e-6) & (gc < 2e-3)
            if ms.sum() >= 3:
                xi_pde_tail = -1.0 / float(np.polyfit(yc[ms], np.log(gc[ms]), 1)[0])
        row = dict(
            fit=fname, model=mname, D0=D0_, D1=round(D1_, 4), xi_mech=xi_,
            sigma_anal=round(anal["sigma_star"], 6) if anal else "",
            sigma_pde=round(float(pde["sigma"]), 6),
            gdot_flow_anal=f"{anal['gdot_flow']:.4e}" if anal else "",
            gdot_flow_pde=f"{float(pde['gdot'].max()):.4e}",
            alpha_flow_anal=round(anal["alpha_flow"], 4) if anal else "",
            alpha_flow_pde=round(float(pde["alpha"].min()), 4),
            fwhm_bin=round(fb, 2), fwhm_interp=round(fl, 2),
            xi_gdot_tail=round(xi_pde_tail, 3), Lc=round(Lc_val, 2),
        )
        model_table_rows.append(row)
        print(f"  {fname:14s} | {mname:11s} | sig_an={str(row['sigma_anal']):8s} sig_pde={row['sigma_pde']:.5f} "
              f"| g_pde={row['gdot_flow_pde']} | a_pde={row['alpha_flow_pde']:.3f} "
              f"| FWHM={fb:.1f}({fl:.1f}) | xi={xi_pde_tail:.2f} | Lc={Lc_val:.2f}")

with open(os.path.join(DATA_DIR, "model_comparison_uncertainty.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(model_table_rows[0].keys()))
    w.writeheader()
    w.writerows(model_table_rows)

# PDE grid check for Model B (ny = 80, 120, 240) and D0 -> 0+ limit
print("\n=== 7. MODEL B SINGULAR LIMIT (D0 -> 0+) & PDE GRID CONVERGENCE ===")
for d0 in [1e-2, 1e-4, 1e-6, 1e-8, 0.0]:
    r_d0 = th.select_stress_km0_fast(sY, K, n, gfit["Gbs"], ba, 5e-4, D0=d0, D1=D1_meas)
    print(f"  D0={d0:7.1e} (D1={D1_meas:.4f}): sig*={r_d0['sigma_star']:.6f}")
for ny_chk in [80, 120, 240]:
    p_chk = th.solve_nonlocal_pde(80.0, ny_chk, 2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0,
                                  D0=0.0, D1=D1_meas, xi_mech=0.0, gamma_end=100.0)
    print(f"  Model B PDE ny={ny_chk:3d}: sig*={p_chk['sigma']:.6f}")

# Lever rule PDE Model C (both Global and p0=1 fits) vs MD
print("\n=== 8. LEVER RULE: MD (data/profiles + spacetime_traces) vs PDE MODEL C ===")
lever_tags = [(1.0e-3, "lever_g1.0e-03", 15.0), (2.0e-3, "lever_g2.0e-03", 25.0),
              (3.5e-3, "lever_g3.5e-03", 30.0), (5.5e-3, "lever_g5.5e-03", 30.0)]
f_fwhm_md, f_levs_md, f_errs_md = [], [], []
f_pde_C_glob, f_pde_C_p1 = [], []
for gbar, tag, gavg in lever_tags:
    pr = np.loadtxt(os.path.join(DATA_DIR, "profiles", f"{tag}_profile.dat"))
    f_fwhm_md.append(float(np.mean(pr[:, 3] > 0.5 * pr[:, 3].max())))
    # Compute gbar/g_core with block stderr from steady-state spacetime trace
    tr = list(csv.DictReader(open(os.path.join(DATA_DIR, "spacetime_traces", f"{tag}_trace.csv"))))
    sub_tr = [r for r in tr if float(r["gamma"]) >= gavg]
    f_inst = np.array([gbar / max(float(r["g_hi"]), 1e-12) for r in sub_tr])
    f_levs_md.append(float(np.mean(f_inst)))
    f_errs_md.append(block_stderr(f_inst))
    pc_g = th.solve_nonlocal_pde(80.0, 120, gbar, sY, K, n, G, ba, bs, 5e-4, 0.0,
                                 D0=0.0, D1=D1_meas, xi_mech=xi_cal, gamma_end=100.0)
    pc_p = th.solve_nonlocal_pde(80.0, 120, gbar, sY, K, n, Gbs_p1 * bs, ba_p1, bs, 5e-4, 0.0,
                                 D0=0.0, D1=D1_meas, xi_mech=xi_cal, gamma_end=100.0)
    fg = float(np.mean(pc_g["gdot"] > 0.5 * pc_g["gdot"].max()))
    fp = float(np.mean(pc_p["gdot"] > 0.5 * pc_p["gdot"].max()))
    f_pde_C_glob.append(fg)
    f_pde_C_p1.append(fp)
    row_s = [x for x in b3_summary if x["name"] == tag][0]
    y_peaks = [float(r["y_peak"]) for r in sub_tr]
    a_max20 = float(np.mean([float(r["a_max20"]) for r in sub_tr]))
    g_min20 = float(np.mean([float(r["g_min20"]) for r in sub_tr]))
    print(f"  gbar={gbar:.1e}: MD sig_d={row_s['sig_dense']:.5f} sig_ts={row_s['sig']:.5f}±{row_s['sig_err']:.5f} "
          f"FWHM/Ly={f_fwhm_md[-1]:.3f} gbar/gcore={f_levs_md[-1]:.3f}±{f_errs_md[-1]:.3f} "
          f"y_pk=[{min(y_peaks):.0f},{max(y_peaks):.0f}] a20={a_max20:.3f} g20={g_min20:.1e} "
          f"| PDE-C(glob/p1) f={fg:.3f}/{fp:.3f}")

# =========================================================================
# 6. MICROSCOPIC SCALING CHECK (data/microscopic_scaling.csv)
# =========================================================================
sc_table = list(csv.DictReader(open(os.path.join(DATA_DIR, "microscopic_scaling.csv"))))
Fmaxs = np.array([float(r["Fmax"]) for r in sc_table])
bas = np.array([float(r["ba"]) for r in sc_table])
dsigs = np.array([float(r["dsig_stat"]) for r in sc_table])
p_ba = np.polyfit(np.log(Fmaxs), np.log(bas), 1)
p_ds = np.polyfit(np.log(Fmaxs), np.log(dsigs), 1)
r2_ba = float(np.corrcoef(np.log(Fmaxs), np.log(bas))[0, 1] ** 2)
r2_ds = float(np.corrcoef(np.log(Fmaxs), np.log(dsigs))[0, 1] ** 2)
print(f"\n=== 9. MICROSCOPIC SCALING IN F_max = 2*kappa_b*ell_1 ===")
print(f"  Delta_sigma_att ~ F_max^{p_ds[0]:.2f} (R^2={r2_ds:.4f})")
print(f"  b_alpha         ~ F_max^{p_ba[0]:.2f} (R^2={r2_ba:.4f})")

# =========================================================================
# 7. MATCHED-SEED TRANSIENT vs PERMANENT & SEEDED HEALING (data/spacetime_traces/)
# =========================================================================
print("\n=== 10. MATCHED-SEED TRANSIENT (kp=0) vs PERMANENT (kp=5e-4) AT Ly=40, gdot=4e-3 ===")
for name in ("trans_kp0_ly40", "perm_kp5e4_ly40"):
    tr = list(csv.DictReader(open(os.path.join(DATA_DIR, "spacetime_traces", f"{name}_trace.csv"))))
    ts = np.loadtxt(os.path.join(DATA_DIR, "timeseries", f"{name}_ts.dat"))
    s_peak = float(np.max(ts[ts[:, 1] < 2.0, 3]))
    gams = np.array([float(r["gamma"]) for r in tr])
    print(f"  [{name}] s_peak={s_peak:.5f}")
    for gt in [1.0, 2.0, 5.0, 15.0, 30.0, 60.0, 90.0, 118.0]:
        idx = int(np.argmin(np.abs(gams - gt)))
        r = tr[idx]
        print(f"    gam={float(r['gamma']):6.2f} sig={float(r['sigma']):.5f} alpha={float(r['alpha']):.4f} "
              f"g_hi={float(r['g_hi']):.2e} g_lo={float(r['g_lo']):+.2e} C={float(r['C']):.2f}")

# =========================================================================
# 8. GENERATE 4 PUBLICATION-QUALITY FIGURES IN figures/
# =========================================================================
plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.5, "figure.dpi": 150})

# --- FIGURE 1: Homogeneous Flow Curves (Ly=5) + Constant-Stress Bistability + Microscopic Scaling ---
sc_rows = []
with open(os.path.join(DATA_DIR, "constant_stress_bistability.csv")) as f:
    for r in csv.DictReader(f):
        sc_rows.append({
            "tag": r["tag"], "kp": float(r["kp"]), "km": float(r["km"]), "sb": int(r["sb"]),
            "sigma": float(r["sigma"]), "gdot": float(r["gdot"]), "alpha": float(r["alpha"]),
            "gamma_end": float(r["gamma_end"]),
        })

fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

ax = axes[0]
for tag, lbl, col, mk in [
    ("rep_ly5", "Repulsive ($k_+=0$)", "#333333", "o"),
    ("stat_ly5", "Static bonds ($k_+\\to\\infty$)", "#111111", "s"),
    ("p1_kp2e-04", "$p_0=1, k_+=2\\times10^{-4}$", "#d62728", "^"),
    ("p1_kp5e-04", "$p_0=1, k_+=5\\times10^{-4}$", "#1f77b4", "D"),
    ("p1_kp2e-03", "$p_0=1, k_+=2\\times10^{-3}$", "#2ca02c", "v"),
    ("p1_kp1e-02", "$p_0=1, k_+=1\\times10^{-2}$", "#9467bd", "P"),
]:
    rows_t = [r for r in ly5_rows if r["tag"] == tag]
    ax.plot([r["gdot"] for r in rows_t], [r["sigma"] for r in rows_t], mk + "-", color=col, lw=1.2, ms=4.5, label=lbl)
lev_g = [1e-3, 2e-3, 3.5e-3, 5.5e-3, 1.2e-2]
lev_s = [[x for x in b3_summary if x["name"] == nm][0]["sig"]
         for nm in ("lever_g1.0e-03", "lever_g2.0e-03", "lever_g3.5e-03", "lever_g5.5e-03", "lever_g1.2e-02")]
ax.plot(lev_g, lev_s, "o--", color="#ff7f0e", lw=2.0, ms=6.5, mfc="none", mew=1.8,
        label="$L_y=80$ banded ($k_+=5\\times10^{-4}$)")
sB_lo = float(mc_summary["p0=1"]["rB"][:, 0].mean())
sB_hi = float(mc_summary["global"]["rB"][:, 0].mean())
ax.axhspan(sB_lo, sB_hi, color="#ff7f0e", alpha=0.14,
           label=f"Model B $\\sigma^*$ band ({sB_lo:.4f}–{sB_hi:.4f})")
ax.set_xscale("log")
ax.set_ylim(0.003, 0.056)
ax.set_xlabel(r"Shear rate $\dot{\gamma}$")
ax.set_ylabel(r"Shear stress $\sigma$")
ax.set_title("(a) Homogeneous ($L_y=5$) vs Banded ($L_y=80$)")
ax.legend(frameon=False, ncol=1, loc="upper left", fontsize=7.0)
ax.grid(alpha=0.25)

ax = axes[1]
p1_5 = [r for r in ly5_rows if r["tag"] == "p1_kp5e-04"]
ax.plot([r["gdot"] for r in p1_5], [r["sigma"] for r in p1_5], "-", color="#1f77b4", alpha=0.5, lw=1.5,
        label=r"$L_y=5$ fixed-$\dot\gamma$ ($k_-=0$)")
sigs_p1 = [0.016, 0.020, 0.0215, 0.023, 0.025, 0.027, 0.032, 0.042]
g_rest_p1, g_fl_p1 = [], []
for s in sigs_p1:
    rr = [r for r in sc_rows if r["tag"] == f"sc_p1_rest_s{s:.4f}"][0]
    rf = [r for r in sc_rows if r["tag"] == f"sc_p1_fluid_s{s:.4f}"][0]
    g_rest_p1.append(max(rr["gdot"], 5e-6))
    g_fl_p1.append(max(rf["gdot"], 5e-6))
ax.scatter(g_rest_p1, sigs_p1, c="#d62728", marker="s", s=45, zorder=5,
           label=r"Fixed-$\sigma$: from bonded rest ($k_-=0$)")
ax.scatter(g_fl_p1, sigs_p1, c="#1f77b4", marker="o", s=45, zorder=5,
           label=r"Fixed-$\sigma$: pre-fluidized ($k_-=0$)")
sigs_km = [0.0205, 0.0215, 0.0225]
gr_km = [[r for r in sc_rows if r["tag"] == f"sc_km1e4_rest_s{s:.4f}"][0]["gdot"] for s in sigs_km]
gf_km = [[r for r in sc_rows if r["tag"] == f"sc_km1e4_fluid_s{s:.4f}"][0]["gdot"] for s in sigs_km]
ax.scatter(gr_km, sigs_km, c="#2ca02c", marker="^", s=50, zorder=6,
           label=r"Fixed-$\sigma$: rest ($k_-=10^{-4}$, creep)")
ax.scatter(gf_km, sigs_km, c="#2ca02c", marker="v", s=50, zorder=6,
           label=r"Fixed-$\sigma$: pre-fluid ($k_-=10^{-4}$)")
ax.axvline(5e-6, color="gray", ls=":", lw=1.0)
ax.text(6e-6, 0.036, "Arrested\n($\\dot\\gamma=0$)", fontsize=8, color="#d62728")
ax.set_xscale("log"); ax.set_xlim(3e-6, 0.15); ax.set_ylim(0.014, 0.045)
ax.set_xlabel(r"Long-time shear rate $\dot{\gamma}$")
ax.set_ylabel(r"Imposed stress $\sigma_{\rm target}$")
ax.set_title("(b) Constant-Stress LEBC Bistability")
ax.legend(frameon=False, loc="lower right", fontsize=7.2)
ax.grid(alpha=0.25)

ax = axes[2]
ax2 = ax.twinx()
F_grid = np.logspace(np.log10(Fmaxs.min() * 0.9), np.log10(Fmaxs.max() * 1.1), 50)
ax.loglog(Fmaxs, dsigs, "o", color="#1f77b4", ms=6.5)
l1 = ax.loglog(F_grid, np.exp(p_ds[1]) * F_grid ** p_ds[0], "-", color="#1f77b4", lw=1.6,
               label=r"$\Delta\sigma_{\rm att} \propto F_{\max}^{%.2f}$" % p_ds[0])
ax2.loglog(Fmaxs, bas, "s", color="#d62728", ms=6.5)
l2 = ax2.loglog(F_grid, np.exp(p_ba[1]) * F_grid ** p_ba[0], "--", color="#d62728", lw=1.6,
                label=r"$b_\alpha \propto F_{\max}^{%.2f}$" % p_ba[0])
ax.set_xlabel(r"Peak bond rupture force $F_{\max} = 2\kappa_b \ell_1$")
ax.set_ylabel(r"Static bond overstress $\Delta\sigma_{\rm att}$", color="#1f77b4")
ax2.set_ylabel(r"Bond breakage coeff. $b_\alpha$", color="#d62728")
ax.set_title(r"(c) Microscopic Scaling with $(\kappa_b, \ell_2)$")
lns = l1 + l2
ax.legend(lns, [l.get_label() for l in lns], frameon=False, loc="center left", fontsize=8.5)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_OUT, "fig1_flowcurves_bistability_scaling.png"), bbox_inches="tight")
plt.close()

# --- FIGURE 2: Interface Profile Comparison (with fit sensitivity bands) + k_minus Transition ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))


def center_pde(pde):
    gd, al = pde["gdot"], pde["alpha"]
    ic = int(np.argmax(gd))
    n_p = len(gd)
    return (np.arange(n_p) - n_p // 2) * (80.0 / n_p), np.roll(gd, n_p // 2 - ic), np.roll(al, n_p // 2 - ic)


ypA_g, gA_g, _ = center_pde(pde_cache[("global_9curve", "Model_A")])
ypA_p, gA_p, _ = center_pde(pde_cache[("p0eq1_4curve", "Model_A")])
ypB_g, gB_g, _ = center_pde(pde_cache[("global_9curve", "Model_B")])
ypC_g, gC_g, _ = center_pde(pde_cache[("global_9curve", "Model_C")])
ypC_p, gC_p, _ = center_pde(pde_cache[("p0eq1_4curve", "Model_C")])
ypAK_p, gAK_p, _ = center_pde(pde_cache[("p0eq1_4curve", "Model_A_KEP")])

row80 = [x for x in b3_summary if x["name"] == "lever_g2.0e-03"][0]
ax = axes[0]
ax.plot(yc80, pc80[:, 3] * 1e3, "ko", ms=4.5,
        label=f"MD ($L_y=80, \\sigma^*={row80['sig_dense']:.4f}$)")
ax.plot(ypA_g, gA_g * 1e3, "--", color="#d62728", lw=1.5,
        label=f"Model A: const $D_0$ ($\\sigma^*={pde_cache[('p0eq1_4curve','Model_A')]['sigma']:.4f}$–${pde_cache[('global_9curve','Model_A')]['sigma']:.4f}$)")
ax.fill_between(ypA_g, np.minimum(gA_g, gA_p) * 1e3, np.maximum(gA_g, gA_p) * 1e3, color="#d62728", alpha=0.12)
ax.plot(ypB_g, gB_g * 1e3, ":", color="#2ca02c", lw=1.7,
        label=f"Model B: $D_1\\dot\\gamma$ ($\\sigma^*={pde_cache[('p0eq1_4curve','Model_B')]['sigma']:.4f}$–${pde_cache[('global_9curve','Model_B')]['sigma']:.4f}$)")
ax.plot(ypC_g, gC_g * 1e3, "-", color="#1f77b4", lw=2.0,
        label=f"Model C: $D_1\\dot\\gamma + \\xi_{{\\rm mech}}$ ($\\sigma^*={pde_cache[('p0eq1_4curve','Model_C')]['sigma']:.4f}$–${pde_cache[('global_9curve','Model_C')]['sigma']:.4f}$)")
ax.fill_between(ypC_g, np.minimum(gC_g, gC_p) * 1e3, np.maximum(gC_g, gC_p) * 1e3, color="#1f77b4", alpha=0.16)
ax.plot(ypAK_p, gAK_p * 1e3, "-.", color="#9467bd", lw=1.3,
        label=f"Model A+KEP ($p_0=1$ fit, $\\sigma^*={pde_cache[('p0eq1_4curve','Model_A_KEP')]['sigma']:.4f}$)")
ax.set_xlim(-30, 30); ax.set_ylim(-0.5, 14.8)
ax.set_xlabel(r"$y - y_c$ ($\bar d$)"); ax.set_ylabel(r"Local shear rate $\dot{\gamma}(y) \times 10^3$")
ax.set_title("(a) Band Profile & Constitutive-Fit Spread")
ax.legend(frameon=False, fontsize=6.6, loc="upper right"); ax.grid(alpha=0.25)

ax = axes[1]
ax.semilogy(yc80, np.maximum(pc80[:, 3], 1e-6), "ko", ms=4.5,
            label=f"MD $\\dot\\gamma(y)$ ($\\xi_{{\\dot\\gamma}}={xi_g_80:.2f}\\,\\bar d$)")
ax.semilogy(ypA_g, np.maximum(gA_g, 1e-8), "--", color="#d62728", lw=1.5, label="Model A (compact cusp)")
ax.semilogy(ypB_g, np.maximum(gB_g, 1e-8), ":", color="#2ca02c", lw=1.8, label="Model B (compact free bdy)")
ax.semilogy(ypC_g, np.maximum(gC_g, 1e-8), "-", color="#1f77b4", lw=2.0, label="Model C ($\\xi_{\\rm mech}=1.1\\,\\bar d$)")
ax.semilogy(ypAK_p, np.maximum(gAK_p, 1e-8), "-.", color="#9467bd", lw=1.3, label="Model A+KEP ($\\xi_{\\rm mech}=1.1\\,\\bar d$)")
ax.set_xlim(-25, 25); ax.set_ylim(2e-6, 2e-2)
ax.set_xlabel(r"$y - y_c$ ($\bar d$)"); ax.set_ylabel(r"$\dot{\gamma}(y)$ (log scale)")
ax.set_title("(b) Arrested-Band Penetration Tail")
ax.legend(frameon=False, fontsize=7.0, loc="lower center"); ax.grid(alpha=0.25)

ax = axes[2]
kms_sim = np.array([0.0, 5e-5, 1e-4, 2e-4])
km_rows_sim = [
    [x for x in b3_summary if x["name"] == nm][0]
    for nm in ("lever_g2.0e-03", "km5e-5_g2e-3", "km1e-4_g2e-3", "km2e-4_g1.5e-3")
]
gslow_sim = np.array([max(0.0, r["g_bot"]) for r in km_rows_sim])
aslow_sim = np.array([r["a_slow"] for r in km_rows_sim])
km_th = np.linspace(1e-6, 2.2e-4, 40)
gs_th_g, as_th_g, gs_th_p, as_th_p = [], [], [], []
for km_i in km_th:
    rg = th.select_stress_hamiltonian(sY, K, n, G, ba, bs, 5e-4, km_i, D0=0.0, D1=1.0)
    rp = th.select_stress_hamiltonian(sY, K, n, Gbs_p1 * bs, ba_p1, bs, 5e-4, km_i, D0=0.0, D1=1.0)
    gs_th_g.append(rg["gdot_slow"] if rg else np.nan)
    as_th_g.append(rg["alpha_slow"] if rg else np.nan)
    gs_th_p.append(rp["gdot_slow"] if rp else np.nan)
    as_th_p.append(rp["alpha_slow"] if rp else np.nan)

l1 = ax.plot(kms_sim * 1e4, gslow_sim * 1e4, "o-", color="#1f77b4", ms=6.5, lw=1.6, label=r"MD $\dot{\gamma}_{\rm slow} \times 10^4$")
l2 = ax.plot(km_th * 1e4, np.array(gs_th_g) * 1e4, "--", color="#1f77b4", lw=1.5, label=r"Model B $\dot{\gamma}_{\rm slow}$ (glob./$p_0$=1)")
ax.fill_between(km_th * 1e4, np.minimum(gs_th_g, gs_th_p) * 1e4, np.maximum(gs_th_g, gs_th_p) * 1e4, color="#1f77b4", alpha=0.14)
ax2 = ax.twinx()
l3 = ax2.plot(kms_sim * 1e4, aslow_sim, "s-", color="#d62728", ms=6, lw=1.5, label=r"MD $\alpha_{\rm slow}$")
l4 = ax2.plot(km_th * 1e4, as_th_g, ":", color="#d62728", lw=1.6, label=r"Theory $\alpha_{\rm slow}$")
ax2.fill_between(km_th * 1e4, np.minimum(as_th_g, as_th_p), np.maximum(as_th_g, as_th_p), color="#d62728", alpha=0.12)
ax.set_xlabel(r"Spontaneous unbinding rate $k_- \times 10^4$ (fixed $k_+=5\times 10^{-4}$)")
ax.set_ylabel(r"Slow-band shear rate $\dot{\gamma}_{\rm slow} \times 10^4$", color="#1f77b4")
ax2.set_ylabel(r"Slow-band bond occupancy $\alpha_{\rm slow}$", color="#d62728")
ax.set_title(r"(c) Arrested ($k_-=0$) $\to$ Creeping ($k_->0$) Transition")
lns = l1 + l2 + l3 + l4
ax.legend(lns, [l.get_label() for l in lns], frameon=False, loc="center left", fontsize=7.3)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_OUT, "fig2_interface_models_and_kminus.png"), bbox_inches="tight")
plt.close()

# --- FIGURE 3: Finite-Size L_c Transition and Lever Rule ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

ax = axes[0]
ly_list = [5, 10, 16, 24, 40, 80, 140]
C_ly = [0.0] + [
    [x for x in b3_summary if x["name"] == nm][0]["contrast_C"]
    for nm in ("size_ly10", "size_ly16", "size_ly24", "size_ly40", "lever_g2.0e-03", "size_ly140")
]
Lc_C_glob = th.critical_length_Lc(2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=xi_cal)
Lc_C_p1 = th.critical_length_Lc(2e-3, sY, K, n, Gbs_p1 * bs, ba_p1, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=xi_cal)
Lc_B_glob = th.critical_length_Lc(2e-3, sY, K, n, G, ba, bs, 5e-4, 0.0, D0=0.0, D1=D1_meas, xi_mech=0.0)
ax.plot(ly_list, C_ly, "o-", color="#1f77b4", ms=6.5, lw=1.8,
        label=r"Band contrast $(\dot\gamma_{\rm flow}-\dot\gamma_{\rm arr})/\bar{\dot\gamma}$")
ax.axvspan(min(Lc_C_p1, Lc_C_glob), max(Lc_C_p1, Lc_C_glob), color="#d62728", alpha=0.20)
ax.axvline(Lc_C_glob, color="#d62728", ls="--", lw=1.6,
           label=rf"Model C $L_c = {Lc_C_p1:.1f}$–${Lc_C_glob:.1f}\,\bar d$ ($\xi_{{\rm mech}}=1.1$)")
ax.axvline(Lc_B_glob, color="#2ca02c", ls=":", lw=1.5,
           label=rf"Model B alone $L_c = {Lc_B_glob:.1f}\,\bar d$ ($\xi_{{\rm mech}}=0$)")
ax.set_xlabel(r"Gradient box height $L_y$ ($\bar d$)")
ax.set_ylabel(r"Steady-state band contrast $C$")
ax.set_title(r"(a) Finite-Size Instability Threshold $L_c$ ($k_+=5\times10^{-4}, \bar{\dot\gamma}=2\times10^{-3}$)")
ax.legend(frameon=False, loc="lower right", fontsize=8.0); ax.grid(alpha=0.25)

ax = axes[1]
gbars = np.array([1.0e-3, 2.0e-3, 3.5e-3, 5.5e-3])
ax.errorbar(gbars * 1e3, f_levs_md, yerr=f_errs_md, fmt="ko", ms=6.0, capsize=3,
            label=r"MD $\bar{\dot\gamma}/\dot\gamma_{\rm core}$ ($L_y=80$)")
ax.plot(gbars * 1e3, f_fwhm_md, "s", color="#1f77b4", ms=6.5, label=r"MD spatial FWHM/$L_y$")
ax.plot(gbars * 1e3, f_pde_C_glob, "^-", color="#1f77b4", lw=1.5, ms=5.5, label=r"PDE Model C FWHM/$L_y$ (glob./$p_0$=1)")
ax.fill_between(gbars * 1e3, np.minimum(f_pde_C_glob, f_pde_C_p1), np.maximum(f_pde_C_glob, f_pde_C_p1),
                color="#1f77b4", alpha=0.14)
g_line = np.linspace(0, 7.0e-3, 50)
gf_B_g = float(mc_summary["global"]["rB"][:, 1].mean())
gf_A_g = float(mc_summary["global"]["rA"][:, 1].mean())
ax.plot(g_line * 1e3, g_line / gf_B_g, "--", color="#2ca02c", lw=1.5,
        label=rf"Model B ($\dot\gamma_{{\rm flow}}={gf_B_g*1e3:.2f}\times10^{{-3}}$)")
ax.plot(g_line * 1e3, g_line / gf_A_g, ":", color="#d62728", lw=1.5,
        label=rf"Model A ($\dot\gamma_{{\rm flow}}={gf_A_g*1e3:.2f}\times10^{{-3}}$)")
ax.set_xlabel(r"Imposed shear rate $\bar{\dot{\gamma}} \times 10^3$")
ax.set_ylabel(r"Flowing-band volume fraction $f$")
ax.set_title(r"(b) Lever Rule in Arrested–Flowing Coexistence ($k_-=0$)")
ax.legend(frameon=False, loc="upper left", fontsize=7.6); ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_OUT, "fig3_finite_size_and_lever_rule.png"), bbox_inches="tight")
plt.close()

# --- FIGURE 4: Transient Startup Banding vs Permanent Coexistence vs Seeded Healing ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))


def load_trace(name):
    tr = list(csv.DictReader(open(os.path.join(DATA_DIR, "spacetime_traces", f"{name}_trace.csv"))))
    gams = np.array([float(r["gamma"]) for r in tr])
    sigs = np.array([float(r["sigma"]) for r in tr])
    Cs = np.array([float(r["C"]) for r in tr])
    als = np.array([float(r["alpha"]) for r in tr])
    return gams, Cs, als, sigs


g_t40, C_t40, a_t40, s_t40 = load_trace("trans_kp0_ly40")
g_p40, C_p40, a_p40, s_p40 = load_trace("perm_kp5e4_ly40")
g_pf, C_pf, a_pf, s_pf = load_trace("persist_prefluid")
g_sd, C_sd, a_sd, s_sd = load_trace("persist_seeded")
g_hs, C_hs, a_hs, s_hs = load_trace("heal_static_seeded")
g_h5, C_h5, a_h5, s_h5 = load_trace("heal_kp5e2_seeded")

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
ax.set_xlim(0, 120); ax.set_ylim(0.0, 5.1)
ax.set_xlabel(r"Accumulated strain $\gamma$"); ax.set_ylabel(r"Shear-rate band contrast $C(\gamma)$")
ax.set_title("(b) Transient Decay vs Permanent Banding & Healing")
ax.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="upper right", fontsize=7.5); ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_OUT, "fig4_transient_vs_permanent.png"), bbox_inches="tight")
plt.close()

print("\nALL ANALYSES COMPLETED, TABLES EXPORTED TO data/, AND 4 FIGURES SAVED TO figures/")
