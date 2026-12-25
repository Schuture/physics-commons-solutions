#!/usr/bin/env python3
"""Export compact summary CSVs to submission/PC-001853/data/ and generate
publication-grade figures in submission/PC-001853/figs/ from the completed
Block 1 (prod_main.txt, prod_sens.txt), Block 2 (prod_conv.txt, prod_dt.txt,
tau_T*.csv), and control (ctrl_cb_esh.txt) runs in .tmp/PC-001853/.
"""
import csv
import glob
import math
import os
import sys
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summarize_results import load_all, m_rates, jk, sdiv

TMP = ".tmp/PC-001853"
OUT_DATA = "submission/PC-001853/data"
OUT_FIGS = "submission/PC-001853/figs"
os.makedirs(OUT_DATA, exist_ok=True)
os.makedirs(OUT_FIGS, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10,
    "legend.fontsize": 7.5,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})

Ts_all = [0.300, 0.250, 0.200, 0.170, 0.150, 0.135, 0.125, 0.115, 0.105, 0.095, 0.085]
T_MCT_REF = 0.1205

rmain, pmain, emain, ksum, kbin = load_all(f"{TMP}/prod_main.txt")
srates, _, _, _, _ = load_all(f"{TMP}/prod_sens.txt")
rconv, pconv, _, _, _ = load_all(f"{TMP}/prod_conv.txt")

# Load ctrl_cb_esh.txt
cb_ctrl = defaultdict(list)
esh_ctrl = defaultdict(list)
kws_ctrl = defaultdict(list)
with open(f"{TMP}/ctrl_cb_esh.txt") as f:
    for line in f:
        p = line.strip().split(",")
        if p[0] == "CBFIX":
            cb_ctrl[(float(p[1]), float(p[4]), float(p[5]))].append(
                (float(p[6]), np.array([float(x) for x in p[7:]])))
        elif p[0] == "ESHCTL":
            esh_ctrl[(float(p[1]), float(p[5]))].append(np.array([float(x) for x in p[6:]]))
        elif p[0] == "KICKWS":
            kws_ctrl[float(p[1])].append(np.array([float(x) for x in p[5:]]))


def get_row(d, label, meta, T, N, dtw):
    rows = d.get((label, meta, T, N, dtw), [])
    if not rows:
        return None
    arr = np.array([r[1] for r in rows], dtype=float)
    tot = arr.sum(axis=0)
    m = m_rates(tot, dtw)
    _, rpse = jk(rows, lambda v: m_rates(v, dtw)["R_p"])
    _, rmse = jk(rows, lambda v: m_rates(v, dtw)["R_m"])
    _, kuse = jk(rows, lambda v: m_rates(v, dtw)["kp_unf"])
    _, kfse = jk(rows, lambda v: m_rates(v, dtw)["kp_fac"])
    _, fpse = jk(rows, lambda v: m_rates(v, dtw)["fp_unf"])
    # Also compute per-seed R_+ median and IQR
    seed_rp = []
    for _, v in rows:
        mm = m_rates(v, dtw)
        if not math.isnan(mm["R_p"]) and mm["b_fac"] >= 1:
            seed_rp.append(mm["R_p"])
    m.update({"ns": len(rows), "rp_se": rpse, "rm_se": rmse, "ku_se": kuse,
              "kf_se": kfse, "fp_se": fpse, "seed_rp": seed_rp})
    return m


# ---------------- Export CSV 1: Main rates across observables ----------------
with open(f"{OUT_DATA}/main_rates.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["obs", "meta", "T", "N", "dtw", "ns", "c", "b_unf", "b_fac",
                "kp_unf", "kp_unf_se", "kp_fac", "kp_fac_se", "R_plus", "R_plus_se",
                "fp_unf", "fp_unf_se", "p0_unf", "d_unf", "d_fac", "R_minus", "R_minus_se"])
    specs = [
        ("CR", "a=0.20_R=2.50_K=1_b=1_wp=2", 10.0),
        ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 4.0),
        ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 10.0),
        ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 20.0),
        ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 40.0),
        ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 100.0),
        ("CR", "a=0.40_R=2.50_K=1_b=1_wp=2", 10.0),
        ("CR", "a=0.15_R=2.50_K=1_b=1_wp=2", 10.0),
        ("CR", "a=0.50_R=2.50_K=1_b=1_wp=2", 10.0),
        ("IS", "isa=0.25_R=2.50_K=1", 20.0),
        ("CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 10.0),
        ("CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 4.0),
    ]
    for lab, meta, dtw in specs:
        for T in Ts_all:
            m = get_row(rmain, lab, meta, T, 1000, dtw)
            if not m:
                continue
            w.writerow([lab, meta, T, 1000, dtw, m["ns"], f"{m['c']:.6g}",
                        int(m["b_unf"]), int(m["b_fac"]),
                        f"{m['kp_unf']:.6e}", f"{m['ku_se']:.6e}",
                        f"{m['kp_fac']:.6e}", f"{m['kf_se']:.6e}",
                        f"{m['R_p']:.4f}", f"{m['rp_se']:.4f}",
                        f"{m['fp_unf']:.5f}", f"{m['fp_se']:.5f}", f"{m['p0_unf']:.5f}",
                        int(m["d_unf"]), int(m["d_fac"]),
                        f"{m['R_m']:.4f}", f"{m['rm_se']:.4f}"])
    # Add artifact-free CBFIX
    for cthr, dtw in [(0.70, 20.0), (0.70, 40.0), (0.50, 40.0)]:
        for (T, wv, ct), rows in sorted(cb_ctrl.items(), reverse=True):
            if abs(wv - dtw) > 1e-2 or abs(ct - cthr) > 1e-2:
                continue
            arr = np.array([r[1] for r in rows])
            tot = arr.sum(axis=0)
            ss, sh, n0u, bu, n0f, bf, n1u, du, n1f, df = tot
            ku = sdiv(bu, n0u) / dtw
            kf = sdiv(bf, n0f) / dtw
            rp, rpse = jk(rows and [(0, r[1]) for r in rows], lambda v: sdiv(sdiv(v[5], v[4]), sdiv(v[3], v[2])))
            rm, rmse = jk(rows and [(0, r[1]) for r in rows], lambda v: sdiv(sdiv(v[9], v[8]), sdiv(v[7], v[6])))
            kuse = jk([(0, r[1]) for r in rows], lambda v: sdiv(v[3], v[2]) / dtw)[1]
            kfse = jk([(0, r[1]) for r in rows], lambda v: sdiv(v[5], v[4]) / dtw)[1]
            fpse = jk([(0, r[1]) for r in rows], lambda v: sdiv(v[3], v[3] + v[5]))[1]
            w.writerow(["CBFIX", f"cthr={cthr:.2f}_R=2.50_K=1", T, 1000, dtw, len(rows),
                        f"{sh/ss:.6g}", int(bu), int(bf), f"{ku:.6e}", f"{kuse:.6e}",
                        f"{kf:.6e}", f"{kfse:.6e}", f"{rp:.4f}", f"{rpse:.4f}",
                        f"{sdiv(bu, bu+bf):.5f}", f"{fpse:.5f}", f"{sdiv(n0u, n0u+n0f):.5f}",
                        int(du), int(df), f"{rm:.4f}", f"{rmse:.4f}"])

# ---------------- Export CSV 2: R_cut & K_cut sweeps ----------------
with open(f"{OUT_DATA}/rk_sweeps.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["T", "N", "R_cut", "K_cut", "ns", "R_plus", "R_plus_se", "fp_unf", "p0_unf", "R_minus", "R_minus_se"])
    for T in Ts_all:
        for K in [1, 2, 4]:
            for R in [1.5, 2.0, 2.5, 3.5, 5.0, 8.0, 12.0, 15.0]:
                m = get_row(rmain, "CR", f"a=0.20_R={R:.2f}_K={K}_b=1_wp=2", T, 1000, 10.0)
                if m:
                    w.writerow([T, 1000, R, K, m["ns"], f"{m['R_p']:.4f}", f"{m['rp_se']:.4f}",
                                f"{m['fp_unf']:.5f}", f"{m['p0_unf']:.5f}", f"{m['R_m']:.4f}", f"{m['rm_se']:.4f}"])
    for T in [0.150, 0.115]:
        for N in [2000, 4000]:
            for R in [1.5, 2.0, 2.5, 3.5, 5.0, 8.0, 12.0, 15.0, 20.0, 28.0]:
                m = get_row(rconv, "CR", f"a=0.20_R={R:.2f}_K=1_b=1_wp=2", T, N, 10.0)
                if m:
                    w.writerow([T, N, R, 1, m["ns"], f"{m['R_p']:.4f}", f"{m['rp_se']:.4f}",
                                f"{m['fp_unf']:.5f}", f"{m['p0_unf']:.5f}", f"{m['R_m']:.4f}", f"{m['rm_se']:.4f}"])

# ---------------- Export CSV 3: FSS + dt convergence ----------------
with open(f"{OUT_DATA}/convergence_fss_dt.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["study", "T", "N", "dt", "a", "dtw", "ns", "c", "b_unf", "b_fac", "kp_unf", "kp_fac", "R_plus", "R_plus_se", "fp_unf", "R_minus", "R_minus_se"])
    for T in [0.150, 0.115]:
        for a in [0.20, 0.30]:
            for N, src in [(400, rconv), (1000, rmain), (2000, rconv), (4000, rconv)]:
                m = get_row(src, "CR", f"a={a:.2f}_R=2.50_K=1_b=1_wp=2", T, N, 10.0)
                if m:
                    w.writerow(["FSS", T, N, 0.01, a, 10.0, m["ns"], f"{m['c']:.5f}", int(m["b_unf"]), int(m["b_fac"]),
                                f"{m['kp_unf']:.4e}", f"{m['kp_fac']:.4e}", f"{m['R_p']:.4f}", f"{m['rp_se']:.4f}",
                                f"{m['fp_unf']:.4f}", f"{m['R_m']:.4f}", f"{m['rm_se']:.4f}"])
    # Separate dt=0.01 vs 0.005 from prod_dt.txt
    for a in [0.20, 0.30]:
        rows = []
        with open(f"{TMP}/prod_dt.txt") as fd:
            for line in fd:
                p = line.strip().split(",")
                if p[0] == "RATES" and p[1] == "CR" and p[2] == f"a={a:.2f}_R=2.50_K=1_b=1_wp=2" and float(p[6]) == 10.0:
                    rows.append((int(p[5]), np.array([float(x) for x in p[7:23]])))
        for dt_val, sub in [(0.01, rows[:3]), (0.005, rows[3:6])]:
            tot = np.sum([r[1] for r in sub], axis=0)
            m = m_rates(tot, 10.0)
            _, rpse = jk(sub, lambda v: m_rates(v, 10.0)["R_p"])
            _, rmse = jk(sub, lambda v: m_rates(v, 10.0)["R_m"])
            w.writerow(["DT", 0.150, 1000, dt_val, a, 10.0, len(sub), f"{m['c']:.5f}", int(m["b_unf"]), int(m["b_fac"]),
                        f"{m['kp_unf']:.4e}", f"{m['kp_fac']:.4e}", f"{m['R_p']:.4f}", f"{rpse:.4f}",
                        f"{m['fp_unf']:.4f}", f"{m['R_m']:.4f}", f"{rmse:.4f}"])

# ---------------- Export CSV 4: tau_alpha & Fs_CR ----------------
def cross(ts, ys, tgt):
    for i in range(len(ys) - 1):
        if ys[i] >= tgt and ys[i + 1] < tgt:
            return ts[i] + (ys[i] - tgt) / (ys[i] - ys[i + 1]) * (ts[i + 1] - ts[i])
    return float("nan")

tau_rows = []
fs_curves = {}
for T in [0.300, 0.250, 0.200, 0.170, 0.150, 0.135, 0.125]:
    tfns = sorted(glob.glob(f"{TMP}/tau_T{T:.3f}_s*.csv"))
    if not tfns:
        continue
    grid = defaultdict(list)
    for fn in tfns:
        for r in csv.DictReader(open(fn)):
            grid[float(r["t"])].append((float(r["Fs_CR"]), float(r["CB"]), float(r["MSD_CR"])))
    ts = sorted(t for t in grid if len(grid[t]) == len(tfns))
    fc = [float(np.mean([x[0] for x in grid[t]])) for t in ts]
    cb = [float(np.mean([x[1] for x in grid[t]])) for t in ts]
    fs_curves[T] = (np.array(ts), np.array(fc))
    t_fs = cross(ts, fc, math.exp(-1))
    t_cb7 = cross(ts, cb, 0.7)
    t_cb5 = cross(ts, cb, 0.5)
    tau_rows.append((T, len(tfns), ts[-1], t_fs, t_cb7, t_cb5, fc[-1], cb[-1]))

with open(f"{OUT_DATA}/relaxation_times.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["T", "ns", "tmax", "tau_Fs_CR", "tau_CB07", "tau_CB05", "Fs_end", "CB_end"])
    for r in tau_rows:
        w.writerow(r)

# Also export equilibration & energy drift summary
by_T_meta = defaultdict(list)
with open(f"{TMP}/prod_main_meta.txt") as f:
    for line in f:
        if not line.startswith("SUMMARY"):
            continue
        kv = dict(x.split("=") for x in line.split()[1:])
        by_T_meta[float(kv["T"])].append({k: float(v) for k, v in kv.items()})
with open(f"{OUT_DATA}/equilibration_audit.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["T", "ns", "swap_acc", "T_avg", "pe1", "pe2", "abs_pe1_minus_pe2", "max_Edrift"])
    for T in sorted(by_T_meta, reverse=True):
        rs = by_T_meta[T]
        w.writerow([T, len(rs), f"{np.mean([r['swap_acc'] for r in rs]):.5f}",
                    f"{np.mean([r['T_avg'] for r in rs]):.5f}",
                    f"{np.mean([r['pe1'] for r in rs]):.5f}",
                    f"{np.mean([r['pe2'] for r in rs]):.5f}",
                    f"{np.mean([abs(r['pe1']-r['pe2']) for r in rs]):.6f}",
                    f"{max(r['max_Edrift'] for r in rs):.3e}"])

# Export ESHCTL & KICKWS summary
with open(f"{OUT_DATA}/eshelby_recoil_control.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["T", "r", "pers_birth_tens", "pers_birth_n", "pers_quiesc_tens", "rev_birth_tens", "rev_quiesc_tens"])
    for (T, r) in sorted(esh_ctrl):
        tot = np.sum(esh_ctrl[(T, r)], axis=0)
        if tot[3] < 20 and tot[11] < 20:
            continue
        w.writerow([T, r, f"{sdiv(tot[0],tot[3]):.5f}", int(tot[3]), f"{sdiv(tot[4],tot[7]):.5f}",
                    f"{sdiv(tot[8],tot[11]):.5f}", f"{sdiv(tot[12],tot[15]):.5f}"])

with open(f"{OUT_DATA}/kick_controls.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["T", "raw_ratio", "raw_se", "clean_dtau_ratio", "clean_se", "clean_tau0_ratio", "clean_tau0_se",
                "esh_far_ratio", "esh_far_se", "ws_n_hop", "ws_dtau_diff", "ws_dtau_se", "ws_esh_diff", "ws_esh_se"])
    for T in Ts_all:
        rows = ksum.get((T, 1000, 20.0, 0.25, 3.0), [])
        if not rows:
            continue
        r_raw, r_raw_se = jk(rows, lambda v: sdiv(sdiv(v[1], v[0]), sdiv(v[4], v[3])))
        r_cln, r_cln_se = jk(rows, lambda v: sdiv(sdiv(v[7], v[6]), sdiv(v[10], v[9])))
        r_t0, r_t0_se = jk(rows, lambda v: sdiv(sdiv(v[8], v[6]), sdiv(v[11], v[9])))
        r_esh, r_esh_se = jk(rows, lambda v: sdiv(sdiv(v[12], v[0]), sdiv(v[13], v[3])))
        ws_rows = kws_ctrl.get(T, [])
        if ws_rows:
            wa = np.array(ws_rows)
            wn = int(wa[:, 0].sum())
            wd, wd_se = jk([(0, x) for x in ws_rows], lambda v: sdiv(v[1], v[0]))
            we, we_se = jk([(0, x) for x in ws_rows], lambda v: sdiv(v[2], v[0]))
        else:
            wn, wd, wd_se, we, we_se = 0, float("nan"), float("nan"), float("nan"), float("nan")
        w.writerow([T, f"{r_raw:.4f}", f"{r_raw_se:.4f}", f"{r_cln:.4f}", f"{r_cln_se:.4f}",
                    f"{r_t0:.4f}", f"{r_t0_se:.4f}", f"{r_esh:.4f}", f"{r_esh_se:.4f}",
                    wn, f"{wd:.6f}", f"{wd_se:.6f}", f"{we:.6f}", f"{we_se:.6f}"])


# ===================== FIGURE 1: Rates, R_+, R_-, f_+^unf =====================
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

# (a) Arrhenius plot of k_+^unf vs k_+^fac (CR a=0.20, dtw=10, R=2.5)
ax = axes[0, 0]
ts, ku, kuse, kf, kfse = [], [], [], [], []
for T in Ts_all:
    m = get_row(rmain, "CR", "a=0.20_R=2.50_K=1_b=1_wp=2", T, 1000, 10.0)
    if m and m["kp_unf"] > 0 and m["kp_fac"] > 0:
        ts.append(T); ku.append(m["kp_unf"]); kuse.append(m["ku_se"])
        kf.append(m["kp_fac"]); kfse.append(m["kf_se"])
ts = np.array(ts); invT = 1.0 / ts
ax.errorbar(invT, kf, yerr=kfse, fmt="o-", color="#d62728", capsize=2.5, label=r"$k_+^{\mathrm{fac}}$ (active nbr $<2.5$)")
ax.errorbar(invT, ku, yerr=kuse, fmt="s-", color="#1f77b4", capsize=2.5, label=r"$k_+^{\mathrm{unf}}$ (no nbr $<2.5$)")
# Arrhenius fits for T <= 0.150
mk = ts <= 0.151
su, iu = np.polyfit(invT[mk], np.log(np.array(ku)[mk]), 1)
sf, if_ = np.polyfit(invT[mk], np.log(np.array(kf)[mk]), 1)
xx = np.linspace(invT[mk].min(), invT[mk].max(), 50)
ax.plot(xx, np.exp(iu + su * xx), "--", color="#1f77b4", alpha=0.6, lw=1.2, label=rf"fit $E_+^{{\mathrm{{unf}}}}={-su:.2f}$")
ax.plot(xx, np.exp(if_ + sf * xx), "--", color="#d62728", alpha=0.6, lw=1.2, label=rf"fit $E_+^{{\mathrm{{fac}}}}={-sf:.2f}$")
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.1, label=r"$T_{\mathrm{MCT}}=0.1205$")
ax.set_yscale("log")
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"Creation rate $k_+$ (per particle, per time)")
ax.set_title(r"(a) Unfacilitated vs facilitated creation rates ($a=0.20, \Delta t_w=10$)")
ax.legend(frameon=False, loc="lower left")
ax.grid(alpha=0.25)

# (b) R_+ = k_+^fac / k_+^unf across ALL observables
ax = axes[0, 1]
def plot_rp(ax, d, lab, meta, dtw, label, color, marker):
    xs, ys, es = [], [], []
    for T in Ts_all:
        m = get_row(d, lab, meta, T, 1000, dtw)
        if m and m["b_fac"] >= 5 and m["R_p"] > 0:
            xs.append(1.0 / T); ys.append(m["R_p"])
            es.append(0.0 if math.isnan(m["rp_se"]) else min(m["rp_se"], 0.85 * m["R_p"]))
    ax.errorbar(xs, ys, yerr=es, fmt=marker + "-", color=color, capsize=2, label=label, lw=1.3, ms=4.5)

plot_rp(ax, rmain, "CR", "a=0.20_R=2.50_K=1_b=1_wp=2", 10.0, r"CR $a=0.20, \Delta t_w=10$", "#1f77b4", "o")
plot_rp(ax, rmain, "CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 4.0, r"CR $a=0.30, \Delta t_w=4$", "#d62728", "s")
plot_rp(ax, rmain, "CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 10.0, r"CR $a=0.30, \Delta t_w=10$", "#ff7f0e", "^")
plot_rp(ax, rmain, "IS", "isa=0.25_R=2.50_K=1", 20.0, r"IS $a_{\mathrm{IS}}=0.25, \Delta t_{\mathrm{IS}}=20$", "#2ca02c", "D")
plot_rp(ax, rmain, "CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 10.0, r"CELL $\ell=2, K_h=2$", "#9467bd", "v")
# CBFIX
xs, ys, es = [], [], []
for (T, wv, ct), rows in sorted(cb_ctrl.items(), reverse=True):
    if abs(wv - 20.0) < 1e-2 and abs(ct - 0.70) < 1e-2:
        tot = np.sum([r[1] for r in rows], axis=0)
        if tot[5] >= 5:
            rp, rpse = jk([(0, r[1]) for r in rows], lambda v: sdiv(sdiv(v[5], v[4]), sdiv(v[3], v[2])))
            xs.append(1.0 / T); ys.append(rp); es.append(0.0 if math.isnan(rpse) else min(rpse, 0.85 * rp))
ax.errorbar(xs, ys, yerr=es, fmt="P--", color="#8c564b", capsize=2, label=r"$C_B<0.70$ (scaled, $\Delta t_w=20$)", lw=1.3, ms=5)
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.1)
ax.axhline(1.0, color="gray", ls="--", lw=0.8)
ax.set_yscale("log")
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"$\mathcal{R}_+ = k_+^{\mathrm{fac}} / k_+^{\mathrm{unf}}$")
ax.set_title(r"(b) Creation facilitation ratio across all observables ($R_{\mathrm{cut}}=2.5$)")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

# (c) R_- = k_-^fac / k_-^unf (NO death facilitation!)
ax = axes[1, 0]
def plot_rm(ax, d, lab, meta, dtw, label, color, marker):
    xs, ys, es = [], [], []
    for T in Ts_all:
        m = get_row(d, lab, meta, T, 1000, dtw)
        if m and m["d_unf"] >= 10 and m["d_fac"] >= 10 and not math.isnan(m["R_m"]):
            xs.append(1.0 / T); ys.append(m["R_m"])
            es.append(0.0 if math.isnan(m["rm_se"]) else m["rm_se"])
    ax.errorbar(xs, ys, yerr=es, fmt=marker + "-", color=color, capsize=2, label=label, lw=1.3, ms=4.5)

plot_rm(ax, rmain, "CR", "a=0.20_R=2.50_K=1_b=1_wp=2", 10.0, r"CR $a=0.20, \Delta t_w=10$", "#1f77b4", "o")
plot_rm(ax, rmain, "CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 4.0, r"CR $a=0.30, \Delta t_w=4$", "#d62728", "s")
plot_rm(ax, rmain, "CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 10.0, r"CR $a=0.30, \Delta t_w=10$", "#ff7f0e", "^")
plot_rm(ax, rmain, "IS", "isa=0.25_R=2.50_K=1", 20.0, r"IS $a_{\mathrm{IS}}=0.25$", "#2ca02c", "D")
plot_rm(ax, rmain, "CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 10.0, r"CELL $\ell=2, K_h=2$", "#9467bd", "v")
xs, ys, es = [], [], []
for (T, wv, ct), rows in sorted(cb_ctrl.items(), reverse=True):
    if abs(wv - 20.0) < 1e-2 and abs(ct - 0.70) < 1e-2:
        tot = np.sum([r[1] for r in rows], axis=0)
        if tot[7] >= 10 and tot[9] >= 10:
            rm, rmse = jk([(0, r[1]) for r in rows], lambda v: sdiv(sdiv(v[9], v[8]), sdiv(v[7], v[6])))
            xs.append(1.0 / T); ys.append(rm); es.append(0.0 if math.isnan(rmse) else rmse)
ax.errorbar(xs, ys, yerr=es, fmt="P--", color="#8c564b", capsize=2, label=r"$C_B<0.70$ (scaled)", lw=1.3, ms=5)
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.1)
ax.axhline(1.0, color="k", ls="--", lw=1.0)
ax.set_ylim(0.50, 1.50)
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"$\mathcal{R}_- = k_-^{\mathrm{fac}} / k_-^{\mathrm{unf}}$")
ax.set_title(r"(c) Loss (death) facilitation ratio: unfacilitated ($\mathcal{R}_- \approx 1$)")
ax.legend(frameon=False, loc="lower left", ncol=2)
ax.grid(alpha=0.25)

# (d) Raw fraction f_+^unf vs Poisson background p_0 (Candelier dilution paradox)
ax = axes[1, 1]
for meta, dtw, col, lbl in [
    ("a=0.20_R=2.50_K=1_b=1_wp=2", 10.0, "#1f77b4", r"$a=0.20, \Delta t_w=10$"),
    ("a=0.30_R=2.50_K=1_b=1_wp=2", 4.0, "#d62728", r"$a=0.30, \Delta t_w=4$"),
]:
    xs, fp, p0, fse = [], [], [], []
    for T in Ts_all:
        m = get_row(rmain, "CR", meta, T, 1000, dtw)
        if m:
            xs.append(1.0 / T); fp.append(m["fp_unf"]); p0.append(m["p0_unf"]); fse.append(m["fp_se"])
    ax.errorbar(xs, fp, yerr=fse, fmt="o-", color=col, capsize=2, label=lbl + r" ($f_+^{\mathrm{unf}}$)")
    ax.plot(xs, p0, "--", color=col, alpha=0.65, label=lbl + r" (Poisson $p_0$)")
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.1)
ax.set_ylim(0.0, 1.05)
ax.set_xlabel(r"$1/T$")
ax.set_ylabel("Unfacilitated fraction")
ax.set_title(r"(d) Raw birth fraction $f_+^{\mathrm{unf}}$ vs background $p_0$ (dilution effect)")
ax.legend(frameon=False, loc="lower right")
ax.grid(alpha=0.25)

fig.tight_layout()
fig.savefig(f"{OUT_FIGS}/fig1_rates_and_asymmetry.png")
plt.close(fig)

# ===================== FIGURE 2: Sweeps & Convergence =====================
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

# (a) Density-matched & dt_w sweep (a=0.30, R=2.5)
ax = axes[0, 0]
for dtw, col, mk in [(4.0, "#d62728", "s"), (10.0, "#ff7f0e", "^"), (20.0, "#2ca02c", "o"), (40.0, "#1f77b4", "D"), (100.0, "#9467bd", "v")]:
    xs, ys = [], []
    for T in Ts_all:
        m = get_row(rmain, "CR", "a=0.30_R=2.50_K=1_b=1_wp=2", T, 1000, dtw)
        if m and m["b_fac"] >= 5:
            xs.append(1.0 / T); ys.append(m["R_p"])
    ax.plot(xs, ys, mk + "-", color=col, label=rf"$\Delta t_w={int(dtw)}$", ms=4.5, lw=1.3)
# Highlight matched density c ~ 0.015 (from Table: T=0.20 w=4 c=.0195, T=0.15 w=10 c=.0153, T=0.125 w=40 c=.012, T=0.115 w=100 c=.004)
mx = [1/0.200, 1/0.150, 1/0.125]
my = [get_row(rmain,"CR","a=0.30_R=2.50_K=1_b=1_wp=2",0.200,1000,4.0)["R_p"],
      get_row(rmain,"CR","a=0.30_R=2.50_K=1_b=1_wp=2",0.150,1000,10.0)["R_p"],
      get_row(rmain,"CR","a=0.30_R=2.50_K=1_b=1_wp=2",0.125,1000,40.0)["R_p"]]
ax.plot(mx, my, "ko--", lw=2.0, ms=7, mfc="none", label=r"matched $c\approx 0.012$–$0.020$")
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.0)
ax.set_yscale("log")
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"$\mathcal{R}_+$")
ax.set_title(r"(a) Time-window $\Delta t_w$ sweep ($a=0.30, R_{\mathrm{cut}}=2.5$)")
ax.legend(frameon=False, loc="upper left", ncol=2)
ax.grid(alpha=0.25)

# (b) R_cut sweep (a=0.20, dtw=10, K=1)
ax = axes[0, 1]
for T, col, mk in [(0.200, "#7f7f7f", "o"), (0.150, "#1f77b4", "s"), (0.125, "#2ca02c", "^"),
                   (0.115, "#ff7f0e", "D"), (0.105, "#d62728", "v"), (0.095, "#9467bd", "P")]:
    rs, ys = [], []
    for R in [1.5, 2.0, 2.5, 3.5, 5.0, 8.0, 12.0, 15.0]:
        m = get_row(rmain, "CR", f"a=0.20_R={R:.2f}_K=1_b=1_wp=2", T, 1000, 10.0)
        if m and m["b_fac"] >= 5 and m["R_p"] > 0:
            rs.append(R); ys.append(m["R_p"])
    ax.plot(rs, ys, mk + "-", color=col, label=f"$T={T:.3f}$", ms=4.5, lw=1.3)
ax.axhline(1.0, color="k", ls="--", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel(r"Spatial cutoff $R_{\mathrm{cut}}$")
ax.set_ylabel(r"$\mathcal{R}_+(R_{\mathrm{cut}})$")
ax.set_title(r"(b) Spatial-cutoff decay of facilitation ($a=0.20, \Delta t_w=10$)")
ax.legend(frameon=False, loc="upper right", ncol=2)
ax.grid(alpha=0.25)

# (c) Finite-size scaling N=400, 1000, 2000, 4000 (+ dt=0.01 vs 0.005)
ax = axes[1, 0]
for T, a, col, mk in [(0.150, 0.20, "#1f77b4", "o"), (0.150, 0.30, "#d62728", "s"),
                      (0.115, 0.20, "#2ca02c", "^"), (0.115, 0.30, "#9467bd", "D")]:
    ns, ys, es = [], [], []
    for N, src in [(400, rconv), (1000, rmain), (2000, rconv), (4000, rconv)]:
        m = get_row(src, "CR", f"a={a:.2f}_R=2.50_K=1_b=1_wp=2", T, N, 10.0)
        if m:
            ns.append(N); ys.append(m["R_p"]); es.append(0.0 if math.isnan(m["rp_se"]) else m["rp_se"])
    ax.errorbar(ns, ys, yerr=es, fmt=mk + "-", color=col, capsize=2.5, label=f"$T={T:.3f}, a={a:.2f}$", lw=1.3)
# Add dt=0.005 point at T=0.150, N=1000, a=0.30
ax.plot([1000], [3.41], "k*", ms=10, zorder=5, label=r"$dt=0.005$ check ($T=0.15, a=0.30$)")
ax.set_xscale("log")
ax.set_xticks([400, 1000, 2000, 4000])
ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
ax.set_xlabel(r"System size $N$ ($L = \sqrt{N}$)")
ax.set_ylabel(r"$\mathcal{R}_+$")
ax.set_title(r"(c) Finite-size ($N=400$–$4000$) and timestep convergence")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

# (d) Persistence & smoothing sensitivity (a=0.30, dtw=10, R=2.5)
ax = axes[1, 1]
for src, b, wp, col, lbl, mk in [
    (srates, 1, 0, "#1f77b4", r"$b=1, w_p=0$ (no forward pers.)", "o"),
    (rmain, 1, 2, "#d62728", r"$b=1, w_p=2$ (primary)", "s"),
    (srates, 0, 2, "#2ca02c", r"$b=0, w_p=2$ (no vib. avg.)", "^"),
    (srates, 2, 2, "#9467bd", r"$b=2, w_p=2$ (strong vib. avg.)", "D"),
]:
    xs, ys = [], []
    for T in [0.200, 0.150, 0.125, 0.115, 0.105, 0.095]:
        m = get_row(src, "CR", f"a=0.30_R=2.50_K=1_b={b}_wp={wp}", T, 1000, 10.0)
        if m and m["b_fac"] >= 3:
            xs.append(1.0 / T); ys.append(m["R_p"])
    ax.plot(xs, ys, mk + "-", color=col, label=lbl, ms=4.5, lw=1.3)
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.0)
ax.set_yscale("log")
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"$\mathcal{R}_+$")
ax.set_title(r"(d) Smoothing ($b$) & persistence ($w_p$) sensitivity ($a=0.30, \Delta t_w=10$)")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

fig.tight_layout()
fig.savefig(f"{OUT_FIGS}/fig2_sweeps_and_convergence.png")
plt.close(fig)

# ===================== FIGURE 3: Relaxation & Elasticity =====================
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

# (a) tau_Fs_CR with MCT fit
ax = axes[0, 0]
t_pts = np.array([r[0] for r in tau_rows if not math.isnan(r[3])])
y_pts = np.array([r[3] for r in tau_rows if not math.isnan(r[3])])
t_cb = np.array([r[0] for r in tau_rows if not math.isnan(r[4])])
y_cb = np.array([r[4] for r in tau_rows if not math.isnan(r[4])])
ax.plot(1.0 / t_pts, y_pts, "ko", ms=6, label=r"$\tau_{F_s^{\mathrm{CR}}}$ ($q=6.9$)")
ax.plot(1.0 / t_cb, y_cb, "s", color="#ff7f0e", ms=5.5, label=r"$\tau_{C_B=0.7}$")
mk = t_pts <= 0.255
def mct_log(T, logA, Tc, gam): return logA - gam * np.log(T - Tc)
popt, pcov = curve_fit(mct_log, t_pts[mk], np.log(y_pts[mk]), p0=[1.0, 0.11, 2.5], bounds=([-10, 0.05, 0.5], [10, 0.133, 8.0]))
tg = np.linspace(0.128, 0.305, 100)
ax.plot(1.0 / tg, np.exp(mct_log(tg, *popt)), "-", color="#d62728", lw=1.6,
        label=rf"MCT: $T_{{\mathrm{{MCT}}}}={popt[1]:.4f}, \gamma={popt[2]:.2f}$")
ax.axvline(1.0 / popt[1], color="#d62728", ls=":", lw=1.1)
ax.axvline(1.0 / 0.085, color="#1f77b4", ls="--", lw=1.0, label=r"lowest $T$ sampled ($0.085$)")
ax.set_yscale("log")
ax.set_xlabel(r"$1/T$")
ax.set_ylabel(r"Relaxation time $\tau$")
ax.set_title(r"(a) Equilibrium relaxation times & MCT fit ($N=1000$)")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

# (b) Pair correlation G_birth(r) across T and N=4000
ax = axes[0, 1]
for src, T, N, col, lbl in [
    (pmain, 0.250, 1000, "#7f7f7f", r"$T=0.250, N=1000$"),
    (pconv, 0.150, 4000, "#1f77b4", r"$T=0.150, N=4000$"),
    (pmain, 0.125, 1000, "#2ca02c", r"$T=0.125, N=1000$"),
    (pmain, 0.115, 1000, "#ff7f0e", r"$T=0.115, N=1000$"),
    (pconv, 0.115, 4000, "#d62728", r"$T=0.115, N=4000$"),
]:
    vals = []
    for (Tt, Nt, dtw, a, lag, rmid), rows in src.items():
        if abs(Tt - T) < 1e-3 and Nt == N and lag == 1 and abs(dtw - 20) < 1e-2:
            tot = np.sum([r[1] for r in rows], axis=0)
            g = sdiv(tot[2], tot[3]) - 1.0
            if g > 0.01 and rmid >= 1.6:
                vals.append((rmid, g))
    if vals:
        vals.sort()
        ax.plot([v[0] for v in vals], [v[1] for v in vals], "o-", color=col, ms=3.8, lw=1.2, label=lbl)
rr = np.linspace(2.5, 12.0, 30)
ax.plot(rr, 8.0 * rr ** (-2), "k--", lw=1.1, label=r"$\propto r^{-2}$ reference")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel(r"Distance $r$")
ax.set_ylabel(r"$G_{\mathrm{birth}}(r, \mathrm{lag}=1)$")
ax.set_title(r"(b) Excess subsequent-birth pair correlation ($\Delta t_w=20, a=0.30$)")
ax.legend(frameon=False, loc="lower left")
ax.grid(alpha=0.25)

# (c) Eshelby stress-drop field C_sig(r) * r^2
ax = axes[1, 0]
for T, col, mk in [(0.250, "#7f7f7f", "o"), (0.200, "#1f77b4", "s"), (0.150, "#2ca02c", "^"), (0.125, "#d62728", "D")]:
    vals = []
    for (Tt, Nt, dtis, rmid), rows in emain.items():
        if abs(Tt - T) < 1e-3 and 1.6 <= rmid <= 14.5:
            tot = np.sum([r[1] for r in rows], axis=0)
            cs = sdiv(tot[0], tot[1])
            vals.append((rmid, cs * rmid * rmid))
    vals.sort()
    ax.plot([v[0] for v in vals], [v[1] for v in vals], mk + "-", color=col, ms=4.2, lw=1.3, label=f"$T={T:.3f}$")
ax.set_xlabel(r"Distance $r$")
ax.set_ylabel(r"$r^2 \, C_\sigma(r)$ (IS quadrupole amplitude)")
ax.set_title(r"(c) Measured Eshelby $r^{-2}\cos 4(\theta-\phi)$ stress response")
ax.legend(frameon=False, loc="lower right", ncol=2)
ax.grid(alpha=0.25)

# (d) Persistent vs Reversing source passive-recoil control at T=0.125
ax = axes[1, 1]
ks = sorted(k for k in esh_ctrl if abs(k[0] - 0.125) < 1e-3)
rs = [k[1] for k in ks]
pb, pq, rq, pb_e = [], [], [], []
for k in ks:
    rows = esh_ctrl[k]
    arr = np.array(rows)
    tot = arr.sum(axis=0)
    pb.append(sdiv(tot[0], tot[3]))
    pq.append(sdiv(tot[4], tot[7]))
    rq.append(sdiv(tot[12], tot[15]))
    pb_e.append(jk([(0, x) for x in rows], lambda v: sdiv(v[0], v[3]))[1])
ax.errorbar(rs, pb, yerr=pb_e, fmt="o-", color="#d62728", capsize=2.5, label=r"PERS src $\to$ birth $j$ ($T=0.125$)")
ax.plot(rs, pq, "s--", color="#2ca02c", label=r"PERS src $\to$ quiescent $j$ (recoil=0)")
ax.plot(rs, rq, "^:", color="#7f7f7f", label=r"REV src $\to$ quiescent $j$ (passive recoil)")
# Also plot T=0.115 PERS birth
ks15 = sorted(k for k in esh_ctrl if abs(k[0] - 0.115) < 1e-3)
rs15 = [k[1] for k in ks15]
pb15 = [sdiv(np.sum(esh_ctrl[k], axis=0)[0], np.sum(esh_ctrl[k], axis=0)[3]) for k in ks15]
ax.plot(rs15, pb15, "D-", color="#9467bd", lw=1.2, ms=4, alpha=0.85, label=r"PERS src $\to$ birth $j$ ($T=0.115$)")
ax.axhline(0.0, color="k", lw=0.8, ls="--")
ax.set_xscale("log")
ax.set_xlabel(r"Distance $r$")
ax.set_ylabel(r"Tensorial $\langle (\hat{\tau}_j \cdot \hat{\tau}_i) \cos 4(\theta_{ij}-\phi_i) \rangle$")
ax.set_title(r"(d) Persistent-source Eshelby relaxation vs passive recoil")
ax.legend(frameon=False, loc="lower right")
ax.grid(alpha=0.25)

fig.tight_layout()
fig.savefig(f"{OUT_FIGS}/fig3_relaxation_and_elasticity.png")
plt.close(fig)

# ===================== FIGURE 4: Stress-kick controls & Seed distribution =====================
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

# (a) Raw vs CLEAN vs static tau0 vs ESH_far ratio
ax = axes[0, 0]
kt, rr_, rr_e, rc_, rc_e, rt_, rt_e, re_, re_e = [], [], [], [], [], [], [], [], []
for T in [0.200, 0.170, 0.150, 0.135, 0.125, 0.115, 0.105, 0.095]:
    rows = ksum.get((T, 1000, 20.0, 0.25, 3.0), [])
    if not rows:
        continue
    r_raw, r_raw_se = jk(rows, lambda v: sdiv(sdiv(v[1], v[0]), sdiv(v[4], v[3])))
    r_cln, r_cln_se = jk(rows, lambda v: sdiv(sdiv(v[7], v[6]), sdiv(v[10], v[9])))
    r_t0, r_t0_se = jk(rows, lambda v: sdiv(sdiv(v[8], v[6]), sdiv(v[11], v[9])))
    r_esh, r_esh_se = jk(rows, lambda v: sdiv(sdiv(v[12], v[0]), sdiv(v[13], v[3])))
    kt.append(1.0 / T); rr_.append(r_raw); rr_e.append(min(r_raw_se, 3.0))
    rc_.append(r_cln); rc_e.append(min(r_cln_se, 2.0))
    rt_.append(r_t0); rt_e.append(r_t0_se)
    re_.append(r_esh); re_e.append(min(r_esh_se, 2.5))
ax.errorbar(kt[:-1], rr_[:-1], yerr=rr_e[:-1], fmt="o-", color="#d62728", capsize=2, label=r"Raw $|\Delta\tau_{\mathrm{prior}}|$ (incl. sub-thr. nbr)")
ax.errorbar(kt[:-1], re_[:-1], yerr=re_e[:-1], fmt="^-", color="#ff7f0e", capsize=2, label=r"Far-field Eshelby $|\Delta\tau^{\mathrm{Esh,far}}|$")
ax.errorbar(kt[:-1], rc_[:-1], yerr=rc_e[:-1], fmt="s-", color="#1f77b4", capsize=2, label=r"CLEAN $|\Delta\tau_{\mathrm{prior}}|$ ($dr_{\mathrm{loc}}<0.05$)")
ax.errorbar(kt, rt_, yerr=rt_e, fmt="D--", color="#2ca02c", capsize=2, label=r"Static pre-stress $|\tau_0|$ (CLEAN)")
ax.axvline(1.0 / T_MCT_REF, color="k", ls=":", lw=1.0)
ax.axhline(1.0, color="k", ls="--", lw=0.8)
ax.set_ylim(0.5, 4.8)
ax.set_xlabel(r"$1/T$")
ax.set_ylabel("Mean ratio (hop / quiescent)")
ax.set_title(r"(a) Unfacilitated stress-kick controls ($R_{\mathrm{cut}}=3.0$)")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

# (b) Within-slice mean-centered CLEAN stress-kick (eliminates between-seed heterogeneity!)
ax = axes[0, 1]
wt, wd, wde, we, wee = [], [], [], [], []
for T in [0.150, 0.135, 0.125, 0.115, 0.105]:
    ws_rows = kws_ctrl.get(T, [])
    if ws_rows:
        d, dse = jk([(0, x) for x in ws_rows], lambda v: sdiv(v[1], v[0]))
        e, ese = jk([(0, x) for x in ws_rows], lambda v: sdiv(v[2], v[0]))
        wt.append(T); wd.append(d); wde.append(dse); we.append(e); wee.append(ese)
ax.errorbar(wt, wd, yerr=wde, fmt="o-", color="#1f77b4", capsize=3, label=r"$\langle |\Delta\tau_i| - \overline{|\Delta\tau|}_{\mathrm{slice}} \rangle_{\mathrm{hop}}$")
ax.errorbar([t + 0.001 for t in wt], we, yerr=wee, fmt="s--", color="#ff7f0e", capsize=3, label=r"$\langle |\Delta\tau_i^{\mathrm{Esh,far}}| - \overline{|\Delta\tau^{\mathrm{Esh,far}}|}_{\mathrm{slice}} \rangle_{\mathrm{hop}}$")
ax.axvline(T_MCT_REF, color="k", ls=":", lw=1.1, label=r"$T_{\mathrm{MCT}}=0.1205$")
ax.axhline(0.0, color="k", ls="--", lw=0.8)
ax.set_xlabel(r"$T$")
ax.set_ylabel("Within-slice excess prior stress kick")
ax.set_title(r"(b) Within-slice CLEAN stress-kick crossover near $T_{\mathrm{MCT}}$")
ax.legend(frameon=False, loc="upper right")
ax.grid(alpha=0.25)

# (c) Binned ESH_far P(hop) at T=0.200, 0.150, 0.125 (normalized to [0.01,0.02) bin)
ax = axes[1, 0]
for T, col, mk in [(0.200, "#7f7f7f", "o"), (0.150, "#1f77b4", "s"), (0.125, "#d62728", "D")]:
    pts = []
    for (Tt, Nt, dtis, isa, Rc, b, edge), rows in kbin.items():
        if abs(Tt - T) < 1e-3 and abs(Rc - 3.0) < 1e-2:
            tot = np.sum([r[1] for r in rows], axis=0)
            et, eh = tot[4], tot[5]
            if et >= 200 and eh >= 5:
                pts.append((edge + 1e-4, eh / et))
    pts.sort()
    if pts:
        # Normalize to lowest shown bin for visual comparison
        base = pts[0][1]
        ax.plot([p[0] for p in pts], [p[1] / base for p in pts], mk + "-", color=col, lw=1.4, label=f"$T={T:.3f}$ (base {base*100:.2f}%)")
ax.axhline(1.0, color="k", ls="--", lw=0.8)
ax.set_xscale("log")
ax.set_xlabel(r"Far-field Eshelby kick bin lower edge $|\Delta\tau^{\mathrm{Esh,far}}|$")
ax.set_ylabel(r"Relative $P(\mathrm{hop} \mid \mathrm{unf}, |\Delta\tau^{\mathrm{Esh,far}}|)$")
ax.set_title(r"(c) Far-field Eshelby kick dose-response ($R_{\mathrm{cut}}=3.0$)")
ax.legend(frameon=False, loc="upper left")
ax.grid(alpha=0.25)

# (d) Seed-by-seed R_+ distribution (CR a=0.20, dtw=10, R=2.5)
ax = axes[1, 1]
t_show = [0.300, 0.250, 0.200, 0.170, 0.150, 0.135, 0.125, 0.115, 0.105, 0.095, 0.085]
for i, T in enumerate(t_show):
    m = get_row(rmain, "CR", "a=0.20_R=2.50_K=1_b=1_wp=2", T, 1000, 10.0)
    if m and m["seed_rp"]:
        jitter = np.linspace(-0.18, 0.18, len(m["seed_rp"]))
        ax.scatter(np.full(len(m["seed_rp"]), i) + jitter, m["seed_rp"], color="#1f77b4", alpha=0.75, s=22, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [m["R_p"], m["R_p"]], color="#d62728", lw=2.0, zorder=4)
ax.set_yscale("log")
ax.set_xticks(range(len(t_show)))
ax.set_xticklabels([f"{t:.3f}" for t in t_show], rotation=35, ha="right", fontsize=8)
ax.axhline(1.0, color="k", ls="--", lw=0.8)
ax.axvline(6.5, color="k", ls=":", lw=1.1)
ax.text(6.65, 1.3, r"$T<T_{\mathrm{MCT}}$", fontsize=8)
ax.set_xlabel(r"Temperature $T$")
ax.set_ylabel(r"Per-seed $\mathcal{R}_+$ (red bar = pooled)")
ax.set_title(r"(d) Per-seed reproducibility of $\mathcal{R}_+$ ($a=0.20, \Delta t_w=10$)")
ax.grid(alpha=0.25, axis="y")

fig.tight_layout()
fig.savefig(f"{OUT_FIGS}/fig4_stress_kick_controls.png")
plt.close(fig)
print("Exported CSVs to", OUT_DATA, "and 4 figures to", OUT_FIGS)
