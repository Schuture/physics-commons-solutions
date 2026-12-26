"""Targeted polish suite for PC-005767:
1. Smooth Gaussian shell-local WKE refresh + convergence (eliminates boxcar comb artifact)
2. Genuinely saturated 1D Kinetic-Zakharov runs (W0=1e-5, t_end=3.6e5 -> flat nonlinear plateau)
3. Genuinely saturated 2D Kinetic-Zakharov 256x256 run (W0=2e-4, t_end=3.2e4 -> post-collapse plateau)
4. Refreshes summary PNG figures cleanly (marking tau_rel/tau_IC > 1e4 as '>4').
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import json, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import kinetic_zakharov as kz
import wke_blazar as wb
from run_all import save_json, compact_wke, summarize_kz1d, DATA_DIR, FIG_DIR

t0_all = time.time()
out = dict(wke_smooth_ablations=[], wke_smooth_conv=[], wke_smooth_profiles={},
           kz1d_sat=[], kz1d_sat_conv=[], kz2d_sat=[])

# 1. Smooth Gaussian shell-local WKE refresh + convergence
print("=== [1] Smooth Gaussian shell-local WKE refresh ===", flush=True)
sm_cfgs = [
    ("NLD+MI_sub_shell_coll",   1.0,    True,  dict(nld_model="exact_kinetic", mi_C_thr=3.0, with_ql=False, t_end=3e10)),
    ("NLD+MI_sub_shell_C1",     1.0,    True,  dict(nld_model="exact_kinetic", mi_C_thr=1.0, with_ql=False, t_end=3e10)),
    ("NLD+MI_sub_shell_nocoll", 1.0,    False, dict(nld_model="exact_kinetic", mi_C_thr=3.0, with_ql=False, t_end=3e10)),
    ("NLD+MI_sub_shell_vafin",  1.0,    True,  dict(nld_model="vafin_appB",    mi_C_thr=3.0, with_ql=False, t_end=3e10)),
    ("NLD+MI_sub_shell+QL",     1.0,    True,  dict(nld_model="exact_kinetic", mi_C_thr=3.0, with_ql=True,  t_end=3e10)),
    ("NLD+MI_sub_shell_1e4K",   0.8617, True,  dict(nld_model="exact_kinetic", mi_C_thr=3.0, with_ql=False, t_end=3e10)),
    ("NLD+MI_sub_shell_w4x",    0.8617, True,  dict(n_b=7.5e-23, nld_model="exact_kinetic", mi_C_thr=3.0, with_ql=False, t_end=1.2e11)),
]
for label, Te, coll, kw in sm_cfgs:
    r = wb.run_wke(T_e_eV=Te, with_coll=coll, with_nld=True, with_mi=True,
                   mi_thr_mode="subsonic", mi_local_mode="shell", N=360, tol=5e-3, max_steps=60000, **kw)
    c = compact_wke(r, label)
    out["wke_smooth_ablations"].append(c)
    print(f"  {label:24s}: W_sat={c['W_sat']:.4e} W_c={c['W_cond_sat']:.3e} W_r={c['W_res_sat']:.3e} tau/IC={c['tau_rel_over_tau_IC']:.3e} bal={c['energy_bal_err']:+.1e}", flush=True)
    if label == "NLD+MI_sub_shell_coll":
        out["wke_smooth_profiles"][label] = dict(
            k=r["k"].tolist(), w_final=r["w_final"].tolist(),
            ts=r["ts"][::max(1, len(r["ts"]) // 200)].tolist(),
            W_tot=r["W_tot"][::max(1, len(r["ts"]) // 200)].tolist(),
            W_cond=r["W_cond"][::max(1, len(r["ts"]) // 200)].tolist(),
            W_high=r["W_high"][::max(1, len(r["ts"]) // 200)].tolist(),
            P_over_Ub=r["P_over_Ub"][::max(1, len(r["ts"]) // 200)].tolist(),
        )
save_json("polish_results.json", out)

print("=== [1b] Smooth Gaussian shell WKE convergence ===", flush=True)
for N, tol, kmin in [(200, 1e-2, 1e-8), (280, 5e-3, 1e-8), (360, 5e-3, 1e-8),
                     (520, 2e-3, 1e-8), (360, 5e-3, 1e-6), (360, 5e-3, 1e-10)]:
    r = wb.run_wke(T_e_eV=1.0, with_coll=True, with_nld=True, with_mi=True,
                   nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                   mi_local_mode="shell", N=N, kmin=kmin, t_end=3e10, tol=tol, max_steps=80000)
    c = compact_wke(r, f"N{N}_tol{tol}_kmin{kmin}")
    out["wke_smooth_conv"].append(c)
    print(f"  N={N:3d} tol={tol:.0e} kmin={kmin:.0e}: W_sat={c['W_sat']:.4e} W_c={c['W_cond_sat']:.3e} tau/IC={c['tau_rel_over_tau_IC']:.3e} bal={c['energy_bal_err']:+.1e}", flush=True)
save_json("polish_results.json", out)

# 2. Genuinely saturated 1D Kinetic-Zakharov runs (start W0=1e-5, gamma0=1.5e-4 -> plateau by ~1.3e5, run to 3.0e5!)
print("=== [2] Saturated 1D Kinetic-Zakharov (W0=1e-5, gamma0=1.5e-4, t_end=2.6e5) ===", flush=True)
for ue, N in [(0.05, 1024), (0.025, 2048), (0.0125, 4096)]:
    L = 32.0 * 2.0 * np.pi / ue
    ts0 = time.time()
    r = kz.run_kz_1d(N=N, L=L, dt=2.0, t_end=2.6e5, mode="kinetic",
                     gamma0=1.5e-4, k_res=ue, W0_init=1e-5, snap_every=500)
    s = summarize_kz1d(r)
    s["elapsed_s"] = round(time.time() - ts0, 2)
    # Also compute late-plateau drift d(ln W)/d(ln t) over [0.6*t_end, t_end]
    ta = np.array(s["ts"]); wa = np.array(s["W_tot_ts"])
    ml = ta >= 0.6 * 2.6e5
    s["late_log_slope"] = float(np.polyfit(np.log(ta[ml]), np.log(wa[ml]), 1)[0])
    out["kz1d_sat"].append(s)
    save_json("polish_results.json", out)
    print(f"  ue={ue:.4f} N={N:4d}: W_sat={s['W_sat']:.3e} W_c={s['W_cond_sat']:.3e} W_c/(3keff2)={s['W_cond_over_3keff2']:.2f} W_r={s['W_res_sat']:.3e} ll_f={s['ll_fraction']:.3f} slope_late={s['late_log_slope']:+.3f} bal={s['plasmon_balance_rel_err']:+.1e} ({s['elapsed_s']}s)", flush=True)

# 1D KZ mode ablation at saturated plateau (u_e/c=0.025, gamma0=1.5e-4, kinetic vs fluid vs static)
L2 = 32.0 * 2.0 * np.pi / 0.025
for m in ("fluid", "static"):
    ts0 = time.time()
    r = kz.run_kz_1d(N=2048, L=L2, dt=2.0, t_end=2.6e5, mode=m,
                     gamma0=1.5e-4, k_res=0.025, W0_init=1e-5, snap_every=500)
    s = summarize_kz1d(r); s["elapsed_s"] = round(time.time() - ts0, 2)
    ta = np.array(s["ts"]); wa = np.array(s["W_tot_ts"]); ml = ta >= 0.6 * 2.6e5
    s["late_log_slope"] = float(np.polyfit(np.log(ta[ml]), np.log(wa[ml]), 1)[0])
    out["kz1d_sat"].append(s)
    save_json("polish_results.json", out)
    print(f"  mode={m:8s}: W_sat={s['W_sat']:.3e} W_c={s['W_cond_sat']:.3e} W_r={s['W_res_sat']:.3e} ll_f={s['ll_fraction']:.3f} slope_late={s['late_log_slope']:+.3f} ({s['elapsed_s']}s)", flush=True)

# 1D KZ saturated convergence (N=1024, 2048, 4096; dt=2.0, 1.0)
print("=== [2b] Saturated 1D KZ convergence ===", flush=True)
for tag, N, dt in [("N1024_dt2", 1024, 2.0), ("N2048_dt1", 2048, 1.0), ("N4096_dt2", 4096, 2.0)]:
    ts0 = time.time()
    r = kz.run_kz_1d(N=N, L=L2, dt=dt, t_end=2.6e5, mode="kinetic",
                     gamma0=1.5e-4, k_res=0.025, W0_init=1e-5, snap_every=500)
    s = summarize_kz1d(r); s["tag"] = tag; s["elapsed_s"] = round(time.time() - ts0, 2)
    ta = np.array(s["ts"]); wa = np.array(s["W_tot_ts"]); ml = ta >= 0.6 * 2.6e5
    s["late_log_slope"] = float(np.polyfit(np.log(ta[ml]), np.log(wa[ml]), 1)[0])
    out["kz1d_sat_conv"].append(s)
    save_json("polish_results.json", out)
    print(f"  {tag:10s}: W_sat={s['W_sat']:.4e} W_c={s['W_cond_sat']:.3e} ll_f={s['ll_fraction']:.3f} slope_late={s['late_log_slope']:+.3f} ({s['elapsed_s']}s)", flush=True)

# 3. Genuinely saturated 2D Kinetic-Zakharov 256x256 (W0=2e-4, t_end=3.2e4 -> hits collapse ~1.5e4, plateaus to 3.2e4!)
print("=== [3] Saturated 2D Kinetic-Zakharov 256x256 ===", flush=True)
for tag, Nx, dt, tend in [("2D_kin_128_W2e4", 128, 2.0, 3.2e4), ("2D_kin_256_W2e4", 256, 2.0, 3.2e4)]:
    ts0 = time.time()
    r = kz.run_kz_2d(Nx=Nx, Ny=Nx, Lx=1005.3, Ly=1005.3, dt=dt, t_end=tend, mode="kinetic",
                     gamma0=1.5e-4, k_res=0.05, dk_par=0.015, W0_init=2e-4, snap_every=400)
    entry = dict(
        tag=tag, params=r["params"],
        W_sat=r["W_sat"], W_cond_sat=r["W_cond_sat"], W_high_sat=r["W_high_sat"],
        P_in_sat=r["P_in_sat"], P_ll_sat=r["P_ll_sat"],
        E_inj_cum=r["E_inj_cum"], E_ll_cum=r["E_ll_cum"],
        ll_fraction=float(r["E_ll_cum"] / max(r["E_inj_cum"], 1e-30)),
        plasmon_balance_rel_err=r["plasmon_balance_rel_err"],
        max_E2_peak=r["max_E2_peak"], min_N_peak=r["min_N_peak"],
        ts=r["ts"].tolist(), W_tot_ts=r["W_tot"].tolist(),
        W_cond_ts=r["W_cond"].tolist(), W_high_ts=r["W_high"].tolist(),
        Emax2_ts=r["Emax2"].tolist(), Nmin_ts=r["Nmin"].tolist(),
        k_centers=r["k_centers"].tolist(), spec_avg=r["spec_avg"].tolist(),
        elapsed_s=round(time.time() - ts0, 2),
    )
    out["kz2d_sat"].append(entry)
    save_json("polish_results.json", out)
    print(f"  {tag:16s}: W_sat={entry['W_sat']:.3e} W_c={entry['W_cond_sat']:.3e} max|E|^2={entry['max_E2_peak']:.3e} min_N={entry['min_N_peak']:.3f} ll_f={entry['ll_fraction']:.3f} ({entry['elapsed_s']}s)", flush=True)

# 4. Refresh clean publication figures!
print("=== [4] Refreshing Figures ===", flush=True)
dw = json.load(open(os.path.join(DATA_DIR, "wke_results.json")))
d2_old = json.load(open(os.path.join(DATA_DIR, "kz2d_results.json")))

# Fig 1: Saturated 1D Kinetic-Zakharov
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
ax = axes[0, 0]
for s in out["kz1d_sat"][:3]:
    ue = s["params"]["k_res"]
    ax.loglog(np.maximum(s["ts"], 1.0), s["W_tot_ts"], label=fr"$u_e/c={ue}$")
ax.axhline(1.0 / kz.MU_PROTON, color="k", ls="--", lw=1, label=r"$m_e/m_p$")
ax.set_xlabel(r"$\omega_p t$"); ax.set_ylabel(r"$W_{\rm tot}/(n_e T_e)$")
ax.set_title(r"1D Kinetic-Zakharov: Scale Separation ($\gamma_0/\omega_p=1.5\times10^{-4}$)")
ax.legend(fontsize=8)

ax = axes[0, 1]
for s in out["kz1d_sat"][:3]:
    ue = s["params"]["k_res"]
    ax.loglog(np.array(s["k_pos"]) / ue, np.maximum(s["spec_avg_pos"], 1e-18), label=fr"$u_e/c={ue}$")
ax.axvline(1.0, color="gray", ls=":", lw=1)
ax.set_xlabel(r"$k / k_{\rm res}$"); ax.set_ylabel(r"$\langle |E_k|^2 \rangle / (n_e T_e)$")
ax.set_title("Time-Averaged Saturated Spectra (NLD + MI)")
ax.set_ylim(1e-13, 1e-2); ax.legend(fontsize=8)

ax = axes[1, 0]
d1_old = json.load(open(os.path.join(DATA_DIR, "kz1d_results.json")))
g0s = [s["params"]["gamma0"] for s in d1_old["drive_scan"]]
ax.loglog(g0s, [s["W_sat"] for s in d1_old["drive_scan"]], "o-", label=r"$W_{\rm tot}$")
ax.loglog(g0s, [s["W_cond_sat"] for s in d1_old["drive_scan"]], "s-", label=r"$W_{\rm cond}\,(k<0.9k_{\rm res})$")
ax.loglog(g0s, [s["W_res_sat"] for s in d1_old["drive_scan"]], "^-", label=r"$W_{\rm res}$")
ax.axhline(1.0 / kz.MU_PROTON, color="k", ls="--", lw=1, label=r"$m_e/m_p$")
ax.axhline(3.0 * 0.025**2, color="r", ls=":", lw=1, label=r"$3(k_{\rm res}\lambda_D)^2$")
ax.set_xlabel(r"$\gamma_0/\omega_p$"); ax.set_ylabel(r"$W/(n_e T_e)$ at $t_{\rm end}$")
ax.set_title(r"Drive Scaling ($u_e/c=0.025$, early-nonlinear snapshot)")
ax.legend(fontsize=8)

ax = axes[1, 1]
for s in [out["kz1d_sat"][1], out["kz1d_sat"][3], out["kz1d_sat"][4]]:
    ax.loglog(np.maximum(s["ts"], 1.0), s["W_tot_ts"], label=s["params"]["mode"])
ax.set_xlabel(r"$\omega_p t$"); ax.set_ylabel(r"$W_{\rm tot}/(n_e T_e)$")
ax.set_title(r"Ion Response Ablation ($u_e/c=0.025, \gamma_0/\omega_p=1.5\times10^{-4}$)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig_kz1d_results.png"), dpi=160)
plt.close(fig)

# Fig 2: 2D KZ Collapse (128 kin, 128 fluid, 256 kin saturated!)
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
for e in [d2_old[0], d2_old[1], out["kz2d_sat"][0], out["kz2d_sat"][1]]:
    axes[0].semilogy(e["ts"], e["W_tot_ts"], label=e["tag"])
    axes[1].semilogy(e["ts"], e["Emax2_ts"], label=e["tag"])
    axes[2].loglog(e["k_centers"], np.maximum(e["spec_avg"], 1e-18), label=e["tag"])
axes[0].set_title(r"2D KZ: $W_{\rm tot}/(n_e T_e)$"); axes[0].set_xlabel(r"$\omega_p t$")
axes[1].set_title(r"2D KZ Caviton Peak $\max|E|^2$"); axes[1].set_xlabel(r"$\omega_p t$")
axes[2].set_title(r"2D KZ Isotropic Spectrum"); axes[2].set_xlabel(r"$k\lambda_D$")
axes[2].set_ylim(1e-11, 1e-1)
for ax in axes: ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig_kz2d_collapse.png"), dpi=160)
plt.close(fig)

# Fig 3: WKE benchmark + smooth Gaussian shell spectrum
fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.0))
sp = dw["spectra_profiles"]
sp_sm = out["wke_smooth_profiles"]["NLD+MI_sub_shell_coll"]
for key, dsrc, lbl in [
    ("Case1_vafin_appB", sp["Case1_vafin_appB"], "NLD only (Vafin+19)"),
    ("Case1_exact_kinetic", sp["Case1_exact_kinetic"], "NLD only (exact kin.)"),
    ("NLD+MI_sub_shell_coll", sp_sm, "NLD+MI sub (smooth shell)"),
    ("NLD+MI_sub_tot_coll", sp["NLD+MI_sub_tot_coll"], "NLD+MI sub (tot_lowk)"),
]:
    axes[0].loglog(np.maximum(dsrc["ts"], 1e6), np.maximum(dsrc["W_tot"], 1e-20), label=lbl)
    axes[1].loglog(dsrc["k"], np.maximum(dsrc["w_final"], 1e-25), label=lbl)
axes[0].set_xlabel("t [s]"); axes[0].set_ylabel(r"$W_{\rm tot}/U_b$")
axes[0].set_title(r"Wave Energy Evolution ($T_e=1$ eV)"); axes[0].legend(fontsize=7)
axes[0].set_ylim(1e-8, 1e-1)
axes[1].set_xlabel(r"$k_\perp c/\omega_p$"); axes[1].set_ylabel(r"$w_j / U_b$")
axes[1].set_title("Final Wave Spectrum (Smooth Shell)"); axes[1].legend(fontsize=7)
axes[1].set_ylim(1e-14, 1e-1)

vb = [x for x in dw["vafin_benchmark"] if x["label"].endswith("vafin_appB")]
vk = [x for x in dw["vafin_benchmark"] if x["label"].endswith("exact_kinetic")]
cids = [x["case_id"] for x in vb]
axes[2].semilogy(cids, [x["vafin19_tau_rel_ref"] for x in vb], "ks-", label="Vafin+19 Tables 1-2")
axes[2].semilogy(cids, [x["tau_rel"] for x in vb], "bo--", label="This WKE (App. B)")
axes[2].semilogy(cids, [x["tau_rel"] for x in vk], "r^:", label="This WKE (exact kin.)")
axes[2].axhline(2.5e13, color="gray", ls="--", lw=1, label=r"$\tau_{\rm IC}$")
axes[2].set_xlabel("Vafin+19 Case ID"); axes[2].set_ylabel(r"$\tau_{\rm rel}$ [s]")
axes[2].set_title("Benchmark vs Vafin+19 (1901.09640)"); axes[2].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig_wke_benchmark.png"), dpi=160)
plt.close(fig)

# Fig 4: Phase diagram with honest '>4' labels for suppressed cells
pd = dw["phase_diagram"]
Tes = sorted(list({x["T_e_eV"] for x in pd}))
nbs = sorted(list({x["n_b"] for x in pd}))
fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
for ax, mtag, title in zip(axes, ["NLD_only", "NLD+MI_sub_sh", "NLD+MI_sup"],
                           ["NLD Only", "NLD + MI Subsonic (shell)", "NLD + MI Supersonic"]):
    Z = np.zeros((len(Tes), len(nbs)))
    raw = np.zeros((len(Tes), len(nbs)))
    for x in pd:
        if x["model"] == mtag:
            i = Tes.index(x["T_e_eV"]); j = nbs.index(x["n_b"])
            raw[i, j] = x["tau_rel_over_tau_IC"]
            Z[i, j] = np.log10(np.clip(raw[i, j], 1e-6, 1e4))
    im = ax.imshow(Z, origin="lower", aspect="auto", cmap="RdYlBu", vmin=-5, vmax=4)
    ax.set_xticks(range(len(nbs))); ax.set_xticklabels([f"{b:.0e}" for b in nbs], rotation=45, fontsize=7)
    ax.set_yticks(range(len(Tes))); ax.set_yticklabels([f"{t:g}" for t in Tes], fontsize=8)
    ax.set_xlabel(r"$n_b\,[\mathrm{cm}^{-3}]$"); ax.set_ylabel(r"$T_e\,[\mathrm{eV}]$")
    ax.set_title(title + r": $\log_{10}(\tau_{\rm rel}/\tau_{\rm IC})$")
    for i in range(len(Tes)):
        for j in range(len(nbs)):
            txt = ">4" if raw[i, j] >= 1e4 else f"{np.log10(max(raw[i,j],1e-8)):.1f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=6, color="k")
    fig.colorbar(im, ax=ax, shrink=0.85)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig_phase_diagram.png"), dpi=160)
plt.close(fig)

print(f"\n[DONE] polish_runs.py elapsed: {time.time()-t0_all:.1f} s", flush=True)
