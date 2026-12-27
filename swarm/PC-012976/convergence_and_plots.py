#!/usr/bin/env python3
"""
Numerical convergence suite (with finer levels beyond relied-on),
physics ablations, radiative sensitivity matrix, and publication figures
for PC-012976.
"""
import argparse, ctypes, json, math, os, sys, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelCfg, ParcelOut, load_lib, default_cfg, run_ens
from run_global_study import REGIMES, apply_inp, make_base_cfg, summarize_ens
import radiative_forcing as rf

def run_convergence(lib_path, out_path):
    lib = load_lib(lib_path)
    conv = {}
    mid_inp = [4.0, 20.0, 0.3, 1.5, 3.0] # NH storm track (28.8 L^-1)
    ttl_inp = [1.5, 2.5, 0.3, 0.5, 0.3]

    print("=== 1. DETERMINISTIC dt CONVERGENCE (const w = 20 cm/s, T=218K, P=260hPa) ===", flush=True)
    dt_det = []
    for dt in [2.0, 1.0, 0.5, 0.25, 0.125]:
        c = make_base_cfg(218.0, 26000.0, dt, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.20; c.sigma_w = 0.0; c.max_coh = 48; c.n_dbin = 12
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        out = ParcelOut()
        lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
        row = dict(dt=dt, N_hom_L=float(out.N_hom_tot*1e-3), N_het_L=float(out.N_het_tot*1e-3),
                   f_hom=float(out.f_hom_cum), tau_mean=float(out.tau_mean), r_eff_um=float(out.r_eff_mean*1e6))
        dt_det.append(row)
        print(f"  dt={dt:5.3f}s: N_hom={row['N_hom_L']:7.3f}L f_hom={row['f_hom']:.5f} tau={row['tau_mean']:.6f} reff={row['r_eff_um']:.3f}um", flush=True)
    conv["dt_det_midlat"] = dt_det

    print("=== 2. STOCHASTIC dt CONVERGENCE (KP19 sigma_w=18 cm/s, n_ens=400, midlat) ===", flush=True)
    dt_st = []
    for dt in [2.0, 1.0, 0.5, 0.25]:
        c = make_base_cfg(218.0, 26000.0, dt, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 2; c.w_bg = 0.015; c.sigma_w = 0.18; c.t_a = 150.0; c.max_coh = 48; c.n_dbin = 12
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        s = summarize_ens(run_ens(lib, c, 400, seed=9000), 400)
        row = dict(dt=dt, f_hom=s["f_hom_num_wt"], f_hom_se=s["f_hom_se"], N_tot_L=s["N_tot_L"], N_tot_se_L=s["N_tot_se_L"], tau_mean=s["tau_mean"])
        dt_st.append(row)
        print(f"  dt={dt:4.2f}s: f_hom={row['f_hom']:.4f}+/-{row['f_hom_se']:.4f} N_tot={row['N_tot_L']:.2f}+/-{row['N_tot_se_L']:.2f}L tau={row['tau_mean']:.5f}", flush=True)
    conv["dt_stoch_midlat"] = dt_st

    print("=== 3. TTL STOCHASTIC dt CONVERGENCE (KP19 sigma_w=12 cm/s, T=195K, n_ens=400) ===", flush=True)
    dt_ttl = []
    for dt in [1.0, 0.5, 0.25]:
        c = make_base_cfg(195.0, 11000.0, dt, 5400.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=7.0)
        c.Si0 = 1.05; c.w_mode = 2; c.w_bg = 0.010; c.sigma_w = 0.12; c.t_a = 135.0; c.max_coh = 48; c.n_dbin = 12
        apply_inp(c, ttl_inp, 195.0, het_mode=1)
        s = summarize_ens(run_ens(lib, c, 400, seed=9100), 400)
        row = dict(dt=dt, f_hom=s["f_hom_num_wt"], f_hom_se=s["f_hom_se"], N_tot_L=s["N_tot_L"], N_tot_se_L=s["N_tot_se_L"], tau_mean=s["tau_mean"])
        dt_ttl.append(row)
        print(f"  TTL dt={dt:4.2f}s: f_hom={row['f_hom']:.4f}+/-{row['f_hom_se']:.4f} N_tot={row['N_tot_L']:.2f}+/-{row['N_tot_se_L']:.2f}L tau={row['tau_mean']:.5f}", flush=True)
    conv["dt_stoch_ttl"] = dt_ttl

    print("=== 4. max_coh CONVERGENCE (const w=20 cm/s, dt=0.5s) ===", flush=True)
    mc_rows = []
    for mc in [16, 32, 48, 96, 192]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.20; c.sigma_w = 0.0; c.max_coh = mc; c.n_dbin = 12
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        out = ParcelOut()
        lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
        row = dict(max_coh=mc, N_hom_L=float(out.N_hom_tot*1e-3), f_hom=float(out.f_hom_cum), tau_mean=float(out.tau_mean), r_eff_um=float(out.r_eff_mean*1e6))
        mc_rows.append(row)
        print(f"  max_coh={mc:3d}: N_hom={row['N_hom_L']:7.3f}L f_hom={row['f_hom']:.5f} tau={row['tau_mean']:.6f} reff={row['r_eff_um']:.3f}um", flush=True)
    conv["max_coh"] = mc_rows

    print("=== 5. n_dbin DROPLET BIN CONVERGENCE (const w=20 cm/s, dt=0.5s) ===", flush=True)
    nd_rows = []
    for nd in [6, 12, 24, 48]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.20; c.sigma_w = 0.0; c.max_coh = 48; c.n_dbin = nd
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        out = ParcelOut()
        lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
        row = dict(n_dbin=nd, N_hom_L=float(out.N_hom_tot*1e-3), f_hom=float(out.f_hom_cum), tau_mean=float(out.tau_mean), r_eff_um=float(out.r_eff_mean*1e6))
        nd_rows.append(row)
        print(f"  n_dbin={nd:2d}: N_hom={row['N_hom_L']:7.3f}L f_hom={row['f_hom']:.5f} tau={row['tau_mean']:.6f} reff={row['r_eff_um']:.3f}um", flush=True)
    conv["n_dbin"] = nd_rows

    print("=== 6. MONTE CARLO ENSEMBLE CONVERGENCE (NH_storm nGW KP19, dt=1.0s -> incl. 2000!) ===", flush=True)
    ne_rows = []
    for ne in [100, 250, 500, 1000, 2000]:
        c = make_base_cfg(220.0, 26000.0, 1.0, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 2; c.w_bg = 0.015; c.sigma_w = 0.18; c.t_a = 150.0; c.max_coh = 48; c.n_dbin = 12
        apply_inp(c, mid_inp, 220.0, het_mode=1)
        s = summarize_ens(run_ens(lib, c, ne, seed=9200), ne)
        row = dict(n_ens=ne, f_hom=s["f_hom_num_wt"], f_hom_se=s["f_hom_se"],
                   N_tot_L=s["N_tot_L"], N_tot_se_L=s["N_tot_se_L"],
                   tau_mean=s["tau_mean"], tau_se=s["tau_se"], cirrus_occ=s["cirrus_occ"])
        ne_rows.append(row)
        print(f"  n_ens={ne:4d}: f_hom={row['f_hom']:.4f}+/-{row['f_hom_se']:.4f} N_tot={row['N_tot_L']:.1f}+/-{row['N_tot_se_L']:.1f}L tau={row['tau_mean']:.5f}+/-{row['tau_se']:.5f}", flush=True)
    conv["n_ens_nh_storm"] = ne_rows

    print("=== 7. PHYSICS ABLATIONS (eq_drop, latent_heat, r0_het, closed-parcel mass err) ===", flush=True)
    abl = {}
    for name, kw in [
        ("baseline_kinetic_LH_r0.5um", dict(eq=0, lh=1, r0=0.5e-6, dz=1000.0)),
        ("eq_droplets",                dict(eq=1, lh=1, r0=0.5e-6, dz=1000.0)),
        ("no_latent_heat",             dict(eq=0, lh=0, r0=0.5e-6, dz=1000.0)),
        ("r0_het_0.1um",               dict(eq=0, lh=1, r0=0.1e-6, dz=1000.0)),
        ("r0_het_1.0um",               dict(eq=0, lh=1, r0=1.0e-6, dz=1000.0)),
        ("closed_parcel_dz0",          dict(eq=0, lh=1, r0=0.5e-6, dz=0.0)),
    ]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=kw["dz"], use_eq_drop=kw["eq"], lat_deg=47.0)
        c.enable_lh = kw["lh"]; c.r0_het = kw["r0"]; c.w_mode = 0; c.w_bg = 0.20; c.sigma_w = 0.0
        c.max_coh = 48; c.n_dbin = 12
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        out = ParcelOut()
        lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
        abl[name] = dict(N_hom_L=float(out.N_hom_tot*1e-3), N_het_L=float(out.N_het_tot*1e-3),
                         f_hom=float(out.f_hom_cum), tau_mean=float(out.tau_mean),
                         r_eff_um=float(out.r_eff_mean*1e6), mass_err_rel=float(out.mass_err_rel))
        print(f"  {name:28s}: N_hom={abl[name]['N_hom_L']:7.3f}L f_hom={abl[name]['f_hom']:.5f} tau={abl[name]['tau_mean']:.6f} merr={abl[name]['mass_err_rel']:.2e}", flush=True)
    conv["ablations"] = abl

    with open(out_path, "w") as f:
        json.dump(conv, f, indent=2)
    print(f"Saved {out_path}", flush=True)
    return conv


def run_rt_sensitivity(study_json, out_path):
    st = json.load(open(study_json))
    b1 = st["B1_global_regimes"]
    sens = {}
    configs = [
        ("baseline",       dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("g_const_0.75",   dict(g_mode="const0.75", Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("g_const_0.85",   dict(g_mode="const0.85", Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("Ta2_0.65",       dict(g_mode="fu96",      Ta2=0.65, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("Ta2_0.85",       dict(g_mode="fu96",      Ta2=0.85, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("mu0_0.40",       dict(g_mode="fu96",      Ta2=0.75, mu0=0.40, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("mu0_0.60",       dict(g_mode="fu96",      Ta2=0.75, mu0=0.60, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("alpha_-0.08",    dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=-0.08,d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("alpha_+0.08",    dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=+0.08,d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.0)),
        ("Tbg_-5K",        dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=-5.0,gamma_scale=1.0, fc_scale=1.0)),
        ("Tbg_+5K",        dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=+5.0,gamma_scale=1.0, fc_scale=1.0)),
        ("gamma_0.7",      dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=0.7, fc_scale=1.0)),
        ("gamma_1.3",      dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.3, fc_scale=1.0)),
        ("fc_x0.75",       dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=0.75)),
        ("fc_x1.25",       dict(g_mode="fu96",      Ta2=0.75, mu0=0.50, d_al=0.00, d_Tbg=0.0, gamma_scale=1.0, fc_scale=1.25)),
    ]
    print("=== RADIATIVE KERNEL SENSITIVITY MATRIX (Method B, mW m^-2) ===", flush=True)
    for cname, kw in configs:
        vals = {}
        for gc in ["ref_EMAC", "nGW_KP19_mid"]:
            dsw = dlw = dnet = 0.0
            for reg in REGIMES:
                it = b1[gc][reg["id"]]
                si, sh = it["INP"], it["HOM"]
                S0, Tbg, al = rf.regime_radiative_props(reg["lat"], reg["ocean"])
                al = float(np.clip(al + kw["d_al"], 0.05, 0.85))
                Tbg = Tbg + kw["d_Tbg"]
                fc_i = reg["f_cir"] * kw["fc_scale"] * si["cirrus_frac"]
                fc_h = reg["f_cir"] * kw["fc_scale"] * sh["cirrus_frac"]
                swi, lwi, ni = rf.two_stream_cre(si["tau_mean"], si["r_eff_m"], fc_i, reg["T"], Tbg, S0, al,
                                                 Ta2=kw["Ta2"], mu0=kw["mu0"], g_mode=kw["g_mode"], gamma_scale=kw["gamma_scale"])
                swh, lwh, nh = rf.two_stream_cre(sh["tau_mean"], sh["r_eff_m"], fc_h, reg["T"], Tbg, S0, al,
                                                 Ta2=kw["Ta2"], mu0=kw["mu0"], g_mode=kw["g_mode"], gamma_scale=kw["gamma_scale"])
                dsw += reg["area"] * (swi - swh) * 1e3
                dlw += reg["area"] * (lwi - lwh) * 1e3
                dnet += reg["area"] * (ni - nh) * 1e3
            vals[gc] = dict(dSW=float(dsw), dLW=float(dlw), dNet=float(dnet))
        vals["delta_nGW_minus_ref"] = vals["nGW_KP19_mid"]["dNet"] - vals["ref_EMAC"]["dNet"]
        sens[cname] = vals
        print(f"  {cname:14s}: ref={vals['ref_EMAC']['dNet']:+6.1f}  nGW={vals['nGW_KP19_mid']['dNet']:+6.1f}  delta={vals['delta_nGW_minus_ref']:+6.1f} mW/m^2", flush=True)
    with open(out_path, "w") as f:
        json.dump(sens, f, indent=2)
    return sens


def make_figures(val_json, study_json, conv_json, rt_json, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    val = json.load(open(val_json))
    st  = json.load(open(study_json))
    cv  = json.load(open(conv_json))
    rts = json.load(open(rt_json))
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.28})

    # Fig 1: Validation (KL02 + Karcher 2026 + Wave stats)
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
    # (a) KL02 homogeneous scaling
    ws = np.array([1, 5, 10, 20, 50, 100])
    for row, col in zip(val["kl2002_benchmark"], ["#1f77b4","#2ca02c","#ff7f0e","#d62728"]):
        ys = [row["Ni_cm3"][str(w/100.0)] for w in ws]
        ax[0].loglog(ws, ys, "o-", color=col, label=f"{row['T']:.0f} K (slope {row['slope_0.05_0.50']:.2f})")
    ax[0].loglog(ws[1:5], 0.008 * (ws[1:5] ** 1.5), "k--", lw=1, label=r"$\propto w^{3/2}$ (KL02)")
    ax[0].set_xlabel("Updraft speed $w$ [cm s$^{-1}$]"); ax[0].set_ylabel(r"$N_i$ [cm$^{-3}$]")
    ax[0].set_title("(a) Homogeneous Freezing Scaling (KL02)"); ax[0].legend(fontsize=7.5)

    # (b) Karcher 2026 TTL benchmark
    names = ["OU30", "KP19", "FL21", "N-filt_Lap"]
    labels = ["OU30\n(Gauss)", "KP19\n(Lap. box)", "FL21\n(Lap. SDE)", "N-filt\n(Lap. LP)"]
    ours = [val["karcher2026_benchmark"][k]["mean_cm3"] for k in names]
    ours_sd = [val["karcher2026_benchmark"][k]["sd_cm3"] for k in names]
    k26_ref = [2.2, 3.1, 3.0, 2.0]  # N-filt compared to SPB 2.0
    x = np.arange(len(names))
    ax[1].bar(x - 0.18, ours, 0.35, color="#1f77b4", label="This model (mean)")
    ax[1].bar(x + 0.18, k26_ref, 0.35, color="#ff7f0e", label="Kärcher 2026 DICE (N-filt vs SPB)")
    ax[1].errorbar(x - 0.18, ours, yerr=[np.zeros(4), ours_sd], fmt="none", ecolor="k", capsize=3, lw=1)
    ax[1].set_xticks(x); ax[1].set_xticklabels(labels, fontsize=8)
    ax[1].set_ylabel(r"Mean (+SD) $N_i$ [cm$^{-3}$]")
    ax[1].set_title("(b) TTL Benchmark (192 K, 100 hPa)")
    ax[1].legend(fontsize=7.5)

    # (c) Wave ACF check
    taus = [0.5, 1.0, 2.0, 3.0]
    for nm, col, mk in [("OU30","#ff7f0e","s-"),("KP19","#1f77b4","o-"),("FL21","#d62728","^-"),("N-filt_Lap","#2ca02c","d-")]:
        kx = val["wave_stats"][nm]["ex_kurt"]
        kx = 0.0 if abs(kx) < 0.05 else kx
        ax[2].plot([0]+taus, [1.0]+val["wave_stats"][nm]["acf"], mk, color=col, label=f"{nm} (κ={kx:.1f})")
    tt = np.linspace(0, 3, 200)
    ax[2].plot(tt, np.exp(-tt), "k:", lw=1, label=r"$e^{-\tau}$")
    ax[2].set_xlabel(r"Dimensionless lag $\tau = t_l / t_a$"); ax[2].set_ylabel("Autocorrelation")
    ax[2].set_title("(c) Stochastic GW ACF & Excess Kurtosis"); ax[2].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig1_validation.png"), dpi=150); plt.close(fig)

    # Fig 2: Mechanisms (amplitude/shape, frequency ta, intermittency beta, TTL INP sweep)
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.2))
    a1 = st["A1_amp_shape"]
    cmap = {"const_weff_sig":("k","s--"),"OU30":("#ff7f0e","o-"),"KP19":("#1f77b4","o-"),
            "FL21":("#d62728","^-"),"Nfilt_Lap":("#2ca02c","d-"),"StrExp_b0.7":("#9467bd","v-"),"MarkovBurst":("#8c564b","P-")}
    for nm, (col, st_) in cmap.items():
        if nm not in a1: continue
        xs = [r["sigma_w_cms"] for r in a1[nm]]
        yf = [r["INP"]["f_hom_num_wt"] for r in a1[nm]]
        yn = [r["INP"]["N_tot_L"] for r in a1[nm]]
        ax[0,0].plot(xs, yf, st_, color=col, label=nm, ms=4.5)
        ax[0,1].semilogy(xs, np.maximum(yn, 1.0), st_, color=col, label=nm, ms=4.5)
    ax[0,0].set_xlabel(r"GW $\sigma_w$ [cm s$^{-1}$]"); ax[0,0].set_ylabel(r"$f_{\rm hom}$ (number-weighted)")
    ax[0,0].set_title("(a) Homogeneous Fraction vs GW Amplitude (215 K)"); ax[0,0].legend(fontsize=7, ncol=2)
    ax[0,1].set_xlabel(r"GW $\sigma_w$ [cm s$^{-1}$]"); ax[0,1].set_ylabel(r"Mean $N_i$ [L$^{-1}$]")
    ax[0,1].set_title(r"(b) Ice Crystal Number $N_i$ vs GW Amplitude (215 K)")

    # (c) Frequency / t_a sweep
    ta_m = st["A3_spec_interm"]["ta_midlat"]; ta_t = st["A3_spec_interm"]["ta_ttl"]
    ax[1,0].semilogx([r["t_a"] for r in ta_m], [r["INP"]["f_hom_num_wt"] for r in ta_m], "o-", color="#1f77b4", label=r"Midlat 215 K ($\sigma_w$=18 cm/s)")
    ax[1,0].semilogx([r["t_a"] for r in ta_t], [r["INP"]["f_hom_num_wt"] for r in ta_t], "s-", color="#d62728", label=r"TTL 192 K ($\sigma_w$=12 cm/s)")
    ax[1,0].set_xlabel(r"Autocorrelation time $t_a$ [s]"); ax[1,0].set_ylabel(r"$f_{\rm hom}$")
    ax[1,0].set_title("(c) Sensitivity to Wave Frequency Spectrum ($t_a$)"); ax[1,0].legend(fontsize=8)

    # (d) TTL INP concentration sweep (prefer high-stat n=1000 ttl_inp_1000.json if present)
    t1k_path = os.path.join(os.path.dirname(conv_json), "ttl_inp_1000.json")
    tis = json.load(open(t1k_path)) if os.path.exists(t1k_path) else st["A2_ttl"]["inp_sweep"]
    xs_i = [max(r["inp_total_L"], 0.05) for r in tis]
    ax[1,1].semilogx(xs_i, [r["res"]["f_hom_num_wt"] for r in tis], "o-", color="#1f77b4", label=r"$f_{\rm hom}$")
    ax2 = ax[1,1].twinx()
    ax2.semilogy(xs_i, [r["res"]["N_tot_L"] for r in tis], "s--", color="#d62728", label=r"$N_i$ [L$^{-1}$]")
    ax[1,1].set_xlabel(r"Active INP concentration [L$^{-1}$] (0 plotted at 0.05)")
    ax[1,1].set_ylabel(r"$f_{\rm hom}$", color="#1f77b4")
    ax2.set_ylabel(r"Mean $N_i$ [L$^{-1}$]", color="#d62728")
    ax[1,1].set_title(r"(d) TTL Competition (192 K, Stratéole-2 $\sigma_w$=12 cm/s)")
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig2_competition_mechanisms.png"), dpi=150); plt.close(fig)

    # Fig 3: 11 global regimes
    b1 = st["B1_global_regimes"]; b2 = st["B2_occurrence"]
    rids = [r["id"] for r in REGIMES]
    x = np.arange(len(rids))
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 8.0))
    ax[0,0].bar(x-0.18, [b1["ref_EMAC"][k]["INP"]["f_hom_num_wt"] for k in rids], 0.35, color="#aec7e8", label="EMAC-like ref")
    ax[0,0].bar(x+0.18, [b1["nGW_KP19_mid"][k]["INP"]["f_hom_num_wt"] for k in rids], 0.35, color="#1f77b4", label="+ nGW (KP19 mid)")
    ax[0,0].set_xticks(x); ax[0,0].set_xticklabels(rids, rotation=35, ha="right", fontsize=8)
    ax[0,0].set_ylabel(r"$f_{\rm hom}$"); ax[0,0].set_title("(a) Homogeneous Freezing Fraction Shift"); ax[0,0].legend(fontsize=8)

    ax[0,1].bar(x-0.18, [b1["ref_EMAC"][k]["INP"]["N_tot_L"] for k in rids], 0.35, color="#ffbb78", label="EMAC-like ref")
    ax[0,1].bar(x+0.18, [b1["nGW_KP19_mid"][k]["INP"]["N_tot_L"] for k in rids], 0.35, color="#ff7f0e", label="+ nGW (KP19 mid)")
    ax[0,1].set_yscale("log"); ax[0,1].set_xticks(x); ax[0,1].set_xticklabels(rids, rotation=35, ha="right", fontsize=8)
    ax[0,1].set_ylabel(r"Mean $N_i$ [L$^{-1}$]"); ax[0,1].set_title("(b) Cirrus Ice Number Concentration Shift"); ax[0,1].legend(fontsize=8)

    ax[1,0].bar(x-0.18, [b2[k]["ref"]["INP"]["cirrus_occ"] for k in rids], 0.35, color="#98df8a", label="EMAC-like ref (INP)")
    ax[1,0].bar(x+0.18, [b2[k]["nGW_KP19"]["INP"]["cirrus_occ"] for k in rids], 0.35, color="#2ca02c", label="+ nGW (INP)")
    ax[1,0].set_xticks(x); ax[1,0].set_xticklabels(rids, rotation=35, ha="right", fontsize=8)
    ax[1,0].set_ylabel("Cirrus occurrence prob. (4 h)"); ax[1,0].set_title(r"(c) Wave-Driven Cirrus Occurrence ($w_{\rm bg}$=0.2 cm/s)"); ax[1,0].legend(fontsize=8)

    # Regional Method A vs Method B delta
    d_ma_fh = [rf.interp_beer_erf_from_fhom(r["band"], b1["nGW_KP19_mid"][r["id"]]["INP"]["f_hom_num_wt"])
               - rf.interp_beer_erf_from_fhom(r["band"], b1["ref_EMAC"][r["id"]]["INP"]["f_hom_num_wt"]) for r in REGIMES]
    d_mb = []
    for r in REGIMES:
        S0, Tbg, al = rf.regime_radiative_props(r["lat"], r["ocean"])
        it1, it0 = b1["nGW_KP19_mid"][r["id"]], b1["ref_EMAC"][r["id"]]
        n1i = rf.two_stream_cre(it1["INP"]["tau_mean"], it1["INP"]["r_eff_m"], r["f_cir"]*it1["INP"]["cirrus_frac"], r["T"], Tbg, S0, al)[2]
        n1h = rf.two_stream_cre(it1["HOM"]["tau_mean"], it1["HOM"]["r_eff_m"], r["f_cir"]*it1["HOM"]["cirrus_frac"], r["T"], Tbg, S0, al)[2]
        n0i = rf.two_stream_cre(it0["INP"]["tau_mean"], it0["INP"]["r_eff_m"], r["f_cir"]*it0["INP"]["cirrus_frac"], r["T"], Tbg, S0, al)[2]
        n0h = rf.two_stream_cre(it0["HOM"]["tau_mean"], it0["HOM"]["r_eff_m"], r["f_cir"]*it0["HOM"]["cirrus_frac"], r["T"], Tbg, S0, al)[2]
        d_mb.append(((n1i-n1h)-(n0i-n0h))*1e3)
    ax[1,1].bar(x-0.18, d_ma_fh, 0.35, color="#1f77b4", label=r"Method A ($\Delta$ERF via $f_{\rm hom}$)")
    ax[1,1].bar(x+0.18, d_mb, 0.35, color="#d62728", label=r"Method B ($\Delta$RF two-stream)")
    ax[1,1].axhline(0, color="k", lw=0.8)
    ax[1,1].set_xticks(x); ax[1,1].set_xticklabels(rids, rotation=35, ha="right", fontsize=8)
    ax[1,1].set_ylabel(r"Local $\Delta$RF(nGW$-$ref) [mW m$^{-2}$]"); ax[1,1].set_title("(d) Change in Local INP–Cirrus Forcing"); ax[1,1].legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig3_global_regimes.png"), dpi=150); plt.close(fig)

    # Fig 4: Global ERF synthesis & Beer benchmark
    fig, ax = plt.subplots(1, 3, figsize=(14.0, 4.4))
    # (a) Method B vs Beer 2024 Fig 7
    mb = st["C1_methodB_bench"]
    ws = [1, 5, 10, 20, 50]
    ax[0].plot(ws, [mb[str(w)]["beer_net_mWm2"] for w in ws], "ko-", label="Beer 2024 Fig. 7 ERF")
    ax[0].plot(ws, [mb[str(w)]["methodB_net_mWm2"] for w in ws], "rs--", label="Method B (offline 2-stream)")
    ax[0].axhline(0, color="k", lw=0.6)
    ax[0].set_xscale("log"); ax[0].set_xlabel("Prescribed uniform $w$ [cm s$^{-1}$]")
    ax[0].set_ylabel(r"Global INP–cirrus forcing [mW m$^{-2}$]")
    ax[0].set_title("(a) Method B vs Beer 2024 Prescribed-$w$"); ax[0].legend(fontsize=7.5)

    # (b) Global forcing across all 9 configs
    rfs = st["C1_rf_summary"]
    gcs = ["ref_EMAC","nGW_KP19_lo","nGW_KP19_mid","nGW_KP19_hi","nGW_OU30_mid","nGW_Nfilt_mid","nGW_Burst_mid","nGW_KP19_noAmSu","nGW_KP19_onset"]
    xl = ["ref","KP19\nlo","KP19\nmid","KP19\nhi","OU30\nmid","N-filt\nmid","Burst\nmid","no\nAmSu","onset\nfact"]
    xx = np.arange(len(gcs))
    ax[1].bar(xx-0.25, [rfs[g]["methodA_fhom_ERF_mWm2"] for g in gcs], 0.24, color="#1f77b4", label=r"Meth A ($f_{\rm hom}$)")
    ax[1].bar(xx,      [rfs[g]["methodA_wrms_ERF_mWm2"] for g in gcs], 0.24, color="#aec7e8", label=r"Meth A ($w_{\rm rms}$)")
    ax[1].bar(xx+0.25, [rfs[g]["methodB_net_mWm2"] for g in gcs], 0.24, color="#d62728", label="Meth B (2-stream)")
    ax[1].axhline(-55, color="k", ls=":", lw=1, label="Beer 2024 F-CEN (−55)")
    ax[1].set_xticks(xx); ax[1].set_xticklabels(xl, fontsize=7.5)
    ax[1].set_ylim(-390, 78)
    ax[1].set_ylabel(r"Global INP–cirrus RF [mW m$^{-2}$]"); ax[1].set_title("(b) Global Forcing Across GW & INP Configs"); ax[1].legend(fontsize=6.5, loc="lower left", ncol=2, frameon=True, framealpha=0.95)

    # (c) Radiative kernel sensitivity delta
    rkeys = [k for k in rts.keys()]
    deltas = [rts[k]["delta_nGW_minus_ref"] for k in rkeys]
    yy = np.arange(len(rkeys))
    ax[2].barh(yy, deltas, color=["#d62728" if k=="baseline" else "#7f7f7f" for k in rkeys])
    ax[2].axvline(rts["baseline"]["delta_nGW_minus_ref"], color="#d62728", ls="--", lw=0.8)
    ax[2].set_yticks(yy); ax[2].set_yticklabels(rkeys, fontsize=7.5)
    ax[2].set_xlabel(r"Method B $\Delta$RF(nGW$-$ref) [mW m$^{-2}$]")
    ax[2].set_title("(c) Offline RT Kernel Sensitivity")
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig4_radiative_forcing.png"), dpi=150); plt.close(fig)

    # Fig 5: Active mixed het+hom convergence suite (convergence_hom.json)
    ch_path = os.path.join(os.path.dirname(conv_json), "convergence_hom.json")
    ch = json.load(open(ch_path)) if os.path.exists(ch_path) else None
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.6))
    if ch is not None:
        dd = ch["dt_det_w35"]
        ref_d = dd[-1]["N_hom_L"]
        ax[0,0].loglog([r["dt"] for r in dd[:-1]], [abs(r["N_hom_L"]-ref_d)/ref_d*100 for r in dd[:-1]], "o-", color="#1f77b4", label=r"$N_{\rm hom}$ vs $\Delta t$=0.125 s ($w$=35 cm/s)")
        ax[0,0].loglog([2.0, 0.25], [2.0, 0.25], "k--", lw=1, label=r"$O(\Delta t)$")
        ax[0,0].axvline(1.0, color="#7f7f7f", ls=":", label="relied UT (1.0 s)")
        ax[0,0].axvline(0.5, color="#2ca02c", ls=":", label="relied TTL (0.5 s)")
        ax[0,0].set_xlabel(r"$\Delta t$ [s]"); ax[0,0].set_ylabel("Rel. error [%]")
        ax[0,0].set_title(r"(a) Active Timestep Convergence ($f_{\rm hom}$=0.955)"); ax[0,0].legend(fontsize=7.2)

        mc = ch["max_coh_w35"]
        ax[0,1].plot([r["max_coh"] for r in mc], [r["N_hom_L"] for r in mc], "o-", color="#2ca02c")
        ax[0,1].axvline(160, color="k", ls=":", label="relied (160)")
        ax[0,1].set_xlabel(r"Fixed log-radius bins $N_R$ (per origin)")
        ax[0,1].set_ylabel(r"$N_{\rm hom}$ [L$^{-1}$]")
        y_m = [r["N_hom_L"] for r in mc]
        ax[0,1].set_ylim(min(y_m)*0.99, max(y_m)*1.01)
        ax[0,1].set_title("(b) Moving-Center Bin Resolution Convergence"); ax[0,1].legend(fontsize=8)

        nd = ch["n_dbin_w35"]
        ax[1,0].plot([r["n_dbin"] for r in nd], [r["N_hom_L"] for r in nd], "s-", color="#ff7f0e")
        ax[1,0].axvline(12, color="k", ls=":", label="relied (12)")
        ax[1,0].set_xlabel("n_dbin"); ax[1,0].set_ylabel(r"$N_{\rm hom}$ [L$^{-1}$]")
        y_d = [r["N_hom_L"] for r in nd]
        ax[1,0].set_ylim(min(y_d)*0.99, max(y_d)*1.01)
        ax[1,0].set_title("(c) Aqueous Droplet Bin Convergence"); ax[1,0].legend(fontsize=8)

        ne = ch["n_ens_sh_polar"]
        ax[1,1].errorbar([r["n_ens"] for r in ne], [r["f_hom"] for r in ne], yerr=[r["f_hom_se"] for r in ne], fmt="o-", color="#1f77b4", capsize=3)
        ax[1,1].axvline(250, color="k", ls=":", label="relied B1 (250)")
        ax[1,1].set_xscale("log"); ax[1,1].set_xlabel("Ensemble size $N_{\\rm ens}$"); ax[1,1].set_ylabel(r"$f_{\rm hom}$ ($\pm$1 SE)")
        ax[1,1].set_title("(d) Active MC Convergence (SH_polar KP19)"); ax[1,1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig5_convergence.png"), dpi=150); plt.close(fig)

    # Fig 6: Matched tau_int=150 s separation + Beer 2024 hetero-INP reconciliation + global ERF summary
    mt_path = os.path.join(os.path.dirname(conv_json), "matched_tau.json")
    br_path = os.path.join(os.path.dirname(conv_json), "beer_reconcile.json")
    if os.path.exists(mt_path) and os.path.exists(br_path):
        mt = json.load(open(mt_path))
        br = json.load(open(br_path))
        fig, ax = plt.subplots(1, 3, figsize=(14.5, 4.3))
        # (a) Matched tau_int=150 s
        cm2 = {"OU30_tau150":("#ff7f0e","s-","OU30 (Gauss, κ=0.0 theo)"),
               "Nfilt_tau150":("#2ca02c","d-","N-filt Lap (LPF)"),
               "KP19_tau150":("#1f77b4","o-","KP19 Lap box (κ=3.0 theo)"),
               "FL21_tau150":("#d62728","^-","FL21 Lap SDE (κ=3.0 theo)"),
               "StrExp0.7_tau150":("#9467bd","v-","StrExp β=0.7 (κ=8.1 theo)"),
               "Burst_tau150":("#8c564b","P-","MarkovBurst (κ=36.9 theo)")}
        for k, (col, st_, lab) in cm2.items():
            rows = mt["midlat_matched_sweep"][k]
            ax[0].plot([r["sigma_w_cms"] for r in rows], [r["INP"]["f_hom_num_wt"] for r in rows], st_, color=col, label=lab, ms=4.5)
        ax[0].set_xlabel(r"GW $\sigma_w$ [cm s$^{-1}$]")
        ax[0].set_ylabel(r"$f_{\rm hom}$ (number-weighted)")
        ax[0].set_title(r"(a) Matched $\tau_{\rm int}$=150 s Separation (215 K)")
        ax[0].legend(fontsize=6.8)

        # (b) Beer 2024 uniform vs heterogeneous INP reconciliation
        ws_b = [1, 5, 10, 20, 50]
        ax[1].semilogx(ws_b, [br["const_w_uniform_inp"][str(w)]["global_mean"] for w in ws_b], "s--", color="#aec7e8", label="Parcel uniform INP")
        ax[1].semilogx(ws_b, [br["const_w_hetero_inp"][str(w)]["global_evmean"] for w in ws_b], "o-", color="#1f77b4", label="Parcel hetero+phase INP (ev)")
        ax[1].semilogx(ws_b, [br["const_w_hetero_inp"][str(w)]["global_numwt"] for w in ws_b], "^:", color="#2ca02c", label="Parcel hetero+phase INP (nw)")
        ax[1].semilogx(ws_b, [br["const_w_uniform_inp"][str(w)]["beer_fig7"] for w in ws_b], "ko-", lw=1.8, label="Beer 2024 Fig. 7g (EMAC)")
        ax[1].set_xlabel("Prescribed uniform $w$ [cm s$^{-1}$]"); ax[1].set_ylabel(r"Global $f_{\rm hom}$")
        ax[1].set_title("(b) Beer 2024 Spatial-INP Heterogeneity")
        ax[1].legend(fontsize=7)

        # (c) Global Method A ERF across matched-tau & all wave configs
        rfs = st["C1_rf_summary"]
        rfe = mt["global_rf_extra"]
        items = [
            ("ref\n(EMAC)",   rfs["ref_EMAC"]["methodA_fhom_ERF_mWm2"],       rfs["ref_EMAC"]["methodA_wrms_ERF_mWm2"]),
            ("ref\n(5 cm/s)", rfe["ref_EMAC_sig5"]["methodA_fhom_ERF_mWm2"],  rfe["ref_EMAC_sig5"]["methodA_wrms_ERF_mWm2"]),
            ("KP19\n(ta)",    rfs["nGW_KP19_mid"]["methodA_fhom_ERF_mWm2"],   rfs["nGW_KP19_mid"]["methodA_wrms_ERF_mWm2"]),
            ("OU30\n(mid)",   rfs["nGW_OU30_mid"]["methodA_fhom_ERF_mWm2"],   rfs["nGW_OU30_mid"]["methodA_wrms_ERF_mWm2"]),
            ("N-filt\n(mid)", rfs["nGW_Nfilt_mid"]["methodA_fhom_ERF_mWm2"],  rfs["nGW_Nfilt_mid"]["methodA_wrms_ERF_mWm2"]),
            ("KP19\n(2ta)",   rfe["nGW_KP19_2ta"]["methodA_fhom_ERF_mWm2"],   rfe["nGW_KP19_2ta"]["methodA_wrms_ERF_mWm2"]),
            ("FL21\n(mid)",   rfe["nGW_FL21_mid"]["methodA_fhom_ERF_mWm2"],   rfe["nGW_FL21_mid"]["methodA_wrms_ERF_mWm2"]),
            ("Burst\n(mid)",  rfs["nGW_Burst_mid"]["methodA_fhom_ERF_mWm2"],  rfs["nGW_Burst_mid"]["methodA_wrms_ERF_mWm2"]),
            ("no\nAmSu",      rfs["nGW_KP19_noAmSu"]["methodA_fhom_ERF_mWm2"],rfs["nGW_KP19_noAmSu"]["methodA_wrms_ERF_mWm2"]),
            ("onset\nfact",   rfs["nGW_KP19_onset"]["methodA_fhom_ERF_mWm2"], rfs["nGW_KP19_onset"]["methodA_wrms_ERF_mWm2"]),
        ]
        xx = np.arange(len(items))
        vf = [x[1] for x in items]; vw = [x[2] for x in items]
        ax[2].bar(xx - 0.18, vf, 0.35, color="#1f77b4", label=r"Meth A ($f_{\rm hom}$, nudged)")
        ax[2].bar(xx + 0.18, vw, 0.35, color="#aec7e8", label=r"Meth A ($w_{\rm rms}$, nudged)")
        ax[2].errorbar(xx - 0.18, vf, yerr=[[-v*0.38 for v in vf], [0]*len(vf)], fmt="none", ecolor="k", capsize=2, lw=0.8, label="free-run (+38%)")
        ax[2].axhline(-55, color="k", ls=":", lw=1, label="Beer F-CEN (−55)")
        ax[2].set_xticks(xx); ax[2].set_xticklabels([x[0] for x in items], fontsize=6.8)
        ax[2].set_ylabel(r"Global INP–cirrus ERF [mW m$^{-2}$]")
        ax[2].set_title(r"(c) Global Method A ERF (vec_3band, incl. matched $\tau_{\rm int}$)")
        ax[2].legend(fontsize=6.5)
        fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig6_matched_tau_and_hetero.png"), dpi=150); plt.close(fig)
        print(f"Saved fig6_matched_tau_and_hetero.png", flush=True)

    # Fig 7: Traceable Beer 2024 Fig. 8 vector profiles, lookup-table sensitivity, and f_hom decomposition
    fts_path = os.path.join(os.path.dirname(conv_json), "forcing_table_sensitivity.json")
    b8_path = os.path.join(os.path.dirname(conv_json), "beer2024_fig8_digitized.json")
    if os.path.exists(fts_path) and os.path.exists(b8_path):
        fts = json.load(open(fts_path))
        b8 = json.load(open(b8_path))
        fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))

        # (a) Exact 64-latitude vector curves from Beer (2024) Fig. 8(a)
        lats = np.array(b8["fig8_latitudes_deg"])
        cols_w = {"1": ("#d4b800", "1 cm/s"), "5": ("#ea7308", "5 cm/s"), "10": ("#ad366e", "10 cm/s"),
                  "20": ("#3d26a6", "20 cm/s"), "50": ("#111111", "50 cm/s")}
        for wk, (col, lab) in cols_w.items():
            prof = np.array(b8["fig8_profiles"]["ERF_all"][wk], dtype=float)
            ax[0].plot(lats, prof, color=col, lw=1.6, label=lab)
        ax[0].axhspan(-60, 20, color="#cccccc", alpha=0.35, label="Erroneous [-60,+20] range")
        for bnd, ls in [(-60, ":"), (-30, "--"), (-15, ":"), (15, ":"), (30, "--"), (60, ":")]:
            ax[0].axvline(bnd, color="#666666", ls=ls, lw=0.7)
        ax[0].axhline(0, color="k", lw=0.7)
        ax[0].set_xlim(-90, 90); ax[0].set_ylim(-1750, 450)
        ax[0].set_xlabel("Latitude [deg]"); ax[0].set_ylabel(r"Beer (2024) Fig. 8a ERF [mW m$^{-2}$]")
        ax[0].set_title("(a) Vector-Extracted Fig. 8a Profiles & Band Cuts")
        ax[0].legend(fontsize=6.5, loc="lower left", ncol=2)

        # (b) Delta ERF relative to ref_EMAC across defensible tables + legacy + Method B
        show_cfgs = [
            ("nGW_KP19_lo", "KP19 lo"), ("nGW_KP19_mid", "KP19 mid"), ("nGW_FL21_lo", "FL21 lo"),
            ("nGW_OU30_mid", "OU30 mid"), ("nGW_Nfilt_mid", "N-filt mid"), ("nGW_KP19_2ta", "KP19 2ta"),
            ("nGW_FL21_mid", "FL21 mid"), ("nGW_Burst_mid", "Burst mid"), ("nGW_KP19_noAmSu", "noAmSu"),
            ("nGW_KP19_hi", "KP19 hi"), ("nGW_FL21_hi", "FL21 hi"),
        ]
        yy = np.arange(len(show_cfgs))
        dls = fts["delta_ERF_vs_ref_mWm2"]
        # Draw horizontal range bars across defensible per-regime zonal f_hom tables
        for i, (gc, _) in enumerate(show_cfgs):
            z_lo, z_hi = fts["sign_stability"][gc]["delta_zonal_fhom_range_mWm2"]
            ax[1].plot([z_lo, z_hi], [i, i], color="#1f77b4", lw=4.0, alpha=0.45,
                       label="Defensible zonal f_hom range" if i == 0 else None)
        markers = [
            ("vec_3band_fhom", "o", "#1f77b4", "vec_3band (f_hom)"),
            ("vec_5band_fhom", "s", "#2ca02c", "vec_5band (f_hom)"),
            ("vec_6band_fhom", "^", "#ff7f0e", "vec_6band (f_hom)"),
            ("sig95_zero_fhom", "v", "#9467bd", "sig95_zero (f_hom)"),
            ("vec_3band_wrms", "D", "#17becf", "vec_3band (w_rms)"),
            ("legacy_raster_sig_on_v1fhom", "x", "#7f7f7f", "legacy raster sig"),
            ("methodB_uncond_delta", "P", "#d62728", "Method B (2-stream)"),
        ]
        for key, mk, col, lab in markers:
            xs_m = [dls[gc][key] for gc, _ in show_cfgs]
            ax[1].scatter(xs_m, yy, marker=mk, color=col, s=26, zorder=4, label=lab)
        ax[1].axvline(0, color="k", lw=1.1, ls="--")
        ax[1].set_yticks(yy); ax[1].set_yticklabels([lab for _, lab in show_cfgs], fontsize=7.5)
        ax[1].set_ylim(len(show_cfgs) + 2.6, -0.7)
        ax[1].set_xlabel(r"$\Delta$RF relative to ref_EMAC [mW m$^{-2}$]")
        ax[1].set_title("(b) Lookup-Table & Method Sign Sensitivity")
        ax[1].legend(fontsize=6.2, loc="lower center", ncol=2, frameon=True, framealpha=0.95)

        # (c) Area-mean per-regime f_hom (orog vs non-orog) vs number-weighted global f_hom
        c_list = [
            ("ref_EMAC", "ref\nEMAC"), ("nGW_KP19_lo", "KP19\nlo"), ("nGW_KP19_mid", "KP19\nmid"),
            ("nGW_OU30_mid", "OU30\nmid"), ("nGW_Nfilt_mid", "N-filt\nmid"), ("nGW_FL21_mid", "FL21\nmid"),
            ("nGW_Burst_mid", "Burst\nmid"), ("nGW_KP19_2ta", "KP19\n2ta"), ("nGW_FL21_hi", "FL21\nhi"),
        ]
        fd = fts["fhom_decomposition"]
        xx = np.arange(len(c_list))
        orog = [fd[g]["orog_area_contrib"] for g, _ in c_list]
        nonorog = [fd[g]["nonorog_area_contrib"] for g, _ in c_list]
        nw = [fd[g]["global_fhom_numwt"] for g, _ in c_list]
        ax[2].bar(xx, orog, 0.52, color="#8c564b", label="Area-mean: orographic (9.8% area)")
        ax[2].bar(xx, nonorog, 0.52, bottom=orog, color="#1f77b4", label="Area-mean: non-orographic (90.2%)")
        ax[2].plot(xx, nw, "ro-", lw=1.6, ms=5, label="Number-weighted global crystal share")
        ax[2].set_xticks(xx); ax[2].set_xticklabels([l for _, l in c_list], fontsize=7.2)
        ax[2].set_ylim(0, 1.09)
        ax[2].set_ylabel(r"Homogeneous freezing fraction $f_{\rm hom}$")
        ax[2].set_title(r"(c) Area-Mean vs Number-Weighted Global $f_{\rm hom}$")
        ax[2].legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, framealpha=0.95)

        fig.tight_layout(); fig.savefig(os.path.join(fig_dir, "fig7_table_sensitivity.png"), dpi=150); plt.close(fig)
        print(f"Saved fig7_table_sensitivity.png", flush=True)
    print(f"Saved figures to {fig_dir}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", choices=["conv", "rt", "plots", "all"], default="all")
    ap.add_argument("--lib", default=os.path.join(HERE, "libcirrus.so"))
    ap.add_argument("--val", default=os.path.join(HERE, "data", "validation.json"))
    ap.add_argument("--study", default=os.path.join(HERE, "data", "study_results.json"))
    ap.add_argument("--conv", default=os.path.join(HERE, "data", "convergence.json"))
    ap.add_argument("--rt", default=os.path.join(HERE, "data", "rt_sensitivity.json"))
    ap.add_argument("--figs", default=os.path.join(HERE, "figures"))
    args = ap.parse_args()

    if args.task in ("conv", "all"):
        run_convergence(args.lib, args.conv)
    if args.task in ("rt", "all"):
        run_rt_sensitivity(args.study, args.rt)
    if args.task in ("plots", "all"):
        make_figures(args.val, args.study, args.conv, args.rt, args.figs)

if __name__ == "__main__":
    main()
