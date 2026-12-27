#!/usr/bin/env python3
"""
Main production study for PC-012976:
Non-orographic gravity-wave updrafts and simulated heterogeneous-homogeneous
freezing competition in cirrus clouds.

Runs on 1 CPU core (OMP/BLAS/NUMBA threads=1) using compiled libcirrus.so.

Experiments:
  A1: Amplitude & distribution-shape sweep at midlatitude UT (T=215 K, P=250 hPa,
      Beer 2024-like INP mix, w_bg=1.5 cm/s, sigma_w=0..36 cm/s) comparing const-w,
      OU30 (Gaussian), KP19 (Laplacian boxcar), FL21 (Laplacian SDE), N-filtered
      Laplacian, StretchedExp (beta=0.7, 0.6), and MarkovBurst.
  A2: TTL competition sweep (T=192 K, P=100 hPa, Strateole-2 sigma_w=12 cm/s,
      t_a=135 s, N=0.0233 rad/s) across N_INP = 0..50 L^-1, plus near-convection
      TTL (sigma_w=25 cm/s) and weak EMAC-like baseline (sigma_w=2 cm/s).
  A3: Frequency spectrum (t_a = 45..1080 s) & intermittency shape (beta = 0.6..2.0)
      sweeps in both TTL (192 K) and Midlat UT (215 K).
  A4: Microphysical & INP-spec sensitivity (onset vs central vs continuous ramp,
      DU+BC vs +AmSu vs all 5 modes, alpha_d = 0.1..1.0, N_INP x 0.5/1.0/2.0,
      dz_col = 500/1000/2000 m, w_bg = 0/0.5/1.5/3.0 cm/s).
  B1: Global 11-regime area-weighted nucleation-competition simulation comparing
      EMAC-like baseline (w_ref) vs +non-orographic GW (KP19, OU30, N-filt, Burst,
      and Low/High GW amplitude bounds), with pure-HOM twin for every single case!
  B2: Global wave-driven cirrus occurrence experiment (weak w_bg=0.2 cm/s, Si0=1.10,
      t_max=14400 s, MTF damping) quantifying change in cirrus occurrence frequency.
  C1: Method A (Beer 2024 GCM-calibrated zonal ERF) & Method B (independent Fu-Liou
      two-stream radiative transfer kernel) global forcing delta + prescribed-w
      benchmark comparison of Method B vs Beer 2024 Fig. 7!
"""
import argparse, ctypes, json, math, os, sys, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelCfg, ParcelOut, load_lib, default_cfg, run_ens, N_HET
import radiative_forcing as rf

OMEGA_E = 7.292115e-5

# 11-regime spherical-area-weighted global climatology (sums to exact 1.0000!)
# Band area checks:
#   Tropics (30S-30N): sin(30) = 0.5000  -> 0.160+0.065+0.240+0.035 = 0.5000
#   SH Ext (30-60S):   0.5*(sin60-sin30) = 0.1830 -> 0.155+0.028 = 0.1830
#   NH Ext (30-60N):   0.5*(sin60-sin30) = 0.1830 -> 0.088+0.060+0.035 = 0.1830
#   SH Polar (60-90S): 0.5*(1-sin60)     = 0.0670
#   NH Polar (60-90N): 0.5*(1-sin60)     = 0.0670
# Total = 1.0000 exact.
# Active INP species [L^-1] at Si=1.4: (DU_dep, AmSu, glPOM, DU_imm, BC)
#   calibrated to Beer et al. (2024) Fig. 1 (T42L41, ~2x Beer 2022 T63L31 Fig. 6a).
# f_cir_clim: representative annual-mean cirrus occurrence weight (Matus & L'Ecuyer 2017 / Hong 2016 range)
REGIMES = [
    dict(id="TTL_bg",    band="TR", lat=7.0,   ocean=True,  area=0.160, T=195.0, P=11000.0,
         sig_ref=0.020, sig_ngw=(0.09, 0.12, 0.16), ta=135.0, N_bv=0.0233, f_cir=0.35,
         inp_L=[1.5, 2.5, 0.3, 0.5, 0.3]),
    dict(id="TTL_conv",  band="TR", lat=5.0,   ocean=True,  area=0.065, T=193.0, P=10500.0,
         sig_ref=0.035, sig_ngw=(0.18, 0.25, 0.35), ta=90.0,  N_bv=0.0233, f_cir=0.45,
         inp_L=[1.5, 2.5, 0.3, 0.5, 0.3]),
    dict(id="TR_UT",     band="TR", lat=22.0,  ocean=True,  area=0.240, T=215.0, P=22000.0,
         sig_ref=0.025, sig_ngw=(0.06, 0.09, 0.14), ta=180.0, N_bv=0.0130, f_cir=0.28,
         inp_L=[6.0, 5.0, 0.4, 2.5, 1.0]),
    dict(id="TR_orog",   band="TR", lat=15.0,  ocean=False, area=0.035, T=212.0, P=20000.0,
         sig_ref=0.180, sig_ngw=(0.10, 0.14, 0.20), ta=150.0, N_bv=0.0140, f_cir=0.32,
         inp_L=[12.0, 6.0, 0.5, 5.0, 1.5]),
    dict(id="SH_storm",  band="SH", lat=-47.0, ocean=True,  area=0.155, T=218.0, P=26000.0,
         sig_ref=0.025, sig_ngw=(0.12, 0.18, 0.26), ta=150.0, N_bv=0.0130, f_cir=0.30,
         inp_L=[1.0, 6.0, 0.2, 0.4, 0.3]),
    dict(id="SH_orog",   band="SH", lat=-45.0, ocean=False, area=0.028, T=218.0, P=26000.0,
         sig_ref=0.220, sig_ngw=(0.14, 0.20, 0.28), ta=150.0, N_bv=0.0130, f_cir=0.34,
         inp_L=[2.5, 6.0, 0.2, 1.0, 0.4]),
    dict(id="NH_storm",  band="NH", lat=47.0,  ocean=True,  area=0.088, T=220.0, P=26000.0,
         sig_ref=0.025, sig_ngw=(0.12, 0.18, 0.26), ta=150.0, N_bv=0.0130, f_cir=0.30,
         inp_L=[4.0, 20.0, 0.3, 1.5, 3.0]),
    dict(id="NH_cont",   band="NH", lat=44.0,  ocean=False, area=0.060, T=222.0, P=27000.0,
         sig_ref=0.035, sig_ngw=(0.08, 0.12, 0.18), ta=180.0, N_bv=0.0130, f_cir=0.24,
         inp_L=[12.0, 30.0, 0.3, 4.5, 4.0]),
    dict(id="NH_orog",   band="NH", lat=42.0,  ocean=False, area=0.035, T=220.0, P=25000.0,
         sig_ref=0.240, sig_ngw=(0.12, 0.16, 0.24), ta=150.0, N_bv=0.0130, f_cir=0.32,
         inp_L=[10.0, 22.0, 0.3, 4.0, 3.0]),
    dict(id="SH_polar",  band="SH", lat=-72.0, ocean=False, area=0.067, T=212.0, P=28000.0,
         sig_ref=0.040, sig_ngw=(0.08, 0.12, 0.18), ta=180.0, N_bv=0.0150, f_cir=0.22,
         inp_L=[0.5, 4.0, 0.1, 0.2, 0.2]),
    dict(id="NH_polar",  band="NH", lat=72.0,  ocean=True,  area=0.067, T=216.0, P=28000.0,
         sig_ref=0.040, sig_ngw=(0.08, 0.12, 0.18), ta=180.0, N_bv=0.0140, f_cir=0.22,
         inp_L=[2.0, 12.0, 0.1, 0.8, 1.0]),
]

def apply_inp(c, inp_L, T0, inp_scale=1.0, species_mask=(1, 1, 1, 1, 1), het_mode=1):
    """Set N_pot from active INP concentrations [L^-1] (Beer 2024 Fig. 1 / Table 1)."""
    c.het_mode = het_mode
    c.Sc_het[0] = 1.10 if T0 <= 220.0 else 1.20
    if het_mode < 0:
        for i in range(N_HET): c.N_pot[i] = 0.0
        return
    f_du_14 = 0.822 if T0 <= 220.0 else 0.105
    c.N_pot[0] = (inp_L[0] * inp_scale * 1e3 / f_du_14) if species_mask[0] else 0.0
    for i in range(1, N_HET):
        c.N_pot[i] = (inp_L[i] * inp_scale * 1e3 / c.fact_cen[i]) if species_mask[i] else 0.0

def summarize_ens(arr, n_ens):
    ev = np.array([arr[i].event_occ for i in range(n_ens)])
    co = np.array([arr[i].cirrus_occ for i in range(n_ens)])
    cf = np.array([arr[i].cirrus_frac for i in range(n_ens)])
    nhom = np.array([arr[i].N_hom_tot * 1e-3 for i in range(n_ens)])  # L^-1
    nhet = np.array([arr[i].N_het_tot * 1e-3 for i in range(n_ens)])  # L^-1
    ni_pk = np.array([arr[i].N_i_peak * 1e-3 for i in range(n_ens)])  # L^-1
    ni_end = np.array([arr[i].N_i_end * 1e-3 for i in range(n_ens)])  # L^-1
    ntot = nhom + nhet
    fhom = np.array([arr[i].f_hom_cum for i in range(n_ens)])
    iwc_m = np.array([arr[i].IWC_mean * 1e6 for i in range(n_ens)])   # mg/kg
    iwc_p = np.array([arr[i].IWC_peak * 1e6 for i in range(n_ens)])   # mg/kg
    reff = np.array([arr[i].r_eff_mean for i in range(n_ens)])        # m
    tau_m = np.array([arr[i].tau_mean for i in range(n_ens)])
    tau_p = np.array([arr[i].tau_peak for i in range(n_ens)])
    si_p = np.array([arr[i].Si_peak for i in range(n_ens)])
    q_sed = np.array([arr[i].q_sed_tot * 1e6 for i in range(n_ens)])  # mg/kg
    merr = float(max(arr[i].mass_err_rel for i in range(n_ens)))
    nm = np.zeros(N_HET)
    for s in range(N_HET):
        nm[s] = float(np.mean([arr[i].N_het_mode[s] * 1e-3 for i in range(n_ens)]))

    m_ev = ev > 0.5
    m_re = reff > 0.0
    # Number-weighted f_hom across entire ensemble (physically matches GCM grid-mean crystal fraction)
    fhom_num_wt = float(nhom.sum() / ntot.sum()) if ntot.sum() > 0 else 0.0
    # Event-mean f_hom (mean across nucleating parcels)
    fhom_ev_mean = float(np.nanmean(fhom[m_ev])) if m_ev.any() else float("nan")
    # Fraction of nucleating parcels where homogeneous freezing produced >= 50% of crystals
    fhom_gt50 = float(np.mean(fhom[m_ev] >= 0.5)) if m_ev.any() else 0.0
    # Standard error of fhom_num_wt via bootstrap (fast 200 draws)
    rng = np.random.default_rng(101)
    if n_ens >= 100 and ntot.sum() > 0:
        idx = rng.integers(0, n_ens, size=(200, n_ens))
        s_h = nhom[idx].sum(axis=1); s_t = ntot[idx].sum(axis=1)
        fhom_se = float(np.std(np.where(s_t > 0, s_h / s_t, 0.0)))
        ni_se = float(np.std(ntot[idx].mean(axis=1)))
        tau_se = float(np.std(tau_m[idx].mean(axis=1)))
    else:
        fhom_se = ni_se = tau_se = 0.0

    # IWC-weighted effective radius
    iwc_wt_reff = float(np.sum(iwc_m[m_re] * reff[m_re]) / np.sum(iwc_m[m_re])) if (m_re.any() and np.sum(iwc_m[m_re]) > 0) else 0.0
    # Conditional on cirrus_occ
    return dict(
        n_ens=int(n_ens),
        event_occ=float(ev.mean()),
        cirrus_occ=float(co.mean()),
        cirrus_frac=float(cf.mean()),
        N_hom_L=float(nhom.mean()),
        N_het_L=float(nhet.mean()),
        N_tot_L=float(ntot.mean()),
        N_tot_se_L=ni_se,
        N_tot_med_L=float(np.median(ntot)),
        N_tot_p90_L=float(np.percentile(ntot, 90)),
        N_i_peak_L=float(ni_pk.mean()),
        N_i_end_L=float(ni_end.mean()),
        N_het_mode_L=[float(x) for x in nm],
        f_hom_num_wt=fhom_num_wt,
        f_hom_se=fhom_se,
        f_hom_ev_mean=fhom_ev_mean,
        f_hom_gt50_frac=fhom_gt50,
        IWC_mean_mgkg=float(iwc_m.mean()),
        IWC_peak_mgkg=float(iwc_p.mean()),
        r_eff_m=iwc_wt_reff,
        tau_mean=float(tau_m.mean()),
        tau_se=tau_se,
        tau_peak=float(tau_p.mean()),
        Si_peak_mean=float(si_p.mean()),
        Si_peak_p95=float(np.percentile(si_p, 95)),
        q_sed_mgkg=float(q_sed.mean()),
        mass_err_max=merr,
    )

def make_base_cfg(T, P, dt, t_max, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=45.0):
    c = default_cfg()
    c.T0 = T; c.P0 = P; c.Si0 = 1.00
    c.N_aer = 500e6; c.r_dry = 20e-9; c.sigma_g = 1.5; c.kappa = 0.5
    c.n_dbin = 12; c.use_eq_drop = use_eq_drop
    c.alpha_d = 0.7; c.alpha_w = 1.0; c.r0_het = 0.5e-6
    c.max_coh = 160; c.enable_lh = 1; c.dz_col = dz_col
    c.dt = dt; c.t_max = t_max; c.sim_mode = sim_mode; c.dSi_stop = 0.025
    c.iwc_thresh = 0.5e-6; c.ni_nuc_min = 1.0 # 1e-3 L^-1
    f_cor = max(2.0 * OMEGA_E * math.sin(math.radians(abs(lat_deg))), 2.3e-5)
    c.lambda_mtf = f_cor
    return c

def run_pair(lib, cfg_base, inp_L, n_ens, seed=1000, inp_scale=1.0, species_mask=(1,1,1,1,1), het_mode=1):
    """Run matched INP + pure-HOM twin pair with IDENTICAL random wave seeds."""
    apply_inp(cfg_base, inp_L, cfg_base.T0, inp_scale=inp_scale, species_mask=species_mask, het_mode=het_mode)
    s_inp = summarize_ens(run_ens(lib, cfg_base, n_ens, seed=seed), n_ens)
    apply_inp(cfg_base, inp_L, cfg_base.T0, het_mode=-1)
    s_hom = summarize_ens(run_ens(lib, cfg_base, n_ens, seed=seed), n_ens)
    return s_inp, s_hom

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--n_a", type=int, default=0)
    ap.add_argument("--n_b", type=int, default=0)
    ap.add_argument("--n_occ", type=int, default=0)
    ap.add_argument("--nr", type=int, default=160)
    ap.add_argument("--out", default=os.path.join(HERE, "data", "study_results.json"))
    args = ap.parse_args()

    quick = (args.mode == "quick")
    n_a = args.n_a if args.n_a > 0 else (150 if quick else 400)
    n_b = args.n_b if args.n_b > 0 else (150 if quick else 500)
    n_occ = args.n_occ if args.n_occ > 0 else (150 if quick else 500)
    dt_ut = 1.0
    dt_ttl = 0.5
    eq_ut = 0  # explicit kinetic droplets are BOTH faster and physically exact!

    lib = load_lib()
    t_start = time.time()
    out = {"meta": {"mode": args.mode, "n_a": n_a, "n_b": n_b, "n_occ": n_occ, "n_r": args.nr,
                    "dt_ut": dt_ut, "dt_ttl": dt_ttl, "eq_ut": eq_ut, "regimes": REGIMES}}

    # Verify spherical area sum
    assert abs(sum(r["area"] for r in REGIMES) - 1.0) < 1e-12

    # === A1: Amplitude & distribution-shape sweep at midlat UT (T=215 K, P=250 hPa) ===
    print("=== A1: Amplitude & distribution-shape sweep (T=215K, P=250hPa) ===", flush=True)
    mid_inp = [5.0, 12.0, 0.3, 2.0, 2.0] # total 21.3 L^-1
    a1 = {}
    sig_list = [0.0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20, 0.28, 0.36]
    if quick: sig_list = [0.0, 0.04, 0.08, 0.12, 0.18, 0.28]
    for dname, wmode, extra in [
        ("const_weff_sig", 0, {}),
        ("OU30", 1, {}),
        ("KP19", 2, {}),
        ("FL21", 3, {}),
        ("Nfilt_Lap", 4, {}),
        ("StrExp_b0.7", 5, {"beta_se": 0.7}),
        ("MarkovBurst", 6, {"burst_p": 0.05, "burst_ratio": 5.0, "burst_dur": 600.0}),
    ]:
        rows = []
        for sw in sig_list:
            c = make_base_cfg(215.0, 25000.0, dt_ut, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=eq_ut, lat_deg=45.0)
            c.w_mode = wmode; c.t_a = 150.0; c.N_bv = 0.013
            if wmode == 0:
                # Compare const w = w_bg + sqrt(2/pi)*sigma_w (same mean positive updraft magnitude)
                c.w_bg = 0.015 + math.sqrt(2.0 / math.pi) * sw
                c.sigma_w = 0.0
                ne = 1
            else:
                c.w_bg = 0.015; c.sigma_w = sw
                ne = n_a if sw > 0 else 1
            for k, v in extra.items(): setattr(c, k, v)
            si, sh = run_pair(lib, c, mid_inp, ne, seed=2000)
            rows.append({"sigma_w_cms": sw * 100.0, "INP": si, "HOM": sh})
        a1[dname] = rows
        fhs = [round(r["INP"]["f_hom_num_wt"], 3) for r in rows]
        nis = [round(r["INP"]["N_tot_L"], 1) for r in rows]
        print(f"  {dname:15s}: f_hom={fhs} | N_i[L^-1]={nis}", flush=True)
    out["A1_amp_shape"] = a1

    # === A2: TTL competition sweep (T=192 K, P=100 hPa, exact Strateole-2) ===
    print("=== A2: TTL competition sweep (T=192K, P=100hPa) ===", flush=True)
    a2 = {"sigma_w_cases": {}, "inp_sweep": []}
    ttl_base_inp = [1.5, 2.5, 0.3, 0.5, 0.3] # total 5.1 L^-1
    for cname, sw, ta, wmode in [
        ("EMAC_ref_2cms_OU",    0.02, 135.0, 1),
        ("TTL_bg_12cms_KP19",   0.12, 135.0, 2),
        ("TTL_bg_12cms_OU30",   0.12, 135.0, 1),
        ("TTL_bg_12cms_Nfilt",  0.12, 135.0, 4),
        ("TTL_bg_12cms_Burst",  0.12, 135.0, 6),
        ("TTL_conv_25cms_KP19", 0.25, 90.0,  2),
    ]:
        c = make_base_cfg(192.0, 10000.0, dt_ttl, 3600.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=7.0)
        c.Si0 = 1.45  # entering upper TTL cold anomaly (below hom ~1.60, above DU_dep 1.10/AmSu 1.25/BC 1.40 -> tests competition!)
        c.Si0 = 1.05
        c.w_mode = wmode; c.w_bg = 0.005; c.sigma_w = sw; c.t_a = ta; c.N_bv = 0.0233
        c.burst_p = 0.05; c.burst_ratio = 5.0; c.burst_dur = 600.0
        # Use 1.40 starting Si for TTL fast-wave competition check where 100% of parcels approach freezing
        c.Si0 = 1.05; c.w_bg = 0.015; c.t_max = 3600.0
        # Wait: at T=192K, w_bg=0.015 lifts by 54m -> dT=-0.53K -> dSi=+0.15; better start at Si0=1.08 or w_bg=0.02, OR t_max=5400!
        # Let's check: with t_max=3600 and Si0=1.05, sigma_w=0.12 random walk reaches Si=1.6 in ~50% of runs!
        # Even cleaner: start at Si0=1.25? No, start below AmSu Sc=1.25 -> Si0=1.05, t_max=5400, w_bg=0.010!
        c.Si0 = 1.05; c.w_bg = 0.010; c.t_max = 5400.0
        si, sh = run_pair(lib, c, ttl_base_inp, n_a, seed=3000)
        a2["sigma_w_cases"][cname] = {"INP": si, "HOM": sh}
        print(f"  {cname:22s}: f_hom={si['f_hom_num_wt']:.3f} N_INP={si['N_tot_L']:6.1f} N_HOM={sh['N_tot_L']:6.1f} L^-1 occ={si['cirrus_occ']:.2f}/{sh['cirrus_occ']:.2f}", flush=True)

    for scale in [0.0, 0.02, 0.2, 1.0, 2.0, 5.0, 10.0]:
        c = make_base_cfg(192.0, 10000.0, dt_ttl, 5400.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=7.0)
        c.Si0 = 1.05; c.w_mode = 2; c.w_bg = 0.010; c.sigma_w = 0.12; c.t_a = 135.0; c.N_bv = 0.0233
        apply_inp(c, ttl_base_inp, 192.0, inp_scale=scale, het_mode=(1 if scale > 0 else -1))
        res = summarize_ens(run_ens(lib, c, n_a, seed=3100), n_a)
        a2["inp_sweep"].append({"inp_total_L": sum(ttl_base_inp) * scale, "res": res})
        print(f"  TTL INP={sum(ttl_base_inp)*scale:5.2f} L^-1: f_hom={res['f_hom_num_wt']:.3f} N_tot={res['N_tot_L']:6.1f} L^-1 Si_pk={res['Si_peak_mean']:.3f}", flush=True)
    out["A2_ttl"] = a2

    # === A3: Frequency spectrum (t_a) & Intermittency shape (beta) ===
    print("=== A3: Frequency (t_a) & intermittency (beta) sweeps ===", flush=True)
    a3 = {"ta_midlat": [], "ta_ttl": [], "beta_midlat": []}
    for ta in [45.0, 90.0, 135.0, 270.0, 540.0, 1080.0]:
        c = make_base_cfg(215.0, 25000.0, dt_ut, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=eq_ut, lat_deg=45.0)
        c.w_mode = 2; c.w_bg = 0.015; c.sigma_w = 0.18; c.t_a = ta
        si, sh = run_pair(lib, c, mid_inp, n_a, seed=4000)
        a3["ta_midlat"].append({"t_a": ta, "INP": si, "HOM": sh})
        print(f"  midlat t_a={ta:6.0f}s: f_hom={si['f_hom_num_wt']:.3f} N_INP={si['N_tot_L']:6.1f} N_HOM={sh['N_tot_L']:6.1f} L^-1", flush=True)
    for ta in [45.0, 90.0, 135.0, 270.0, 540.0]:
        c = make_base_cfg(192.0, 10000.0, dt_ttl, 5400.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=7.0)
        c.Si0 = 1.05; c.w_mode = 2; c.w_bg = 0.010; c.sigma_w = 0.12; c.t_a = ta
        si, sh = run_pair(lib, c, ttl_base_inp, n_a, seed=4100)
        a3["ta_ttl"].append({"t_a": ta, "INP": si, "HOM": sh})
        print(f"  ttl    t_a={ta:6.0f}s: f_hom={si['f_hom_num_wt']:.3f} N_INP={si['N_tot_L']:6.1f} N_HOM={sh['N_tot_L']:6.1f} L^-1", flush=True)
    for beta in [0.6, 0.7, 0.85, 1.0, 1.5, 2.0]:
        c = make_base_cfg(215.0, 25000.0, dt_ut, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=eq_ut, lat_deg=45.0)
        c.w_mode = 5; c.beta_se = beta; c.w_bg = 0.015; c.sigma_w = 0.18; c.t_a = 150.0
        si, sh = run_pair(lib, c, mid_inp, n_a, seed=4200)
        a3["beta_midlat"].append({"beta": beta, "INP": si, "HOM": sh})
        print(f"  midlat beta={beta:.2f}: f_hom={si['f_hom_num_wt']:.3f} N_INP={si['N_tot_L']:6.1f} L^-1", flush=True)
    out["A3_spec_interm"] = a3

    # === A4: Microphysics & INP sensitivity at midlat UT (storm track sigma_w=0.18 vs ref 0.025) ===
    print("=== A4: Microphysical & INP-spec sensitivity ===", flush=True)
    a4 = {}
    sens_cases = [
        ("baseline_central_all",  dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("onset_fact",            dict(het_mode=0, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("continuous_ramp",       dict(het_mode=2, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("DU_BC_no_AmSu",         dict(het_mode=1, inp_scale=1.0, mask=(1,0,0,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("DU_BC_AmSu_no_glPOM",   dict(het_mode=1, inp_scale=1.0, mask=(1,1,0,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("INP_x0.5_T63like",      dict(het_mode=1, inp_scale=0.5, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("INP_x2.0",              dict(het_mode=1, inp_scale=2.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.015)),
        ("alpha_d_0.1",           dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.1, dz_col=1000.0, w_bg=0.015)),
        ("alpha_d_0.5",           dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.5, dz_col=1000.0, w_bg=0.015)),
        ("alpha_d_1.0",           dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=1.0, dz_col=1000.0, w_bg=0.015)),
        ("dz_500m",               dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=500.0,  w_bg=0.015)),
        ("dz_2000m",              dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=2000.0, w_bg=0.015)),
        ("w_bg_0.005",            dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.005)),
        ("w_bg_0.030",            dict(het_mode=1, inp_scale=1.0, mask=(1,1,1,1,1), alpha_d=0.7, dz_col=1000.0, w_bg=0.030)),
    ]
    for sname, kw in sens_cases:
        row = {}
        for label, wm, sw in [("ref", 1, 0.025), ("nGW", 2, 0.18)]:
            c = make_base_cfg(218.0, 26000.0, dt_ut, 7200.0, sim_mode=1, dz_col=kw["dz_col"], use_eq_drop=eq_ut, lat_deg=47.0)
            c.alpha_d = kw["alpha_d"]; c.w_bg = kw["w_bg"]; c.w_mode = wm; c.sigma_w = sw; c.t_a = 150.0
            si, sh = run_pair(lib, c, [4.0, 20.0, 0.3, 1.5, 3.0], n_a, seed=5000,
                              inp_scale=kw["inp_scale"], species_mask=kw["mask"], het_mode=kw["het_mode"])
            row[label] = {"INP": si, "HOM": sh}
        a4[sname] = row
        print(f"  {sname:22s}: ref f_hom={row['ref']['INP']['f_hom_num_wt']:.3f} -> nGW f_hom={row['nGW']['INP']['f_hom_num_wt']:.3f} (N_i {row['ref']['INP']['N_tot_L']:.1f}->{row['nGW']['INP']['N_tot_L']:.1f} L^-1)", flush=True)
    out["A4_sensitivity"] = a4

    # === B1: Global 11-regime competition & forcing delta ===
    print("=== B1: Global 11-regime competition (ref vs +non-orographic GW) ===", flush=True)
    gw_configs = ["ref_EMAC", "nGW_KP19_lo", "nGW_KP19_mid", "nGW_KP19_hi",
                  "nGW_OU30_mid", "nGW_Nfilt_mid", "nGW_Burst_mid", "nGW_KP19_noAmSu", "nGW_KP19_onset"]
    b1 = {gc: {} for gc in gw_configs}
    for reg in REGIMES:
        dt_r = dt_ttl if reg["T"] < 200.0 else dt_ut
        eq_r = 0 if reg["T"] < 200.0 else eq_ut
        t_max_r = 5400.0 if reg["T"] < 200.0 else 7200.0
        Si0_r = 1.05 if reg["T"] < 200.0 else 1.00
        w_bg_r = 0.010 if reg["T"] < 200.0 else 0.015
        for gc in gw_configs:
            c = make_base_cfg(reg["T"], reg["P"], dt_r, t_max_r, sim_mode=1,
                              dz_col=1000.0, use_eq_drop=eq_r, lat_deg=reg["lat"])
            c.Si0 = Si0_r; c.w_bg = w_bg_r; c.t_a = reg["ta"]; c.N_bv = reg["N_bv"]
            c.burst_p = 0.05; c.burst_ratio = 5.0; c.burst_dur = 600.0
            mask = (1, 1, 1, 1, 1); hm = 1
            if gc == "ref_EMAC":
                c.w_mode = 1; c.sigma_w = reg["sig_ref"]; c.t_a = 600.0
            elif gc == "nGW_KP19_lo":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][0]
            elif gc == "nGW_KP19_mid":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]
            elif gc == "nGW_KP19_hi":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][2]
            elif gc == "nGW_OU30_mid":
                c.w_mode = 1; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1])
            elif gc == "nGW_Nfilt_mid":
                c.w_mode = 4; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1])
            elif gc == "nGW_Burst_mid":
                c.w_mode = 6; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1])
            elif gc == "nGW_KP19_noAmSu":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]
                mask = (1, 0, 0, 1, 1)
            elif gc == "nGW_KP19_onset":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]
                hm = 0
            si, sh = run_pair(lib, c, reg["inp_L"], n_b, seed=6000, species_mask=mask, het_mode=hm)
            # Compute effective updraft (RMS of total w' + w_bg) for Beer w_rms mapping
            if gc == "ref_EMAC":
                w_rms = math.hypot(w_bg_r, reg["sig_ref"])
            elif gc in ("nGW_KP19_lo",):
                w_rms = math.sqrt(w_bg_r**2 + reg["sig_ref"]**2 + reg["sig_ngw"][0]**2)
            elif gc in ("nGW_KP19_hi",):
                w_rms = math.sqrt(w_bg_r**2 + reg["sig_ref"]**2 + reg["sig_ngw"][2]**2)
            else:
                w_rms = math.sqrt(w_bg_r**2 + reg["sig_ref"]**2 + reg["sig_ngw"][1]**2)
            b1[gc][reg["id"]] = {"INP": si, "HOM": sh, "w_rms_cms": w_rms * 100.0}
        r0 = b1["ref_EMAC"][reg["id"]]["INP"]
        r1 = b1["nGW_KP19_mid"][reg["id"]]["INP"]
        print(f"  {reg['id']:10s} ({reg['band']}): f_hom {r0['f_hom_num_wt']:.3f} -> {r1['f_hom_num_wt']:.3f} | N_i {r0['N_tot_L']:6.1f} -> {r1['N_tot_L']:6.1f} L^-1 | tau {r0['tau_mean']:.4f} -> {r1['tau_mean']:.4f}", flush=True)
    out["B1_global_regimes"] = b1

    # === B2: Pure wave-driven cirrus occurrence experiment (weak w_bg=0.2 cm/s, Si0=1.10, 4h) ===
    print("=== B2: Wave-driven cirrus occurrence (w_bg=0.2 cm/s, Si0=1.10, t_max=14400s) ===", flush=True)
    b2 = {}
    for reg in REGIMES:
        dt_r = 0.5 if reg["T"] < 200.0 else max(dt_ut, 1.0)
        eq_r = 0 if reg["T"] < 200.0 else 1
        row = {}
        for label, wm, sw in [("ref", 1, reg["sig_ref"]), ("nGW_KP19", 7, reg["sig_ngw"][1])]:
            c = make_base_cfg(reg["T"], reg["P"], dt_r, 14400.0, sim_mode=1,
                              dz_col=1000.0, use_eq_drop=eq_r, lat_deg=reg["lat"])
            c.Si0 = 1.10; c.w_bg = 0.002; c.w_mode = wm; c.N_bv = reg["N_bv"]
            if wm == 1:
                c.sigma_w = sw; c.t_a = 600.0
            else:
                c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = sw; c.t_a = reg["ta"]
            si, sh = run_pair(lib, c, reg["inp_L"], n_occ, seed=7000)
            row[label] = {"INP": si, "HOM": sh}
        b2[reg["id"]] = row
        print(f"  {reg['id']:10s}: occ_INP {row['ref']['INP']['cirrus_occ']:.3f}->{row['nGW_KP19']['INP']['cirrus_occ']:.3f} | occ_HOM {row['ref']['HOM']['cirrus_occ']:.3f}->{row['nGW_KP19']['HOM']['cirrus_occ']:.3f}", flush=True)
    out["B2_occurrence"] = b2

    # === C1: Method A (Beer 2024 calibrated) & Method B (two-stream RT) ===
    print("=== C1: Global Radiative Forcing Synthesis (Method A & Method B) ===", flush=True)
    # First: Benchmark Method B directly on constant w = 1, 5, 10, 20, 50 cm/s!
    mb_bench = {}
    for w_cms in [1, 5, 10, 20, 50]:
        w0 = w_cms * 0.01
        dsw_g = dlw_g = dnet_g = 0.0
        for reg in REGIMES:
            c = make_base_cfg(reg["T"], reg["P"], min(0.5, 0.05 / w0), 7200.0,
                              sim_mode=1, dz_col=1000.0, use_eq_drop=(0 if reg["T"] < 200 else eq_ut), lat_deg=reg["lat"])
            c.w_mode = 0; c.w_bg = w0; c.sigma_w = 0.0; c.lambda_mtf = 0.0
            si, sh = run_pair(lib, c, reg["inp_L"], 1, seed=8000)
            S0, Tbg, al = rf.regime_radiative_props(reg["lat"], reg["ocean"])
            sw_i, lw_i, n_i = rf.two_stream_cre(si["tau_mean"], si["r_eff_m"], reg["f_cir"] * si["cirrus_frac"], reg["T"], Tbg, S0, al)
            sw_h, lw_h, n_h = rf.two_stream_cre(sh["tau_mean"], sh["r_eff_m"], reg["f_cir"] * sh["cirrus_frac"], reg["T"], Tbg, S0, al)
            dsw_g += reg["area"] * (sw_i - sw_h) * 1e3
            dlw_g += reg["area"] * (lw_i - lw_h) * 1e3
            dnet_g += reg["area"] * (n_i - n_h) * 1e3
        idx = list(rf.BEER_W_CMS).index(float(w_cms))
        mb_bench[str(w_cms)] = dict(
            methodB_SW_mWm2=float(dsw_g), methodB_LW_mWm2=float(dlw_g), methodB_net_mWm2=float(dnet_g),
            beer_SW_mWm2=float(rf.BEER_FIG7["SW_all"][idx]),
            beer_LW_mWm2=float(rf.BEER_FIG7["LW_all"][idx]),
            beer_net_mWm2=float(rf.BEER_FIG7["ERF_all"][idx]),
        )
        print(f"  Method B bench w={w_cms:2d} cm/s: dNet={dnet_g:+7.1f} (Beer {rf.BEER_FIG7['ERF_all'][idx]:+6.1f}) | dSW={dsw_g:+6.1f} dLW={dlw_g:+7.1f} mW/m^2", flush=True)

    # Global area-weighted forcing summaries for every gc in B1
    rf_summary = {}
    for gc in gw_configs:
        w_fhom_erf = 0.0; w_rms_erf = 0.0; w_fhom_erf_fr = 0.0; w_rms_erf_fr = 0.0
        b_sw = 0.0; b_lw = 0.0; b_net = 0.0
        gl_fhom_num = 0.0; gl_fhom_den = 0.0; gl_fhom_area = 0.0
        gl_fhom_orog = 0.0; gl_fhom_nonorog = 0.0
        clip_lo = 0.0; clip_hi = 0.0
        gl_ni_inp = 0.0; gl_ni_hom = 0.0; gl_tau_inp = 0.0; gl_tau_hom = 0.0
        gl_cf_inp = 0.0; gl_cf_hom = 0.0
        band_erf_fhom = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        band_erf_wrms = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        band_mb_net   = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        band_area     = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        for reg in REGIMES:
            item = b1[gc][reg["id"]]
            si, sh = item["INP"], item["HOM"]
            ar = reg["area"]; bd = reg["band"]
            band_area[bd] += ar
            # Method A (traceable vec_3band from data/beer2024_fig8_digitized.json)
            xs_fh = rf.BEER_ZONAL_FHOM[bd]
            if si["f_hom_num_wt"] <= xs_fh[0]: clip_lo += ar
            if si["f_hom_num_wt"] >= xs_fh[-1]: clip_hi += ar
            e_fh = rf.interp_beer_erf_from_fhom(bd, si["f_hom_num_wt"], False)
            e_wr = rf.interp_beer_erf(bd, item["w_rms_cms"], False)
            w_fhom_erf += ar * e_fh
            w_rms_erf  += ar * e_wr
            w_fhom_erf_fr += ar * e_fh * rf.BEER_FREE_RUNNING_FACTOR
            w_rms_erf_fr  += ar * e_wr * rf.BEER_FREE_RUNNING_FACTOR
            band_erf_fhom[bd] += ar * e_fh
            band_erf_wrms[bd] += ar * e_wr
            # Method B (using cirrus occurrence weight f_cir * cirrus_frac)
            S0, Tbg, al = rf.regime_radiative_props(reg["lat"], reg["ocean"])
            sw_i, lw_i, n_i = rf.two_stream_cre(si["tau_mean"], si["r_eff_m"], reg["f_cir"] * si["cirrus_frac"], reg["T"], Tbg, S0, al)
            sw_h, lw_h, n_h = rf.two_stream_cre(sh["tau_mean"], sh["r_eff_m"], reg["f_cir"] * sh["cirrus_frac"], reg["T"], Tbg, S0, al)
            dsw = (sw_i - sw_h) * 1e3; dlw = (lw_i - lw_h) * 1e3; dn = (n_i - n_h) * 1e3
            b_sw += ar * dsw; b_lw += ar * dlw; b_net += ar * dn
            band_mb_net[bd] += ar * dn
            # Global microphysical sums
            gl_fhom_num += ar * si["N_hom_L"]
            gl_fhom_den += ar * si["N_tot_L"]
            gl_fhom_area += ar * si["f_hom_num_wt"]
            if "orog" in reg["id"]:
                gl_fhom_orog += ar * si["f_hom_num_wt"]
            else:
                gl_fhom_nonorog += ar * si["f_hom_num_wt"]
            gl_ni_inp += ar * si["N_tot_L"]
            gl_ni_hom += ar * sh["N_tot_L"]
            gl_tau_inp += ar * si["tau_mean"]
            gl_tau_hom += ar * sh["tau_mean"]
            gl_cf_inp += ar * si["cirrus_frac"]
            gl_cf_hom += ar * sh["cirrus_frac"]
        for bd in ("SH", "TR", "NH"):
            band_erf_fhom[bd] /= band_area[bd]
            band_erf_wrms[bd] /= band_area[bd]
            band_mb_net[bd]   /= band_area[bd]
        # Consistent Method B in-cloud metric (both renorm over cf>0.01 mask and fixed-orog mask!)
        ic_raw = ic_area = ic_sw_raw = ic_lw_raw = 0.0
        ic_orog = ic_orog_area = 0.0
        for reg in REGIMES:
            item = b1[gc][reg["id"]]
            si, sh = item["INP"], item["HOM"]
            ar = reg["area"]
            S0, Tbg, al = rf.regime_radiative_props(reg["lat"], reg["ocean"])
            if sh["cirrus_frac"] > 0.01 and si["cirrus_frac"] > 0.01:
                swi, lwi, ni2 = rf.two_stream_cre(si["tau_mean"]/si["cirrus_frac"], si["r_eff_m"], reg["f_cir"], reg["T"], Tbg, S0, al)
                swh, lwh, nh2 = rf.two_stream_cre(sh["tau_mean"]/sh["cirrus_frac"], sh["r_eff_m"], reg["f_cir"], reg["T"], Tbg, S0, al)
                ic_raw += ar * (ni2 - nh2) * 1e3
                ic_sw_raw += ar * (swi - swh) * 1e3
                ic_lw_raw += ar * (lwi - lwh) * 1e3
                ic_area += ar
                if "orog" in reg["id"]:
                    ic_orog += ar * (ni2 - nh2) * 1e3
                    ic_orog_area += ar
        rf_summary[gc] = dict(
            global_fhom_area=float(gl_fhom_area),
            global_fhom_area_orog=float(gl_fhom_orog),
            global_fhom_area_nonorog=float(gl_fhom_nonorog),
            global_fhom_numwt=float(gl_fhom_num / gl_fhom_den) if gl_fhom_den > 0 else 0.0,
            global_Ni_INP_L=float(gl_ni_inp),
            global_Ni_HOM_L=float(gl_ni_hom),
            global_dNi_pct=float(100.0 * (gl_ni_inp - gl_ni_hom) / gl_ni_hom) if gl_ni_hom > 0 else 0.0,
            global_tau_INP=float(gl_tau_inp),
            global_tau_HOM=float(gl_tau_hom),
            global_cf_INP=float(gl_cf_inp),
            global_cf_HOM=float(gl_cf_hom),
            methodA_table="vec_3band",
            methodA_fhom_ERF_mWm2=float(w_fhom_erf),
            methodA_wrms_ERF_mWm2=float(w_rms_erf),
            methodA_fhom_ERF_free_mWm2=float(w_fhom_erf_fr),
            methodA_wrms_ERF_free_mWm2=float(w_rms_erf_fr),
            methodA_fhom_bands=band_erf_fhom,
            methodA_wrms_bands=band_erf_wrms,
            methodA_fhom_clip_lo_area=float(clip_lo),
            methodA_fhom_clip_hi_area=float(clip_hi),
            methodB_SW_mWm2=float(b_sw),
            methodB_LW_mWm2=float(b_lw),
            methodB_net_mWm2=float(b_net),
            methodB_bands=band_mb_net,
            methodB_incloud_raw_mWm2=float(ic_raw),
            methodB_incloud_area_kept=float(ic_area),
            methodB_incloud_renorm_mWm2=float(ic_raw / ic_area) if ic_area > 0 else 0.0,
            methodB_incloud_SW_renorm_mWm2=float(ic_sw_raw / ic_area) if ic_area > 0 else 0.0,
            methodB_incloud_LW_renorm_mWm2=float(ic_lw_raw / ic_area) if ic_area > 0 else 0.0,
            methodB_incloud_orog_only_mWm2=float(ic_orog / ic_orog_area) if ic_orog_area > 0 else 0.0,
        )
        print(f"  {gc:16s}: f_hom(area/num)={gl_fhom_area:.3f}/{rf_summary[gc]['global_fhom_numwt']:.3f} | N_i={gl_ni_inp:6.1f} L^-1 | MethA(fhom/wrms)={w_fhom_erf:+6.1f}/{w_rms_erf:+6.1f} | MethB={b_net:+6.1f} mW/m^2", flush=True)

    # Also compute global occurrence delta summary from B2
    occ_summary = {}
    for label in ("ref", "nGW_KP19"):
        gi = sum(r["area"] * b2[r["id"]][label]["INP"]["cirrus_occ"] for r in REGIMES)
        gh = sum(r["area"] * b2[r["id"]][label]["HOM"]["cirrus_occ"] for r in REGIMES)
        fi = sum(r["area"] * b2[r["id"]][label]["INP"]["cirrus_frac"] for r in REGIMES)
        fh = sum(r["area"] * b2[r["id"]][label]["HOM"]["cirrus_frac"] for r in REGIMES)
        occ_summary[label] = dict(glob_occ_INP=float(gi), glob_occ_HOM=float(gh),
                                  glob_frac_INP=float(fi), glob_frac_HOM=float(fh))
    print(f"  B2 occurrence global: ref INP/HOM={occ_summary['ref']['glob_occ_INP']:.3f}/{occ_summary['ref']['glob_occ_HOM']:.3f} -> nGW INP/HOM={occ_summary['nGW_KP19']['glob_occ_INP']:.3f}/{occ_summary['nGW_KP19']['glob_occ_HOM']:.3f}", flush=True)

    out["C1_methodB_bench"] = mb_bench
    out["C1_rf_summary"] = rf_summary
    out["C1_occ_summary"] = occ_summary
    out["meta"]["elapsed_s"] = float(time.time() - t_start)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {args.out} in {out['meta']['elapsed_s']:.1f} s")

if __name__ == "__main__":
    main()
