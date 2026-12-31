#!/usr/bin/env python3
"""
Additional parcel-level robustness and verification checks for PC-012976:
  1. Cross-wave-model 4 h cirrus occurrence sweep across all 11 regimes
     (ref_EMAC, KP19 lo/mid/hi, OU30_mid, Nfilt_mid, Burst_mid; n_occ=150, eq=0).
  2. Full 11-regime global spatial-INP heterogeneity test (Beer et al. 2022 Fig. 6a
     lognormal sigma_ln=1.8 + 45% zero crystalline AmSu + 65% zero glPOM;
     ref_EMAC, nGW_KP19_mid, nGW_OU30_mid; n_samp=200 per regime).
  3. High-sample (n_ens=1000) Monte Carlo check on high-SE transitional regimes
     and active stochastic timestep convergence (dt=1.0, 0.5, 0.25 s on
     SH_storm nGW_OU30_mid, n_ens=250).

Writes data/robustness_checks.json (supports --part occ|hetero_mc|merge|all).
"""
import argparse, ctypes, json, math, os, sys, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelOut, load_lib, run_ens
from run_global_study import REGIMES, apply_inp, make_base_cfg, run_pair, summarize_ens
from beer_reconcile import sample_beer_inp


def configure_wave(c, reg, gc):
    c.N_bv = reg["N_bv"]
    c.burst_p = 0.05; c.burst_ratio = 5.0; c.burst_dur = 600.0
    if gc == "ref_EMAC":
        c.w_mode = 1; c.sigma_w = reg["sig_ref"]; c.t_a = 600.0
    elif gc == "nGW_KP19_lo":
        c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][0]; c.t_a = reg["ta"]
    elif gc == "nGW_KP19_mid":
        c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]; c.t_a = reg["ta"]
    elif gc == "nGW_KP19_hi":
        c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][2]; c.t_a = reg["ta"]
    elif gc == "nGW_OU30_mid":
        c.w_mode = 1; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1]); c.t_a = reg["ta"]
    elif gc == "nGW_Nfilt_mid":
        c.w_mode = 4; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1]); c.t_a = reg["ta"]
    elif gc == "nGW_Burst_mid":
        c.w_mode = 6; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1]); c.t_a = reg["ta"]
    elif gc == "nGW_KP19_2ta":
        c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]; c.t_a = 2.0 * reg["ta"]
    elif gc == "nGW_KP19_noAmSu":
        c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]; c.t_a = reg["ta"]
    else:
        raise ValueError(gc)


def run_occ_models(lib, n_occ=150):
    print(f"=== 1. CROSS-WAVE-MODEL 4h CIRRUS OCCURRENCE (n_occ={n_occ}, eq=0) ===", flush=True)
    cfgs = ["ref_EMAC", "nGW_KP19_lo", "nGW_KP19_mid", "nGW_KP19_hi",
            "nGW_OU30_mid", "nGW_Nfilt_mid", "nGW_Burst_mid"]
    res = {"n_occ": n_occ, "global": {}, "by_regime": {gc: {} for gc in cfgs}}
    for gc in cfgs:
        gi = gh = fi = fh = 0.0
        for reg in REGIMES:
            dt_r = 0.5 if reg["T"] < 200.0 else 1.0
            c = make_base_cfg(reg["T"], reg["P"], dt_r, 14400.0, sim_mode=1,
                              dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
            c.Si0 = 1.10; c.w_bg = 0.002
            configure_wave(c, reg, gc)
            si, sh = run_pair(lib, c, reg["inp_L"], n_occ, seed=7500)
            res["by_regime"][gc][reg["id"]] = {
                "occ_INP": round(si["cirrus_occ"], 4), "occ_HOM": round(sh["cirrus_occ"], 4),
                "frac_INP": round(si["cirrus_frac"], 4), "frac_HOM": round(sh["cirrus_frac"], 4),
            }
            ar = reg["area"]
            gi += ar * si["cirrus_occ"]; gh += ar * sh["cirrus_occ"]
            fi += ar * si["cirrus_frac"]; fh += ar * sh["cirrus_frac"]
        res["global"][gc] = {
            "glob_occ_INP": round(gi, 4), "glob_occ_HOM": round(gh, 4),
            "glob_frac_INP": round(fi, 4), "glob_frac_HOM": round(fh, 4),
        }
        print(f"  {gc:15s}: occ INP={gi:.3f} HOM={gh:.3f} | frac INP={fi:.3f} HOM={fh:.3f}", flush=True)
    return res


def run_global_hetero_inp(lib, n_samp=200):
    print(f"=== 2. FULL 11-REGIME SPATIAL-INP HETEROGENEITY (n_samp={n_samp}) ===", flush=True)
    cfgs = ["ref_EMAC", "nGW_KP19_mid", "nGW_OU30_mid"]
    res = {"n_samp": n_samp, "sigma_ln": 1.8, "p_zero_amsu": 0.45, "p_zero_glpom": 0.65,
           "global": {}, "by_regime": {gc: {} for gc in cfgs}}
    for gc in cfgs:
        rng = np.random.default_rng(8800)
        fh_area_nw = fh_area_ev = fh_orog_nw = fh_non_nw = 0.0
        nh_tot = nt_tot = nt_orog = 0.0
        for reg in REGIMES:
            dt_r = 0.5 if reg["T"] < 200.0 else 1.0
            t_max_r = 5400.0 if reg["T"] < 200.0 else 7200.0
            Si0_r = 1.05 if reg["T"] < 200.0 else 1.00
            w_bg_r = 0.010 if reg["T"] < 200.0 else 0.015
            c = make_base_cfg(reg["T"], reg["P"], dt_r, t_max_r, sim_mode=1,
                              dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
            c.Si0 = Si0_r; c.w_bg = w_bg_r
            configure_wave(c, reg, gc)
            nh_s = nt_s = 0.0
            fh_evs = []
            for k in range(n_samp):
                inp_k = sample_beer_inp(rng, reg["inp_L"], sigma_ln=1.8, p_zero_amsu=0.45, p_zero_glpom=0.65)
                apply_inp(c, inp_k, reg["T"], het_mode=1)
                o = ParcelOut()
                lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(6000 + k * 2654435761), ctypes.byref(o))
                nh_s += o.N_hom_tot * 1e-3
                nt_s += (o.N_hom_tot + o.N_het_tot) * 1e-3
                if np.isfinite(o.f_hom_cum):
                    fh_evs.append(float(o.f_hom_cum))
            r_nw = float(nh_s / nt_s) if nt_s > 0 else 0.0
            r_ev = float(np.mean(fh_evs)) if fh_evs else 0.0
            r_ni = float(nt_s / n_samp)
            r_nh = float(nh_s / n_samp)
            res["by_regime"][gc][reg["id"]] = {
                "f_hom_nw": round(r_nw, 4), "f_hom_ev": round(r_ev, 4), "N_tot_L": round(r_ni, 2),
            }
            ar = reg["area"]
            fh_area_nw += ar * r_nw
            fh_area_ev += ar * r_ev
            if "orog" in reg["id"]:
                fh_orog_nw += ar * r_nw
                nt_orog += ar * r_ni
            else:
                fh_non_nw += ar * r_nw
            nh_tot += ar * r_nh
            nt_tot += ar * r_ni
        res["global"][gc] = {
            "global_fhom_area_nw": round(fh_area_nw, 4),
            "global_fhom_area_ev": round(fh_area_ev, 4),
            "global_fhom_area_orog_nw": round(fh_orog_nw, 4),
            "global_fhom_area_nonorog_nw": round(fh_non_nw, 4),
            "global_fhom_numwt": round(nh_tot / nt_tot, 4) if nt_tot > 0 else 0.0,
            "global_Ni_L": round(nt_tot, 2),
            "orog_share_of_global_Ni": round(nt_orog / nt_tot, 4) if nt_tot > 0 else 0.0,
        }
        g = res["global"][gc]
        print(f"  {gc:14s}: area_fhom(nw/ev)={g['global_fhom_area_nw']:.3f}/{g['global_fhom_area_ev']:.3f} (orog {g['global_fhom_area_orog_nw']:.3f}+non {g['global_fhom_area_nonorog_nw']:.3f}) | numwt={g['global_fhom_numwt']:.3f} | Ni={g['global_Ni_L']:.1f} L^-1", flush=True)
    return res


def run_mc_and_dt(lib):
    print("=== 3. HIGH-SAMPLE (n=1000) TRANSITIONAL REGIME MC CHECK ===", flush=True)
    rmap = {r["id"]: r for r in REGIMES}
    targets = [
        ("nGW_KP19_mid", "TTL_bg", (1, 1, 1, 1, 1), 1, 6000),
        ("nGW_OU30_mid", "NH_storm", (1, 1, 1, 1, 1), 1, 6000),
        ("nGW_OU30_mid", "SH_polar", (1, 1, 1, 1, 1), 1, 6000),
        ("nGW_KP19_noAmSu", "SH_storm", (1, 0, 0, 1, 1), 1, 6000),
        ("nGW_KP19_noAmSu", "NH_polar", (1, 0, 0, 1, 1), 1, 6000),
        ("nGW_KP19_2ta", "TR_UT", (1, 1, 1, 1, 1), 1, 6500),
        ("nGW_KP19_2ta", "NH_storm", (1, 1, 1, 1, 1), 1, 6500),
        ("nGW_KP19_2ta", "NH_polar", (1, 1, 1, 1, 1), 1, 6500),
    ]
    mc_out = {}
    for gc, rid, mask, hm, seed in targets:
        reg = rmap[rid]
        dt_r = 0.5 if reg["T"] < 200.0 else 1.0
        t_max_r = 5400.0 if reg["T"] < 200.0 else 7200.0
        Si0_r = 1.05 if reg["T"] < 200.0 else 1.00
        w_bg_r = 0.010 if reg["T"] < 200.0 else 0.015
        c = make_base_cfg(reg["T"], reg["P"], dt_r, t_max_r, sim_mode=1,
                          dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
        c.Si0 = Si0_r; c.w_bg = w_bg_r
        configure_wave(c, reg, gc)
        apply_inp(c, reg["inp_L"], reg["T"], species_mask=mask, het_mode=hm)
        s = summarize_ens(run_ens(lib, c, 1000, seed=seed), 1000)
        key = f"{gc}__{rid}"
        mc_out[key] = {
            "n_ens": 1000,
            "f_hom": round(s["f_hom_num_wt"], 4), "f_hom_se": round(s["f_hom_se"], 4),
            "N_tot_L": round(s["N_tot_L"], 2), "N_tot_se_L": round(s["N_tot_se_L"], 2),
        }
        print(f"  {key:28s}: f_hom={s['f_hom_num_wt']:.3f}+/-{s['f_hom_se']:.3f} | N_tot={s['N_tot_L']:.1f}+/-{s['N_tot_se_L']:.1f} L^-1", flush=True)

    print("=== 4. ACTIVE STOCHASTIC dt CONVERGENCE (SH_storm nGW_OU30_mid, n_ens=250) ===", flush=True)
    reg = rmap["SH_storm"]
    dt_out = []
    for dt in [1.0, 0.5, 0.25]:
        c = make_base_cfg(reg["T"], reg["P"], dt, 7200.0, sim_mode=1,
                          dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
        c.Si0 = 1.00; c.w_bg = 0.015
        configure_wave(c, reg, "nGW_OU30_mid")
        apply_inp(c, reg["inp_L"], reg["T"], het_mode=1)
        s = summarize_ens(run_ens(lib, c, 250, seed=6000), 250)
        row = {
            "dt": dt, "f_hom": round(s["f_hom_num_wt"], 4), "f_hom_se": round(s["f_hom_se"], 4),
            "N_tot_L": round(s["N_tot_L"], 2), "N_tot_se_L": round(s["N_tot_se_L"], 2),
            "tau_mean": round(s["tau_mean"], 5),
        }
        dt_out.append(row)
        print(f"  dt={dt:4.2f}s: f_hom={row['f_hom']:.4f}+/-{row['f_hom_se']:.4f} | N_tot={row['N_tot_L']:.1f}+/-{row['N_tot_se_L']:.1f} L^-1 | tau={row['tau_mean']:.5f}", flush=True)

    return {"transitional_mc_1000": mc_out, "active_stoch_dt_sh_storm_ou30": dt_out}


def run_preexisting_ice(lib):
    print("=== 5. PRE-EXISTING ICE SENSITIVITY (het_mode=3, Sc=1.05, n_ens=250) ===", flush=True)
    out = {}
    for label, T, P, dt, tmax, Si0, wbg, sw, ta, wm in [
        ("TTL_192K_KP19_12cms", 192.0, 10000.0, 0.5, 5400.0, 1.05, 0.010, 0.12, 135.0, 2),
        ("Midlat_215K_FL21_18cms", 215.0, 25000.0, 1.0, 7200.0, 1.00, 0.015, 0.18, 150.0, 3),
    ]:
        rows = []
        for n_pre_L in [0.0, 1.0, 5.0, 10.0, 25.0, 50.0]:
            c = make_base_cfg(T, P, dt, tmax, sim_mode=1, dz_col=1000.0, use_eq_drop=0,
                              lat_deg=7.0 if T < 200.0 else 45.0)
            c.Si0 = Si0; c.w_bg = wbg; c.w_mode = wm; c.sigma_w = sw; c.t_a = ta
            c.het_mode = 3 if n_pre_L > 0 else -1
            c.seed_N = n_pre_L * 1e3; c.seed_Sc = 1.05
            s = summarize_ens(run_ens(lib, c, 250, seed=3000), 250)
            rows.append({
                "N_pre_L": n_pre_L, "f_hom": round(s["f_hom_num_wt"], 4),
                "N_hom_L": round(s["N_hom_L"], 2), "N_tot_L": round(s["N_tot_L"], 2),
            })
        out[label] = rows
        print(f"  {label}: f_hom={[r['f_hom'] for r in rows]} | N_hom={[r['N_hom_L'] for r in rows]}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["all", "occ", "hetero_mc", "preice", "merge"], default="all")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "robustness_checks.json"))
    ap.add_argument("--p1", default="")
    ap.add_argument("--p2", default="")
    args = ap.parse_args()

    t0 = time.time()
    if args.part == "merge":
        d1 = json.load(open(args.p1))
        d2 = json.load(open(args.p2))
        out = {**d1, **d2}
    else:
        lib = load_lib()
        out = {}
        if args.part in ("all", "occ"):
            out["occ_wave_models"] = run_occ_models(lib, n_occ=150)
        if args.part in ("all", "hetero_mc"):
            out["global_hetero_inp"] = run_global_hetero_inp(lib, n_samp=200)
            out.update(run_mc_and_dt(lib))
        if args.part in ("all", "preice"):
            out["preexisting_ice_sensitivity"] = run_preexisting_ice(lib)
        out["elapsed_s"] = round(float(time.time() - t0), 1)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out}", flush=True)


if __name__ == "__main__":
    main()
