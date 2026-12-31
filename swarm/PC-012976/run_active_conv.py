#!/usr/bin/env python3
"""Active mixed het+hom convergence suite (const w=35 cm/s + SH_polar n_ens=100..2000)
and high-sample TTL INP concentration sweep (n_ens=1000, seed=3000 -> ttl_inp_1000.json)."""
import ctypes, json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelOut, load_lib
from run_global_study import apply_inp, make_base_cfg, summarize_ens, run_ens

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "data", "convergence_hom.json"))
    ap.add_argument("--ttl_out", default=os.path.join(HERE, "data", "ttl_inp_1000.json"))
    args = ap.parse_args()
    lib = load_lib()
    mid_inp = [4.0, 20.0, 0.3, 1.5, 3.0]
    sp_inp = [0.5, 4.0, 0.1, 0.2, 0.2]
    out = {"dt_det_w35": [], "max_coh_w35": [], "n_dbin_w35": [], "abl_w35": {}, "n_ens_sh_polar": []}
    for dt in [2.0, 1.0, 0.5, 0.25, 0.125]:
        c = make_base_cfg(218.0, 26000.0, dt, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.35; c.max_coh = 160; c.n_dbin = 12; apply_inp(c, mid_inp, 218.0, het_mode=1)
        o = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
        out["dt_det_w35"].append(dict(dt=dt, N_hom_L=float(o.N_hom_tot*1e-3), f_hom=float(o.f_hom_cum), tau=float(o.tau_mean), reff_um=float(o.r_eff_mean*1e6)))
    for mc in [80, 160, 320, 640]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.35; c.max_coh = mc; c.n_dbin = 12; apply_inp(c, mid_inp, 218.0, het_mode=1)
        o = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
        out["max_coh_w35"].append(dict(max_coh=mc, N_hom_L=float(o.N_hom_tot*1e-3), f_hom=float(o.f_hom_cum), tau=float(o.tau_mean), reff_um=float(o.r_eff_mean*1e6)))
    for nd in [6, 12, 24, 48]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=47.0)
        c.w_mode = 0; c.w_bg = 0.35; c.max_coh = 160; c.n_dbin = nd; apply_inp(c, mid_inp, 218.0, het_mode=1)
        o = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
        out["n_dbin_w35"].append(dict(n_dbin=nd, N_hom_L=float(o.N_hom_tot*1e-3), f_hom=float(o.f_hom_cum), tau=float(o.tau_mean), reff_um=float(o.r_eff_mean*1e6)))
    for nm, kw in [("baseline", dict(eq=0,lh=1,r0=0.5e-6,dz=1000.0)), ("eq_drop", dict(eq=1,lh=1,r0=0.5e-6,dz=1000.0)),
                   ("no_lh", dict(eq=0,lh=0,r0=0.5e-6,dz=1000.0)), ("r0_0.1um", dict(eq=0,lh=1,r0=0.1e-6,dz=1000.0)),
                   ("r0_1.0um", dict(eq=0,lh=1,r0=1.0e-6,dz=1000.0)), ("closed_dz0", dict(eq=0,lh=1,r0=0.5e-6,dz=0.0))]:
        c = make_base_cfg(218.0, 26000.0, 0.5, 7200.0, sim_mode=1, dz_col=kw["dz"], use_eq_drop=kw["eq"], lat_deg=47.0)
        c.enable_lh = kw["lh"]; c.r0_het = kw["r0"]; c.w_mode = 0; c.w_bg = 0.35; c.max_coh = 160; c.n_dbin = 12
        apply_inp(c, mid_inp, 218.0, het_mode=1)
        o = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
        out["abl_w35"][nm] = dict(N_hom_L=float(o.N_hom_tot*1e-3), f_hom=float(o.f_hom_cum), tau=float(o.tau_mean), reff_um=float(o.r_eff_mean*1e6), merr=float(o.mass_err_rel))
    for ne in [100, 250, 500, 1000, 2000]:
        c = make_base_cfg(212.0, 28000.0, 1.0, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=-72.0)
        c.w_mode = 7; c.sigma_ref = 0.04; c.ta_ref = 600.0; c.w_bg = 0.015; c.sigma_w = 0.12; c.t_a = 180.0; c.max_coh = 160; c.n_dbin = 12
        apply_inp(c, sp_inp, 212.0, het_mode=1)
        s = summarize_ens(run_ens(lib, c, ne, seed=6000), ne)
        out["n_ens_sh_polar"].append(dict(n_ens=ne, f_hom=s["f_hom_num_wt"], f_hom_se=s["f_hom_se"], N_tot_L=s["N_tot_L"], N_tot_se_L=s["N_tot_se_L"], tau=s["tau_mean"], tau_se=s["tau_se"]))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out}")

    # High-sample TTL INP sweep (192 K, 100 hPa, Strateole-2 KP19 sigma_w=12 cm/s, n_ens=1000, seed=3000)
    ttl_base_inp = [1.5, 2.5, 0.3, 0.5, 0.3]
    ttl_sweep = []
    for scale in [0.0, 0.02, 0.2, 1.0, 2.0, 5.0, 10.0]:
        c = make_base_cfg(192.0, 10000.0, 0.5, 5400.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=7.0)
        c.Si0 = 1.05; c.w_mode = 2; c.w_bg = 0.010; c.sigma_w = 0.12; c.t_a = 135.0; c.N_bv = 0.0233
        apply_inp(c, ttl_base_inp, 192.0, inp_scale=scale, het_mode=(1 if scale > 0 else -1))
        res = summarize_ens(run_ens(lib, c, 1000, seed=3000), 1000)
        ttl_sweep.append({"inp_total_L": sum(ttl_base_inp) * scale, "res": res})
    os.makedirs(os.path.dirname(os.path.abspath(args.ttl_out)), exist_ok=True)
    with open(args.ttl_out, "w") as f:
        json.dump(ttl_sweep, f, indent=2)
    print(f"Saved {args.ttl_out}")

if __name__ == "__main__":
    main()
