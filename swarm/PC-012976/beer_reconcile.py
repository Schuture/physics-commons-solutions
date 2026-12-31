#!/usr/bin/env python3
"""
Tests whether EMAC-like spatial heterogeneity of INP concentrations (Beer et al. 2022
Fig. 6a: ~1.5-2 decade spread + intermittent absence of phase-dependent AmSu/glPOM)
reconciles our sharp single-value constant-w f_hom(w) step with Beer et al. (2024)
Fig. 7g & Fig. 8g smooth GCM curves, AND tests how INP spatial variability affects
the ref -> +non-orographic GW competition shift in storm tracks!
"""
import ctypes, json, os, sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelOut, load_lib
from run_global_study import apply_inp, make_base_cfg, summarize_ens, REGIMES

BEER_JSON_PATH = os.path.join(HERE, "data", "beer2024_fig8_digitized.json")

def sample_beer_inp(rng, base_inp_L, sigma_ln=1.8, p_zero_amsu=0.45, p_zero_glpom=0.65):
    """
    Draw a single grid-box realization of active INPs [L^-1] mimicking Beer et al. (2022)
    Fig. 6a (lognormal spread with mean = base_inp_L, plus phase-transition zero probs
    for crystalline AmSu [44-49% in Fig 6a] and glassy glPOM [up to 77%]).
    """
    out = np.zeros(5)
    for s in range(5):
        p0 = p_zero_amsu if s == 1 else (p_zero_glpom if s == 2 else 0.0)
        if rng.random() < p0:
            out[s] = 0.0
        else:
            # E[exp(mu + sigma*Z)] = 1 -> mu = -0.5*sigma^2; divide by (1-p0) to preserve band mean
            mu = -0.5 * sigma_ln ** 2
            out[s] = (base_inp_L[s] / (1.0 - p0)) * np.exp(mu + sigma_ln * rng.standard_normal())
    return out.tolist()

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "data", "beer_reconcile.json"))
    ap.add_argument("--n_samp", type=int, default=200)
    args = ap.parse_args()

    lib = load_lib()
    beer_data = json.load(open(BEER_JSON_PATH))
    beer_w_cms = [float(w) for w in beer_data["w_cms"]]
    beer_fhom_fig7 = [float(x) for x in beer_data["fig7_global"]["f_hom"]]
    rng = np.random.default_rng(2026)

    bands = [
        ("SH", 0.25, 218.0, 26000.0, [1.5, 8.0, 0.2, 0.5, 0.4]),
        ("TR", 0.50, 208.0, 17000.0, [5.0, 5.0, 0.4, 2.0, 1.0]),
        ("NH", 0.25, 220.0, 26000.0, [8.0, 25.0, 0.3, 3.0, 3.0]),
    ]
    res = {"const_w_uniform_inp": {}, "const_w_hetero_inp": {}, "storm_track_hetero_inp": {}}

    print("=== Beer 2024 Prescribed-w Reconciliation: Uniform vs LogNormal+Phase-Intermittent INP ===", flush=True)
    for w_cms in [1, 5, 10, 20, 50]:
        w0 = w_cms * 0.01
        dt = min(1.0, 0.05 / w0)
        t_max = 18000.0 if w0 <= 0.02 else 7200.0
        uni_b, het_b = {}, {}
        for bd, wt, T0, P0, inp_base in bands:
            # Uniform INP
            c = make_base_cfg(T0, P0, dt, t_max, sim_mode=1, dz_col=0.0, use_eq_drop=0, lat_deg=45.0)
            c.w_mode = 0; c.w_bg = w0; c.sigma_w = 0.0; c.lambda_mtf = 0.0; c.Si0 = 1.05
            apply_inp(c, inp_base, T0, het_mode=1)
            o = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
            uni_b[bd] = float(o.f_hom_cum) if np.isfinite(o.f_hom_cum) else 0.0

            # Heterogeneous INP (n_samp draws per band)
            nh_sum = 0.0; nt_sum = 0.0; fh_list = []
            for k in range(args.n_samp):
                inp_k = sample_beer_inp(rng, inp_base, sigma_ln=1.8, p_zero_amsu=0.45, p_zero_glpom=0.65)
                apply_inp(c, inp_k, T0, het_mode=1)
                ok = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(k + 1), ctypes.byref(ok))
                nh_sum += ok.N_hom_tot; nt_sum += ok.N_hom_tot + ok.N_het_tot
                if np.isfinite(ok.f_hom_cum): fh_list.append(ok.f_hom_cum)
            het_b[bd] = {
                "f_hom_numwt": float(nh_sum / nt_sum) if nt_sum > 0 else 0.0,
                "f_hom_evmean": float(np.mean(fh_list)) if fh_list else 0.0,
            }
        idx = beer_w_cms.index(float(w_cms))
        uni_gl = sum(wt * uni_b[bd] for bd, wt, *_ in bands)
        het_gl_ev = sum(wt * het_b[bd]["f_hom_evmean"] for bd, wt, *_ in bands)
        het_gl_nw = sum(wt * het_b[bd]["f_hom_numwt"] for bd, wt, *_ in bands)
        res["const_w_uniform_inp"][str(w_cms)] = {"bands": uni_b, "global_mean": uni_gl, "beer_fig7": float(beer_fhom_fig7[idx])}
        res["const_w_hetero_inp"][str(w_cms)]  = {"bands": het_b, "global_evmean": het_gl_ev, "global_numwt": het_gl_nw, "beer_fig7": float(beer_fhom_fig7[idx])}
        print(f"  w={w_cms:2d} cm/s: uniform={uni_gl:.3f} | hetero_ev={het_gl_ev:.3f} hetero_nw={het_gl_nw:.3f} | Beer24={beer_fhom_fig7[idx]:.3f} | SH/TR/NH(het_ev)={het_b['SH']['f_hom_evmean']:.2f}/{het_b['TR']['f_hom_evmean']:.2f}/{het_b['NH']['f_hom_evmean']:.2f}", flush=True)

    # Storm-track stochastic GW test with heterogeneous INPs (SH_storm & NH_storm)
    print("=== Storm-track Stochastic GW with Heterogeneous INPs (n_samp draws) ===", flush=True)
    for rid in ["SH_storm", "NH_storm"]:
        reg = [r for r in REGIMES if r["id"] == rid][0]
        res["storm_track_hetero_inp"][rid] = {}
        for label, wm, sw in [("ref_EMAC", 1, reg["sig_ref"]), ("nGW_KP19", 7, reg["sig_ngw"][1])]:
            nh_s = nt_s = 0.0; fh_ev = []; ni_ev = []
            for k in range(args.n_samp):
                inp_k = sample_beer_inp(rng, reg["inp_L"], sigma_ln=1.8, p_zero_amsu=0.45, p_zero_glpom=0.65)
                c = make_base_cfg(reg["T"], reg["P"], 1.0, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
                c.w_bg = 0.015; c.w_mode = wm; c.N_bv = reg["N_bv"]
                if wm == 1:
                    c.sigma_w = sw; c.t_a = 600.0
                else:
                    c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = sw; c.t_a = reg["ta"]
                apply_inp(c, inp_k, reg["T"], het_mode=1)
                ok = ParcelOut(); lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(6000 + k), ctypes.byref(ok))
                nh_s += ok.N_hom_tot; nt_s += ok.N_hom_tot + ok.N_het_tot
                if np.isfinite(ok.f_hom_cum): fh_ev.append(ok.f_hom_cum)
                ni_ev.append((ok.N_hom_tot + ok.N_het_tot) * 1e-3)
            res["storm_track_hetero_inp"][rid][label] = {
                "f_hom_numwt": float(nh_s / nt_s) if nt_s > 0 else 0.0,
                "f_hom_evmean": float(np.mean(fh_ev)) if fh_ev else 0.0,
                "N_tot_L": float(np.mean(ni_ev)),
            }
        r0 = res["storm_track_hetero_inp"][rid]["ref_EMAC"]
        r1 = res["storm_track_hetero_inp"][rid]["nGW_KP19"]
        print(f"  {rid}: f_hom_ev {r0['f_hom_evmean']:.3f}->{r1['f_hom_evmean']:.3f} | f_hom_nw {r0['f_hom_numwt']:.3f}->{r1['f_hom_numwt']:.3f} | N_i {r0['N_tot_L']:.1f}->{r1['N_tot_L']:.1f} L^-1", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {args.out}", flush=True)

if __name__ == "__main__":
    main()
