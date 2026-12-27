#!/usr/bin/env python3
"""
Matched integral correlation time (tau_int) ablation for PC-012976.

Separates THREE distinct dynamical properties of non-orographic GW forcing:
  1. Integral correlation time tau_int = int_0^inf ACF(t) dt
       - OU30, FL21 (exponential ACF): tau_int = 1.0 * t_a
       - KP19, StrExp (triangular ACF): tau_int = 0.5 * t_a  -> set t_a = 2 * tau_int!
       - N-filt Lap (4th-order Butterworth LPF): measured numerically -> matched t_a!
  2. Amplitude PDF tail / intermittency (at exact matched sigma_w AND tau_int):
       Gaussian (OU30) vs Laplace (KP19, FL21) vs stretched-exp (beta=0.7) vs MarkovBurst.
  3. High-frequency spectral power / roughness across buoyancy frequency N:
       smooth N-filtered Laplacian vs boxcar KP19 vs SDE-rough FL21 (all Laplacian!).

Also runs nGW_FL21_mid and nGW_KP19_tauMatch across all 11 global regimes
to bracket the exact global INP-cirrus forcing delta across wave parameterizations.
"""
import ctypes, json, math, os, sys, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import load_lib, default_cfg
from run_global_study import REGIMES, make_base_cfg, run_pair
import radiative_forcing as rf

def measure_tau_int(lib, w_mode, t_a, N_bv=0.013, dt=1.0, n_pts=400000):
    c = default_cfg()
    c.w_mode = w_mode; c.sigma_w = 0.12; c.t_a = t_a; c.N_bv = N_bv; c.dt = dt
    buf = (ctypes.c_double * n_pts)()
    lib.gen_w_series(ctypes.byref(c), ctypes.c_uint64(42), n_pts, buf)
    w = np.ctypeslib.as_array(buf).copy()
    w -= w.mean()
    # FFT autocorrelation (fast & exact)
    nfft = 1 << (2 * n_pts - 1).bit_length()
    fw = np.fft.rfft(w, nfft)
    acf = np.fft.irfft(fw * np.conj(fw), nfft)[:2000]
    acf /= acf[0]
    # Integrate until first crossing below 0.01 (avoid tail noise)
    neg = np.where(acf < 0.0)[0]
    cut = int(neg[0]) if len(neg) > 0 else 1500
    tau_int = float(np.trapezoid(acf[:cut], dx=dt))
    kurt_ex = float(np.mean((w / w.std()) ** 4) - 3.0)
    return tau_int, kurt_ex, float(w.std())

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "data", "matched_tau.json"))
    ap.add_argument("--n_ens", type=int, default=400)
    args = ap.parse_args()

    lib = load_lib()
    t0 = time.time()
    out = {"tau_int_checks": {}, "midlat_matched_sweep": {}, "global_11reg_extra": {}, "global_rf_extra": {}}

    print("=== 1. Verify integral correlation time tau_int (target 150 s at midlat N=0.013) ===", flush=True)
    for nm, wm, ta, extra in [
        ("OU30_ta150",      1, 150.0, {}),
        ("FL21_ta150",      3, 150.0, {}),
        ("KP19_ta300",      2, 300.0, {}),
        ("Nfilt_ta150",     4, 150.0, {}),
        ("Nfilt_ta200",     4, 200.0, {}),
        ("Nfilt_ta260",     4, 260.0, {}),
        ("StrExp0.7_ta300", 5, 300.0, {"beta_se": 0.7}),
        ("Burst_ta300",     6, 300.0, {"burst_p": 0.05, "burst_ratio": 5.0, "burst_dur": 600.0}),
    ]:
        ti, ke, sd = measure_tau_int(lib, wm, ta, N_bv=0.013, dt=1.0)
        out["tau_int_checks"][nm] = dict(tau_int_s=ti, ex_kurt=ke, std=sd, t_a=ta)
        print(f"  {nm:18s}: tau_int={ti:6.1f}s  ex_kurt={ke:5.2f}  std={sd:.4f}", flush=True)

    print("=== 2. Matched tau_int = 150 s amplitude sweep (T=215 K, P=250 hPa, INP=21.3 L^-1) ===", flush=True)
    mid_inp = [5.0, 12.0, 0.3, 2.0, 2.0]
    sigs = [0.04, 0.08, 0.12, 0.16, 0.20, 0.28]
    for nm, wm, ta, extra in [
        ("OU30_tau150",     1, 150.0, {}),
        ("FL21_tau150",     3, 150.0, {}),
        ("KP19_tau150",     2, 300.0, {}),
        ("Nfilt_tau150",    4, 200.0, {}),
        ("StrExp0.7_tau150",5, 300.0, {"beta_se": 0.7}),
        ("Burst_tau150",    6, 300.0, {"burst_p": 0.05, "burst_ratio": 5.0, "burst_dur": 600.0}),
    ]:
        rows = []
        for sw in sigs:
            c = make_base_cfg(215.0, 25000.0, 1.0, 7200.0, sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=45.0)
            c.w_mode = wm; c.w_bg = 0.015; c.sigma_w = sw; c.t_a = ta; c.N_bv = 0.013
            for k, v in extra.items(): setattr(c, k, v)
            si, sh = run_pair(lib, c, mid_inp, args.n_ens, seed=3300)
            rows.append({"sigma_w_cms": sw * 100.0, "INP": si, "HOM": sh})
        out["midlat_matched_sweep"][nm] = rows
        print(f"  {nm:18s}: f_hom={[round(r['INP']['f_hom_num_wt'],3) for r in rows]} | N_i={[round(r['INP']['N_tot_L'],1) for r in rows]}", flush=True)

    print("=== 3. Global 11-regime: FL21_mid, KP19_tauMatch (t_a=2*ta), and ref_EMAC_sig5 ===", flush=True)
    for gc in ["nGW_FL21_mid", "nGW_KP19_2ta", "nGW_FL21_lo", "nGW_FL21_hi", "ref_EMAC_sig5"]:
        out["global_11reg_extra"][gc] = {}
        w_fh = w_wr = b_sw = b_lw = b_net = 0.0
        gl_fh_a = gl_fh_orog = gl_fh_non = gl_nh = gl_nt = gl_ni = gl_nhom = 0.0
        clip_hi = clip_lo = fh_clip_lo = fh_clip_hi = 0.0
        band_erf_fhom = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        band_erf_wrms = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        band_area = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
        for reg in REGIMES:
            dt_r = 0.5 if reg["T"] < 200.0 else 1.0
            t_max_r = 5400.0 if reg["T"] < 200.0 else 7200.0
            Si0_r = 1.05 if reg["T"] < 200.0 else 1.00
            w_bg_r = 0.010 if reg["T"] < 200.0 else 0.015
            c = make_base_cfg(reg["T"], reg["P"], dt_r, t_max_r, sim_mode=1,
                              dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
            c.Si0 = Si0_r; c.w_bg = w_bg_r; c.N_bv = reg["N_bv"]
            if gc == "nGW_FL21_mid":
                c.w_mode = 3; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][1]); c.t_a = reg["ta"]
            elif gc == "nGW_FL21_lo":
                c.w_mode = 3; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][0]); c.t_a = reg["ta"]
            elif gc == "nGW_FL21_hi":
                c.w_mode = 3; c.sigma_w = math.hypot(reg["sig_ref"], reg["sig_ngw"][2]); c.t_a = reg["ta"]
            elif gc == "nGW_KP19_2ta":
                c.w_mode = 7; c.sigma_ref = reg["sig_ref"]; c.ta_ref = 600.0; c.sigma_w = reg["sig_ngw"][1]; c.t_a = 2.0 * reg["ta"]
            elif gc == "ref_EMAC_sig5":
                c.w_mode = 1; c.sigma_w = max(reg["sig_ref"], 0.05); c.t_a = 600.0
            si, sh = run_pair(lib, c, reg["inp_L"], args.n_ens, seed=6500)
            w_rms = math.hypot(w_bg_r, c.sigma_w if c.w_mode != 7 else math.hypot(c.sigma_ref, c.sigma_w)) * 100.0
            if w_rms >= 50.0: clip_hi += reg["area"]
            if w_rms <= 1.0: clip_lo += reg["area"]
            out["global_11reg_extra"][gc][reg["id"]] = {"INP": si, "HOM": sh, "w_rms_cms": w_rms}
            ar = reg["area"]; bd = reg["band"]
            band_area[bd] += ar
            xs_fh = rf.BEER_ZONAL_FHOM[bd]
            if si["f_hom_num_wt"] <= xs_fh[0]: fh_clip_lo += ar
            if si["f_hom_num_wt"] >= xs_fh[-1]: fh_clip_hi += ar
            e_fh = rf.interp_beer_erf_from_fhom(bd, si["f_hom_num_wt"])
            e_wr = rf.interp_beer_erf(bd, w_rms)
            w_fh += ar * e_fh
            w_wr += ar * e_wr
            band_erf_fhom[bd] += ar * e_fh
            band_erf_wrms[bd] += ar * e_wr
            S0, Tbg, al = rf.regime_radiative_props(reg["lat"], reg["ocean"])
            swi, lwi, ni = rf.two_stream_cre(si["tau_mean"], si["r_eff_m"], reg["f_cir"] * si["cirrus_frac"], reg["T"], Tbg, S0, al)
            swh, lwh, nh = rf.two_stream_cre(sh["tau_mean"], sh["r_eff_m"], reg["f_cir"] * sh["cirrus_frac"], reg["T"], Tbg, S0, al)
            b_sw += ar * (swi - swh) * 1e3; b_lw += ar * (lwi - lwh) * 1e3; b_net += ar * (ni - nh) * 1e3
            gl_fh_a += ar * si["f_hom_num_wt"]; gl_nh += ar * si["N_hom_L"]; gl_nt += ar * si["N_tot_L"]
            if "orog" in reg["id"]: gl_fh_orog += ar * si["f_hom_num_wt"]
            else: gl_fh_non += ar * si["f_hom_num_wt"]
            gl_ni += ar * si["N_tot_L"]; gl_nhom += ar * sh["N_tot_L"]
        for bd in ("SH", "TR", "NH"):
            band_erf_fhom[bd] /= band_area[bd]
            band_erf_wrms[bd] /= band_area[bd]
        out["global_rf_extra"][gc] = dict(
            global_fhom_area=float(gl_fh_a),
            global_fhom_area_orog=float(gl_fh_orog),
            global_fhom_area_nonorog=float(gl_fh_non),
            global_fhom_numwt=float(gl_nh / gl_nt) if gl_nt > 0 else 0.0,
            global_Ni_INP_L=float(gl_ni), global_Ni_HOM_L=float(gl_nhom),
            methodA_table="vec_3band",
            methodA_fhom_ERF_mWm2=float(w_fh), methodA_wrms_ERF_mWm2=float(w_wr),
            methodA_fhom_ERF_free_mWm2=float(w_fh * rf.BEER_FREE_RUNNING_FACTOR),
            methodA_wrms_ERF_free_mWm2=float(w_wr * rf.BEER_FREE_RUNNING_FACTOR),
            methodA_fhom_bands=band_erf_fhom, methodA_wrms_bands=band_erf_wrms,
            methodA_fhom_clip_lo_area=float(fh_clip_lo), methodA_fhom_clip_hi_area=float(fh_clip_hi),
            methodB_SW_mWm2=float(b_sw), methodB_LW_mWm2=float(b_lw), methodB_net_mWm2=float(b_net),
            wrms_clip_hi_area=float(clip_hi), wrms_clip_lo_area=float(clip_lo),
        )
        r = out["global_rf_extra"][gc]
        print(f"  {gc:15s}: f_hom(a/nw)={r['global_fhom_area']:.3f}/{r['global_fhom_numwt']:.3f} | N_i={r['global_Ni_INP_L']:6.1f} L^-1 | MethA(fh/wr)={w_fh:+6.1f}/{w_wr:+6.1f} | MethB={b_net:+6.1f} (SW {b_sw:+5.1f} LW {b_lw:+5.1f}) mW/m^2", flush=True)

    out["elapsed_s"] = float(time.time() - t0)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out} in {out['elapsed_s']:.1f} s", flush=True)

if __name__ == "__main__":
    main()
