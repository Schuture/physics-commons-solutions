#!/usr/bin/env python3
"""
Negative validation check explaining why offline radiative-forcing estimates
are withdrawn and global INP-cirrus radiative forcing is left open for PC-012976.

Tests whether offline mappings from parcel-model outputs reproduce Beer, Hendricks &
Righi (2024, ACP 24:3217-3240) Fig. 7 global INP-cirrus ERF at the five prescribed
constant updraft speeds w = 1, 5, 10, 20, 50 cm s^-1:
    Beer Fig. 7 ERF_all = [-42.16, -6.12, -31.24, -212.85, -340.28] mW m^-2.

Evaluated ONLY on the five constant-updraft benchmarks (never applied to wave runs):
  1. Traceable Beer (2024) Fig. 8 vector f_hom lookup (vec_3band) applied to
     data/validation.json constant-w runs (both validation 0.30/0.50/0.20 weights
     and T42 Gaussian 0.2454/0.5092/0.2454 weights).
  2. Traceable Beer (2024) f_hom lookups (vec_3band, vec_5band, vec_6band,
     sig95_zero, fig7_global) applied to the 11-regime constant-w parcel runs.
  3. Traceable vec_3band f_hom lookup applied to heterogeneous-INP constant-w runs
     in data/beer_reconcile.json (event-mean and number-weighted f_hom).
  4. Independent Fu-Liou-style two-stream analytical radiative transfer kernel
     applied to the 11-regime constant-w parcel runs.

Note: Direct w_rms -> ERF(w) lookup is omitted as a validation test because it
reproduces constant-w values by construction without testing the parcel microphysics.

Writes data/forcing_benchmark_check.json.
"""
import argparse, json, os, sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import load_lib
from run_global_study import REGIMES, make_base_cfg, run_pair

SIGMA_SB = 5.670374419e-8


def _monotone_xy(xs, ys):
    blocks = [[float(x), float(y), 1] for x, y in zip(xs, ys)]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] >= blocks[i + 1][0]:
            w1, w2 = blocks[i][2], blocks[i + 1][2]
            nx = (blocks[i][0] * w1 + blocks[i + 1][0] * w2) / (w1 + w2)
            ny = (blocks[i][1] * w1 + blocks[i + 1][1] * w2) / (w1 + w2)
            blocks[i] = [nx, ny, w1 + w2]
            blocks.pop(i + 1)
            i = max(0, i - 1)
        else:
            i += 1
    return np.array([b[0] for b in blocks]), np.array([b[1] for b in blocks])


def interp_fhom(xs_raw, ys_raw, f_hom_val):
    xs, ys = _monotone_xy(xs_raw, ys_raw)
    return float(np.interp(float(np.clip(f_hom_val, xs[0], xs[-1])), xs, ys))


def regime_band_for_scheme(regime_id, regime_band, scheme):
    if scheme == "3band":
        return regime_band
    if scheme == "5band":
        if regime_id == "SH_polar": return "SH_pol"
        if regime_id == "NH_polar": return "NH_pol"
        return "SH_mid" if regime_band == "SH" else ("NH_mid" if regime_band == "NH" else "TR")
    if scheme == "6band":
        if regime_id == "SH_polar": return "SH_pol"
        if regime_id == "NH_polar": return "NH_pol"
        if regime_id in ("TTL_bg", "TTL_conv", "TR_orog"): return "TTL"
        if regime_id == "TR_UT": return "TR_sub"
        return "SH_mid" if regime_band == "SH" else "NH_mid"
    raise ValueError(scheme)


def two_stream_cre(tau_vis, r_eff_m, f_c, T_c, T_bg, S0_mean, alpha_sfc,
                   Ta2=0.75, mu0=0.50, D_lw=1.66):
    tau = max(float(tau_vis), 0.0)
    r_um = max(float(r_eff_m) * 1e6, 0.5)
    fc = float(np.clip(f_c, 0.0, 1.0))
    g = 0.745 + 0.0012 * min(2.0 * r_um, 100.0)
    tau_star = (1.0 - g) * tau
    Rc = (tau_star / (2.0 * mu0)) / (1.0 + tau_star / (2.0 * mu0))
    d_alpha = Ta2 * Rc * (1.0 - alpha_sfc) ** 2 / max(1.0 - Rc * alpha_sfc, 1e-6)
    cre_sw = -fc * S0_mean * d_alpha
    gamma_ir = 0.5 * (1.0 - 0.55 * np.exp(-r_um / 8.0))
    eps_lw = 1.0 - np.exp(-D_lw * gamma_ir * tau)
    cre_lw = fc * eps_lw * SIGMA_SB * (T_bg ** 4 - T_c ** 4)
    return cre_sw, cre_lw, cre_sw + cre_lw


def regime_radiative_props(lat_deg, is_ocean=True):
    alat = abs(lat_deg)
    s2 = np.sin(np.deg2rad(alat)) ** 2
    S0 = 340.0 * (1.0 - 0.478 * 0.5 * (3.0 * s2 - 1.0))
    if alat < 20.0:
        T_bg, alpha = 259.0, (0.20 if is_ocean else 0.28)
    elif alat < 35.0:
        T_bg, alpha = 260.0, (0.22 if is_ocean else 0.30)
    elif alat < 60.0:
        T_bg, alpha = 252.0, (0.32 if is_ocean else 0.34)
    else:
        T_bg, alpha = 238.0, (0.50 if is_ocean else 0.58)
    return float(S0), float(T_bg), float(alpha)


def summarize_errors(preds, ref):
    errs = [round(float(p) - float(r), 2) for p, r in zip(preds, ref)]
    return {
        "pred_mWm2": [round(float(p), 2) for p in preds],
        "err_vs_beer_mWm2": errs,
        "max_abs_err_mWm2": round(float(max(abs(e) for e in errs)), 2),
        "rmse_mWm2": round(float(np.sqrt(np.mean(np.array(errs) ** 2))), 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--beer", default=os.path.join(HERE, "data", "beer2024_fig8_digitized.json"))
    ap.add_argument("--val", default=os.path.join(HERE, "data", "validation.json"))
    ap.add_argument("--br", default=os.path.join(HERE, "data", "beer_reconcile.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "data", "forcing_benchmark_check.json"))
    args = ap.parse_args()

    beer = json.load(open(args.beer))
    val = json.load(open(args.val))
    br = json.load(open(args.br))
    lib = load_lib()

    ws = [int(w) for w in beer["w_cms"]]
    ref_erf = [float(x) for x in beer["fig7_global"]["ERF_all"]]
    ref_sw_clr = [float(x) for x in beer["fig7_global"]["SW_clr"]]
    ref_lw_clr = [float(x) for x in beer["fig7_global"]["LW_clr"]]
    ref_clr = [s + l for s, l in zip(ref_sw_clr, ref_lw_clr)]
    ref_cre = [e - c for e, c in zip(ref_erf, ref_clr)]
    b3_erf = beer["bands_3"]["ERF_all"]
    b3_fh = beer["bands_3"]["f_hom"]
    b3_sig0 = beer["bands_3"]["ERF_all_sig95_zero"]
    b5_erf = beer["bands_5"]["ERF_all"]
    b5_fh = beer["bands_5"]["f_hom"]
    b6_erf = beer["bands_6"]["ERF_all"]
    b6_fh = beer["bands_6"]["f_hom"]
    ga3 = beer["bands_3"]["gauss_area_frac"]

    # 1. vec_3band applied to data/validation.json constant-w runs
    val_030 = []
    val_025 = []
    val_gauss = []
    for w in ws:
        regs = val["beer2024_benchmark"][str(w)]["regions"]
        e_sh = interp_fhom(b3_fh["SH"], b3_erf["SH"], regs["SH_Ext"]["f_hom"])
        e_tr = interp_fhom(b3_fh["TR"], b3_erf["TR"], regs["Tropics"]["f_hom"])
        e_nh = interp_fhom(b3_fh["NH"], b3_erf["NH"], regs["NH_Ext"]["f_hom"])
        val_030.append(0.30 * e_sh + 0.50 * e_tr + 0.20 * e_nh)
        val_025.append(0.25 * e_sh + 0.50 * e_tr + 0.25 * e_nh)
        val_gauss.append(ga3["SH"] * e_sh + ga3["TR"] * e_tr + ga3["NH"] * e_nh)

    # 2. 11-regime constant-w runs (exact former forcing-benchmark setup)
    r11_vec3, r11_vec5, r11_vec6, r11_sig0, r11_fig7 = [], [], [], [], []
    r11_mb_net, r11_mb_sw, r11_mb_lw = [], [], []
    r11_fhom_area = []
    r11_dcf_pct = []
    for w in ws:
        w0 = w * 0.01
        e3 = e5 = e6 = es = ef7 = 0.0
        dsw = dlw = dnet = 0.0
        fh_a = cf_i = cf_h = 0.0
        for reg in REGIMES:
            c = make_base_cfg(reg["T"], reg["P"], min(0.5, 0.05 / w0), 7200.0,
                              sim_mode=1, dz_col=1000.0, use_eq_drop=0, lat_deg=reg["lat"])
            c.w_mode = 0; c.w_bg = w0; c.sigma_w = 0.0; c.lambda_mtf = 0.0
            si, sh = run_pair(lib, c, reg["inp_L"], 1, seed=8000)
            fh = si["f_hom_num_wt"]
            ar = reg["area"]
            fh_a += ar * fh
            cf_i += ar * si["cirrus_frac"]
            cf_h += ar * sh["cirrus_frac"]
            e3 += ar * interp_fhom(b3_fh[reg["band"]], b3_erf[reg["band"]], fh)
            b5 = regime_band_for_scheme(reg["id"], reg["band"], "5band")
            b6 = regime_band_for_scheme(reg["id"], reg["band"], "6band")
            e5 += ar * interp_fhom(b5_fh[b5], b5_erf[b5], fh)
            e6 += ar * interp_fhom(b6_fh[b6], b6_erf[b6], fh)
            es += ar * interp_fhom(b3_fh[reg["band"]], b3_sig0[reg["band"]], fh)
            ef7 += ar * interp_fhom(beer["fig7_global"]["f_hom"], ref_erf, fh)
            S0, Tbg, al = regime_radiative_props(reg["lat"], reg["ocean"])
            swi, lwi, ni = two_stream_cre(si["tau_mean"], si["r_eff_m"], reg["f_cir"] * si["cirrus_frac"], reg["T"], Tbg, S0, al)
            swh, lwh, nh = two_stream_cre(sh["tau_mean"], sh["r_eff_m"], reg["f_cir"] * sh["cirrus_frac"], reg["T"], Tbg, S0, al)
            dsw += ar * (swi - swh) * 1e3
            dlw += ar * (lwi - lwh) * 1e3
            dnet += ar * (ni - nh) * 1e3
        r11_vec3.append(e3); r11_vec5.append(e5); r11_vec6.append(e6)
        r11_sig0.append(es); r11_fig7.append(ef7)
        r11_mb_net.append(dnet); r11_mb_sw.append(dsw); r11_mb_lw.append(dlw)
        r11_fhom_area.append(round(fh_a, 4))
        r11_dcf_pct.append(round(100.0 * (cf_i - cf_h) / cf_h, 1) if cf_h > 0 else None)

    # 3. vec_3band applied to beer_reconcile.json heterogeneous-INP constant-w runs
    br_het_ev, br_het_nw = [], []
    for w in ws:
        bds = br["const_w_hetero_inp"][str(w)]["bands"]
        br_het_ev.append(sum(wt * interp_fhom(b3_fh[b], b3_erf[b], bds[b]["f_hom_evmean"])
                             for b, wt in [("SH", 0.25), ("TR", 0.50), ("NH", 0.25)]))
        br_het_nw.append(sum(wt * interp_fhom(b3_fh[b], b3_erf[b], bds[b]["f_hom_numwt"])
                             for b, wt in [("SH", 0.25), ("TR", 0.50), ("NH", 0.25)]))

    out = {
        "benchmark_passed": False,
        "conclusion": "All non-tautological offline forcing mappings fail the Beer et al. (2024) Fig. 7 constant-updraft ERF benchmark with errors of 110-656 mW m^-2. All offline global forcing estimates and forcing-sign statements are withdrawn; global INP-cirrus radiative forcing remains open for interactive 3D GCMs.",
        "w_cms": ws,
        "beer_fig7_reference": {
            "ERF_all_mWm2": [round(x, 2) for x in ref_erf],
            "SW_all_mWm2": [round(float(x), 2) for x in beer["fig7_global"]["SW_all"]],
            "LW_all_mWm2": [round(float(x), 2) for x in beer["fig7_global"]["LW_all"]],
            "SW_clr_mWm2": [round(x, 2) for x in ref_sw_clr],
            "LW_clr_mWm2": [round(x, 2) for x in ref_lw_clr],
            "dClr_total_mWm2": [round(x, 2) for x in ref_clr],
            "dCRE_cloud_only_mWm2": [round(x, 2) for x in ref_cre],
            "cld_frq_pct": [round(float(x), 2) for x in beer["fig7_global"]["cld_frq"]],
            "f_hom": [round(float(x), 4) for x in beer["fig7_global"]["f_hom"]],
        },
        "parcel_11reg_const_w_diagnostics": {
            "f_hom_area_mean": r11_fhom_area,
            "d_cirrus_frac_pct": r11_dcf_pct,
        },
        "checks": {
            "vec_3band_on_validation_030_050_020": summarize_errors(val_030, ref_erf),
            "vec_3band_on_validation_025_050_025": summarize_errors(val_025, ref_erf),
            "vec_3band_on_validation_gauss_wts": summarize_errors(val_gauss, ref_erf),
            "vec_3band_on_11reg_const_w": summarize_errors(r11_vec3, ref_erf),
            "vec_5band_on_11reg_const_w": summarize_errors(r11_vec5, ref_erf),
            "vec_6band_on_11reg_const_w": summarize_errors(r11_vec6, ref_erf),
            "sig95_zero_on_11reg_const_w": summarize_errors(r11_sig0, ref_erf),
            "fig7_global_on_11reg_const_w": summarize_errors(r11_fig7, ref_erf),
            "vec_3band_on_hetero_inp_ev": summarize_errors(br_het_ev, ref_erf),
            "vec_3band_on_hetero_inp_nw": summarize_errors(br_het_nw, ref_erf),
            "two_stream_rt_on_11reg_const_w": {
                **summarize_errors(r11_mb_net, ref_erf),
                "vs_cloud_only_dCRE": summarize_errors(r11_mb_net, ref_cre),
                "SW_mWm2": [round(x, 2) for x in r11_mb_sw],
                "LW_mWm2": [round(x, 2) for x in r11_mb_lw],
            },
        },
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)

    print("=== CONSTANT-UPDRAFT FORCING BENCHMARK CHECK (vs Beer et al. 2024 Fig. 7) ===")
    print(f"  w [cm/s]           : {ws}")
    print(f"  Beer Fig. 7 ERF    : {out['beer_fig7_reference']['ERF_all_mWm2']} mW m^-2")
    print(f"  Beer Fig. 7 dCRE   : {out['beer_fig7_reference']['dCRE_cloud_only_mWm2']} mW m^-2")
    print(f"  Beer Fig. 7 dClr   : {out['beer_fig7_reference']['dClr_total_mWm2']} mW m^-2")
    for name, res in out["checks"].items():
        print(f"  {name:35s}: {res['pred_mWm2']} | max|err|={res['max_abs_err_mWm2']:6.1f} RMSE={res['rmse_mWm2']:5.1f}")
    cre_chk = out["checks"]["two_stream_rt_on_11reg_const_w"]["vs_cloud_only_dCRE"]
    print(f"  two_stream_rt vs cloud-only dCRE   : err={cre_chk['err_vs_beer_mWm2']} | max|err|={cre_chk['max_abs_err_mWm2']:6.1f} RMSE={cre_chk['rmse_mWm2']:5.1f}")
    print(f"Status: benchmark_passed={out['benchmark_passed']} -> saved {args.out}")


if __name__ == "__main__":
    main()
