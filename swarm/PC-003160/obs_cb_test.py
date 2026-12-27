#!/usr/bin/env python3
"""
PC-003160 Pillar C: Multi-Spacecraft In-Situ Observational Test of
Asymmetric Critical Balance (z^+ vs z^-), Local-Mean-Field Directional Stability
(Wang et al. 2016 / Oughton & Matthaeus 2020 + Theorem 4 Outer-Scale Stability Remedy),
and Nonpropagating/Compressible Contamination Across 13.3 R_sun to 1.0 au
(PSP, Solar Orbiter, and Wind).

Uses strictly single-sector, HCS-free high-Alfvenicity windows from cached NASA SPDF CDFs
in .tmp/PC-004218/cdfs/, .tmp/PC-007907/psp_solo/, and .tmp/PC-007907/wind/.
"""
import datetime
import glob
import json
import math
import os
import sys
import numpy as np
import pandas as pd

LOCAL_SP = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(LOCAL_SP) and LOCAL_SP not in sys.path:
    sys.path.insert(0, LOCAL_SP)
import cdflib

SUB_DIR = os.path.abspath("submission/PC-003160")
os.makedirs(SUB_DIR, exist_ok=True)
VA_COEFF = 21.812133


def ts_utc(s):
    return datetime.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=datetime.timezone.utc).timestamp()


def load_psp_window(t0_str, t1_str, dt=3.0):
    t0, t1 = ts_utc(t0_str), ts_utc(t1_str)
    days = sorted({datetime.datetime.utcfromtimestamp(t).strftime("%Y%m%d") for t in [t0, t1]})
    tm_l, bm_l, tp_l, vp_l, np_l = [], [], [], [], []
    for d in days:
        ms = [p for p in [f".tmp/PC-004218/cdfs/psp_mag_{d}.cdf", f".tmp/PC-007907/psp_solo/psp_mag_{d}.cdf"] if os.path.exists(p)]
        ps = [p for p in [f".tmp/PC-004218/cdfs/psp_spi_{d}.cdf", f".tmp/PC-007907/psp_solo/psp_spi_{d}.cdf"] if os.path.exists(p)]
        if not (ms and ps):
            continue
        cm = cdflib.CDF(ms[0])
        tm = cdflib.cdfepoch.unixtime(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        bm = np.asarray(cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)
        okm = np.all(np.isfinite(bm) & (np.abs(bm) < 1e5), axis=1) & (tm >= t0 - 30) & (tm <= t1 + 30)
        tm_l.append(tm[okm]); bm_l.append(bm[okm])
        cp = cdflib.CDF(ps[0])
        tp = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
        vp = np.asarray(cp.varget("VEL_RTN_SUN"), dtype=np.float64)
        npv = np.asarray(cp.varget("DENS"), dtype=np.float64)
        qf = np.asarray(cp.varget("QUALITY_FLAG"), dtype=np.int64)
        okp = ((qf & 0x0D09) == 0) & np.all(np.isfinite(vp) & (np.abs(vp) < 5000), axis=1) & np.isfinite(npv) & (npv > 0) & (npv < 1e6) & (tp >= t0 - 30) & (tp <= t1 + 30)
        tp_l.append(tp[okp]); vp_l.append(vp[okp]); np_l.append(npv[okp])
    if not tm_l or not tp_l:
        return None
    tm, bm = np.concatenate(tm_l), np.vstack(bm_l)
    tp, vp, npv = np.concatenate(tp_l), np.vstack(vp_l), np.concatenate(np_l)
    if len(tm) < 100 or len(tp) < 100:
        return None
    grid = np.arange(max(t0, tm[0], tp[0]), min(t1, tm[-1], tp[-1]), dt)
    if len(grid) < 200:
        return None
    B_g = np.column_stack([np.interp(grid, tm, bm[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, vp[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


def load_solo_window(t0_str, t1_str, dt=4.0):
    t0, t1 = ts_utc(t0_str), ts_utc(t1_str)
    days = sorted({datetime.datetime.utcfromtimestamp(t).strftime("%Y%m%d") for t in [t0, t1]})
    tm_l, bm_l, tp_l, vp_l, np_l = [], [], [], [], []
    for d in days:
        ms = [p for p in [f".tmp/PC-004218/cdfs/solo_mag_{d}.cdf", f".tmp/PC-007907/psp_solo/solo_mag_{d}.cdf"] if os.path.exists(p)]
        ps = [p for p in [f".tmp/PC-004218/cdfs/solo_pas_{d}.cdf", f".tmp/PC-007907/psp_solo/solo_pas_{d}.cdf"] if os.path.exists(p)]
        if not (ms and ps):
            continue
        cm = cdflib.CDF(ms[0])
        tm = cdflib.cdfepoch.unixtime(cm.varget("EPOCH"))
        bm = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
        qfm = np.asarray(cm.varget("QUALITY_FLAG"), dtype=np.int32)
        okm = (qfm >= 2) & np.all(np.isfinite(bm) & (np.abs(bm) < 1e5), axis=1) & (tm >= t0 - 30) & (tm <= t1 + 30)
        tm_l.append(tm[okm]); bm_l.append(bm[okm])
        cp = cdflib.CDF(ps[0])
        tp = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
        vp = np.asarray(cp.varget("V_RTN"), dtype=np.float64)
        npv = np.asarray(cp.varget("N"), dtype=np.float64)
        qfp = np.asarray(cp.varget("quality_factor"), dtype=np.float64)
        okp = np.all(np.isfinite(vp) & (np.abs(vp) < 5000), axis=1) & np.isfinite(npv) & (npv > 0) & (npv < 1e5) & (qfp >= 0) & (qfp <= 0.25) & (tp >= t0 - 30) & (tp <= t1 + 30)
        tp_l.append(tp[okp]); vp_l.append(vp[okp]); np_l.append(npv[okp])
    if not tm_l or not tp_l:
        return None
    tm, bm = np.concatenate(tm_l), np.vstack(bm_l)
    tp, vp, npv = np.concatenate(tp_l), np.vstack(vp_l), np.concatenate(np_l)
    if len(tm) < 100 or len(tp) < 100:
        return None
    grid = np.arange(max(t0, tm[0], tp[0]), min(t1, tm[-1], tp[-1]), dt)
    if len(grid) < 200:
        return None
    B_g = np.column_stack([np.interp(grid, tm, bm[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, vp[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


def load_wind_window(date_str, h0, dur_h=8, dt=3.0):
    mfi_p = f".tmp/PC-007907/wind/mfi_{date_str}.cdf"
    pm_p = f".tmp/PC-007907/wind/pm_{date_str}.cdf"
    if not (os.path.exists(mfi_p) and os.path.exists(pm_p)):
        return None
    dt0 = datetime.datetime.strptime(date_str, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
    t0 = dt0.timestamp() + h0 * 3600.0
    t1 = t0 + dur_h * 3600.0
    cm = cdflib.CDF(mfi_p)
    tm = cdflib.cdfepoch.unixtime(cm.varget("Epoch3"))
    bm = np.asarray(cm.varget("B3GSE"), dtype=np.float64)
    okm = np.all(np.isfinite(bm) & (np.abs(bm) < 1e4), axis=1) & (tm >= t0 - 30) & (tm <= t1 + 30)
    cp = cdflib.CDF(pm_p)
    tp = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
    vp = np.asarray(cp.varget("P_VELS"), dtype=np.float64)
    npv = np.asarray(cp.varget("P_DENS"), dtype=np.float64)
    okp = np.all(np.isfinite(vp) & (np.abs(vp) < 1e4), axis=1) & np.isfinite(npv) & (npv > 0) & (npv < 1e4) & (tp >= t0 - 30) & (tp <= t1 + 30)
    if np.sum(okm) < 200 or np.sum(okp) < 200:
        return None
    B_rtn = np.column_stack([-bm[okm, 0], -bm[okm, 1], bm[okm, 2]])
    V_rtn = np.column_stack([-vp[okp, 0], -vp[okp, 1], vp[okp, 2]])
    tm, tp, npv = tm[okm], tp[okp], npv[okp]
    grid = np.arange(max(t0, tm[0], tp[0]), min(t1, tm[-1], tp[-1]), dt)
    if len(grid) < 400:
        return None
    B_g = np.column_stack([np.interp(grid, tm, B_rtn[:, c]) for c in range(3)])
    V_g = np.column_stack([np.interp(grid, tp, V_rtn[:, c]) for c in range(3)])
    N_g = np.interp(grid, tp, npv)
    return B_g, V_g, N_g


def analyze_obs_ensemble(name, segs, dt, lag_secs):
    """Per-segment polarity-rectified local-mean-field structure functions S2^+(ell), S2^-(ell),
    directional-stability conditioning (Wang+16 fixed cuts + Theorem 4 outer-scale cut),
    and compressibility/residual-energy nonpropagating exclusion."""
    # Rectify each segment individually using its OWN sector polarity (eliminates sector cancellation!)
    B_list, Bo_list, V_list, N_list, pol_list = [], [], [], [], []
    w_out = max(5, int(round(600.0 / dt)))
    ker = np.ones(w_out) / w_out
    sc_seg, sr_seg, dbb_seg, vsw_seg, va_seg = [], [], [], [], []

    for B, V, N in segs:
        n_med = float(np.median(N))
        B_med_vec = np.median(B, axis=0)
        # Outward Parker sector polarity: use sign(B_R - B_T*tan(Phi_P)) or simply sign(mean(B_R)) for single-sector windows
        # Even better: determine outward Elsasser polarity directly from sign(-<dv.db>) since solar wind Alfven waves are outward!
        b_alf = VA_COEFF * B / math.sqrt(n_med)
        dv = V - np.mean(V, axis=0)
        db = b_alf - np.mean(b_alf, axis=0)
        dv2 = float(np.mean(np.sum(dv**2, axis=1)))
        db2 = float(np.mean(np.sum(db**2, axis=1)))
        dvdb = float(np.mean(np.sum(dv * db, axis=1)))
        pol = 1.0 if dvdb <= 0.0 else -1.0  # outward waves have dv = -pol * db
        sc = (-2.0 * pol * dvdb) / max(dv2 + db2, 1e-12)
        sr = (dv2 - db2) / max(dv2 + db2, 1e-12)
        B_mag = np.linalg.norm(B, axis=1)
        dbb = math.sqrt(np.mean(np.sum((B - np.mean(B, axis=0))**2, axis=1))) / float(np.mean(B_mag))
        sc_seg.append(sc); sr_seg.append(sr); dbb_seg.append(dbb)
        vsw_seg.append(float(np.median(np.linalg.norm(V, axis=1))))
        va_seg.append(float(VA_COEFF * np.median(B_mag) / math.sqrt(n_med)))
        Bo = np.column_stack([np.convolve(B[:, c], ker, mode="same") for c in range(3)])
        B_list.append(B); Bo_list.append(Bo); V_list.append(V); N_list.append(N); pol_list.append(pol)

    v_sw = float(np.median(vsw_seg))
    vA_med = float(np.median(va_seg))
    res = {
        "name": name, "dt_s": dt, "n_segments": len(segs),
        "bulk": {
            "n_pts": int(sum(len(x) for x in N_list)),
            "v_sw_kms": round(v_sw, 1), "vA_kms": round(vA_med, 1),
            "sigma_c_med": round(float(np.median(sc_seg)), 3),
            "sigma_r_med": round(float(np.median(sr_seg)), 3),
            "dB_over_B0_med": round(float(np.median(dbb_seg)), 3),
        },
        "by_cut": {},
    }

    cut_degs = [10.0, 20.0, 45.0, 180.0, -25.0]
    for cdeg in cut_degs:
        crad = math.radians(abs(cdeg))
        is_outer = (cdeg < 0)
        for clean_mode in [0, 1]:
            key = f"{'outer' if is_outer else 'cut'}{int(abs(cdeg))}_clean{clean_mode}"
            rows = []
            for tau in lag_secs:
                h = max(1, int(round(0.5 * tau / dt)))
                tau_eff = 2.0 * h * dt
                ell_km = v_sw * tau_eff
                sp_par, sm_par, sb_par = [], [], []
                sp_perp, sm_perp, sb_perp, sin_perp = [], [], [], []
                n_all, n_keep = 0, 0
                for B, Bo, V, N, pol in zip(B_list, Bo_list, V_list, N_list, pol_list):
                    if len(N) < 2 * h + 10:
                        continue
                    step = max(1, h // 4)
                    i0 = np.arange(h, len(N) - h, step)
                    im, ip = i0 - h, i0 + h
                    n_all += len(i0)

                    B_loc = 0.25 * B[im] + 0.5 * B[i0] + 0.25 * B[ip]
                    V_loc = 0.25 * V[im] + 0.5 * V[i0] + 0.25 * V[ip]
                    N_loc = 0.25 * N[im] + 0.5 * N[i0] + 0.25 * N[ip]
                    Bl_m = np.linalg.norm(B_loc, axis=1)
                    Vl_m = np.linalg.norm(V_loc, axis=1)
                    Bm_m = np.linalg.norm(B[im], axis=1)
                    Bp_m = np.linalg.norm(B[ip], axis=1)

                    c1 = np.clip(np.sum(B[im] * B_loc, axis=1) / np.maximum(Bm_m * Bl_m, 1e-12), -1, 1)
                    c2 = np.clip(np.sum(B[ip] * B_loc, axis=1) / np.maximum(Bp_m * Bl_m, 1e-12), -1, 1)
                    c3 = np.clip(np.sum(B[im] * B[ip], axis=1) / np.maximum(Bm_m * Bp_m, 1e-12), -1, 1)
                    dth = np.maximum(np.maximum(np.arccos(c1), np.arccos(c2)), np.arccos(c3))

                    ho = w_out // 2
                    i0_m = np.maximum(i0 - ho, 0); i0_p = np.minimum(i0 + ho, len(N) - 1)
                    co_ang = np.clip(np.sum(Bo[i0_m] * Bo[i0_p], axis=1) / np.maximum(np.linalg.norm(Bo[i0_m], axis=1) * np.linalg.norm(Bo[i0_p], axis=1), 1e-12), -1, 1)
                    dth_outer = np.arccos(co_ang)

                    cos_vb = np.clip(np.abs(np.sum(V_loc * B_loc, axis=1) / np.maximum(Vl_m * Bl_m, 1e-12)), 0, 1)
                    th_vb = np.degrees(np.arccos(cos_vb))

                    dv = V[ip] - V[im]; dB = B[ip] - B[im]
                    db = VA_COEFF * dB / np.sqrt(np.maximum(N_loc, 1e-6))[:, None]
                    dzp = dv - pol * db; dzm = dv + pol * db
                    dp2 = np.sum(dzp**2, axis=1); dm2 = np.sum(dzm**2, axis=1)
                    db2 = np.sum(db**2, axis=1); du2 = np.sum(dv**2, axis=1)
                    comp_B = np.abs(Bp_m - Bm_m) / np.maximum(np.linalg.norm(dB, axis=1), 1e-12)
                    sr_i = (du2 - db2) / np.maximum(du2 + db2, 1e-12)

                    keep = (dth_outer <= crad) if is_outer else (dth <= crad)
                    if clean_mode == 1:
                        keep &= (comp_B < 0.25) & (np.abs(sr_i) < 0.55)
                    n_keep += int(np.sum(keep))

                    m_par = keep & (th_vb <= 25.0)
                    m_perp = keep & (th_vb >= 65.0)
                    if np.any(m_par):
                        sp_par.append(dp2[m_par]); sm_par.append(dm2[m_par]); sb_par.append(db2[m_par])
                    if np.any(m_perp):
                        sp_perp.append(dp2[m_perp]); sm_perp.append(dm2[m_perp]); sb_perp.append(db2[m_perp])
                        cr = np.linalg.norm(np.cross(dzp[m_perp], dzm[m_perp]), axis=1)
                        sin_perp.append(cr / np.maximum(np.sqrt(dp2[m_perp] * dm2[m_perp]), 1e-12))

                def mcat(lst):
                    if not lst: return (0, np.nan)
                    a = np.concatenate(lst)
                    return (int(len(a)), float(np.mean(a)))

                n_pa, s2p_pa = mcat(sp_par); _, s2m_pa = mcat(sm_par); _, s2b_pa = mcat(sb_par)
                n_pe, s2p_pe = mcat(sp_perp); _, s2m_pe = mcat(sm_perp); _, s2b_pe = mcat(sb_perp)
                _, sth_pe = mcat(sin_perp)
                rows.append({
                    "tau_s": tau_eff, "ell_km": ell_km, "keep_frac": n_keep / max(n_all, 1),
                    "n_par": n_pa, "n_perp": n_pe,
                    "S2p_par": s2p_pa, "S2m_par": s2m_pa, "S2b_par": s2b_pa,
                    "S2p_perp": s2p_pe, "S2m_perp": s2m_pe, "S2b_perp": s2b_pe,
                    "sin_th_perp": sth_pe,
                })

            ells = np.array([r["ell_km"] for r in rows])
            def fit_sl(vals, counts):
                v = np.array(vals, float); c = np.array(counts)
                ok = np.isfinite(v) & (v > 0) & (c >= 30)
                return float(np.polyfit(np.log(ells[ok]), np.log(v[ok]), 1)[0]) if np.sum(ok) >= 3 else np.nan

            zb_pa = fit_sl([r["S2b_par"] for r in rows], [r["n_par"] for r in rows])
            zb_pe = fit_sl([r["S2b_perp"] for r in rows], [r["n_perp"] for r in rows])
            zp_pa = fit_sl([r["S2p_par"] for r in rows], [r["n_par"] for r in rows])
            zp_pe = fit_sl([r["S2p_perp"] for r in rows], [r["n_perp"] for r in rows])
            zm_pa = fit_sl([r["S2m_par"] for r in rows], [r["n_par"] for r in rows])
            zm_pe = fit_sl([r["S2m_perp"] for r in rows], [r["n_perp"] for r in rows])

            def infer_chi(s2_par_k, s2_perp_k, adv_perp_k):
                vp = np.array([r[s2_par_k] for r in rows], float); cp = np.array([r["n_par"] for r in rows])
                ok = np.isfinite(vp) & (vp > 0) & (cp >= 30)
                if np.sum(ok) < 3: return []
                sl, ic = np.polyfit(np.log(ells[ok]), np.log(vp[ok]), 1)
                if sl <= 0.15: return []
                out_c = []
                for r in rows:
                    if r["n_perp"] >= 30 and np.isfinite(r[s2_perp_k]) and r[s2_perp_k] > 0 and np.isfinite(r[adv_perp_k]) and r[adv_perp_k] > 0:
                        ell_par = math.exp((math.log(r[s2_perp_k]) - ic) / sl)
                        dz_adv = math.sqrt(r[adv_perp_k])
                        st = r["sin_th_perp"] if np.isfinite(r["sin_th_perp"]) else 1.0
                        cb = (ell_par / vA_med) / (r["ell_km"] / dz_adv)
                        out_c.append({"tau_s": r["tau_s"], "ell_par_over_perp": ell_par / r["ell_km"], "chi_bare": cb, "chi_al": cb * st})
                return out_c

            cm = infer_chi("S2m_par", "S2m_perp", "S2p_perp")
            cp = infer_chi("S2p_par", "S2p_perp", "S2m_perp")
            res["by_cut"][key] = {
                "cut_deg": cdeg, "clean_mode": clean_mode,
                "alpha_B_par": round(-(1.0 + zb_pa), 3) if np.isfinite(zb_pa) else None,
                "alpha_B_perp": round(-(1.0 + zb_pe), 3) if np.isfinite(zb_pe) else None,
                "alpha_zp_par": round(-(1.0 + zp_pa), 3) if np.isfinite(zp_pa) else None,
                "alpha_zp_perp": round(-(1.0 + zp_pe), 3) if np.isfinite(zp_pe) else None,
                "alpha_zm_par": round(-(1.0 + zm_pa), 3) if np.isfinite(zm_pa) else None,
                "alpha_zm_perp": round(-(1.0 + zm_pe), 3) if np.isfinite(zm_pe) else None,
                "med_chi_m_al": round(float(np.median([x["chi_al"] for x in cm])), 3) if cm else None,
                "med_chi_m_bare": round(float(np.median([x["chi_bare"] for x in cm])), 3) if cm else None,
                "med_chi_p_al": round(float(np.median([x["chi_al"] for x in cp])), 3) if cp else None,
                "med_chi_p_bare": round(float(np.median([x["chi_bare"] for x in cp])), 3) if cp else None,
                "med_keep_frac": round(float(np.median([r["keep_frac"] for r in rows])), 3),
                "keep_small_to_large": [round(rows[0]["keep_frac"], 3), round(rows[-1]["keep_frac"], 3)],
                "rows": rows,
            }
    return res


def main():
    out = {}

    # 1. PSP single-sector high-sigma_c inner-heliosphere windows (13.3-25.1 Rs, verified HCS-free!)
    psp_wins = [
        ("2022-02-25 14:00", "2022-02-25 22:00"),  # Ep3b 13.3 Rs
        ("2022-05-31 00:00", "2022-05-31 12:00"),  # Ep4  25.1 Rs
        ("2023-03-17 22:00", "2023-03-18 06:00"),  # Ep7  13.6 Rs
        ("2024-03-31 10:00", "2024-04-01 04:00"),  # Ep10 25.1 Rs
    ]
    psp_segs = [r for s0, s1 in psp_wins if (r := load_psp_window(s0, s1, 3.0)) is not None]
    if psp_segs:
        out["PSP_inner_13_25Rs"] = analyze_obs_ensemble("PSP_inner_13_25Rs", psp_segs, 3.0, [12, 24, 48, 96, 192, 384])

    # 2. Solar Orbiter single-sector mid-heliosphere windows (0.30-0.94 au, verified HCS-free!)
    solo_wins = [
        ("2022-02-27 06:00", "2022-02-27 20:00"),  # Ep3b 0.59 au
        ("2022-06-02 18:00", "2022-06-03 08:00"),  # Ep4  0.94 au
        ("2023-03-19 04:00", "2023-03-19 16:00"),  # Ep7  0.53 au
        ("2024-04-01 22:00", "2024-04-02 12:00"),  # Ep10 0.30 au
    ]
    solo_segs = [r for s0, s1 in solo_wins if (r := load_solo_window(s0, s1, 4.0)) is not None]
    if solo_segs:
        out["SolO_mid_0.30_0.94au"] = analyze_obs_ensemble("SolO_mid_0.30_0.94au", solo_segs, 4.0, [16, 32, 64, 128, 256, 512])

    # 3. Wind 1.0 au single-sector high-sigma_c slow Alfvenic intervals (from PC-007907 verified catalogue!)
    wdf = pd.read_csv("submission/PC-007907/wind_intervals_summary.csv")
    # Pick top 12 highest-|sigma_c| single-sector Wind 8-hr intervals!
    wdf["abs_sc"] = wdf["sc"].abs()
    wtop = wdf.sort_values("abs_sc", ascending=False).head(15)
    wind_segs = []
    for _, row in wtop.iterrows():
        r = load_wind_window(str(int(row["date"])), int(row["h0"]), dur_h=8, dt=3.0)
        if r is not None:
            wind_segs.append(r)
    if wind_segs:
        out["Wind_1au_Alfvenic"] = analyze_obs_ensemble("Wind_1au_Alfvenic", wind_segs, 3.0, [18, 36, 72, 144, 288, 576])

    out_path = os.path.join(SUB_DIR, "obs_cb_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")
    for k, v in out.items():
        print(f"\n=== {k}: n_seg={v['n_segments']}, bulk={v['bulk']} ===")
        for ck in ["cut10_clean0", "cut20_clean0", "cut45_clean0", "cut180_clean0", "outer25_clean0", "outer25_clean1", "cut180_clean1"]:
            c = v["by_cut"][ck]
            print(f"  {ck:15s}: keep={c['med_keep_frac']:.3f} ({c['keep_small_to_large']}) | aB={c['alpha_B_par']}/{c['alpha_B_perp']} | "
                  f"azp={c['alpha_zp_par']}/{c['alpha_zp_perp']} | chi-_al={c['med_chi_m_al']} (bare={c['med_chi_m_bare']}) | chi+_al={c['med_chi_p_al']} (bare={c['med_chi_p_bare']})")


if __name__ == "__main__":
    main()
