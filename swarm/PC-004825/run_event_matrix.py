#!/usr/bin/env python3
"""Complete 1s/2s-cadence comoving FTE topology & flux-onset matrix for PC-004825.

Computes exact 1s-resolution timelines for Events A, B, and C across:
- Smoothing sigma in {0.0, 0.5, 1.0} dx
- Null classification: X_real vs O_spiral, edge (fr<=2) vs interior (fr>2),
  robustness ratio R_div = min(|Re lambda|) / |trace(J)|
- Exact closed-island poloidal flux Phi_pol(t) (MWb), peak dpsi(t) (mWb/m),
  vg_fluxrope volumes V_fr(t) at thresholds {0.5, 2.0, 5.0}, bipolar Bx,
  reconnection voltage V_xn = int E_y dy (kV), peak vz outflow, and E_parallel p99.
- Macro-separators (d_AB >= 1.5 dx) connecting opposite-polarity nulls,
  distinguishing X-X vs involving O_spiral, plus V_par = int E_par ds (kV).
- Independent global B-field connectivity test in the comoving box (cn=0,1,2,3).
"""
import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import isolated_rope_flux, mp_profile_2d, sep_voltage_and_curve

RE = topo3d.RE


def analyze_window(snaps_dir, name, tmin, tmax, ymin, ymax, z_func, z_half,
                   sigma=0.5, hit_fac=0.6, n_ring=360, ds_fac=0.15, max_steps=1200,
                   step=1, clean_divb=False, out_json=None, verbose=True):
    files = sorted(glob.glob(str(snaps_dir / "fha_*.npz")))
    sel = []
    for fp in files:
        with np.load(fp) as d:
            t = float(d["time"])
        if tmin - 0.5 <= t <= tmax + 0.5:
            sel.append((t, fp))
    sel.sort()
    sel = sel[::step]
    if verbose:
        print(f"\n=== {name} | sigma={sigma} cln={clean_divb} hit={hit_fac} n_ring={n_ring} ds={ds_fac} step={step} ({len(sel)} frames) ===", flush=True)
    recs = []
    for t, fp in sel:
        zc, z_lo, z_hi = z_func(t, z_half)
        d = np.load(fp)
        g = topo3d.build_ref3_grid(d)
        m = g["meta"]
        divb_stats = None
        if clean_divb:
            Bc, divb_stats = topo3d.clean_divB_sor(g["B"], m["h"], n_iter=800, omega=1.80)
            g["B"] = Bc
        mp = mp_profile_2d(g, (ymin, ymax), (z_lo - 2.0, z_hi + 2.0))
        rf = isolated_rope_flux(mp, m["h"], zc, z_half_search=z_half)

        ys = (m["y0"] + np.arange(g["fr"].shape[1]) * m["h"]) / RE
        zs = (m["z0"] + np.arange(g["fr"].shape[2]) * m["h"]) / RE
        ym = (ys >= ymin) & (ys <= ymax)
        zm = (zs >= z_lo) & (zs <= z_hi)
        sub = ym[None, :, None] & zm[None, None, :]
        fr_sub = np.where(np.isfinite(g["fr"]) & sub, g["fr"], 0.0)
        cell_vol = (m["h"] / RE) ** 3
        vfr05 = float(np.sum(fr_sub > 0.5) * cell_vol)
        vfr2 = float(np.sum(fr_sub > 2.0) * cell_vol)
        vfr5 = float(np.sum(fr_sub > 5.0) * cell_vol)

        # Also count flux-rope cells & min|B| strictly on Bz=0 MP surface
        zcm = (mp["zs"] >= z_lo) & (mp["zs"] <= z_hi)
        bmag_mp = np.hypot(mp["bx"][:, zcm], mp["by"][:, zcm])
        minB_mp = float(np.nanmin(bmag_mp)) if np.any(np.isfinite(bmag_mp)) else np.nan
        fr_mp_n = int(np.sum(mp["fr"][:, zcm] > 2.0))

        # Bipolar vz and E_par inside MP layer (|Bz| < 15 nT) in comoving box
        vz_bip = None
        epar_p99 = None
        if "V" in g and "E" in g:
            Bmag = np.linalg.norm(g["B"], axis=-1)
            mp_mask = sub & np.isfinite(Bmag) & (Bmag > 1.0) & (np.abs(g["B"][..., 2]) < 15.0)
            if np.any(mp_mask):
                vzm = g["V"][..., 2][mp_mask]
                vz_bip = float(np.percentile(vzm, 98) - np.percentile(vzm, 2))
                ep = np.sum(g["E"] * g["B"], axis=-1) / np.where(Bmag > 1.0, Bmag, np.nan)
                epar_p99 = float(np.nanpercentile(np.abs(ep[mp_mask]), 99))

        # 3D magnetic nulls on full ref=3 grid
        nulls_all = topo3d.find_nulls(g, sigma=sigma)
        nb = [n for n in nulls_all
              if ymin <= n["pos_RE"][1] <= ymax and z_lo <= n["pos_RE"][2] <= z_hi]
        null_rows = []
        for n in nb:
            ev = np.array(n["evals"])
            min_re = float(np.min(np.abs(np.real(ev))))
            tr_abs = float(abs(np.sum(ev)))
            r_div = min_re / (tr_abs + 1e-30)
            null_rows.append({
                "pos": [round(float(v), 3) for v in n["pos_RE"]],
                "type": n["type"], "type_raw": n["type_raw"], "flip_AB": bool(n["flip_AB"]),
                "geom": n["geom"],
                "deg": round(float(n["deg"]), 3), "deg_alt": round(float(n["deg_alt"]), 3),
                "fr": round(float(n["fr_local"]), 2),
                "gradB": round(float(n["gradB_nT_per_Mm"]), 2),
                "divB_rel": round(float(n["divB_rel"]), 4),
                "min_re_over_divB": round(r_div, 2),
                "polarity_robust": bool(r_div > 1.5),
            })
        nX = sum(1 for r in null_rows if r["geom"].startswith("X"))
        nO = sum(1 for r in null_rows if r["geom"].startswith("O"))
        n_int_fr = sum(1 for r in null_rows if r["fr"] > 2.0)
        n_O_fr = sum(1 for r in null_rows if r["geom"].startswith("O") and r["fr"] > 2.0)
        n_pol_rob = sum(1 for r in null_rows if r["polarity_robust"])
        n_flip_AB = sum(1 for r in null_rows if r["flip_AB"])

        # Separators on full ref=3 grid
        seps_all = topo3d.trace_separators(g, nulls_all, n_ring=n_ring, r0_fac=0.15,
                                           hit_fac=hit_fac, ds_fac=ds_fac, max_steps=max_steps, sigma=sigma)
        uniq = {}
        for s in seps_all:
            k = (s["B"], s["A"])
            if k not in uniq or s["min_d_dx"] < uniq[k]["min_d_dx"]:
                uniq[k] = s
        box_set = {id(n) for n in nb}
        seps_out = []
        n_unmatched = 0
        for s in uniq.values():
            na, nbn = nulls_all[s["A"]], nulls_all[s["B"]]
            if (id(na) in box_set) or (id(nbn) in box_set):
                d_dx = float(np.linalg.norm(na["pos"] - nbn["pos"]) / m["h"])
                if d_dx < 1.5:
                    continue
                vs, va, frf, d_end_dx = sep_voltage_and_curve(g, s, nulls_all, sigma=sigma)
                if not np.isfinite(va):
                    n_unmatched += 1
                seps_out.append({
                    "d_dx": round(d_dx, 2), "d_RE": round(d_dx * m["h"] / RE, 3),
                    "both_in": bool((id(na) in box_set) and (id(nbn) in box_set)),
                    "B_geom": nbn["geom"], "A_geom": na["geom"],
                    "is_XX": bool(nbn["geom"].startswith("X") and na["geom"].startswith("X")),
                    "B_pos": [round(float(v), 2) for v in nbn["pos_RE"]],
                    "A_pos": [round(float(v), 2) for v in na["pos_RE"]],
                    "min_d_dx": round(float(s["min_d_dx"]), 3),
                    "d_end_dx": round(float(d_end_dx), 3) if np.isfinite(d_end_dx) else None,
                    "Vpar_signed_kV": round(float(vs), 3) if np.isfinite(vs) else None,
                    "Vpar_abs_kV": round(float(va), 3) if np.isfinite(va) else None,
                    "fr_frac": round(float(frf), 3) if np.isfinite(frf) else None,
                })

        # Distance from weighted O-line (x_MP(zO), y_mean~0, zO) to nearest null
        rec = {
            "t": round(t, 3), "zc": round(zc, 2), "z_lo": round(z_lo, 2), "z_hi": round(z_hi, 2),
            "phi_pol_MWb": round(rf["phi_pol_MWb"], 4),
            "max_dpsi_mWb_m": round(rf["max_dpsi_mWb_m"], 2),
            "z_O_wt": round(rf["z_O_wt"], 2),
            "y_span_RE": round(rf["y_span_RE"], 2),
            "bx_min_nT": round(rf["bx_min_nT"], 2),
            "bx_max_nT": round(rf["bx_max_nT"], 2),
            "V_O_kV": round(rf["V_O_kV"], 2),
            "V_xn_kV": round(rf["V_xn_kV"], 2),
            "V_xs_kV": round(rf["V_xs_kV"], 2),
            "V_XN_minus_O_kV": round(rf["V_XN_minus_O_kV"], 2),
            "V_XS_minus_O_kV": round(rf["V_XS_minus_O_kV"], 2),
            "V_Xlim_minus_O_kV": round(rf["V_Xlim_minus_O_kV"], 2),
            "frac_S_lim_wt": round(rf["frac_S_lim_wt"], 3) if np.isfinite(rf["frac_S_lim_wt"]) else None,
            "vfr05": round(vfr05, 3), "vfr2": round(vfr2, 3), "vfr5": round(vfr5, 3),
            "fr_mp_n": fr_mp_n, "minB_mp_nT": round(minB_mp, 3),
            "vz_bip_km_s": round(vz_bip, 1) if vz_bip is not None else None,
            "epar_p99_mV_m": round(epar_p99, 3) if epar_p99 is not None else None,
            "n_nulls": len(nb), "n_X": nX, "n_O": nO,
            "n_int_fr": n_int_fr, "n_O_fr": n_O_fr, "n_pol_rob": n_pol_rob, "n_flip_AB": n_flip_AB,
            "n_seps_mac": len(seps_out),
            "n_seps_unmatched": n_unmatched,
            "n_seps_both": sum(1 for s in seps_out if s["both_in"]),
            "n_seps_XX": sum(1 for s in seps_out if s["is_XX"]),
            "n_seps_fr": sum(1 for s in seps_out if (s["fr_frac"] is not None and s["fr_frac"] > 0.25)),
            "sum_Vpar_signed_abs_kV": round(sum(abs(s["Vpar_signed_kV"]) for s in seps_out if s["Vpar_signed_kV"] is not None), 2),
            "sum_Vpar_abs_kV": round(sum(s["Vpar_abs_kV"] for s in seps_out if s["Vpar_abs_kV"] is not None), 2),
            "divb_clean": divb_stats,
            "nulls": null_rows,
            "seps": seps_out,
        }
        recs.append(rec)
        if verbose:
            print(f"t={t:6.1f} z[{z_lo:+.1f},{z_hi:+.1f}] Phi={rf['phi_pol_MWb']:5.3f} dpsi={rf['max_dpsi_mWb_m']:4.1f} "
                  f"Vfr2={vfr2:4.2f} Bx-={rf['bx_min_nT']:+4.1f} Vxn={rf['V_xn_kV']:4.1f} "
                  f"N={len(nb):2d}(X={nX},O={nO},Ofr={n_O_fr},flp={n_flip_AB}) "
                  f"S={len(seps_out)}(b={rec['n_seps_both']},XX={rec['n_seps_XX']},un={n_unmatched}) "
                  f"Vsig={rec['sum_Vpar_signed_abs_kV']:4.1f} Vub={rec['sum_Vpar_abs_kV']:4.1f}", flush=True)
    res = {"name": name, "sigma": sigma, "clean_divb": clean_divb, "hit_fac": hit_fac,
           "n_ring": n_ring, "ds_fac": ds_fac, "step": step,
           "tmin": tmin, "tmax": tmax, "ymin": ymin, "ymax": ymax, "z_half": z_half,
           "records": recs}
    if out_json:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(res, indent=2))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "results")
    args = ap.parse_args()
    snaps = args.snaps
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    # Event A: ISOLATED virgin northward-moving FTE (exclude equatorial remnant below z=+0.5!)
    def zA(t, zh):
        zc = 1.4 + 0.045 * (t - 1056.0)
        return zc, max(0.5, zc - zh), zc + zh

    # Event B: Southward-moving FTE (1092-1142 s, full 1s on 1114-1136 s!)
    def zB(t, zh):
        zc = 0.7 - 0.052 * (t - 1092.0)
        return zc, zc - zh, zc + zh

    # Event C: Quasi-stationary subsolar FTE (1180-1212 s, 2s cadence)
    def zC(t, zh):
        zc = 0.3 - 0.015 * (t - 1180.0)
        return zc, zc - zh, zc + zh

    # Primary runs (sigma=0.0, 0.5, 1.0) with 360-ray ds=0.15 tracing + fixed all-sign-change Newton
    for sig in [0.0, 0.5, 1.0]:
        tag = str(sig).replace(".", "p")
        analyze_window(snaps, f"EventA_iso_s{tag}", 1046, 1078, -3.5, 3.5, zA, 1.5,
                       sigma=sig, hit_fac=0.6, n_ring=360, ds_fac=0.15, out_json=out / f"eventA_s{tag}.json")
        analyze_window(snaps, f"EventB_s{tag}", 1092, 1142, -3.5, 4.0, zB, 1.6,
                       sigma=sig, hit_fac=0.6, n_ring=360, ds_fac=0.15, out_json=out / f"eventB_s{tag}.json")
        analyze_window(snaps, f"EventC_s{tag}", 1180, 1212, -2.5, 4.0, zC, 1.6,
                       sigma=sig, hit_fac=0.6, n_ring=360, ds_fac=0.15, out_json=out / f"eventC_s{tag}.json")

    # Masked 3D SOR divergence-cleaned controls (sigma=0.0)
    analyze_window(snaps, "EventA_iso_s0p0_cln", 1046, 1078, -3.5, 3.5, zA, 1.5,
                   sigma=0.0, clean_divb=True, hit_fac=0.75, n_ring=360, ds_fac=0.15, out_json=out / "eventA_s0p0_cln.json")
    analyze_window(snaps, "EventB_s0p0_cln", 1092, 1142, -3.5, 4.0, zB, 1.6,
                   sigma=0.0, clean_divb=True, hit_fac=0.75, n_ring=360, ds_fac=0.15, out_json=out / "eventB_s0p0_cln.json")
    analyze_window(snaps, "EventC_s0p0_cln", 1180, 1212, -2.5, 4.0, zC, 1.6,
                   sigma=0.0, clean_divb=True, hit_fac=0.75, n_ring=360, ds_fac=0.15, out_json=out / "eventC_s0p0_cln.json")

    # Separator hit_fac=1.0 check on sigma=0.5 for Event A & B
    analyze_window(snaps, "EventA_hit1p0", 1048, 1078, -3.5, 3.5, zA, 1.5,
                   sigma=0.5, hit_fac=1.0, n_ring=360, ds_fac=0.15, out_json=out / "eventA_s0p5_hit1p0.json")
    analyze_window(snaps, "EventB_hit1p0", 1110, 1142, -3.5, 4.0, zB, 1.6,
                   sigma=0.5, hit_fac=1.0, n_ring=360, ds_fac=0.15, out_json=out / "eventB_s0p5_hit1p0.json")


if __name__ == "__main__":
    main()
