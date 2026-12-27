#!/usr/bin/env python3
"""
Recompute ONLY the SCET entries in submission/PC-001497/outputs_target_a.json
after fixing J~^2 * S~ truncation to exact O(alpha_s^{f_ord}) in thrust_engine.py,
and separating pure mu_H = e_H * Q from e_H-coupled-to-mu_s (2412.15164 Table 2).
Uses at most 2 parallel processes (OMP_NUM_THREADS=1 each).
"""
import concurrent.futures
import json
import math
import os
import sys
import time
import numpy as np
from scipy.interpolate import CubicSpline

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import thrust_engine as te
import run_target_a as rta

Q_MZ = 91.1876


def _run_window_scet(args):
    wname, mask_list, a91 = args
    mask = np.array(mask_list, dtype=bool)
    out_w = {}
    def make_scet(gap_scheme="msbar", deriv_mode="fixed_mu", np_model="shift"):
        def ev(t, p):
            al = p[0]
            spec = lambda tp: te.scet_cumulant_and_diff(tp, al, order=3, profile_scheme="2024",
                                                        gap_scheme=gap_scheme, deriv_mode=deriv_mode,
                                                        include_f1_ns=True, norm_to="sigma_had", Q=Q_MZ)
            if np_model == "shape_func_rgap":
                t_sp = np.geomspace(0.005, 0.42, 110)
                s_sp = spec(t_sp)
                fin = np.isfinite(s_sp) & (np.abs(s_sp) < 1e4)
                if fin.sum() < 10:
                    return np.full_like(np.asarray(t, dtype=float), 1e12)
                cs = CubicSpline(np.log(t_sp[fin]), np.maximum(0.0, s_sp[fin]), extrapolate=False)
                t_lo_ok = float(t_sp[fin][0])
                def spec_fast(tp):
                    tp = np.asarray(tp, dtype=float)
                    ok = (tp >= t_lo_ok) & (tp <= 0.42)
                    out = np.zeros_like(tp)
                    if np.any(ok):
                        out[ok] = np.maximum(0.0, cs(np.log(tp[ok])))
                    return out
                return te.convolve_np(t, spec_fast, model="shape_func_rgap", params=(p[1],), Q=Q_MZ, n_grid=80)
            return te.convolve_np(t, spec, model="shift", params=(p[1],), Q=Q_MZ)
        return ev

    specs = [
        ("SCET N3LL' (fixed_mu, MSbar) + shift", dict(gap_scheme="msbar", deriv_mode="fixed_mu", np_model="shift"), (0.116, 0.40), ((0.095, 0.135), (0.05, 1.5))),
        ("SCET N3LL' (fixed_mu, R-gap) + shift", dict(gap_scheme="rgap", deriv_mode="fixed_mu", np_model="shift"), (0.114, 0.35), ((0.095, 0.135), (0.05, 1.5))),
        ("SCET N3LL' (R-gap) + shape_func R-gap", dict(gap_scheme="rgap", deriv_mode="fixed_mu", np_model="shape_func_rgap"), (0.114, 0.35), ((0.095, 0.135), (0.08, 1.5))),
    ]
    for lbl, kw, init_p, bnds in specs:
        t0 = time.time()
        ev = make_scet(**kw)
        r0 = rta.fit_2param(a91, mask, ev, init=init_p, bounds=bnds, rho=0.0)
        r5 = rta.fit_2param(a91, mask, ev, init=tuple(r0["params"]), bounds=bnds, rho=0.5)
        out_w[lbl] = {"rho0": r0, "rho05": r5}
        print(f"  [{wname}] {lbl:40s}: a_s={r0['params'][0]:.4f}±{r0['errors'][0]:.4f}, Ω1={r0['params'][1]:.4f}±{r0['errors'][1]:.4f}, χ²/d={r0['chi2_dof']:.3f} (ρ=.5: {r5['params'][0]:.4f}, {r5['chi2_dof']:.3f}) {'[BND]' if r0['hit_bound'] else ''} ({time.time()-t0:.1f}s)", flush=True)
    return wname, out_w


def main():
    t0 = time.time()
    path = os.path.join(BASE_DIR, "outputs_target_a.json")
    out = json.load(open(path))

    # 1. SCET fixed-scale vs FO O(a_s^3)
    print("=== 1. SCET fixed-scale (truncated J^2*S, sigma_had) vs FO O(a_s^3) ===", flush=True)
    taus_chk = np.array([0.04, 0.08, 0.12, 0.20])
    a_sm = 0.01 / math.pi
    R1, R2, R3 = te.fo_singular_cum_coeffs(taus_chk, nf=5)
    R_fo = 1.0 + a_sm * R1 + a_sm**2 * R2 + a_sm**3 * R3
    scet_f = te.scet_cumulant_and_diff(taus_chk, 0.01, order=3, profile_scheme="fixed", include_f1_ns=False, deriv_mode="cumulant_only", norm_to="sigma_had")
    rel_scet = float(np.max(np.abs(scet_f - R_fo) / R_fo))
    h = 1e-3 * taus_chk
    R1p, R2p, R3p = te.fo_singular_cum_coeffs(taus_chk + h, nf=5)
    R1m, R2m, R3m = te.fo_singular_cum_coeffs(taus_chk - h, nf=5)
    dR_fo = (a_sm * (R1p - R1m) + a_sm**2 * (R2p - R2m) + a_sm**3 * (R3p - R3m)) / (2 * h)
    dR_scet = te.scet_cumulant_and_diff(taus_chk, 0.01, order=3, profile_scheme="fixed", include_f1_ns=False, deriv_mode="fixed_mu", norm_to="sigma_had")
    rel_dscet = float(np.max(np.abs(dR_scet - dR_fo) / np.abs(dR_fo)))
    out["scet_fo_check"] = {"cum_rel_diff_alpha001": rel_scet, "diff_rel_diff_alpha001": rel_dscet}
    print(f"  cum={rel_scet:.3e}, diff={rel_dscet:.3e}", flush=True)

    # 2. SCET entries in ablation_matched
    print("\n=== 2. SCET entries in ablation_matched ===", flush=True)
    tau_dij = np.array([0.06, 0.08, 0.10, 0.12, 0.15])
    tau_trn = np.array([0.15, 0.20, 0.25, 0.30, 0.33])
    tau_all = np.unique(np.concatenate([tau_dij, tau_trn]))
    base_mat = rta.matched_cum_and_diff(tau_all, 0.118, space="laplace", order=4, matching="additive", include_f1_ns=True)
    scet_abl_specs = [
        ("SCET N3LL' (2024 prof, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="2024", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (2024 prof, cumulant, MSbar, f1)", dict(order=3, profile_scheme="2024", gap_scheme="msbar", deriv_mode="cumulant", include_f1_ns=True)),
        ("SCET N3LL' (2024 prof, fixed_mu, R-gap, f1)", dict(order=3, profile_scheme="2024", gap_scheme="rgap", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (2010 prof, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="2010", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
        ("SCET N3LL' (fixed mu=Q, fixed_mu, MSbar, f1)", dict(order=3, profile_scheme="fixed", gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)),
    ]
    new_scet_rows = {}
    for lbl, skw in scet_abl_specs:
        v = te.scet_cumulant_and_diff(tau_all, 0.118, norm_to="sigma_had", **skw)
        r = v / base_mat - 1.0
        md, mt = slice(0, 5), slice(4, 9)
        row = dict(label=lbl, ref="laplace_n4ll_mat", vals=v.tolist(), rel_pct=(r * 100).tolist(),
                   dijet_mean_pct=float(np.mean(r[md]) * 100), dijet_max_abs_pct=float(np.max(np.abs(r[md])) * 100),
                   dijet_slope_pct=float((r[4] - r[0]) * 100), trans_mean_pct=float(np.mean(r[mt]) * 100),
                   trans_max_abs_pct=float(np.max(np.abs(r[mt])) * 100))
        new_scet_rows[lbl] = row
        print(f"  {lbl:46s} | dij: {row['dijet_mean_pct']:+6.2f}% (max {row['dijet_max_abs_pct']:5.2f}%, slp {row['dijet_slope_pct']:+6.2f}%) | trn: {row['trans_mean_pct']:+6.2f}% (max {row['trans_max_abs_pct']:5.2f}%)", flush=True)
    out["ablation_matched"] = [new_scet_rows.get(row["label"], row) for row in out["ablation_matched"]]

    # 3. SCET 2024 profile breakdown (separating eH_coupled vs eH_pure_muH!)
    print("\n=== 3. SCET 2024 profile breakdown (truncated J^2*S) ===", flush=True)
    scet_base = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
    prof_ranges = [
        ("eH_coupled", "eH", 0.5, 2.0, {}), ("eH_pure_muH", "eH", 0.5, 2.0, {"pure_muH": True}),
        ("rs", "rs", 1.5, 2.5, {}), ("eJ", "eJ", -1.5, 1.5, {}),
        ("t2", "t2", 0.225, 0.275, {}), ("ts", "ts", 0.375, 0.425, {}), ("ns", "ns", -1.0, 1.0, {}),
        ("n0", "n0", 1.5, 2.5, {}), ("n1", "n1", 8.5, 11.5, {}),
    ]
    prof_breakdown = {}
    for key_lbl, name, lo, hi, extra in prof_ranges:
        p_lo = dict(extra); p_lo[name] = lo
        p_hi = dict(extra); p_hi[name] = hi
        vlo = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, profile_params=p_lo, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
        vhi = te.scet_cumulant_and_diff(tau_dij, 0.118, order=3, profile_params=p_hi, gap_scheme="msbar", deriv_mode="fixed_mu", include_f1_ns=True)
        plo, phi = (vlo / scet_base - 1) * 100, (vhi / scet_base - 1) * 100
        prof_breakdown[key_lbl] = {"lo": lo, "hi": hi, "lo_pct": plo.tolist(), "hi_pct": phi.tolist(),
                                   "max_abs_pct": float(max(np.max(np.abs(plo)), np.max(np.abs(phi))))}
        print(f"  {key_lbl:12s} [{lo:5.3f}, {hi:5.3f}]: lo mean={plo.mean():+6.2f}%, hi mean={phi.mean():+6.2f}%, max|d|={prof_breakdown[key_lbl]['max_abs_pct']:5.2f}%", flush=True)
    out["scet_profile_breakdown"] = prof_breakdown

    # 4. SCET entries in synthetic closure
    print("\n=== 4. SCET entries in synthetic closure (dijet [0.06, 0.15]) ===", flush=True)
    a91 = rta.load_aleph_table(os.path.join(BASE_DIR, "data", "aleph2004_thrust_91.2GeV_t54.csv"), is_thrust=True)
    truth_fn = lambda t: te.convolve_np(t, lambda tp: rta.matched_cum_and_diff(tp, 0.1180, space="laplace", order=4, matching="additive"), model="shift", params=(0.40,), Q=Q_MZ)
    synth = dict(a91)
    synth["val"] = rta.bin_avg(truth_fn, a91["t_lo"], a91["t_hi"])
    m_dij_91 = (a91["t_lo"] >= 0.0599) & (a91["t_hi"] <= 0.1501)
    m_pk_91 = (a91["t_lo"] >= 0.0199) & (a91["t_hi"] <= 0.1501)
    m_dt_91 = (a91["t_lo"] >= 0.0599) & (a91["t_hi"] <= 0.3301)
    m_tr_91 = (a91["t_lo"] >= 0.1499) & (a91["t_hi"] <= 0.3301)
    for lbl, skw in [
        ("SCET N3LL' (2024, fixed_mu, MSbar)", dict(gap_scheme="msbar", deriv_mode="fixed_mu")),
        ("SCET N3LL' (2024, cumulant, MSbar)", dict(gap_scheme="msbar", deriv_mode="cumulant")),
        ("SCET N3LL' (2024, fixed_mu, R-gap)", dict(gap_scheme="rgap", deriv_mode="fixed_mu")),
    ]:
        ev = lambda t, p, s=skw: te.convolve_np(t, lambda tp: te.scet_cumulant_and_diff(tp, p[0], order=3, profile_scheme="2024", include_f1_ns=True, norm_to="sigma_had", Q=Q_MZ, **s), model="shift", params=(p[1],), Q=Q_MZ)
        r = rta.fit_2param(synth, m_dij_91, ev, init=(0.118, 0.35), bounds=((0.095, 0.145), (-0.8, 1.5)))
        da, do = r["params"][0] - 0.1180, r["params"][1] - 0.40
        out["synthetic_closure_dijet"][lbl] = dict(r, delta_alpha_s=da, delta_omega1=do)
        print(f"  {lbl:42s}: a_s={r['params'][0]:.5f} (Δ={da:+.5f}), Ω1={r['params'][1]:.4f} (Δ={do:+.4f}), χ²/dof={r['chi2_dof']:.3f}{' [BND]' if r['hit_bound'] else ''}", flush=True)

    # 5. SCET entries in real ALEPH 2004 fits (2 parallel workers -> <= 2 cores!)
    print("\n=== 5. SCET entries in real ALEPH 2004 Table 54 fits (2 workers) ===", flush=True)
    jobs = [
        ("dijet_0.06_0.15", m_dij_91.tolist(), a91),
        ("peak_0.02_0.15", m_pk_91.tolist(), a91),
        ("full_0.06_0.33", m_dt_91.tolist(), a91),
        ("trans_0.15_0.33", m_tr_91.tolist(), a91),
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        for wname, out_w in ex.map(_run_window_scet, jobs):
            for lbl, val in out_w.items():
                out["aleph2004_fits"][wname][lbl] = val

    out["meta"]["scet_note"] = "J~^2 * S~ truncated explicitly to O(alpha_s^{f_ord}); updated via update_scet_truncated.py (and run_target_a.py updated identically)."
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f}s. Updated {path}", flush=True)


if __name__ == "__main__":
    main()
