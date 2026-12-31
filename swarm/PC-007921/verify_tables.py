#!/usr/bin/env python3
"""Reproduce and cross-check all summary tables, strict-core counts,
steady-state vs non-stationary/arresting partitions, Maron-Pierce fits,
bimodal f_rig gap, tau-invariance counts, and C_net collapse from the
CSV/JSON datasets in this folder.
"""
import csv
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))


def _to_bool(x):
    if x in ("True", "1", "1.0", True, 1):
        return True
    if x in ("False", "0", "0.0", False, 0):
        return False
    return None


def verify_all(verbose=True):
    with open(os.path.join(HERE, "steady_state_runs.csv")) as f:
        ss_runs = list(csv.DictReader(f))
    with open(os.path.join(HERE, "steady_state_runs.json")) as f:
        ss_runs_j = json.load(f)
    with open(os.path.join(HERE, "steady_state_snapshots.csv")) as f:
        ss_snaps = list(csv.DictReader(f))
    with open(os.path.join(HERE, "steady_state_snapshots.json")) as f:
        ss_snaps_j = json.load(f)
    with open(os.path.join(HERE, "maron_pierce_fit.json")) as f:
        mp = json.load(f)
    with open(os.path.join(HERE, "all_snapshots.csv")) as f:
        all_snaps = list(csv.DictReader(f))

    assert len(ss_runs) == 50 and len(ss_runs_j) == 50
    assert len(ss_snaps) == 265 and len(ss_snaps_j) == 265

    # 1. Exact CSV == JSON and per-run aggregation check (n_core == sum(core_sb == 1))
    by_run = {}
    for s in ss_snaps:
        by_run.setdefault(s["run"], []).append(s)

    for r_csv, r_json in zip(ss_runs, ss_runs_j):
        assert r_csv["name"] == r_json["name"]
        lst = by_run[r_csv["name"]]
        n = len(lst)
        sb = sum(int(s["TRUE_sb"]) for s in lst)
        csb = sum(int(s["core_sb"]) for s in lst)
        assert int(r_csv["n_snaps_analyzed"]) == n == r_json["n_snaps_analyzed"]
        assert int(r_csv["n_sb"]) == sb == r_json["n_sb"]
        assert int(r_csv["n_core"]) == csb == r_json["n_core"], (
            f"n_core mismatch on {r_csv['name']}: csv={r_csv['n_core']} json={r_json['n_core']} core_sb={csb}"
        )
        assert abs(float(r_csv["P_sb"]) - sb / n) < 1e-12
        assert abs(float(r_csv["P_core"]) - csb / n) < 1e-12
        assert abs(r_json["P_core"] - csb / n) < 1e-12

    # 2. Check the two excluded core_size > 0, core_sb == 0 snapshots explicitly
    excluded_cores = [
        s for s in ss_snaps if int(s["core_size"]) > 0 and int(s["core_sb"]) == 0
    ]
    assert len(excluded_cores) == 2
    excl_keys = {(s["run"], s["snap"]): (int(s["core_size"]), int(s["core_N0"]), int(s["core_Nss"]))
                 for s in excluded_cores}
    assert excl_keys == {
        ("ss250_p560_s100_sd101", "snap_final.txt"): (4, 6, 0),
        ("ss250_p560_s100_sd303", "snap_g2.250.txt"): (178, 3, 0),
    }, excl_keys

    # Confirm every core_sb == 1 snapshot has core_N0 == 3, core_Nss >= 1, TRUE_sb == 1, TRUE_wxyz == 1
    csb1_all = [s for s in ss_snaps if int(s["core_sb"]) == 1]
    assert len(csb1_all) == 37  # 25 steady-state flowing + 12 non-stationary arresting
    for s in csb1_all:
        assert int(s["core_size"]) >= 175
        assert int(s["core_N0"]) == 3
        assert int(s["core_Nss"]) >= 2
        assert int(s["TRUE_sb"]) == 1 and int(s["TRUE_wxyz"]) == 1

    # 3. Partition strictly into steady-state flowing (phi <= 0.56, gamma >= 1.5)
    #    vs non-stationary start-up / arresting (phi >= 0.57, gamma = 0.13-0.90)
    flowing = [s for s in ss_snaps if float(s["phi"]) <= 0.56 + 1e-9]
    arrest_br = [s for s in ss_snaps if float(s["phi"]) >= 0.57 - 1e-9]
    assert len(flowing) == 253 and len(arrest_br) == 12
    assert all(float(s["gamma_total"]) >= 1.5 for s in flowing)
    assert all(int(s["arrested"]) == 0 for s in flowing)
    assert all(0.12 < float(s["gamma_total"]) < 0.91 for s in arrest_br)
    assert sum(int(s["arrested"]) for s in arrest_br) == 3
    assert min(int(s["core_size"]) for s in arrest_br) == 193 and max(int(s["core_size"]) for s in arrest_br) == 216
    assert min(int(s["core_Nss"]) for s in arrest_br) == 29 and max(int(s["core_Nss"]) for s in arrest_br) == 157

    # 4. Table 4.1a (Steady-state phi sweep, sigma_tilde=100, phi=0.48..0.56)
    if verbose:
        print("=== Table 4.1a: Steady-state flowing sweep (N=250, sigma_tilde=100, gamma>=1.5) ===")
    expected_ss_phi = {
        0.48: (4, 0, 0, 4, 0, 0),
        0.50: (4, 0, 0, 4, 0, 0),
        0.52: (4, 0, 0, 4, 0, 0),
        0.54: (40, 1, 0, 36, 1, 0),
        0.55: (60, 12, 5, 52, 12, 5),
        0.56: (37, 24, 16, 29, 18, 11),
    }
    for phi, (en, esb, ecsb, en2, esb2, ecsb2) in expected_ss_phi.items():
        rs = sorted(
            [r for r in ss_runs if abs(float(r["phi"]) - phi) < 1e-6 and abs(float(r["sigma_tilde"]) - 100.0) < 1e-6],
            key=lambda r: int(r["seed"]),
        )
        ss = [s for s in flowing if abs(float(s["phi"]) - phi) < 1e-6 and abs(float(s["sigma_tilde"]) - 100.0) < 1e-6]
        ss2 = [s for s in ss if float(s["gamma_total"]) >= 2.0]
        sb = sum(int(s["TRUE_sb"]) for s in ss)
        csb = sum(int(s["core_sb"]) for s in ss)
        sb2 = sum(int(s["TRUE_sb"]) for s in ss2)
        csb2 = sum(int(s["core_sb"]) for s in ss2)
        assert (len(ss), sb, csb, len(ss2), sb2, csb2) == (en, esb, ecsb, en2, esb2, ecsb2)
        per_sb = [f"{r['n_sb']}/{r['n_snaps_analyzed']}" for r in rs]
        per_core = [f"{r['n_core']}/{r['n_snaps_analyzed']}" for r in rs]
        if abs(phi - 0.55) < 1e-6:
            assert per_sb == ["4/15", "2/15", "4/15", "2/15"]
            assert per_core == ["2/15", "1/15", "1/15", "1/15"]
        if abs(phi - 0.56) < 1e-6:
            assert per_sb == ["8/11", "4/5", "7/10", "5/11"]
            assert per_core == ["6/11", "2/5", "5/10", "3/11"]
        eta_t_vals = [float(r["eta_t"]) for r in rs]
        eta_g_vals = [float(r["eta_g"]) for r in rs]
        h_ratio = np.mean([float(r["eta_h1"]) for r in rs]) / np.mean([float(r["eta_h2"]) for r in rs])
        if verbose:
            print(
                f"  phi={phi:.3f} | eta_t={np.mean(eta_t_vals):6.1f}±{np.std(eta_t_vals, ddof=1)/2:5.1f} "
                f"eta_g={np.mean(eta_g_vals):6.1f} h1/h2={h_ratio:.3f} | "
                f"sb={sb:2d}/{len(ss):2d} ({100*sb/len(ss):5.1f}%) "
                f"core_sb={csb:2d}/{len(ss):2d} ({100*csb/len(ss):5.1f}%) | "
                f"g>=2: sb={sb2:2d}/{len(ss2):2d} core_sb={csb2:2d}/{len(ss2):2d} | "
                f"per-seed core_sb={per_core}"
            )

    # 5. Table 4.1b (Non-stationary start-up / arresting bracket, phi=0.570..0.590)
    if verbose:
        print("\n=== Table 4.1b: Non-stationary start-up / arresting bracket (gamma=0.13-0.90) ===")
    for phi, exp_arr in [(0.570, 0), (0.575, 1), (0.580, 1), (0.590, 1)]:
        rs = sorted(
            [r for r in ss_runs if abs(float(r["phi"]) - phi) < 1e-6 and abs(float(r["sigma_tilde"]) - 100.0) < 1e-6],
            key=lambda r: int(r["seed"]),
        )
        ss = [s for s in arrest_br if abs(float(s["phi"]) - phi) < 1e-6]
        assert len(rs) == 3 and len(ss) == 3
        assert sum(int(r["arrested"]) for r in rs) == exp_arr
        assert sum(int(s["TRUE_sb"]) for s in ss) == 3
        assert sum(int(s["core_sb"]) for s in ss) == 3
        gmin = min(float(s["gamma_total"]) for s in ss)
        gmax = max(float(s["gamma_total"]) for s in ss)
        if verbose:
            print(
                f"  phi={phi:.3f} | arr={exp_arr}/3 gamma=[{gmin:.3f},{gmax:.3f}] | "
                f"end-snap sb=3/3 core_sb=3/3 Cnet={np.mean([float(s['TRUE_Cnet']) for s in ss]):.2f}"
            )

    # 6. Table 4.2: Reproduce all 6 ranges x 5 weightings + free exponent in maron_pierce_fit.json
    if verbose:
        print("\n=== Table 4.2: Maron-Pierce fit verification (6 ranges x weightings) ===")
    phis = [0.48, 0.50, 0.52, 0.54, 0.55, 0.56]
    for fit_key, mkey, skey in [
        ("fits_time_averaged_eta_t", "eta_t_mean", "eta_t_sem"),
        ("fits_strain_harmonic_eta_g", "eta_g_mean", "eta_g_sem"),
    ]:
        for entry in mp[fit_key]:
            lo, hi = entry["range"]
            sp_arr = np.array([p for p in phis if lo - 1e-9 <= p <= hi + 1e-9])
            ys = np.array([mp["steady_state_viscosities"][f"{p:.3f}"][mkey] for p in sp_arr])
            es = np.array([mp["steady_state_viscosities"][f"{p:.3f}"][skey] for p in sp_arr])

            def f_log(p, alpha, pm):
                return np.log(alpha) - 2.0 * np.log(1.0 - p / pm)

            def f_lin(p, c, pm):
                return c * (1.0 - p / pm)

            def f_raw(p, alpha, pm):
                return alpha * (1.0 - p / pm) ** (-2.0)

            def f_free(p, alpha, pm, nu):
                return np.log(alpha) - nu * np.log(1.0 - p / pm)

            p_wl, _ = curve_fit(f_log, sp_arr, np.log(ys), p0=[1.2, 0.575], sigma=es / ys, absolute_sigma=False)
            p_ul, _ = curve_fit(f_log, sp_arr, np.log(ys), p0=[1.2, 0.575])
            inv_s, inv_se = ys ** (-0.5), 0.5 * (ys ** (-1.5)) * es
            p_wlin, _ = curve_fit(f_lin, sp_arr, inv_s, p0=[0.9, 0.575], sigma=inv_se, absolute_sigma=False)
            p_ulin, _ = curve_fit(f_lin, sp_arr, inv_s, p0=[0.9, 0.575])
            p_unw, _ = curve_fit(f_raw, sp_arr, ys, p0=[1.2, 0.575])
            p_fr, _ = curve_fit(f_free, sp_arr, np.log(ys), p0=[1.2, 0.575, 2.0], sigma=es / ys, absolute_sigma=False, maxfev=20000)

            assert abs(p_wl[1] - entry["wlog_phi_m"]) < 1e-6
            assert abs(p_ul[1] - entry["ulog_phi_m"]) < 1e-6
            assert abs(p_wlin[1] - entry["wlin_phi_m"]) < 1e-6
            assert abs(p_ulin[1] - entry["ulin_phi_m"]) < 1e-6
            assert abs(p_unw[1] - entry["unw_phi_m"]) < 1e-6
            assert abs(p_fr[1] - entry["free_exp"]["phi_m"]) < 1e-5
            assert abs(p_fr[2] - entry["free_exp"]["nu"]) < 1e-5
    if verbose:
        print("  All 12 range/convention blocks x 6 fit types reproduced to < 1e-5!")

    # 7. Table 4.3: Stress sweep at phi = 0.56
    if verbose:
        print("\n=== Table 4.3: Multi-seed steady-state stress sweep (phi=0.56, N=250) ===")
    expected_sig = {
        1.0: (18, 0, 0, 15, 0, 0),
        3.0: (18, 0, 0, 15, 0, 0),
        10.0: (45, 0, 0, 37, 0, 0),
        30.0: (23, 9, 4, 15, 6, 4),
        100.0: (37, 24, 16, 29, 18, 11),
    }
    prev_sig, prev_eta = None, None
    for sig, (en, esb, ecsb, en2, esb2, ecsb2) in expected_sig.items():
        rs = sorted(
            [r for r in ss_runs if abs(float(r["phi"]) - 0.56) < 1e-6 and abs(float(r["sigma_tilde"]) - sig) < 1e-6],
            key=lambda r: int(r["seed"]),
        )
        ss = [s for s in flowing if abs(float(s["phi"]) - 0.56) < 1e-6 and abs(float(s["sigma_tilde"]) - sig) < 1e-6]
        ss2 = [s for s in ss if float(s["gamma_total"]) >= 2.0]
        sb = sum(int(s["TRUE_sb"]) for s in ss)
        csb = sum(int(s["core_sb"]) for s in ss)
        sb2 = sum(int(s["TRUE_sb"]) for s in ss2)
        csb2 = sum(int(s["core_sb"]) for s in ss2)
        assert (len(ss), sb, csb, len(ss2), sb2, csb2) == (en, esb, ecsb, en2, esb2, ecsb2)
        eta_m = np.mean([float(r["eta_t"]) for r in rs])
        eta_sem = np.std([float(r["eta_t"]) for r in rs], ddof=1) / math.sqrt(len(rs))
        slope = math.log(eta_m / prev_eta) / math.log(sig / prev_sig) if prev_sig else float("nan")
        prev_sig, prev_eta = sig, eta_m
        if verbose:
            print(
                f"  sig={sig:5.1f} | eta_t={eta_m:6.1f}±{eta_sem:5.1f} slope={slope:5.3f} | "
                f"sb={sb:2d}/{len(ss):2d} ({100*sb/len(ss):5.1f}%) "
                f"core_sb={csb:2d}/{len(ss):2d} ({100*csb/len(ss):5.1f}%) | "
                f"g>=2: sb={sb2:2d}/{len(ss2):2d} core_sb={csb2:2d}/{len(ss2):2d}"
            )

    # 8. Bimodal f_rig gap on 253 steady-state flowing snapshots
    frigs = [float(s["TRUE_f_rig"]) for s in flowing]
    n_zero = sum(1 for x in frigs if x == 0.0)
    n_mid = sum(1 for x in frigs if 0.0 < x < 0.688)
    n_hi = sum(1 for x in frigs if x >= 0.688)
    assert (n_zero, n_mid, n_hi) == (205, 1, 47)
    sb1_flow = [s for s in flowing if int(s["TRUE_sb"]) == 1]
    assert len(sb1_flow) == 46 and all(int(s["TRUE_wxyz"]) == 1 for s in sb1_flow)

    # 9. C_net collapse on 235 steady-state frictional snapshots (phi<=0.56, sigma>=3)
    fric_ss = [s for s in flowing if float(s["sigma_tilde"]) >= 3.0]
    assert len(fric_ss) == 235
    c_nsb = [float(s["TRUE_Cnet"]) for s in fric_ss if int(s["TRUE_sb"]) == 0]
    c_sb = [float(s["TRUE_Cnet"]) for s in fric_ss if int(s["TRUE_sb"]) == 1]
    c_nc = [float(s["TRUE_Cnet"]) for s in fric_ss if int(s["core_sb"]) == 0]
    c_c = [float(s["TRUE_Cnet"]) for s in fric_ss if int(s["core_sb"]) == 1]
    assert len(c_nsb) == 189 and len(c_sb) == 46
    assert len(c_nc) == 210 and len(c_c) == 25
    assert abs(max(c_nsb) - 11.598) < 1e-3
    assert abs(np.percentile(c_nsb, 95) - 11.387) < 1e-3
    assert abs(min(c_sb) - 11.250) < 1e-3
    assert abs(np.percentile(c_sb, 5) - 11.411) < 1e-3
    assert abs(max(c_nc) - 11.742) < 1e-3
    assert abs(np.percentile(c_nc, 95) - 11.581) < 1e-3
    assert abs(min(c_c) - 11.429) < 1e-3
    assert abs(np.percentile(c_c, 5) - 11.571) < 1e-3

    # 10. tau-invariance counts
    assert sum(int(s["tau_const_1e11_1e5"]) for s in flowing) == 248
    assert sum(int(s["tau_const_1e11_1e5"]) for s in arrest_br) == 12
    sup_tau = [s for s in all_snaps if s["tau_const_1e11_1e5"] != ""]
    sup_fric_tau = [s for s in sup_tau if float(s["mu_s"]) > 0 and float(s["sigma_tilde"]) >= 3.0]
    assert sum(1 for s in sup_tau if _to_bool(s["tau_const_1e11_1e5"])) == 137 and len(sup_tau) == 140
    assert sum(1 for s in sup_fric_tau if _to_bool(s["tau_const_1e11_1e5"])) == 109 and len(sup_fric_tau) == 112

    if verbose:
        print("\n=== C_net collapse (235 steady-state frictional snaps, sigma>=3, phi<=0.56) ===")
        print(f"  non-sb   (n={len(c_nsb)}): max={max(c_nsb):.3f}, p95={np.percentile(c_nsb,95):.3f} | "
              f"sb      (n={len(c_sb)}): min={min(c_sb):.3f}, p05={np.percentile(c_sb,5):.3f}")
        print(f"  core_sb=0(n={len(c_nc)}): max={max(c_nc):.3f}, p95={np.percentile(c_nc,95):.3f} | "
              f"core_sb=1(n={len(c_c)}): min={min(c_c):.3f}, p05={np.percentile(c_c,5):.3f}")
        print(f"  max_gap across all 265 steady/arrest snaps = {max(float(s['max_gap']) for s in ss_snaps):.3e}")
        print("\nALL TABLE & COUNT CONSISTENCY CHECKS PASSED!")


if __name__ == "__main__":
    verify_all(verbose=True)
