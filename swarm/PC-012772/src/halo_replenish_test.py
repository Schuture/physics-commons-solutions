#!/usr/bin/env python3
"""Direct 3-body binary-single halo-encounter test of asymmetric S_L treatment.

Uses the unmodified regularized integrator (src/pbh_3body.cpp, suite2 with rp_mode=1
uniform-in-b^2 sampling) to test 42,000 hard-binary halo encounters across:
  1. Strong 3D resonant encounters (rp <= 2 a0, q=1, mu3=0.5, v_inf=0.1, N=2000 x 9 j0);
  2. Wide encounters separating distant tidal flybys (rp in [2, 15] a0) from close
     passages (rp <= 15 a0, q=1, mu3=0.5, v_inf=0.1, N=2000 x 6 j0);
  3. Higher halo velocity robustness check (v_inf=0.3, rp <= 2 a0, N=1000 x 3 j0);
  4. Heavy halo perturber check (mu3=5.0, v_inf=0.1, rp <= 2 a0, N=1000 x 3 j0);
  5. Unequal-mass binary check (q=10, mu3=0.5, v_inf=0.1, rp <= 2 a0, N=1000 x 3 j0);
  6. Light halo perturber check (q=1, mu3=0.05, v_inf=0.1, rp <= 2 a0, N=1000 x 3 j0).

Quantifies ionization fraction, post-encounter angular-momentum thermalization,
energy hardening, and the exact post- vs pre-encounter Peters merger-rate kernel
ratio M_post / M_pre for:
  - unperturbed E2-like binaries (delta at j0),
  - comparable-mass Suite-1 E3 ensembles (q=1, mu3=0.5 and mu3=3.0),
  - already-thermalized E3 ensembles (F(j) = j^2), and
  - weakly perturbed light-interloper E3 ensembles (Suite-1 q=1, mu3=0.01).
"""
import argparse
import json
import os
import subprocess
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import analyze_kernels as ak

J0_RP2 = [0.005, 0.01, 0.02, 0.05, 0.15, 0.35, 0.55, 0.75, 0.92]
J0_RP15 = [0.01, 0.02, 0.05, 0.15, 0.35, 0.65]
J0_EXTRA = [0.01, 0.15, 0.55]


def run_simulations(bin_path, raw_dir, omp_threads=2):
    os.makedirs(raw_dir, exist_ok=True)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    def _run(q_val, mu3, j0, v_inf, rp_max, n_samp, seed, fname):
        out_p = os.path.join(raw_dir, fname)
        if os.path.isfile(out_p) and os.path.getsize(out_p) > 0:
            return
        cmd = [
            bin_path, "suite2", str(q_val), str(mu3), str(j0), str(v_inf),
            "0.02", str(rp_max), "1", str(n_samp), "1e-9", str(seed),
            out_p, "500", "80000", "1e-6",
        ]
        subprocess.run(cmd, env=env, check=True)

    for j0 in J0_RP2:
        _run(1.0, 0.5, j0, 0.1, 2.0, 2000, 9601, f"s2_v0.1_rp2_j{j0}.csv")
    for j0 in J0_RP15:
        _run(1.0, 0.5, j0, 0.1, 15.0, 2000, 9701, f"s2_v0.1_rp15_j{j0}.csv")
    for j0 in J0_EXTRA:
        _run(1.0, 0.5, j0, 0.3, 2.0, 1000, 9801, f"s2_v0.3_rp2_j{j0}.csv")
    for j0 in J0_EXTRA:
        _run(1.0, 5.0, j0, 0.1, 2.0, 1000, 9901, f"s2_mu5_v0.1_rp2_j{j0}.csv")
    for j0 in J0_EXTRA:
        _run(10.0, 0.5, j0, 0.1, 2.0, 1000, 9951, f"s2_q10_mu0.5_rp2_j{j0}.csv")
    for j0 in J0_EXTRA:
        _run(1.0, 0.05, j0, 0.1, 2.0, 1000, 9961, f"s2_q1_mu0.05_rp2_j{j0}.csv")


def eval_kernel_samples(jf, er, xlim, r_fixed_1=False):
    r = np.ones_like(er) if r_fixed_1 else er
    jmin = (np.maximum(r, 0.0) * xlim) ** (4.0 / 7.0)
    m = (r > 0.0) & (r * xlim < 1.0) & (jf >= jmin * (1.0 - 1e-12)) & (jf > 0.0)
    r_s = np.where(m, r, 1.0)
    j_s = np.where(m, jf, 1.0)
    vals = np.where(m, (r_s ** (16.0 / 9.0)) * (j_s ** (-28.0 / 9.0)), 0.0)
    return float(np.mean(vals)), float(np.std(vals, ddof=1) / np.sqrt(len(vals)))


def sample_from_s1_cdf(rec, n=400000, seed=42):
    p = np.asarray(rec["j_cdf_p"], dtype=np.float64)
    v = np.asarray(rec["j_cdf_vals"], dtype=np.float64)
    blo = float(rec["beta_low"])
    rng = np.random.default_rng(seed)
    u = rng.uniform(0.0, 1.0, size=n)
    return np.where(u < p[0], v[0] * ((u / p[0]) ** (1.0 / blo)), np.interp(u, p, v))


def summarize_single_run(d, j0, rp_min_cut=None):
    esc = d["outcome"] == 0
    if rp_min_cut is not None:
        mask = esc & (d["rp"] > rp_min_cut)
    else:
        mask = esc
    jf = d["j_fin"][mask]
    er = d["E_ratio"][mask]
    tau_rat = (er ** (-4.0)) * ((jf / j0) ** 7.0)
    gam, _, _, _ = ak.fit_gamma_mle(jf)
    blo, _, _, _ = ak.fit_beta_low(jf, 0.10, 15)
    return {
        "j0": j0,
        "n_tot": int(len(d["outcome"])),
        "n_used": int(mask.sum()),
        "n_ion": int(np.sum(d["outcome"] == 3)),
        "n_badE": int(np.sum(d["outcome"] == 2)),
        "f_swap": float(np.mean(d["swap"][mask])) if "swap" in d else float(np.mean(d["swap_flag"][mask])),
        "med_j": float(np.median(jf)),
        "q05_j": float(np.quantile(jf, 0.05)),
        "P_j_lt_0p05": float(np.mean(jf < 0.05)),
        "P_j_lt_0p10": float(np.mean(jf < 0.10)),
        "gamma_mle": float(gam),
        "beta_low": float(blo),
        "med_E_ratio": float(np.median(er)),
        "q90_E_ratio": float(np.quantile(er, 0.90)),
        "P_tau_gt_10t0": float(np.mean(tau_rat > 10.0)),
        "P_tau_lt_0p1t0": float(np.mean(tau_rat < 0.1)),
    }


def analyze(raw_dir, s1_json, out_json):
    s1 = [r for r in json.load(open(s1_json)) if r["yt_bin"] == "hier_1.5_4.0"]
    by_qm = {(r["q"], r["mu3"]): r for r in s1}

    rp2_rows, data2 = [], {}
    for j0 in J0_RP2:
        d = ak.read_csv_dict(os.path.join(raw_dir, f"s2_v0.1_rp2_j{j0}.csv"))
        rp2_rows.append(summarize_single_run(d, j0))
        esc = d["outcome"] == 0
        data2[j0] = (d["j_fin"][esc], d["E_ratio"][esc])

    fly_rows, data_fly, data_all15 = [], {}, {}
    for j0 in J0_RP15:
        d = ak.read_csv_dict(os.path.join(raw_dir, f"s2_v0.1_rp15_j{j0}.csv"))
        fly_rows.append(summarize_single_run(d, j0, rp_min_cut=2.0))
        esc = d["outcome"] == 0
        fly = esc & (d["rp"] > 2.0)
        data_fly[j0] = (d["j_fin"][fly], d["E_ratio"][fly])
        data_all15[j0] = (d["j_fin"][esc], d["E_ratio"][esc])

    v03_rows = [
        summarize_single_run(ak.read_csv_dict(os.path.join(raw_dir, f"s2_v0.3_rp2_j{j0}.csv")), j0)
        for j0 in J0_EXTRA
    ]
    mu5_rows = [
        summarize_single_run(ak.read_csv_dict(os.path.join(raw_dir, f"s2_mu5_v0.1_rp2_j{j0}.csv")), j0)
        for j0 in J0_EXTRA
    ]
    q10_rows = [
        summarize_single_run(ak.read_csv_dict(os.path.join(raw_dir, f"s2_q10_mu0.5_rp2_j{j0}.csv")), j0)
        for j0 in J0_EXTRA
    ]
    mu005_rows = [
        summarize_single_run(ak.read_csv_dict(os.path.join(raw_dir, f"s2_q1_mu0.05_rp2_j{j0}.csv")), j0)
        for j0 in J0_EXTRA
    ]

    # Sample pre-encounter populations
    rng = np.random.default_rng(7)
    js_therm = np.sqrt(rng.uniform(0.0, 1.0, size=400000))
    js_s1_eq = sample_from_s1_cdf(by_qm[(1.0, 0.5)], n=400000, seed=42)
    js_s1_hv = sample_from_s1_cdf(by_qm[(1.0, 3.0)], n=400000, seed=43)
    js_s1_lt = sample_from_s1_cdf(by_qm[(1.0, 0.01)], n=400000, seed=44)

    def _eval_ensemble(j0_list, dset, js_pre, xlim):
        jmin = xlim ** (4.0 / 7.0)
        edges = np.concatenate([[0.0], 0.5 * (np.array(j0_list)[:-1] + np.array(j0_list)[1:]), [1.0]])
        pb_all = np.histogram(js_pre, bins=edges)[0] / len(js_pre)
        pb_surv = np.histogram(js_pre[js_pre >= jmin], bins=edges)[0] / len(js_pre)
        m_pre, _ = eval_kernel_samples(js_pre, np.ones_like(js_pre), xlim, r_fixed_1=True)

        def _sum_pb(pb):
            mf, vf, mr1, vr1 = 0.0, 0.0, 0.0, 0.0
            for k, j0 in enumerate(j0_list):
                if pb[k] <= 0.0:
                    continue
                a, sa = eval_kernel_samples(*dset[j0], xlim, r_fixed_1=False)
                b, sb = eval_kernel_samples(*dset[j0], xlim, r_fixed_1=True)
                mf += pb[k] * a; vf += (pb[k] * sa) ** 2
                mr1 += pb[k] * b; vr1 += (pb[k] * sb) ** 2
            return (
                float(mf / m_pre) if m_pre > 0 else None,
                float(np.sqrt(vf) / m_pre) if m_pre > 0 else None,
                float(mr1 / m_pre) if m_pre > 0 else None,
                float(np.sqrt(vr1) / m_pre) if m_pre > 0 else None,
            )

        rs, ses, rsr1, sesr1 = _sum_pb(pb_surv)
        ra, sea, rar1, sear1 = _sum_pb(pb_all)
        return {
            "ratio_surv": rs, "se_surv": ses,
            "ratio_surv_r1": rsr1, "se_surv_r1": sesr1,
            "ratio_all": ra, "se_all": sea,
            "ratio_all_r1": rar1, "se_all_r1": sear1,
        }

    def _eval_delta(dset, j0, xlim):
        m_pre = j0 ** (-28.0 / 9.0)
        a, sa = eval_kernel_samples(*dset[j0], xlim, r_fixed_1=False)
        b, sb = eval_kernel_samples(*dset[j0], xlim, r_fixed_1=True)
        return {
            "j0": j0,
            "ratio_full": float(a / m_pre), "se_full": float(sa / m_pre),
            "ratio_r1": float(b / m_pre), "se_r1": float(sb / m_pre),
        }

    kernel_ratios = {}
    for jmin0 in [0.010, 0.0139, 0.020, 0.0467, 0.050]:
        xlim = jmin0 ** (7.0 / 4.0)
        key = f"jmin_{jmin0:.4f}"
        j0_e2 = 0.01 if jmin0 <= 0.01 else (0.02 if jmin0 <= 0.02 else 0.05)
        kernel_ratios[key] = {
            "j_min": jmin0, "x_lim": xlim,
            "strong_rp_le_2": {
                "E2_delta": _eval_delta(data2, j0_e2, xlim),
                "E3_S1_equal_mass": _eval_ensemble(J0_RP2, data2, js_s1_eq, xlim),
                "E3_S1_heavy_mu3_3": _eval_ensemble(J0_RP2, data2, js_s1_hv, xlim),
                "E3_S1_light_mu3_0p01": _eval_ensemble(J0_RP2, data2, js_s1_lt, xlim),
                "E3_thermal_F_j2": _eval_ensemble(J0_RP2, data2, js_therm, xlim),
            },
            "flyby_rp_2_to_15": {
                "E2_delta": _eval_delta(data_fly, j0_e2, xlim),
                "E3_S1_equal_mass": _eval_ensemble(J0_RP15, data_fly, js_s1_eq, xlim),
                "E3_S1_light_mu3_0p01": _eval_ensemble(J0_RP15, data_fly, js_s1_lt, xlim),
                "E3_thermal_F_j2": _eval_ensemble(J0_RP15, data_fly, js_therm, xlim),
            },
            "all_rp_le_15": {
                "E2_delta": _eval_delta(data_all15, j0_e2, xlim),
                "E3_S1_equal_mass": _eval_ensemble(J0_RP15, data_all15, js_s1_eq, xlim),
                "E3_S1_light_mu3_0p01": _eval_ensemble(J0_RP15, data_all15, js_s1_lt, xlim),
                "E3_thermal_F_j2": _eval_ensemble(J0_RP15, data_all15, js_therm, xlim),
            },
        }

    # Multi-encounter Markov iteration (k=1,2,5,10) at j_min=0.02 using the measured transition kernels
    def _markov(j0_list, dset, j_init, xlim, r_fixed_1=False):
        rng_m = np.random.default_rng(123)
        j = j_init.copy()
        r = np.ones_like(j)
        jmin0 = xlim ** (4.0 / 7.0)
        alive = j >= jmin0 * (1.0 - 1e-12)
        m_pre, _ = eval_kernel_samples(j_init, np.ones_like(j_init), xlim, r_fixed_1=True)
        edges = np.concatenate([[0.0], 0.5 * (np.array(j0_list)[:-1] + np.array(j0_list)[1:]), [1.01]])
        res = {}
        for step in range(1, 11):
            idx_bin = np.clip(np.digitize(j, edges) - 1, 0, len(j0_list) - 1)
            new_j = np.zeros_like(j)
            new_r = np.zeros_like(r)
            for b, j0 in enumerate(j0_list):
                m = alive & (idx_bin == b)
                cnt = int(np.sum(m))
                if cnt == 0:
                    continue
                jf_p, er_p = dset[j0]
                pick = rng_m.integers(0, len(jf_p), size=cnt)
                new_j[m] = jf_p[pick]
                new_r[m] = r[m] * (1.0 if r_fixed_1 else er_p[pick])
            j, r = new_j, new_r
            if step in (1, 2, 5, 10):
                jmin = (np.maximum(r, 0.0) * xlim) ** (4.0 / 7.0)
                ok = alive & (r > 0.0) & (r * xlim < 1.0) & (j >= jmin * (1.0 - 1e-12)) & (j > 0.0)
                r_s = np.where(ok, r, 1.0)
                j_s = np.where(ok, j, 1.0)
                vals = np.where(ok, (r_s ** (16.0 / 9.0)) * (j_s ** (-28.0 / 9.0)), 0.0)
                res[f"k{step}"] = float(np.mean(vals) / m_pre)
        return res

    xlim_m = 0.02 ** (7.0 / 4.0)
    pops_m = {
        "E2_delta_j0_0p02": np.full(200000, 0.02),
        "E3_S1_light_mu3_0p01": js_s1_lt[:200000],
        "E3_S1_equal_mass": js_s1_eq[:200000],
        "E3_thermal_F_j2": js_therm[:200000],
    }
    markov_out = {
        "j_min": 0.02,
        "flyby_rp_2_to_15": {k: _markov(J0_RP15, data_fly, v, xlim_m, False) for k, v in pops_m.items()},
        "strong_rp_le_2_with_hardening": {k: _markov(J0_RP2, data2, v, xlim_m, False) for k, v in pops_m.items()},
        "strong_rp_le_2_r1_only": {k: _markov(J0_RP2, data2, v, xlim_m, True) for k, v in pops_m.items()},
    }

    total_enc = sum(r["n_tot"] for r in rp2_rows + v03_rows + mu5_rows + q10_rows + mu005_rows) + sum(r["n_tot"] for r in fly_rows)
    total_ion = sum(r["n_ion"] for r in rp2_rows + fly_rows + v03_rows + mu5_rows + q10_rows + mu005_rows)
    out = {
        "total_encounters": total_enc,
        "total_ionizations": total_ion,
        "strong_v0p1_rp2_by_j0": rp2_rows,
        "flyby_v0p1_rp2_to_15_by_j0": fly_rows,
        "strong_v0p3_rp2_by_j0": v03_rows,
        "heavy_mu5_v0p1_rp2_by_j0": mu5_rows,
        "unequal_q10_mu0p5_rp2_by_j0": q10_rows,
        "light_pert_mu0p05_rp2_by_j0": mu005_rows,
        "merger_kernel_ratios_post_over_pre": kernel_ratios,
        "multi_encounter_markov_jmin0p02": markov_out,
    }
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_json} ({total_enc} encounters, {total_ion} ionizations).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--s1-json", default="data/kernels_suite1.json")
    ap.add_argument("--out-json", default="data/halo_replenish_test.json")
    ap.add_argument("--run-sim", action="store_true")
    ap.add_argument("--bin", default="./pbh_3body")
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    if args.run_sim:
        run_simulations(args.bin, args.raw_dir, omp_threads=args.threads)
    analyze(args.raw_dir, args.s1_json, args.out_json)


if __name__ == "__main__":
    main()
