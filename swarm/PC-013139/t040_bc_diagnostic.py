"""Exact on-surface s(0)=s_dag Bennett-Chandler reactive-flux diagnostic at T=0.40
(the lower endpoint of the independently measured relaxation range) plus a cv=1 Path-CV
check on the single |delta F_anh|>4.5 outlier at T=0.40 (N500_T0.40_s2 e=32).

Deterministically regenerates N=500 seeds 1 and 2 down to T=0.40 (verifying bit-for-bit
match against excitations_N500_clean.json), then runs the same 3-mode BC diagnostic as
bc_diagnostic.py (unprojected at s_pmf, stiff+projected at s_pmf, stiff+projected at
s_hint; n_traj=150) on all 3 originally tested T=0.40 excitations (s1 e=17, s1 e=1,
s2 e=10) plus two additional T=0.40 barriers (s1 e=34, s2 e=14).

Saves results to data/bc_diagnostic_T040_N500.json.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
import stage1_eq_md as s1
import stage2_aseer_hessian as s2
import stage3_anharmonic as s3
import bc_diagnostic as bcd

DATA_DIR = os.path.join(_DIR, "data")


def _eq_one(seed):
    temps = [0.70, 0.65, 0.60, 0.54, 0.50, 0.47, 0.45, 0.40]
    return seed, s1._equilibrate_one((500, seed, temps, 1800, 1200))


def _find_idx(tag, eid):
    d = np.load(os.path.join(s2.EXC_DIR, f"{tag}_payloads.npz"))
    for i in range(int(d["n_exc"])):
        if int(d[f"meta_{i}"][0]) == eid:
            return i
    raise KeyError((tag, eid))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_traj", type=int, default=150)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", type=str, default="bc_diagnostic_T040_N500.json")
    args = ap.parse_args()

    seeds = [1, 2]
    os.makedirs(s1.CONFIG_DIR, exist_ok=True)
    os.makedirs(s2.EXC_DIR, exist_ok=True)

    # 1. Regenerate N=500 seeds 1, 2 down to T=0.40
    eq_need = [sd for sd in seeds if not os.path.exists(os.path.join(s1.CONFIG_DIR, f"N500_T0.40_s{sd}.npz"))]
    if eq_need:
        print(f"=== Stage 1 N=500 equilibration down to T=0.40 for seeds {eq_need} ===", flush=True)
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for sd, res in ex.map(_eq_one, eq_need):
                r40 = [r for r in res if abs(r["T"] - 0.40) < 1e-6][0]
                print(f"  seed={sd} T=0.40: e_IS=({r40['e_is_1']:.5f}->{r40['e_is_2']:.5f}) sw={r40['acc_sw']:.3f}", flush=True)
        print(f"Stage 1 done in {time.time() - t0:.1f}s", flush=True)

    # 2. Regenerate Stage 2 payloads for T=0.40 seeds 1, 2
    s2_need = [sd for sd in seeds if not os.path.exists(os.path.join(s2.EXC_DIR, f"N500_T0.40_s{sd}_payloads.npz"))]
    if s2_need:
        print(f"=== Stage 2 N=500 T=0.40 payloads for seeds {s2_need} ===", flush=True)
        t0 = time.time()
        jobs_s2 = [(500, 0.40, sd, 150, 140, 0.05, 1.2, 50.0, 35, 3.5) for sd in s2_need]
        ref_exc = json.load(open(os.path.join(DATA_DIR, "excitations_N500_clean.json")))
        ref_map = {s["seed"]: s for s in ref_exc["summaries"] if abs(s["T"] - 0.40) < 1e-6}
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for summ, recs in ex.map(s2._process_config, jobs_s2):
                ref_s = ref_map.get(summ["seed"])
                diff_e = abs(summ["e_is0"] - ref_s["e_is0"]) if ref_s else float("nan")
                print(f"  T=0.40 s={summ['seed']}: n_elem={summ['n_elem']} (ref {ref_s['n_elem'] if ref_s else '?'}) "
                      f"badIdx={summ['n_bad_index']} |de_is0|={diff_e:.2e} ({summ['t_aseer']:.1f}s+{summ['t_neb_hess']:.1f}s)", flush=True)
        print(f"Stage 2 done in {time.time() - t0:.1f}s", flush=True)

    # 3. Map s_sad_pmf from anh_N500_cv0_clean.json
    anh = json.load(open(os.path.join(DATA_DIR, "anh_N500_cv0_clean.json")))
    pmf_map = {}
    for r in anh:
        if r["cv_mode"] == 0 and abs(r["T_meas"] - 0.40) < 1e-4 and abs(r["T_par"] - 0.40) < 1e-4:
            pmf_map[(r["tag"], r["eid"])] = r["s_sad_pmf"]

    targets = [
        ("N500_T0.40_s1", 17),  # orig kBC = -0.007, dE = 2.57
        ("N500_T0.40_s1", 34),  # dE = 3.34
        ("N500_T0.40_s1", 1),   # orig kBC = +0.177, dE = 9.13
        ("N500_T0.40_s2", 14),  # dE = 9.88
        ("N500_T0.40_s2", 10),  # orig kBC = +0.226, dE = 12.27
    ]
    bc_jobs = [
        (tag, _find_idx(tag, eid), 0.40, pmf_map[(tag, eid)], 0.65, 4.5, args.n_traj)
        for tag, eid in targets
    ]
    print(f"=== T=0.40 Bennett-Chandler 3-mode diagnostic ({len(bc_jobs)} excitations, n_traj={args.n_traj}) ===", flush=True)
    t0 = time.time()
    bc_results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(bcd._run_one, bc_jobs):
            bc_results.append(r)
            m_a = r["modes"]["unproj_orig_ks_at_pmf"]
            m_b = r["modes"]["stiff_proj_at_pmf"]
            m_c = r["modes"]["stiff_proj_at_hint"]
            print(f"  {r['tag']} e={r['eid']:2d} (dE={r['dE_f']:5.2f}): "
                  f"unproj={m_a['kappa_plateau']:+.3f}±{m_a['kappa_boot_se']:.3f} | "
                  f"proj@pmf={m_b['kappa_plateau']:+.3f}±{m_b['kappa_boot_se']:.3f} | "
                  f"proj@hint={m_c['kappa_plateau']:+.3f}±{m_c['kappa_boot_se']:.3f}", flush=True)

    # 4. Path-CV (cv=1) cross-check on the single |dF|>4.5 T=0.40 outlier (s2 e=32, cv=0 dF=+4.690)
    idx_32 = _find_idx("N500_T0.40_s2", 32)
    print("=== Path-CV (cv=1) cross-check on T=0.40 |dF|>4.5 outlier (N500_T0.40_s2 e=32) ===", flush=True)
    r_cv1_32 = s3.run_umbrella_one(
        ("N500_T0.40_s2", idx_32, 0.40, 1, 22, 1200, 4000, 10, 4.5, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01)
    )
    print(f"  N500_T0.40_s2 e=32 cv=1: dE={r_cv1_32['dE_f']:.2f}, dF_anh={r_cv1_32['delta_F_anh']:+.3f}±{r_cv1_32['dF_se']:.3f}, "
          f"ov={r_cv1_32['ov_min']:.3f}, z_max={r_cv1_32['z_mean_max']:.2f}, cage={r_cv1_32['cage_hits_mean']:.3f}", flush=True)

    out_obj = {
        "bc_T040": bc_results,
        "outlier_e32_cv1_check": r_cv1_32,
        "wall_bc_and_cv1": time.time() - t0,
    }
    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(out_obj, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
