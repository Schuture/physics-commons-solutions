"""Targeted N=1000 finite-size check at the reference temperature T=0.50 and T=0.30
on fresh independent seeds (seeds 2, 3) to directly test:
  (1) whether the strong cooling rise of full-box ln(nu_eff) seen in the 2-seed
      N=1000 pilot (T=0.45 -> 0.30) persists from T=0.50 to T=0.30 across fresh seeds, and
  (2) direct N=1000 bare and same-t0_lit harmonic T=0.50 -> 0.30 shifts.

Saves compact results to data/excitations_N1000_t050_t030.json without modifying
the original N=500 or N=1000 datasets.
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

DATA_DIR = os.path.join(_DIR, "data")
LOG_T0_LIT = -7.58


def _eq_seed(job):
    seed, temps, n_eq, n_chk = job
    t0 = time.time()
    res = s1._equilibrate_one((1000, seed, temps, n_eq, n_chk))
    return seed, res, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=str, default="2,3")
    ap.add_argument("--temps", type=str, default="0.50,0.30")
    ap.add_argument("--eq_temps", type=str, default="0.60,0.50,0.45,0.30")
    ap.add_argument("--n_eq", type=int, default=1000)
    ap.add_argument("--n_check", type=int, default=700)
    ap.add_argument("--max_pairs", type=int, default=65)
    ap.add_argument("--max_exc", type=int, default=60)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", type=str, default="excitations_N1000_t050_t030.json")
    args = ap.parse_args()

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    temps = [float(x) for x in args.temps.split(",") if x.strip()]
    eq_temps = [float(x) for x in args.eq_temps.split(",") if x.strip()]
    os.makedirs(s1.CONFIG_DIR, exist_ok=True)
    os.makedirs(s2.EXC_DIR, exist_ok=True)

    # 1. Equilibrate missing configs
    eq_jobs = []
    for sd in seeds:
        if any(not os.path.exists(os.path.join(s1.CONFIG_DIR, f"N1000_T{T:.2f}_s{sd}.npz")) for T in temps):
            eq_jobs.append((sd, eq_temps, args.n_eq, args.n_check))
    eq_rows = []
    if eq_jobs:
        print(f"=== N=1000 Stage 1 equilibration for seeds {[j[0] for j in eq_jobs]} ===", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for sd, res, wall in ex.map(_eq_seed, eq_jobs):
                eq_rows.extend(res)
                print(f"  seed={sd} done in {wall:.1f}s: " +
                      ", ".join(f"T={r['T']:.2f}: e_IS=({r['e_is_1']:.4f}->{r['e_is_2']:.4f}) sw={r['acc_sw']:.3f}" for r in res),
                      flush=True)

    # 2. Stage 2 ASEER + CI-NEB + Dimer + exact LDL^T Hessian at target temps
    s2_jobs = [
        (1000, T, sd, args.max_pairs, args.max_exc, 0.05, 1.2, 50.0, 0, 3.5)
        for T in temps for sd in seeds
    ]
    print(f"=== N=1000 Stage 2 Hessian check ({len(s2_jobs)} configs, workers={args.workers}) ===", flush=True)
    t0 = time.time()
    summaries, records = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for summ, recs in ex.map(s2._process_config, s2_jobs):
            summaries.append(summ)
            records.extend(recs)
            lns = [r["log_nu_eff"] for r in recs]
            lnl = [r["log_nu_loc"] for r in recs if np.isfinite(r["log_nu_loc"])]
            dEs = [r["dE_f"] for r in recs]
            print(f"  N=1000 T={summ['T']:.2f} s={summ['seed']}: n_elem={summ['n_elem']} badIdx={summ['n_bad_index']} "
                  f"lam_min0={summ['lam_min0']:.3f} dE_med={np.median(dEs) if dEs else np.nan:.2f} "
                  f"ln_nu={np.mean(lns) if lns else np.nan:+.3f} ln_loc={np.mean(lnl) if lnl else np.nan:+.3f} "
                  f"({summ['t_aseer']:.1f}s+{summ['t_neb_hess']:.1f}s)", flush=True)

    # 3. Combine with original N=1000 (s=0,1) for pooled summary statistics
    orig_path = os.path.join(DATA_DIR, "excitations_N1000.json")
    orig = json.load(open(orig_path)) if os.path.exists(orig_path) else {"summaries": [], "records": []}
    pooled_recs = orig["records"] + records
    by_T = {}
    for r in pooled_recs:
        by_T.setdefault(round(r["T"], 2), []).append(r)

    # 2D OLS on pooled N=1000
    def ols2d(recs_in, yk):
        sub = [r for r in recs_in if np.isfinite(r[yk])]
        X = np.column_stack([np.ones(len(sub)), [r["dE_f"] for r in sub], [r["T"] for r in sub]])
        y = np.array([r[yk] for r in sub])
        b, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ b
        s2_v = float(np.sum(res ** 2) / max(1, len(y) - 3))
        se = np.sqrt(np.maximum(0.0, np.diag(s2_v * np.linalg.pinv(X.T @ X))))
        return {"n": len(sub), "b0": float(b[0]), "b0_se": float(se[0]),
                "b_dE": float(b[1]), "b_dE_se": float(se[1]),
                "b_T": float(b[2]), "b_T_se": float(se[2])}

    pooled_stats = {}
    for T in sorted(by_T.keys(), reverse=True):
        sub = by_T[T]
        vf = np.array([r["log_nu_eff"] for r in sub])
        vl = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
        dE = np.array([r["dE_f"] for r in sub])
        db = [r["db_err"] for r in sub if np.isfinite(r["db_err"])]
        pooled_stats[f"{T:.2f}"] = {
            "n": len(sub), "n_seeds": len(set(r["seed"] for r in sub)),
            "dE_med": float(np.median(dE)),
            "log_nu_mean": float(np.mean(vf)), "log_nu_se": float(np.std(vf, ddof=1) / np.sqrt(len(vf))),
            "log_nu_med": float(np.median(vf)),
            "log_nu_loc_mean": float(np.mean(vl)), "log_nu_loc_se": float(np.std(vl, ddof=1) / np.sqrt(len(vl))),
            "db_err_max": float(max(db)) if db else float("nan"),
        }
        st = pooled_stats[f"{T:.2f}"]
        print(f"  POOLED N=1000 T={T:.2f} (n={st['n']}, {st['n_seeds']} seeds): dE_med={st['dE_med']:.2f} "
              f"ln_nu={st['log_nu_mean']:+.3f}±{st['log_nu_se']:.3f} ln_loc={st['log_nu_loc_mean']:+.3f}±{st['log_nu_loc_se']:.3f}", flush=True)

    # Direct N=1000 T=0.50 -> 0.30 unnormalized shift over F in [2, 10] per 65 probed pairs
    shift_summary = {}
    if 0.50 in by_T and 0.30 in by_T:
        nc50 = len(set(r["seed"] for r in by_T[0.50]))
        nc30 = len(set(r["seed"] for r in by_T[0.30]))
        # Use F grid well inside the min per-config count of both T=0.50 and T=0.30
        max_f = min(len(by_T[0.50]) / nc50, len(by_T[0.30]) / nc30) * 0.85
        F_grid = np.linspace(2.0, max(4.0, min(12.0, max_f)), 25)
        ln_ref_1k = float(np.median([r["log_nu_eff"] for r in by_T[0.50]]))

        def sh_1k(fn):
            v50 = np.sort([fn(r) for r in by_T[0.50]])
            v30 = np.sort([fn(r) for r in by_T[0.30]])
            m50 = np.array([v50[min(len(v50) - 1, max(0, int(round(fc * nc50)) - 1))] for fc in F_grid])
            m30 = np.array([v30[min(len(v30) - 1, max(0, int(round(fc * nc30)) - 1))] for fc in F_grid])
            return float(np.mean(m30 - m50))

        shift_summary = {
            "F_range": [float(F_grid[0]), float(F_grid[-1])],
            "n_seeds_050": nc50, "n_seeds_030": nc30,
            "log_nu_ref_050": ln_ref_1k,
            "bare_030_vs_050": sh_1k(lambda r: r["dE_f"]),
            "harm_t0ref_030_vs_050": sh_1k(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - ln_ref_1k)),
            "harm_t0lit_030_vs_050": sh_1k(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT)),
        }
        print(f"  N=1000 direct T=0.50->0.30 shift (F in {shift_summary['F_range']}): "
              f"bare={shift_summary['bare_030_vs_050']:+.2f}, "
              f"harm(t0_ref)={shift_summary['harm_t0ref_030_vs_050']:+.2f}, "
              f"harm(t0_lit)={shift_summary['harm_t0lit_030_vs_050']:+.2f}", flush=True)

    out_obj = {
        "eq_summary": eq_rows,
        "summaries": summaries,
        "records": records,
        "pooled_N1000_stats": pooled_stats,
        "pooled_N1000_ols_full": ols2d(pooled_recs, "log_nu_eff"),
        "pooled_N1000_ols_loc": ols2d(pooled_recs, "log_nu_loc"),
        "direct_shift_030_vs_050": shift_summary,
        "wall_stage2": time.time() - t0,
    }
    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(out_obj, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
