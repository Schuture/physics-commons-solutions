#!/usr/bin/env python3
"""Targeted convergence & sensitivity checks for PC-007932:
  1. Minimization force-tolerance convergence: paired comparison f_tol=1e-10 vs 1e-12
     on identical starting configurations (poly & minf, N=1500).
  2. AQS step-size convergence: d_gamma=2e-3 vs 5e-4 on identical FB minima (poly & minf).
  3. Matrix-free LOBPCG accuracy check vs exact SuperLU+eigsh at N=3000,
     then N=6000 spot-check (and N=12000 1-config timing/check if feasible).
"""
import argparse, ctypes, json, os, time
from multiprocessing import Pool
import numpy as np
import run_factorial as rf

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

def tol_pair_worker(args):
    mid, N, Tp, pid, eq_steps, n_chain, hop_steps, base_seed = args
    lib = rf.load_lib()
    p_seed = base_seed + pid * 1000003
    sys_p = lib.qlm_create(N, mid, 1.0, p_seed)
    lib.qlm_init_velocities(sys_p, 1.0, p_seed + 1)
    lib.qlm_run_md(sys_p, 500, 1.0, 0.01, 1.0, 0, p_seed + 2)
    lib.qlm_init_velocities(sys_p, Tp, p_seed + 3)
    lib.qlm_run_md(sys_p, eq_steps, Tp, 0.01, 0.1, 1, p_seed + 4)

    rows = []
    for c_idx in range(n_chain):
        c_seed = p_seed + 100 + c_idx * 97
        lib.qlm_init_velocities(sys_p, Tp, c_seed)
        lib.qlm_run_md(sys_p, hop_steps, Tp, 0.01, 1.0, 0, c_seed + 1)
        out = {}
        for tol in [1e-10, 1e-12]:
            cp = lib.qlm_clone(sys_p)
            E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            st = np.empty(6)
            lib.qlm_minimize(cp, tol, 1e-9, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                             ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            res = rf.analyze_min_eh_and_modes(lib, cp, N, 25, True)
            out[tol] = (E.value / N, fn.value, res)
            lib.qlm_destroy(cp)
        e10, f10, r10 = out[1e-10]
        e12, f12, r12 = out[1e-12]
        if r10 is not None and r12 is not None:
            w10 = r10["omegas"][r10["omegas"] > 0][:15]
            w12 = r12["omegas"][r12["omegas"] > 0][:15]
            k_c = min(len(w10), len(w12))
            max_rel_w = float(np.max(np.abs(w10[:k_c] - w12[:k_c]) / np.maximum(w12[:k_c], 1e-6))) if k_c else np.nan
            rows.append({
                "pid": pid, "cid": c_idx,
                "de_per_N": abs(e10 - e12),
                "f10": f10, "f12": f12,
                "w1_10": float(w10[0]) if len(w10) else np.nan,
                "w1_12": float(w12[0]) if len(w12) else np.nan,
                "max_rel_dw_15": max_rel_w,
                "dG": abs(r10["G"] - r12["G"]),
                "d_lam5_wal": abs(r10["lam_min_M5_wal"] - r12["lam_min_M5_wal"]),
                "same_eh_vp5": int((r10["n_neg_M5_wal"] == 0) == (r12["n_neg_M5_wal"] == 0)),
                "pr1_10": float(r10["PR"][0]), "pr1_12": float(r12["PR"][0]),
            })
    lib.qlm_destroy(sys_p)
    return rows

def aqs_dg_worker(args):
    mid, N, Tp, pid, eq_steps, n_chain, hop_steps, base_seed = args
    lib = rf.load_lib()
    p_seed = base_seed + pid * 1000003
    sys_p = lib.qlm_create(N, mid, 1.0, p_seed)
    lib.qlm_init_velocities(sys_p, 1.0, p_seed + 1)
    lib.qlm_run_md(sys_p, 500, 1.0, 0.01, 1.0, 0, p_seed + 2)
    lib.qlm_init_velocities(sys_p, Tp, p_seed + 3)
    lib.qlm_run_md(sys_p, eq_steps, Tp, 0.01, 0.1, 1, p_seed + 4)
    rows = []
    for c_idx in range(n_chain):
        c_seed = p_seed + 100 + c_idx * 97
        lib.qlm_init_velocities(sys_p, Tp, c_seed)
        lib.qlm_run_md(sys_p, hop_steps, Tp, 0.01, 1.0, 0, c_seed + 1)
        fb = lib.qlm_clone(sys_p)
        E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
        st = np.empty(6)
        lib.qlm_minimize(fb, 1e-12, 1e-9, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                         ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        rec = {"pid": pid, "cid": c_idx}
        for sm, sn in [(3, "S"), (4, "P")]:
            for dg in [2e-3, 5e-4]:
                cp = lib.qlm_clone(fb)
                dr, rm = ctypes.c_double(), ctypes.c_double()
                nf, nr = ctypes.c_int(), ctypes.c_int()
                msd = lib.qlm_aqs_branch(cp, sm, dg, 1e-9, 1e-6,
                                         ctypes.byref(dr), ctypes.byref(nf), ctypes.byref(nr), ctypes.byref(rm))
                rec[f"msd_{sn}_{dg}"] = float(msd)
                lib.qlm_destroy(cp)
        rec["agree_S"] = int((rec["msd_S_0.002"] < 1e-6) == (rec["msd_S_0.0005"] < 1e-6))
        rec["agree_P"] = int((rec["msd_P_0.002"] < 1e-6) == (rec["msd_P_0.0005"] < 1e-6))
        rows.append(rec)
        lib.qlm_destroy(fb)
    lib.qlm_destroy(sys_p)
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["tol", "aqs_dg", "lobpcg_check"])
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    t0 = time.time()

    if args.mode == "tol":
        out = {}
        for mname, mid in [("poly", 0), ("minf", 2)]:
            tasks = [(mid, 1500, 0.1, pid, 6000, 8, 150, 900000 + mid * 100000) for pid in range(6)]
            rows = []
            with Pool(args.workers) as pool:
                for r in pool.map(tol_pair_worker, tasks):
                    rows.extend(r)
            out[mname] = {
                "n_pairs": len(rows),
                "max_de_per_N": float(max(r["de_per_N"] for r in rows)),
                "med_max_rel_dw15": float(np.median([r["max_rel_dw_15"] for r in rows])),
                "p95_max_rel_dw15": float(np.percentile([r["max_rel_dw_15"] for r in rows], 95)),
                "frac_dw15_lt_1e4": float(np.mean([r["max_rel_dw_15"] < 1e-4 for r in rows])),
                "frac_same_eh_vp5": float(np.mean([r["same_eh_vp5"] for r in rows])),
                "max_dG": float(max(r["dG"] for r in rows)),
                "f10_med": float(np.median([r["f10"] for r in rows])),
                "f12_med": float(np.median([r["f12"] for r in rows])),
                "rows": rows,
            }
            print(f"TOL {mname}: n={len(rows)} f10={out[mname]['f10_med']:.1e} f12={out[mname]['f12_med']:.1e} "
                  f"med_dw15={out[mname]['med_max_rel_dw15']:.2e} p95_dw15={out[mname]['p95_max_rel_dw15']:.2e} "
                  f"same_EH_VP5={out[mname]['frac_same_eh_vp5']:.3f} max_dG={out[mname]['max_dG']:.2e}", flush=True)
        with open(os.path.join(DATA_DIR, "tol_convergence.json"), "w") as f:
            json.dump(out, f, indent=2)

    elif args.mode == "aqs_dg":
        out = {}
        for mname, mid in [("poly", 0), ("minf", 2)]:
            tasks = [(mid, 1500, 0.1, pid, 6000, 6, 150, 950000 + mid * 100000) for pid in range(6)]
            rows = []
            with Pool(args.workers) as pool:
                for r in pool.map(aqs_dg_worker, tasks):
                    rows.extend(r)
            out[mname] = {
                "n": len(rows),
                "agree_S": float(np.mean([r["agree_S"] for r in rows])),
                "agree_P": float(np.mean([r["agree_P"] for r in rows])),
                "rows": rows,
            }
            print(f"AQS_DG {mname}: n={len(rows)} agree_S={out[mname]['agree_S']:.3f} agree_P={out[mname]['agree_P']:.3f}", flush=True)
        with open(os.path.join(DATA_DIR, "aqs_dg_convergence.json"), "w") as f:
            json.dump(out, f, indent=2)

    elif args.mode == "lobpcg_check":
        lib = rf.load_lib()
        p = lib.qlm_create(3000, 0, 1.0, 4444)
        lib.qlm_init_velocities(p, 1.0, 1); lib.qlm_run_md(p, 400, 1.0, 0.01, 1.0, 0, 2)
        lib.qlm_init_velocities(p, 0.1, 3); lib.qlm_run_md(p, 3000, 0.1, 0.01, 0.1, 1, 4)
        E, fn, sd = ctypes.c_double(), ctypes.c_double(), ctypes.c_double(); st = np.empty(6)
        lib.qlm_minimize(p, 1e-12, 1e-9, 5000, 0, 0.0, ctypes.byref(E), ctypes.byref(fn),
                         ctypes.byref(sd), st.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        t1 = time.time(); r_si = rf.analyze_min_eh_and_modes(lib, p, 3000, 25, True); t_si = time.time() - t1
        t2 = time.time(); r_lo = rf.analyze_min_eh_and_modes(lib, p, 3000, 25, False); t_lo = time.time() - t2
        rel_w = np.max(np.abs(r_si["omegas"][:20] - r_lo["omegas"][:20]) / np.maximum(r_si["omegas"][:20], 1e-6))
        print(f"LOBPCG vs SI (N=3000): t_si={t_si:.2f}s t_lo={t_lo:.2f}s max_rel_w20={rel_w:.2e} "
              f"dG={abs(r_si['G']-r_lo['G']):.2e} d_lam5={abs(r_si['lam_min_M5_wal']-r_lo['lam_min_M5_wal']):.2e}")
        print("  SI low6:", np.round(r_si["omegas"][:6], 5))
        print("  LO low6:", np.round(r_lo["omegas"][:6], 5))
        lib.qlm_destroy(p)

    print(f"Done in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
