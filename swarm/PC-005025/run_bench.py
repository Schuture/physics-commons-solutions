"""
Historical benchmark runner for PC-005025. Use study.py for the revision.
The original stopping criteria and PSD screen do not test objective error.
Use this script to investigate the finite-penalty results in Section 2.
Each (solver, instance) run executes in a fresh Python process with
single-threaded BLAS/OpenMP/Rayon env vars to record peak RSS.
"""
import argparse, json, os, resource, subprocess, sys, time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)


def _worker(args):
    from maxwell_qcqp import build_2d_tm_qcqp, build_3d_scalar_qcqp, best_heuristic_design
    from solvers import solve_rdlb_ldl, solve_clarabel_chordal, solve_sketchycgal

    if args.mode == "baseline_rss":
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        print("JSON_RESULT:" + json.dumps({"solver": "baseline_rss", "rss_mb": rss}))
        return

    chi_c = complex(args.chi_re, args.chi_im)
    if args.dim == 2:
        prob = build_2d_tm_qcqp(
            args.N, w_pad=args.w_pad, w_pml=args.w_pml, ppw=args.ppw,
            chi_c=chi_c, sigma_pml=args.sigma_pml, objective=args.objective,
        )
    else:
        prob = build_3d_scalar_qcqp(
            args.N, w_pad=args.w_pad, w_pml=args.w_pml, ppw=args.ppw,
            chi_c=chi_c, sigma_pml=args.sigma_pml, objective=args.objective,
        )

    psi_hint = None
    if args.solver == "rdlb_ldl":
        res = solve_rdlb_ldl(
            prob, tol=args.tol, rho_init=args.rho_init, rho_max=args.rho_max,
            mu_init=args.mu_init, mu_min=args.mu_min, m_hist=args.m_hist,
            inner_max=args.inner_max, max_total_iters=args.max_iter,
            verbose=args.verbose,
        )
        psi_hint = res.pop("psi_cert", None)
        res.pop("nu_cert", None)
    elif args.solver == "clarabel_chordal":
        res = solve_clarabel_chordal(
            prob, tol=args.tol, chordal=True, merge=args.merge,
            compact=not args.no_compact, max_iter=args.max_iter,
            time_limit=args.time_limit, verbose=args.verbose,
            verify_cert=not args.no_verify,
        )
    elif args.solver == "clarabel_dense":
        res = solve_clarabel_chordal(
            prob, tol=args.tol, chordal=False, merge="none",
            compact=True, max_iter=args.max_iter,
            time_limit=args.time_limit, verbose=args.verbose,
            verify_cert=not args.no_verify,
        )
    elif args.solver == "sketchycgal":
        res = solve_sketchycgal(
            prob, max_iter=args.max_iter, sketch_rank=args.sketch_rank,
            tol=args.tol, verbose=args.verbose,
        )
    else:
        raise ValueError(args.solver)

    if args.check_design:
        dv, _ = best_heuristic_design(prob, psi_hint=psi_hint, max_evals=150)
        res["val_heuristic_design"] = dv

    res["dim"] = args.dim
    res["w_pad"] = args.w_pad
    res["w_pml"] = args.w_pml
    res["ppw"] = args.ppw
    res["chi_re"] = args.chi_re
    res["chi_im"] = args.chi_im
    res["sigma_pml"] = args.sigma_pml
    res["objective"] = args.objective
    res["P_vac"] = prob["P_vac"]
    if not args.keep_history:
        res.pop("history", None)

    res["scope"] = "legacy screen only, true objective error not assessed"
    print("JSON_RESULT:" + json.dumps(res))


def run_isolated(cmd_args, timeout_s=600):
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1",
    })
    py = sys.executable
    full_cmd = [py, "-u", os.path.abspath(__file__), "--worker"] + cmd_args
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            full_cmd, env=env, capture_output=True, text=True, timeout=timeout_s
        )
    except subprocess.TimeoutExpired:
        return {"status": "Timeout", "timeout_s": timeout_s, "args": cmd_args}
    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        return {
            "status": f"Error({proc.returncode})",
            "stderr_tail": proc.stderr[-500:],
            "stdout_tail": proc.stdout[-500:],
            "args": cmd_args,
        }
    for line in proc.stdout.splitlines()[::-1]:
        if line.startswith("JSON_RESULT:"):
            obj = json.loads(line[len("JSON_RESULT:"):])
            obj["subprocess_wall_s"] = wall
            return obj
    return {"status": "NoOutput", "stdout_tail": proc.stdout[-500:], "args": cmd_args}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--worker", action="store_true")
    p.add_argument("--mode", default="solve", choices=["solve", "baseline_rss", "suite"])
    p.add_argument("--solver", default="rdlb_ldl")
    p.add_argument("--dim", type=int, default=2)
    p.add_argument("--N", type=int, default=4)
    p.add_argument("--w_pad", type=int, default=1)
    p.add_argument("--w_pml", type=int, default=2)
    p.add_argument("--ppw", type=int, default=10)
    p.add_argument("--chi_re", type=float, default=4.0)
    p.add_argument("--chi_im", type=float, default=0.2)
    p.add_argument("--sigma_pml", type=float, default=2.0)
    p.add_argument("--objective", default="ldos")
    p.add_argument("--tol", type=float, default=1e-4)
    p.add_argument("--rho_init", type=float, default=500.0)
    p.add_argument("--rho_max", type=float, default=2e4)
    p.add_argument("--mu_init", type=float, default=0.2)
    p.add_argument("--mu_min", type=float, default=1e-9)
    p.add_argument("--m_hist", type=int, default=60)
    p.add_argument("--inner_max", type=int, default=1200)
    p.add_argument("--max_iter", type=int, default=15000)
    p.add_argument("--sketch_rank", type=int, default=20)
    p.add_argument("--merge", default="clique_graph")
    p.add_argument("--no_compact", action="store_true")
    p.add_argument("--no_verify", action="store_true")
    p.add_argument("--time_limit", type=float, default=300.0)
    p.add_argument("--check_design", action="store_true")
    p.add_argument("--keep_history", action="store_true")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--out", default="")
    args = p.parse_args()

    if args.worker:
        _worker(args)
        return

    if args.mode == "baseline_rss":
        r = run_isolated(["--mode", "baseline_rss"])
        print(json.dumps(r, indent=2))
        return

    if args.mode == "solve":
        # Re-run exact worker in subprocess for clean RSS
        fwd = [a for a in sys.argv[1:] if a != "--worker"]
        r = run_isolated(fwd, timeout_s=int(args.time_limit) + 60)
        print(json.dumps(r, indent=2))
        if args.out:
            os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
            with open(args.out, "w") as f:
                json.dump(r, f, indent=2)
        return

    # Full suite
    out_dir = os.path.join(SCRIPT_DIR, "data", "legacy-rerun")
    os.makedirs(out_dir, exist_ok=True)
    print("Running full benchmark suite ->", out_dir, flush=True)

    results = {}
    # 0. Baseline Python RSS (without clarabel import)
    results["baseline_rss"] = run_isolated(["--mode", "baseline_rss"])
    print("baseline_rss:", results["baseline_rss"], flush=True)

    # 1. Main overlapping 2D scaling benchmark: w_pad=1, w_pml=2, chi=4+0.2j, ldos
    # Note: Clarabel HSD at tol=1e-4 can stop ~3.5% early on N=4, so run Clarabel at
    # both settings. Neither one ensures matched true objective accuracy.
    main_runs = []
    for N in [2, 3, 4, 5, 6]:
        r = run_isolated([
            "--solver", "clarabel_chordal", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-6",
            "--max_iter", "100", "--time_limit", "300", "--check_design",
        ], timeout_s=360)
        main_runs.append(r)
        print(f"clarabel_chordal(1e-6) N={N}: st={r.get('status')} obj={r.get('obj_val')} "
              f"d_cert={r.get('d_cert')} it={r.get('iters')} t={r.get('t_opt')} rss={r.get('rss_mb')}", flush=True)
        results["main_2d_ldos"] = main_runs
        with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
            json.dump(results, f, indent=2)
        if r.get("status") not in ("Solved", "AlmostSolved"):
            break

    # Clarabel at nominal tol=1e-4 on N=2..4 (to document early HSD stopping vs RDLB-LDL)
    cl_1e4 = []
    for N in [2, 3, 4]:
        r = run_isolated([
            "--solver", "clarabel_chordal", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-4",
            "--max_iter", "100", "--time_limit", "180",
        ], timeout_s=240)
        cl_1e4.append(r)
        print(f"clarabel_chordal(1e-4) N={N}: st={r.get('status')} obj={r.get('obj_val')} "
              f"d_cert={r.get('d_cert')} it={r.get('iters')} t={r.get('t_opt')} rss={r.get('rss_mb')}", flush=True)
    results["clarabel_tol1e4"] = cl_1e4

    # One dense non-chordal Clarabel run on N=2 (tol=1e-6)
    for N in [2]:
        r = run_isolated([
            "--solver", "clarabel_dense", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-6",
            "--max_iter", "100", "--time_limit", "180",
        ], timeout_s=240)
        main_runs.append(r)
        print(f"clarabel_dense(1e-6) N={N}: st={r.get('status')} obj={r.get('obj_val')} "
              f"t={r.get('t_opt')} rss={r.get('rss_mb')}", flush=True)

    # RDLB-LDL main scaling N=2..32 (same w_pad=1, w_pml=2, tol=1e-4!)
    for N in [2, 3, 4, 5, 6, 8, 12, 16, 24, 32]:
        max_it = "15000" if N <= 16 else "12000"
        r = run_isolated([
            "--solver", "rdlb_ldl", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-4",
            "--max_iter", max_it, "--check_design",
        ], timeout_s=480)
        main_runs.append(r)
        print(f"rdlb_ldl N={N:2d} n={r.get('n')}: st={r.get('status')} d_cert={r.get('d_cert')} "
              f"p={r.get('p_val')} gap={r.get('rel_gap')} feas={r.get('feas_all')} "
              f"rho={r.get('rho_final')} t_tot={r.get('t_total')} t_cert={r.get('t_cert')} "
              f"rss={r.get('rss_mb')} h_des={r.get('val_heuristic_design')}", flush=True)
        results["main_2d_ldos"] = main_runs
        with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
            json.dump(results, f, indent=2)

    # 1b. RDLB-LDL at tol=1e-3 pushing to N=48 and N=64
    rdlb_1e3 = []
    for N in [8, 12, 16, 24, 32, 48, 64]:
        r = run_isolated([
            "--solver", "rdlb_ldl", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-3",
            "--inner_max", "800", "--max_iter", "10000", "--check_design",
        ], timeout_s=480)
        rdlb_1e3.append(r)
        print(f"rdlb_ldl(1e-3) N={N:2d} n={r.get('n')}: st={r.get('status')} d_cert={r.get('d_cert')} "
              f"p={r.get('p_val')} gap={r.get('rel_gap')} feas={r.get('feas_all')} rho={r.get('rho_final')} "
              f"t_tot={r.get('t_total')} t_cert={r.get('t_cert')} rss={r.get('rss_mb')} "
              f"nnzL={r.get('nnzL')} h_des={r.get('val_heuristic_design')}", flush=True)
        results["rdlb_tol1e3"] = rdlb_1e3
        with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
            json.dump(results, f, indent=2)

    # 1c. RDLB-LDL large memory/certification scaling N=48, 64 (tol=1e-2, capped iters)
    rdlb_large = []
    for N, mi in [(48, 1200), (64, 500)]:
        r = run_isolated([
            "--solver", "rdlb_ldl", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-2",
            "--inner_max", "400", "--max_iter", str(mi), "--mu_min", "1e-5",
        ], timeout_s=420)
        rdlb_large.append(r)
        print(f"rdlb_ldl(1e-2) N={N:2d} n={r.get('n')}: st={r.get('status')} d_cert={r.get('d_cert')} "
              f"p={r.get('p_val')} gap={r.get('rel_gap')} feas={r.get('feas_all')} "
              f"t_tot={r.get('t_total')} t_cert={r.get('t_cert')} rss={r.get('rss_mb')} nnzL={r.get('nnzL')}", flush=True)
        results["rdlb_large"] = rdlb_large
        with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
            json.dump(results, f, indent=2)

    # 2. SketchyCGAL comparison (w_pad=1, w_pml=2, tol=1e-4)
    scgal_runs = []
    for N, mi in [(2, 3000), (4, 2000), (8, 1000), (16, 500)]:
        r = run_isolated([
            "--solver", "sketchycgal", "--N", str(N),
            "--w_pad", "1", "--w_pml", "2", "--tol", "1e-4",
            "--max_iter", str(mi), "--sketch_rank", "20",
        ], timeout_s=240)
        scgal_runs.append(r)
        print(f"sketchycgal N={N}: st={r.get('status')} obj_X={r.get('obj_X')} "
              f"d_cert={r.get('d_scgal_cert')} feas={r.get('feas_inf')} "
              f"t={r.get('t_total')} rss={r.get('rss_mb')}", flush=True)
    results["sketchycgal_2d"] = scgal_runs
    with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
        json.dump(results, f, indent=2)

    # 3. Tolerance sensitivity at N=4 and N=8 (tol = 1e-2, 1e-3, 1e-4, 1e-5)
    tol_runs = []
    for N in [4, 8]:
        for tol in ["1e-2", "1e-3", "1e-4", "1e-5"]:
            r = run_isolated([
                "--solver", "rdlb_ldl", "--N", str(N),
                "--w_pad", "1", "--w_pml", "2", "--tol", tol,
                "--max_iter", "10000", "--keep_history",
            ], timeout_s=240)
            tol_runs.append(r)
            print(f"tol_sens N={N} tol={tol}: st={r.get('status')} d_cert={r.get('d_cert')} "
                  f"gap={r.get('rel_gap')} feas={r.get('feas_all')} it={r.get('iters')} "
                  f"t={r.get('t_total')}", flush=True)
    results["tol_sensitivity"] = tol_runs
    with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
        json.dump(results, f, indent=2)

    # 4. PML thickness, second objective (focus), material loss, lossless, contrast & 3D checks
    extra_runs = []
    for label, flags in [
        ("pml4_N8", ["--N", "8", "--w_pad", "2", "--w_pml", "4", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "8000"]),
        ("pml4_N16", ["--N", "16", "--w_pad", "2", "--w_pml", "4", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "8000"]),
        ("pml6_N8", ["--N", "8", "--w_pad", "2", "--w_pml", "6", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "8000"]),
        ("focus_N4", ["--N", "4", "--w_pad", "1", "--w_pml", "2", "--objective", "focus", "--tol", "1e-4", "--check_design"]),
        ("focus_N8", ["--N", "8", "--w_pad", "1", "--w_pml", "2", "--objective", "focus", "--tol", "1e-3", "--inner_max", "800", "--check_design"]),
        ("focus_N16", ["--N", "16", "--w_pad", "1", "--w_pml", "2", "--objective", "focus", "--tol", "1e-3", "--inner_max", "800", "--check_design"]),
        ("loss_0.05_N4", ["--N", "4", "--w_pad", "1", "--w_pml", "2", "--chi_re", "4.0", "--chi_im", "0.05", "--tol", "1e-4"]),
        ("loss_0.01_N4", ["--N", "4", "--w_pad", "1", "--w_pml", "2", "--chi_re", "4.0", "--chi_im", "0.01", "--tol", "1e-4", "--max_iter", "15000"]),
        ("lossless_N4", ["--N", "4", "--w_pad", "1", "--w_pml", "2", "--chi_re", "4.0", "--chi_im", "0.0", "--tol", "1e-4", "--max_iter", "15000"]),
        ("high_contrast_N4", ["--N", "4", "--w_pad", "1", "--w_pml", "2", "--chi_re", "11.0", "--chi_im", "0.1", "--tol", "1e-4", "--max_iter", "15000"]),
        ("high_contrast_N8", ["--N", "8", "--w_pad", "1", "--w_pml", "2", "--chi_re", "11.0", "--chi_im", "0.1", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "15000"]),
        ("3d_N2", ["--dim", "3", "--N", "2", "--w_pad", "1", "--w_pml", "2", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "6000"]),
        ("3d_N3", ["--dim", "3", "--N", "3", "--w_pad", "1", "--w_pml", "2", "--tol", "1e-3", "--inner_max", "800", "--max_iter", "4000"]),
    ]:
        r = run_isolated(["--solver", "rdlb_ldl"] + flags, timeout_s=240)
        r["label"] = label
        extra_runs.append(r)
        print(f"extra {label}: st={r.get('status')} n={r.get('n')} d_cert={r.get('d_cert')} "
              f"gap={r.get('rel_gap')} feas={r.get('feas_all')} t={r.get('t_total')} rss={r.get('rss_mb')}", flush=True)
    results["extra_checks"] = extra_runs
    with open(os.path.join(out_dir, "bench_results.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("DONE! Saved to", os.path.join(out_dir, "bench_results.json"), flush=True)


if __name__ == "__main__":
    main()
