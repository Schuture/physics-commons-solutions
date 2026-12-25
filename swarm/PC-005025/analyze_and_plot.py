"""Analyze bench_results.json, fit scaling exponents, and generate scaling_plots.png."""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(SCRIPT_DIR, "data", "bench_results.json")


def fit_powerlaw(xs, ys):
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return float(slope), float(np.exp(intercept)), r2


def main():
    with open(DATA_PATH) as f:
        data = json.load(f)

    base_rss = data["baseline_rss"]["rss_mb"]
    main_runs = data["main_2d_ldos"]

    cl = [r for r in main_runs if r.get("solver", "").startswith("clarabel_chordal") and r.get("status") == "Solved"]
    cl_all = [r for r in main_runs if r.get("solver", "").startswith("clarabel_chordal")]
    cl_1e4 = data.get("clarabel_tol1e4", [])
    cl_d = [r for r in main_runs if r.get("solver", "").startswith("clarabel_dense")]
    rd = [r for r in main_runs if r.get("solver") == "rdlb_ldl" and r.get("certified")]
    rd_solved = [r for r in rd if r.get("status") == "Solved"]
    rd_1e3 = [r for r in data.get("rdlb_tol1e3", []) if r.get("certified")]
    rd_large = [r for r in data.get("rdlb_large", []) if r.get("certified")]
    sc = data.get("sketchycgal_2d", [])

    print(f"Python+NumPy+SciPy baseline RSS: {base_rss:.2f} MB")

    print("\n=== Clarabel chordal (1 thread, clique_graph, compact=True, tol=1e-6) ===")
    for r in cl_all:
        rss = r.get("rss_mb", float("nan"))
        print(f"  N={r.get('N')} n={r.get('n')} st={r.get('status')} obj={r.get('obj_val')} "
              f"d_cert={r.get('d_cert')} it={r.get('iters')} t_opt={r.get('t_opt')} rss={rss:.1f}MB (inc={rss-base_rss:.1f}MB)")

    if cl_1e4:
        print("\n=== Clarabel chordal (tol=1e-4 early-stop check) ===")
        for r in cl_1e4:
            print(f"  N={r.get('N')} n={r.get('n')} st={r.get('status')} obj={r.get('obj_val')} "
                  f"d_cert={r.get('d_cert')} it={r.get('iters')} t_opt={r.get('t_opt')} rss={r.get('rss_mb', float('nan')):.1f}MB")

    print("\n=== RDLB-LDL (1 thread, tol=1e-4) ===")
    for r in rd:
        rss = r.get("rss_mb", float("nan"))
        print(f"  N={r['N']:2d} n={r['n']:5d} st={r['status']:18s} d_cert={r['d_cert']:.7f} "
              f"p={r['p_val']:.7f} gap={r['rel_gap']:.2e} feas={r['feas_all']:.2e} "
              f"rho={r['rho_final']:.0f} t_tot={r['t_total']:.2f}s t_cert={r['t_cert']:.3f}s "
              f"rss={rss:.1f}MB (inc={rss-base_rss:.1f}MB) nnzL={r['nnzL']}")

    if rd_large:
        print("\n=== RDLB-LDL large (tol=1e-2) ===")
        for r in rd_large:
            rss = r.get("rss_mb", float("nan"))
            print(f"  N={r['N']:2d} n={r['n']:5d} st={r['status']:18s} d_cert={r['d_cert']:.7f} "
                  f"gap={r['rel_gap']:.2e} feas={r['feas_all']:.2e} t_tot={r['t_total']:.2f}s "
                  f"t_cert={r['t_cert']:.3f}s rss={rss:.1f}MB (inc={rss-base_rss:.1f}MB) nnzL={r['nnzL']}")

    if sc:
        print("\n=== SketchyCGAL (1 thread, R=20) ===")
        for r in sc:
            print(f"  N={r.get('N')} n={r.get('n')} st={r.get('status')} obj_X={r.get('obj_X')} "
                  f"d_cert={r.get('d_scgal_cert')} feas_inf={r.get('feas_inf')} alpha={r.get('alpha_trace')} "
                  f"t={r.get('t_total')} rss={r.get('rss_mb')}")

    # Scaling fits (note rd_all_mem includes N=48,64 for memory/cert/nnzL scaling!)
    rd_mem = rd + [r for r in rd_large if r["N"] not in {x["N"] for x in rd}]
    summary = {"baseline_rss_mb": base_rss}
    if len(cl) >= 3:
        ns_c = [r["n"] for r in cl]
        ts_c = [r["t_opt"] for r in cl]
        rss_c = [r["rss_mb"] for r in cl]
        irss_c = [max(1.0, r["rss_mb"] - base_rss) for r in cl]
        a_t, c_t, r2_t = fit_powerlaw(ns_c, ts_c)
        a_r, c_r, r2_r = fit_powerlaw(ns_c, rss_c)
        a_ir, c_ir, r2_ir = fit_powerlaw(ns_c, irss_c)
        print(f"\nClarabel chordal time ~ {c_t:.3e} * n^{a_t:.3f} (R^2={r2_t:.4f})")
        print(f"Clarabel chordal total RSS ~ {c_r:.3e} * n^{a_r:.3f} (R^2={r2_r:.4f})")
        print(f"Clarabel chordal inc RSS   ~ {c_ir:.3e} * n^{a_ir:.3f} (R^2={r2_ir:.4f})")
        summary["clarabel_fit"] = {
            "time_exp_n": a_t, "time_r2": r2_t,
            "rss_exp_n": a_r, "rss_r2": r2_r,
            "inc_rss_exp_n": a_ir, "inc_rss_r2": r2_ir,
            "N_range": [cl[0]["N"], cl[-1]["N"]],
            "n_range": [ns_c[0], ns_c[-1]],
        }

    if len(rd) >= 4:
        # Fit on all certified N>=8 where asymptotic dominates, and also full range
        for label, sub in [("all_1e4", rd), ("solved_1e4", rd_solved), ("mem_all_incl_48_64", rd_mem), ("N>=8_mem", [r for r in rd_mem if r["N"] >= 8])]:
            if len(sub) < 3:
                continue
            ns = [r["n"] for r in sub]
            ts = [r["t_total"] for r in sub]
            tc = [r["t_cert"] for r in sub]
            nnz = [r["nnzL"] for r in sub]
            rss = [r["rss_mb"] for r in sub]
            irss = [max(0.1, r["rss_mb"] - base_rss) for r in sub]
            at, ct, r2t = fit_powerlaw(ns, ts)
            ac, cc, r2c = fit_powerlaw(ns, tc)
            an, cn, r2n = fit_powerlaw(ns, nnz)
            ar, cr, r2r = fit_powerlaw(ns, rss)
            air, cir, r2ir = fit_powerlaw(ns, irss)
            print(f"\nRDLB-LDL ({label}):")
            print(f"  total time ~ {ct:.3e} * n^{at:.3f} (R^2={r2t:.4f})")
            print(f"  cert time  ~ {cc:.3e} * n^{ac:.3f} (R^2={r2c:.4f})")
            print(f"  nnz(L)     ~ {cn:.3e} * n^{an:.3f} (R^2={r2n:.4f})")
            print(f"  total RSS  ~ {cr:.3e} * n^{ar:.3f} (R^2={r2r:.4f})")
            print(f"  inc RSS    ~ {cir:.3e} * n^{air:.3f} (R^2={r2ir:.4f})")
            summary[f"rdlb_fit_{label}"] = {
                "time_exp_n": at, "time_r2": r2t,
                "cert_exp_n": ac, "cert_r2": r2c,
                "nnzL_exp_n": an, "nnzL_r2": r2n,
                "rss_exp_n": ar, "rss_r2": r2r,
                "inc_rss_exp_n": air, "inc_rss_r2": r2ir,
                "N_range": [sub[0]["N"], sub[-1]["N"]],
                "n_range": [ns[0], ns[-1]],
            }

    # Exact agreement check on overlapping sizes
    print("\n=== Overlap agreement (RDLB-LDL vs Clarabel chordal) ===")
    cl_by_N = {r["N"]: r for r in cl}
    rd_by_N = {r["N"]: r for r in rd}
    overlap = []
    for N in sorted(set(cl_by_N) & set(rd_by_N)):
        c_obj = cl_by_N[N]["obj_val"]
        r_cert = rd_by_N[N]["d_cert"]
        rel = abs(r_cert - c_obj) / max(1.0, abs(c_obj))
        speedup = cl_by_N[N]["t_opt"] / rd_by_N[N]["t_total"]
        mem_ratio = cl_by_N[N]["rss_mb"] / rd_by_N[N]["rss_mb"]
        print(f"  N={N} n={cl_by_N[N]['n']}: Clarabel={c_obj:.7f} RDLB_d_cert={r_cert:.7f} "
              f"rel_diff={rel:.2e} speedup={speedup:.1f}x RSS_ratio={mem_ratio:.2f}x")
        overlap.append({"N": N, "n": cl_by_N[N]["n"], "clarabel_obj": c_obj, "rdlb_d_cert": r_cert,
                        "rel_diff": rel, "speedup": speedup, "rss_ratio": mem_ratio})
    summary["overlap"] = overlap

    with open(os.path.join(SCRIPT_DIR, "data", "scaling_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # Generate 2x2 plot
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8))

    # (a) Runtime vs n
    ax = axes[0, 0]
    if cl:
        ax.loglog([r["n"] for r in cl], [r["t_opt"] for r in cl], "s-", lw=2, label="Clarabel chordal (1T, tol=$10^{-6}$)")
    if cl_d:
        ax.loglog([r["n"] for r in cl_d if r.get("t_opt")], [r["t_opt"] for r in cl_d if r.get("t_opt")],
                  "^", ms=9, label="Clarabel dense (1T, tol=$10^{-6}$)")
    if rd:
        ax.loglog([r["n"] for r in rd], [r["t_total"] for r in rd], "o-", lw=2, label="RDLB-LDL + cert (1T, tol=$10^{-4}$)")
        ax.loglog([r["n"] for r in rd_mem], [r["t_cert"] for r in rd_mem], "o--", lw=1.2, alpha=0.8, label="Interval Gershgorin cert only")
    if sc:
        ax.loglog([r["n"] for r in sc if r.get("t_total")], [r["t_total"] for r in sc if r.get("t_total")],
                  "D:", lw=1.5, label="SketchyCGAL (unconverged)")
    ax.set_xlabel("Total grid unknowns $n = (N+6)^2$")
    ax.set_ylabel("Wall-clock time (s)")
    ax.set_title("(a) Runtime scaling (2D TM FDFD)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    # (b) Peak RSS vs n
    ax = axes[0, 1]
    if cl:
        ax.loglog([r["n"] for r in cl], [r["rss_mb"] for r in cl], "s-", lw=2, label="Clarabel chordal (total RSS)")
    if rd_mem:
        ax.loglog([r["n"] for r in rd_mem], [r["rss_mb"] for r in rd_mem], "o-", lw=2, label="RDLB-LDL (total RSS)")
        ax.loglog([r["n"] for r in rd_mem], [max(0.1, r["rss_mb"] - base_rss) for r in rd_mem], "o--", lw=1.5, label="RDLB-LDL (inc. over Python)")
        ax.loglog([r["n"] for r in rd_mem], [r["nnzL"] * 32.0 / (1024**2) for r in rd_mem], "k:", lw=1.5, label="L+Z storage (32 B/nnz)")
    if sc:
        ax.loglog([r["n"] for r in sc if r.get("rss_mb")], [r["rss_mb"] for r in sc if r.get("rss_mb")],
                  "D:", lw=1.5, label="SketchyCGAL (total RSS)")
    ax.set_xlabel("Total grid unknowns $n = (N+6)^2$")
    ax.set_ylabel("Peak RSS memory (MB)")
    ax.set_title("(b) Peak memory scaling (fresh subprocesses)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    # (c) Certified upper bound vs physical designs
    ax = axes[1, 0]
    if rd:
        ns_d = [r["N"] for r in rd]
        ax.plot(ns_d, [r["d_cert"] for r in rd], "o-", lw=2, label="RDLB-LDL certified bound $d_{\\rm cert}$")
        hv = [r.get("val_heuristic_design") for r in rd]
        if any(v is not None for v in hv):
            ax.plot([N for N, v in zip(ns_d, hv) if v is not None],
                    [v for v in hv if v is not None], "v--", lw=1.5, label="Best heuristic binary design")
        ax.plot(ns_d, [r["val_full"] for r in rd], ":x", lw=1.2, label="Uniform dielectric ($\\chi_c$)")
        ax.axhline(1.0, color="gray", ls="--", lw=1.0, label="Vacuum ($F_P=1$)")
    if cl:
        ax.plot([r["N"] for r in cl], [r["obj_val"] for r in cl], "s", ms=7, mfc="none", lw=1.5, label="Clarabel chordal")
    ax.set_xlabel("Design grid size $N$ ($N\\times N$ design domain)")
    ax.set_ylabel("Normalized dipole power $F_P$")
    ax.set_title("(c) Certified upper bound vs. achievable designs")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (d) Convergence history on N=8 (from tol_sensitivity)
    ax = axes[1, 1]
    tols = data.get("tol_sensitivity", [])
    pick = [r for r in tols if r.get("N") == 8 and r.get("tol") in (1e-4, 1e-5) and r.get("history")]
    if pick:
        pick.sort(key=lambda r: r["tol"])
        h = pick[0]["history"]
        its = [e["iter"] for e in h]
        ax.semilogy(its, [max(1e-16, e["gap"]) for e in h], "o-", ms=3, lw=1.8, label="Rel. duality gap")
        ax.semilogy(its, [max(1e-16, e["feas_d"]) for e in h], "s-", ms=3, lw=1.5, label="Design feas. $\\|\\nabla_y\\phi_\\mu\\|_\\infty$")
        ax.semilogy(its, [max(1e-16, e["feas_nq"]) for e in h], "^--", ms=3, lw=1.3, label="ND quad. feas.")
        ax.semilogy(its, [max(1e-16, e["feas_lin"]) for e in h], "d:", ms=3, lw=1.2, label="ND linear feas.")
        ax.axhline(pick[0]["tol"], color="k", ls="--", lw=1.0, label=f"Target tol={pick[0]['tol']:.0e}")
        ax.set_title(f"(d) RDLB-LDL convergence ($N=8$, $n=196$, tol={pick[0]['tol']:.0e})")
    ax.set_xlabel("L-BFGS outer-accumulated iterations")
    ax.set_ylabel("Residual / relative gap")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    out_png = os.path.join(SCRIPT_DIR, "scaling_plots.png")
    fig.savefig(out_png, dpi=180)
    print(f"\nSaved {out_png}")


if __name__ == "__main__":
    main()
