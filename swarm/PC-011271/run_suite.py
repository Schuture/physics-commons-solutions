#!/usr/bin/env python3
"""
Production simulation suite for PC-011271:
Extra first-wall heating by 3.52 MeV fusion alpha particles during ITER Q=10 disruptions.

Resume-safe (skips outputs whose *_summary.json already exists).
Strictly respects OMP_NUM_THREADS=2.
Saves compact summary JSONs + selected hit/fluence CSVs to data/.
"""
import json, os, subprocess, sys, time

BASE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(BASE, "alpha_tq")
EQ  = os.path.join(BASE, "iter_eq.bin")
OUT = os.path.join(BASE, "data")
os.makedirs(OUT, exist_ok=True)

ENV = os.environ.copy()
ENV["OMP_NUM_THREADS"] = "2"
ENV["OPENBLAS_NUM_THREADS"] = "1"
ENV["MKL_NUM_THREADS"] = "1"

def run_case(name, args, extra_log=False):
    jpath = os.path.join(OUT, f"{name}_summary.json")
    if os.path.exists(jpath):
        print(f"[SKIP] {name} (exists)")
        return
    cmd = [BIN] + args + ["--out", os.path.join(OUT, name)]
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"[FAIL] {name} ({dt:.1f}s): {p.stderr[-400:]}")
        sys.exit(1)
    # Grab [OUT] lines
    out_lines = [l.strip() for l in p.stdout.splitlines() if l.startswith("[OUT]") or l.startswith("      u_peak") or l.startswith("[POINCARE]")]
    print(f"[DONE] {name:30s} ({dt:5.1f}s) | " + " | ".join(out_lines), flush=True)
    if extra_log:
        with open(os.path.join(OUT, f"{name}_stdout.txt"), "w") as f:
            f.write(p.stdout)

def main():
    t_all = time.time()
    # Note: headline GC dt=2e-7 s (validated against 5e-8, 1e-7, 4e-7 s in convergence suite!).
    # ------------------------------------------------------------------
    # 1. Headline ITER Q=10 Amplitude & Topology Sweep (GC, full physics)
    # ------------------------------------------------------------------
    print("\n=== SUITE B: ITER Q=10 Amplitude & Topology Sweep (GC, tTQ=1.5ms, tend=6ms) ===")
    # Baseline axisymmetric prompt loss (very fast: no 3D spline eval!)
    run_case("b_axisym", ["--eq", EQ, "--pusher", "gc", "--topo", "axisym", "--dB", "0",
                          "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "10000", "--dump_hits"])

    # Global broadband (n=1..5, 24 modes)
    for db, N, dump in [
        ("3e-4",   1500, False),
        ("1e-3",   1500, False),
        ("3e-3",   2500, True),
        ("6e-3",   3000, True),
        ("1e-2",   4000, True),
        ("1.5e-2", 2500, False),
        ("2e-2",   3000, True),
    ]:
        args = ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", db,
                "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", str(N)]
        if dump: args.append("--dump_hits")
        run_case(f"b_global_{db}", args)

    # Core-only stochasticity (Izzo 2011-like: dB drops to ~1e-6 at rho>0.8)
    for db in ["3e-3", "1e-2", "2e-2"]:
        run_case(f"b_core_{db}", ["--eq", EQ, "--pusher", "gc", "--topo", "core", "--dB", db,
                                  "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500"])

    # Partial outer barrier (rho>0.85 attenuated x0.15; dt=50ns resolves steep tanh step cleanly!)
    for db in ["6e-3", "1e-2", "2e-2"]:
        run_case(f"b_barrier_{db}", ["--eq", EQ, "--pusher", "gc", "--topo", "barrier", "--dB", db,
                                     "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500"])
    for db in ["1e-2", "2e-2"]:
        run_case(f"b_barrier_{db}_dt50", ["--eq", EQ, "--pusher", "gc", "--topo", "barrier", "--dB", db,
                                          "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "5e-8", "--N", "1500"])

    # Low-n helical MHD + secondary stochastic sea (1/1, 2/1, 3/2 dominant -> asymmetric peaking!)
    for db, N, dump in [("6e-3", 2000, False), ("1e-2", 3000, True), ("2e-2", 2000, False)]:
        args = ["--eq", EQ, "--pusher", "gc", "--topo", "lown", "--dB", db,
                "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", str(N)]
        if dump: args.append("--dump_hits")
        run_case(f"b_lown_{db}", args)

    # Pure n=1 coherent helical islands (1/1, 2/1, 3/1 only)
    for db in ["1e-2", "2e-2"]:
        run_case(f"b_n1_{db}", ["--eq", EQ, "--pusher", "gc", "--topo", "global_n1", "--dB", db,
                                "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500"])

    # Rotating MHD modes (f_rot = 1 kHz)
    run_case("b_rot1k_1e-2", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                              "--frot", "1000", "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500"])

    # ------------------------------------------------------------------
    # 2. Suite C: TQ Duration, Mitigation Density/Impurity, Tf, E_phi, Distribution
    # ------------------------------------------------------------------
    print("\n=== SUITE C: Physics Sensitivity (global dB=1e-2, GC) ===")
    for tTQ, tend in [("0.5e-3", "4e-3"), ("3.0e-3", "8e-3"), ("5.0e-3", "10e-3")]:
        run_case(f"c_tTQ_{tTQ}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                                  "--tTQ", tTQ, "--tend", tend, "--dt", "2e-7", "--N", "1500"])

    # Post-TQ density & Ne impurity mitigation
    for tag, nep, zi in [("ne3e20_D", "3e20", "1"), ("ne1e21_D", "1e21", "1"), ("ne1e21_Ne6", "1e21", "6")]:
        run_case(f"c_{tag}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                              "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500",
                              "--ne_post", nep, "--Z_imp", zi])

    # Post-TQ temperature Tf
    for tf in ["5", "50"]:
        run_case(f"c_Tf_{tf}eV", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                                  "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--Tf", tf])

    # Inductive CQ/TQ electric field E_phi0 & Faraday E_3D toggle
    for e0 in ["5", "15", "30"]:
        run_case(f"c_Ephi0_{e0}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                                   "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--Ephi0", e0])
    run_case("c_noE3d", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                         "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--no_E3d"])

    # Distribution & collisionless checks
    run_case("c_mono35", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                          "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--mono_35"])
    run_case("c_nocoll", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                          "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--no_coll"])

    # Direct apples-to-apples ZOW vs GC comparison across amplitude (full TQ physics!)
    print("\n=== SUITE C2: ZOW vs GC Finite-Orbit-Width Suppression (tTQ=1.5ms, tend=6ms) ===")
    for db in ["3e-3", "6e-3", "1e-2", "1.5e-2", "2e-2"]:
        run_case(f"zow_global_{db}", ["--eq", EQ, "--pusher", "zow", "--topo", "global", "--dB", db,
                                      "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "3000"])
    for db in ["6e-3", "1e-2", "2e-2"]:
        run_case(f"zow_lown_{db}", ["--eq", EQ, "--pusher", "zow", "--topo", "lown", "--dB", db,
                                    "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "3000"])

    # ------------------------------------------------------------------
    # 3. Suite D: Full-Orbit Relativistic Boris FLR Validation (matched seed!)
    # ------------------------------------------------------------------
    print("\n=== SUITE D: Full-Orbit Relativistic Boris vs GC vs ZOW (matched seed=12345, tend=1.0ms) ===")
    for topo, db, N_b, dump in [
        ("axisym", "0",    400, False),
        ("global", "6e-3", 200, False),
        ("global", "1e-2", 250, True),
        ("global", "2e-2", 200, True),
        ("lown",   "1e-2", 200, False),
    ]:
        args_b = ["--eq", EQ, "--pusher", "boris", "--topo", topo, "--dB", db,
                  "--tTQ", "1.5e-3", "--tend", "1.0e-3", "--dt", "1e-9", "--N", str(N_b), "--seed", "12345"]
        args_g = ["--eq", EQ, "--pusher", "gc",    "--topo", topo, "--dB", db,
                  "--tTQ", "1.5e-3", "--tend", "1.0e-3", "--dt", "2e-7", "--N", str(N_b), "--seed", "12345"]
        args_z = ["--eq", EQ, "--pusher", "zow",   "--topo", topo, "--dB", db,
                  "--tTQ", "1.5e-3", "--tend", "1.0e-3", "--dt", "2e-7", "--N", str(N_b), "--seed", "12345"]
        if dump: args_b.append("--dump_hits"); args_g.append("--dump_hits")
        run_case(f"d_boris_{topo}_{db}", args_b)
        run_case(f"d_gc_{topo}_{db}",    args_g)
        run_case(f"d_zow_{topo}_{db}",   args_z)

    # ------------------------------------------------------------------
    # 4. Suite E: Convergence & Phase-Realization Ensemble Tables
    # ------------------------------------------------------------------
    print("\n=== SUITE E: Convergence & Phase Ensemble ===")
    # Particle count N (including 8000 = 2x headline 4000!)
    for N in [500, 1000, 2000, 8000]:
        run_case(f"e_N_{N}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                              "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", str(N)])
    # Time step dt (GC, including 50 ns = 4x finer than headline 200 ns!)
    for dt in ["4e-7", "2e-7", "1e-7", "5e-8"]:
        run_case(f"e_dt_gc_{dt}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                                   "--tTQ", "1.5e-3", "--tend", "3e-3", "--dt", dt, "--N", "1500"])
    # Time step dt (Boris, including 0.5 ns = 2x finer than 1.0 ns!)
    for dt in ["2e-9", "1e-9", "0.5e-9"]:
        run_case(f"e_dt_boris_{dt}", ["--eq", EQ, "--pusher", "boris", "--topo", "global", "--dB", "1e-2",
                                      "--tTQ", "1.5e-3", "--tend", "0.5e-3", "--dt", dt, "--N", "100"])
    # Mode truncation convergence: narrow (n=1..3) vs global (n=1..5) vs wide (n=1..6)
    for topo in ["global_narrow", "global_wide"]:
        run_case(f"e_modes_{topo}", ["--eq", EQ, "--pusher", "gc", "--topo", topo, "--dB", "1e-2",
                                     "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "2000"])
    # Random MHD phase realizations (4 additional seeds besides 42!)
    for ps in [101, 202, 303, 404]:
        run_case(f"e_phase_global_{ps}", ["--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                                          "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--phase_seed", str(ps)])
        run_case(f"e_phase_lown_{ps}", ["--eq", EQ, "--pusher", "gc", "--topo", "lown", "--dB", "1e-2",
                                        "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7", "--N", "1500", "--phase_seed", str(ps)])

    # ------------------------------------------------------------------
    # 5. Suite F: Poincare Maps, TFTR & RR Verification Snapshots
    # ------------------------------------------------------------------
    print("\n=== SUITE F: Poincare Maps & Benchmarks ===")
    for topo, db in [("global", "1e-3"), ("global", "3e-3"), ("global", "6e-3"),
                     ("global", "1e-2"), ("global", "2e-2"),
                     ("core", "1e-2"), ("barrier", "1e-2"), ("lown", "1e-2")]:
        run_case(f"f_poinc_{topo}_{db}", ["--eq", EQ, "--pusher", "zow", "--topo", topo, "--dB", db,
                                          "--const_B", "--no_coll", "--no_E3d", "--tTQ", "1.5e-3",
                                          "--tend", "0.02e-3", "--dt", "2e-7", "--N", "10", "--dump_poincare"])

    # Clean short-time RR cylindrical benchmark (0.02 ms -> minimal wall hits; incl. dB=0 banana baseline!)
    for pusher in ["zow", "gc"]:
        topo0 = "axisym"
        run_case(f"f_rr_{pusher}_0", ["--device", "rr_cyl", "--pusher", pusher, "--topo", topo0, "--dB", "0",
                                      "--const_B", "--no_coll", "--no_E3d", "--mono_35", "--init_rho", "0.5",
                                      "--tend", "0.02e-3", "--dt", "2e-8", "--N", "2500"])
    for db in ["1e-3", "2e-3", "3e-3", "5e-3", "8e-3"]:
        for pusher, dt in [("zow", "2e-8"), ("gc", "2e-8")]:
            run_case(f"f_rr_{pusher}_{db}", ["--device", "rr_cyl", "--pusher", pusher, "--topo", "global", "--dB", db,
                                             "--const_B", "--no_coll", "--no_E3d", "--mono_35", "--init_rho", "0.5",
                                             "--tend", "0.02e-3", "--dt", dt, "--N", "2500"])
    # TFTR comparison (Zweben NF 1999)
    for db in ["0", "3e-3", "1e-2"]:
        topo = "axisym" if db == "0" else "global"
        run_case(f"f_tftr_{db}", ["--device", "tftr", "--pusher", "gc", "--topo", topo, "--dB", db,
                                  "--tTQ", "1.0e-3", "--tend", "2.0e-3", "--dt", "1e-7", "--N", "2500"])

    # Revision suites R1-R4 (high-N peak fluence convergence, 5-seed phase ensemble, bulk-TQ proxy)
    import run_revision_suite
    run_revision_suite.main(["R4a", "R1", "R2", "R4b", "R3"])

    print(f"\n[ALL DONE] Total wall time: {(time.time() - t_all)/60.0:.2f} min")

if __name__ == "__main__":
    main()
