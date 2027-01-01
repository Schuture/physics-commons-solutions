#!/usr/bin/env python3
"""
Revision simulation suite for PC-011271 (Review Round 1):
  - Suite R1: High-N marker convergence for headline global dB=1e-2 (seed 42,
              4 independent batches of N=12,000 -> N_tot=48,000, full 6 ms, --dump_hits)
  - Suite R2: Converged 5-seed MHD phase ensemble (seeds 101, 202, 303, 404 at N=6,000)
  - Suite R3: High-N footprints for global 2e-2, lown 1e-2, and mitigated ne_post=1e21 D
  - Suite R4: Same-field, same-bin conductive bulk-TQ proxy (--bulk_thermal, ZOW, dt=2e-8)

Strictly respects OMP_NUM_THREADS=2. Resume-safe (skips existing *_summary.json).
"""
import os, subprocess, sys, time

BASE = os.path.dirname(os.path.abspath(__file__))
BIN  = os.path.join(BASE, "alpha_tq")
EQ   = os.path.join(BASE, "iter_eq.bin")
OUT  = os.path.join(BASE, "data")
os.makedirs(OUT, exist_ok=True)

ENV = os.environ.copy()
ENV["OMP_NUM_THREADS"] = "2"
ENV["OPENBLAS_NUM_THREADS"] = "1"
ENV["MKL_NUM_THREADS"] = "1"

def run_case(name, args):
    jpath = os.path.join(OUT, f"{name}_summary.json")
    if os.path.exists(jpath):
        print(f"[SKIP] {name} (exists)", flush=True)
        return
    cmd = [BIN] + args + ["--out", os.path.join(OUT, name)]
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        print(f"[FAIL] {name} ({dt:.1f}s): {p.stderr[-400:]}", flush=True)
        sys.exit(1)
    out_lines = [l.strip() for l in p.stdout.splitlines() if l.startswith("[OUT]") or l.startswith("      u_peak")]
    print(f"[DONE] {name:28s} ({dt:5.1f}s) | " + " | ".join(out_lines), flush=True)

def main(groups=None):
    t_all = time.time()
    if groups is None:
        groups = sys.argv[1:] if len(sys.argv) > 1 else ["R4a", "R1", "R2", "R4b", "R3"]

    if "R4a" in groups:
        print("\n=== SUITE R4a: Same-field Bulk Conductive TQ Proxy (seed 42, global 1e-2) ===", flush=True)
        run_case("r_bulk_global_1e-2_s42", [
            "--eq", EQ, "--pusher", "zow", "--bulk_thermal", "--no_coll", "--no_E3d",
            "--topo", "global", "--dB", "1e-2", "--tTQ", "1.5e-3", "--tend", "1.5e-3",
            "--dt", "2e-8", "--N", "12000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])

    if "R1" in groups:
        print("\n=== SUITE R1: High-N Convergence Batches (seed 42, global 1e-2, 4x12,000 = 48,000) ===", flush=True)
        for bi, sd in [(1, 12345), (2, 22345), (3, 32345), (4, 42345)]:
            run_case(f"r_global_1e-2_s42_b{bi}", [
                "--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7",
                "--N", "12000", "--seed", str(sd), "--phase_seed", "42", "--dump_hits"
            ])

    if "R2" in groups:
        print("\n=== SUITE R2: Converged 5-Seed MHD Phase Ensemble (global 1e-2, N=6,000 each) ===", flush=True)
        for ps in [101, 202, 303, 404]:
            run_case(f"r_phase_global_{ps}", [
                "--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
                "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7",
                "--N", "6000", "--seed", "12345", "--phase_seed", str(ps), "--dump_hits"
            ])

    if "R4b" in groups:
        print("\n=== SUITE R4b: Same-field Bulk Conductive Proxy (phase seeds, global 2e-2, lown 1e-2) ===", flush=True)
        for ps in [101, 202, 303, 404]:
            run_case(f"r_bulk_global_1e-2_s{ps}", [
                "--eq", EQ, "--pusher", "zow", "--bulk_thermal", "--no_coll", "--no_E3d",
                "--topo", "global", "--dB", "1e-2", "--tTQ", "1.5e-3", "--tend", "1.5e-3",
                "--dt", "2e-8", "--N", "3000", "--seed", "12345", "--phase_seed", str(ps), "--dump_hits"
            ])
        run_case("r_bulk_global_2e-2_s42", [
            "--eq", EQ, "--pusher", "zow", "--bulk_thermal", "--no_coll", "--no_E3d",
            "--topo", "global", "--dB", "2e-2", "--tTQ", "1.5e-3", "--tend", "1.5e-3",
            "--dt", "2e-8", "--N", "6000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])
        run_case("r_bulk_lown_1e-2_s42", [
            "--eq", EQ, "--pusher", "zow", "--bulk_thermal", "--no_coll", "--no_E3d",
            "--topo", "lown", "--dB", "1e-2", "--tTQ", "1.5e-3", "--tend", "1.5e-3",
            "--dt", "2e-8", "--N", "6000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])

    if "R3" in groups:
        print("\n=== SUITE R3: High-N Footprints (global 2e-2, lown 1e-2, mitigated ne1e21_D) ===", flush=True)
        run_case("r_global_2e-2", [
            "--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "2e-2",
            "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7",
            "--N", "8000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])
        run_case("r_lown_1e-2", [
            "--eq", EQ, "--pusher", "gc", "--topo", "lown", "--dB", "1e-2",
            "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7",
            "--N", "8000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])
        run_case("r_ne1e21_D", [
            "--eq", EQ, "--pusher", "gc", "--topo", "global", "--dB", "1e-2",
            "--tTQ", "1.5e-3", "--tend", "6e-3", "--dt", "2e-7",
            "--ne_post", "1e21", "--Z_imp", "1",
            "--N", "8000", "--seed", "12345", "--phase_seed", "42", "--dump_hits"
        ])

    print(f"\n[REVISION SUITE DONE] Total wall time: {(time.time() - t_all)/60.0:.2f} min", flush=True)

if __name__ == "__main__":
    main()
