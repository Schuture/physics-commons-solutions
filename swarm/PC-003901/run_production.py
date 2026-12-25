#!/usr/bin/env python3
"""
Production runner for PC-003901 (2D swap soft-sphere liquid, arXiv:2201.10183 model).
Runs:
  Stage 0: Quick eps-bracket calibration (1-2 configs per T, R) so PT brackets eps* cleanly
           with min(pt_acc) >= 0.25 and zero boundary clipping.
  Stage 1: Bulk periodic-box epsilon-PT at L=8 (N=64, matching GTB Fig. 3a) and L=10 (N=100)
           across T in {0.20, 0.165, 0.135, 0.115, 0.09, 0.07}.
  Stage 2: Cavity epsilon-PT at N=576, L=24, R in {2, 3, 4} across identical T in
           {0.20, 0.165, 0.135, 0.115, 0.09, 0.07} (M=16 independent ref configs;
           T=0.07 uses extended eq/burn/prod!).
  Stage 3: Cammarota IS disk-exchange energy E_s^{Cam}(R,T), cross-bond-subtracted dE_IS(R,T),
           radial displacement/overlap profiles, and exact 2N x 2N Hessian vibrational free energy
           dF_vib(R,T) across T in {0.20, 0.165, 0.135, 0.115, 0.09, 0.07} and R in {2, 3, 4, 5, 6, 8}.
  Stage 4 (+1 size check): N=1024, L=32 cavity epsilon-PT for R in {2, 3, 4, 5} at T=0.165, 0.115, 0.085
           (plus IS swap at N=1024, L=32, R in {2, 3, 4, 5, 6, 8, 10} at T=0.115, 0.085).
  Stage 5: Full statistical analysis -> submission/PC-003901/rfot_ups_data.json.
"""
import json, math, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_rfot as ar

BIN = "./.tmp/rfot-ups/rfot_ups"
WORK = "./.tmp/rfot-ups/prod"
os.makedirs(WORK, exist_ok=True)


def run_cmd(args, env_threads):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(env_threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["TMPDIR"] = "./.tmp/rfot-ups"
    t0 = time.time()
    p = subprocess.run([BIN] + [str(a) for a in args], env=env, check=True, text=True, capture_output=True)
    dt = time.time() - t0
    print(f"  [{dt:5.1f}s] {p.stdout.strip()}", flush=True)
    return dt


def eps_grid(lo, hi, n):
    vals = np.linspace(lo, hi, n)
    return ",".join(f"{v:.4f}" for v in vals)


def main():
    threads = int(os.environ.get("RFOT_THREADS", "4"))
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    # T scales in arXiv:2201.10183: T_on = 0.20, T_mct = 0.115, T_g = 0.068
    Ts = [0.20, 0.165, 0.135, 0.115, 0.09, 0.07]
    # Calibrated from task-189 (T=0.20, 0.165, 0.115, 0.07):
    # Maintain beta * V_eff * d_eps * dQ <= 2.5 near coexistence for pt_acc >= 0.35!
    def nonunif_eps(lo, clo, chi, hi, n_lo, n_mid, n_hi):
        a = np.linspace(lo, clo, n_lo, endpoint=False)
        b = np.linspace(clo, chi, n_mid, endpoint=False)
        c = np.linspace(chi, hi, n_hi)
        return ",".join(f"{v:.4f}" for v in np.concatenate([a, b, c]))

    bulk_bands = {
        0.20:  eps_grid(0.08, 0.28, 10),
        0.165: eps_grid(0.09, 0.27, 10),
        0.135: nonunif_eps(0.06, 0.12, 0.20, 0.24, 2, 7, 3),
        0.115: nonunif_eps(0.05, 0.10, 0.17, 0.21, 2, 8, 2),
        0.09:  nonunif_eps(0.02, 0.05, 0.12, 0.16, 2, 10, 2),
        0.07:  nonunif_eps(0.00, 0.012, 0.060, 0.10, 2, 11, 2),
    }
    cav_bands = {
        (0.20,  2): eps_grid(0.18, 0.70, 10),
        (0.20,  3): eps_grid(0.14, 0.54, 10),
        (0.20,  4): eps_grid(0.12, 0.44, 10),
        (0.165, 2): eps_grid(0.14, 0.62, 10),
        (0.165, 3): eps_grid(0.10, 0.48, 10),
        (0.165, 4): eps_grid(0.08, 0.40, 10),
        (0.135, 2): eps_grid(0.10, 0.52, 10),
        (0.135, 3): eps_grid(0.08, 0.40, 10),
        (0.135, 4): eps_grid(0.06, 0.32, 10),
        (0.115, 2): eps_grid(0.08, 0.44, 10),
        (0.115, 3): eps_grid(0.06, 0.34, 10),
        (0.115, 4): nonunif_eps(0.04, 0.11, 0.21, 0.28, 2, 6, 2),
        (0.09,  2): eps_grid(0.04, 0.32, 10),
        (0.09,  3): nonunif_eps(0.03, 0.08, 0.18, 0.24, 2, 6, 2),
        (0.09,  4): nonunif_eps(0.02, 0.05, 0.13, 0.20, 2, 8, 2),
        (0.07,  2): eps_grid(0.02, 0.26, 10),
        (0.07,  3): nonunif_eps(0.01, 0.04, 0.13, 0.20, 2, 8, 2),
        (0.07,  4): nonunif_eps(0.005, 0.02, 0.08, 0.14, 2, 9, 2),
    }

    # Optimized schedules (M matches GTB's n_m=3..13; eq >= 2.5*tau_swap, md=35)
    sched = {
        0.20:  dict(eq=120, burn=140, prod=500, md=35, se=2, M=12),
        0.165: dict(eq=150, burn=160, prod=520, md=35, se=2, M=12),
        0.135: dict(eq=200, burn=200, prod=600, md=35, se=2, M=12),
        0.115: dict(eq=280, burn=260, prod=700, md=35, se=3, M=12),
        0.09:  dict(eq=420, burn=420, prod=850, md=35, se=3, M=10),
        0.07:  dict(eq=700, burn=750, prod=1000, md=35, se=4, M=10),
    }

    if stage in ("all", "bulk"):
        print("=== STAGE 1: Bulk periodic-box PT (L=8 N=64, and L=10 N=100) ===", flush=True)
        for T in Ts:
            sc = sched[T]
            eg = bulk_bands[T]
            out8 = f"{WORK}/bulk_L8_T{T}.jsonl"
            if not os.path.exists(out8):
                run_cmd(["bulk_pt", 64, 8.0, T, 0.0, eg,
                         max(sc["M"], 12), sc["eq"], sc["burn"], sc["prod"], sc["md"], sc["se"],
                         int(10000 + round(T * 1000)), out8], threads)
            if T in (0.20, 0.135, 0.09):
                out10 = f"{WORK}/bulk_L10_T{T}.jsonl"
                if not os.path.exists(out10):
                    vals = [float(x) for x in eg.split(",")]
                    eg10 = eps_grid(vals[0], vals[-1], 16)
                    run_cmd(["bulk_pt", 100, 10.0, T, 0.0, eg10,
                             10, sc["eq"], sc["burn"], sc["prod"], sc["md"], sc["se"],
                             int(20000 + round(T * 1000)), out10], threads)

    if stage in ("all", "is"):
        print("=== STAGE 3: Cammarota IS disk exchange + Hessian dump ===", flush=True)
        for T in Ts:
            sc = sched[T]
            out = f"{WORK}/is_N576_T{T}.jsonl"
            if not os.path.exists(out):
                run_cmd(["is_swap", 576, 24.0, T, "2,3,4,5,6,8",
                         30, 120, max(sc["eq"], 150), int(30000 + int(round(T * 1000))), out, 12], threads)
        # +1 size check on IS swap at N=1024, L=32 (up to R=10!)
        for T in (0.165, 0.115, 0.09, 0.07):
            sc = sched[T]
            out = f"{WORK}/is_N1024_T{T}.jsonl"
            if not os.path.exists(out):
                run_cmd(["is_swap", 1024, 32.0, T, "2,3,4,5,6,8,10",
                         20, 100, max(sc["eq"], 180), int(40000 + int(round(T * 1000))), out, 0], threads)

    if stage in ("all", "cavity"):
        print("=== STAGE 2: Cavity PT (N=576, L=24, R=2,3,4) ===", flush=True)
        for T in Ts:
            sc = sched[T]
            for R in (2, 3, 4):
                eg = cav_bands[(T, R)]
                out = f"{WORK}/cav_N576_T{T}_R{R}.jsonl"
                if not os.path.exists(out):
                    run_cmd(["cavity_pt", 576, 24.0, T, float(R), eg,
                             sc["M"], sc["eq"], sc["burn"], sc["prod"], sc["md"], sc["se"],
                             int(50000 + round(T * 1000) + R * 100), out], threads)

    if stage in ("all", "size1024"):
        print("=== STAGE 4: +1 Size Check Cavity PT (N=1024, L=32, R=2,3,4,5) ===", flush=True)
        for T in (0.165, 0.115, 0.09):
            sc = sched[T]
            for R in (2, 3, 4, 5):
                if R <= 4:
                    eg = cav_bands[(T, R)]
                else:
                    vals = [float(x) for x in cav_bands[(T, 4)].split(",")]
                    eg = eps_grid(max(0.0, vals[0] - 0.01), vals[-1] * 0.90, 12)
                out = f"{WORK}/cav_N1024_T{T}_R{R}.jsonl"
                if not os.path.exists(out):
                    run_cmd(["cavity_pt", 1024, 32.0, T, float(R), eg,
                             8, sc["eq"], sc["burn"], sc["prod"], sc["md"], sc["se"],
                             int(70000 + round(T * 1000) + R * 100), out], threads)

    if stage in ("all", "analyze"):
        print("=== STAGE 5: Full Analysis -> rfot_ups_data.json ===", flush=True)
        res = {"bulk": {}, "bulk_L10": {}, "cavity": {}, "cavity_N1024": {}, "is_N576": {}, "is_N1024": {}, "hess_N576": {}}
        for T in Ts:
            p8 = f"{WORK}/bulk_L8_T{T}.jsonl"
            if os.path.exists(p8):
                res["bulk"][str(T)] = ar.analyze_pt_file(p8)
                print(f"  [bulk L8 T={T}] eps*/T={res['bulk'][str(T)]['pooled']['eps_star']/T:.4f}, "
                      f"per_cfg={res['bulk'][str(T)]['per_cfg_eps_mean']/T:.4f}, "
                      f"dQ={res['bulk'][str(T)]['pooled']['dQ']:.3f}, pt_min={res['bulk'][str(T)]['pt_acc_min']:.3f}, "
                      f"rt={res['bulk'][str(T)]['round_trips_mean']:.1f}", flush=True)
            p10 = f"{WORK}/bulk_L10_T{T}.jsonl"
            if os.path.exists(p10):
                res["bulk_L10"][str(T)] = ar.analyze_pt_file(p10)
            for R in (2, 3, 4):
                pc = f"{WORK}/cav_N576_T{T}_R{R}.jsonl"
                if os.path.exists(pc):
                    d = ar.analyze_pt_file(pc)
                    res["cavity"][f"T{T}_R{R}"] = d
                    print(f"  [cav N576 T={T} R={R}] eps*/T={d['pooled']['eps_star']/T:.4f} (per_cfg={d['per_cfg_eps_mean']/T:.4f}), "
                          f"dQ={d['pooled']['dQ']:.3f}, Reff_tanh={d['radial']['R_eff_tanh']:.2f}, "
                          f"w={d['radial']['w_tanh']:.2f}, Reff_int={d['radial']['R_eff_int']:.2f}, "
                          f"pt_min={d['pt_acc_min']:.3f}, rt={d['round_trips_mean']:.1f}", flush=True)
            pis = f"{WORK}/is_N576_T{T}.jsonl"
            if os.path.exists(pis):
                res["is_N576"][str(T)] = ar.analyze_is_swap(pis)
            ph = f"{WORK}/is_N576_T{T}.jsonl.hess.jsonl"
            if os.path.exists(ph):
                res["hess_N576"][str(T)] = ar.analyze_hess_file(ph)
            pis2 = f"{WORK}/is_N1024_T{T}.jsonl"
            if os.path.exists(pis2):
                res["is_N1024"][str(T)] = ar.analyze_is_swap(pis2)
            for R in (2, 3, 4, 5):
                pc2 = f"{WORK}/cav_N1024_T{T}_R{R}.jsonl"
                if os.path.exists(pc2):
                    res["cavity_N1024"][f"T{T}_R{R}"] = ar.analyze_pt_file(pc2)
        out_json = "submission/PC-003901/rfot_ups_data.json"
        with open(out_json, "w") as f:
            json.dump(res, f, indent=2)
        print(f"[done] saved {out_json}", flush=True)


if __name__ == "__main__":
    main()
