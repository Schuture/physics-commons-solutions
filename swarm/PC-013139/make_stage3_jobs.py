"""Generate stratified Stage 3 US+WHAM job lists from Stage 2 saved payloads."""
import argparse
import glob
import json
import os
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
EXC_DIR = os.path.join(os.environ.get("PC_TMP_DIR", os.path.abspath(os.path.join(_DIR, "..", ".tmp", "PC-013139"))), "excitations")


def load_meta(tag):
    path = os.path.join(EXC_DIR, f"{tag}_payloads.npz")
    if not os.path.exists(path):
        return []
    d = np.load(path)
    n_exc = int(d["n_exc"])
    out = []
    for i in range(n_exc):
        m = d[f"meta_{i}"]
        out.append({
            "tag": tag, "idx": i, "eid": int(m[0]),
            "dE_f": float(m[1]), "dE_b": float(m[2]),
            "log_nu_eff": float(m[3]), "lam0_sad": float(m[4]),
            "n_p": int(m[5]), "V_pr": float(m[6]), "delta_max": float(m[7]),
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["prod_N500", "robustness", "prod_N1000"], default="prod_N500")
    ap.add_argument("--out_json", required=True)
    args = ap.parse_args()

    jobs = []
    if args.suite == "prod_N500":
        # Stratified ensemble across T = 0.70, 0.60, 0.50, 0.40, 0.30 (10 exc per T = 50 native barriers!)
        # Choose excitations spanning [low, mid, high] up to ~12 (relevant to E_a scale)
        for T in (0.70, 0.60, 0.50, 0.40, 0.30):
            pool = []
            for sd in (0, 1, 2, 3):
                pool.extend(load_meta(f"N500_T{T:.2f}_s{sd}"))
            # Keep physically accessible barriers (dE_f in [1.0, 13.0]) and stratify by dE_f
            pool = [p for p in pool if 1.0 <= p["dE_f"] <= 13.5]
            pool.sort(key=lambda p: p["dE_f"])
            if not pool:
                continue
            picks_idx = np.linspace(0, len(pool) - 1, min(10, len(pool))).astype(int)
            picks = [pool[k] for k in picks_idx]
            for p in picks:
                # (tag, exc_idx, T_meas, cv_mode, n_win, n_eq, n_prod, sample_every,
                #  R_active, r_cage, k_cage, z_max, k_z, ks_scale, run_bc, run_string, dt)
                jobs.append((p["tag"], p["idx"], T, 1, 22, 900, 3200, 10, 4.0, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))
    elif args.suite == "robustness":
        # Systematic checks on N500_T0.50_s0 e=17 (dE=1.77), e=11 (dE=7.42), and N500_T0.40_s0 (1 low, 1 mid)
        t50 = load_meta("N500_T0.50_s0")
        t40 = load_meta("N500_T0.40_s0")
        t40_s = sorted([p for p in t40 if 2.0 <= p["dE_f"] <= 10.0], key=lambda p: p["dE_f"])
        # 1. r_cage & R_active sensitivity at T=0.50 on e=17 (low) and e=11 (mid)
        for idx in (17, 11):
            for Rc in (0.50, 0.65, 0.85):
                jobs.append(("N500_T0.50_s0", idx, 0.50, 1, 22, 1000, 3500, 10, 4.0, Rc, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))
            for Ra in (3.0, 5.0):
                jobs.append(("N500_T0.50_s0", idx, 0.50, 1, 22, 1000, 3500, 10, Ra, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))
        # 2. No cage wall check at T=0.30 on a T=0.40 excitation
        if t40_s:
            for p in (t40_s[0], t40_s[len(t40_s)//2]):
                jobs.append((p["tag"], p["idx"], 0.30, 1, 24, 1000, 3500, 10, 4.0, 0.0, 0.0, 0.0, 0.0, 1.0, False, False, 0.01))
                jobs.append((p["tag"], p["idx"], 0.30, 1, 24, 1000, 3500, 10, 4.0, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))
        # 3. Fixed parent state T_par=0.50 reheating T_meas scan (0.30, 0.40, 0.50, 0.60) on e=17 and e=11
        for idx in (17, 11):
            for Tm in (0.30, 0.40, 0.60):
                jobs.append(("N500_T0.50_s0", idx, Tm, 1, 22, 1000, 3500, 10, 4.0, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))
        # 4. Bennett-Chandler kappa_BC check (cv=0) across straight excitations at T=0.70, 0.60, 0.50, 0.40, 0.30
        for T in (0.70, 0.60, 0.50, 0.40, 0.30):
            pool = load_meta(f"N500_T{T:.2f}_s0")
            # pick straight low-to-mid barriers
            pool = [p for p in pool if 1.0 <= p["dE_f"] <= 9.0]
            pool.sort(key=lambda p: p["dE_f"])
            for p in pool[:2]:
                jobs.append((p["tag"], p["idx"], T, 0, 20, 1000, 3500, 10, 4.0, 0.65, 50.0, 0.0, 0.0, 1.0, True, False, 0.01))
    elif args.suite == "prod_N1000":
        for T in (0.60, 0.40):
            pool = []
            for sd in (0, 1):
                pool.extend(load_meta(f"N1000_T{T:.2f}_s{sd}"))
            pool = [p for p in pool if 1.5 <= p["dE_f"] <= 12.0]
            pool.sort(key=lambda p: p["dE_f"])
            if not pool:
                continue
            picks_idx = np.linspace(0, len(pool) - 1, min(4, len(pool))).astype(int)
            for k in picks_idx:
                p = pool[k]
                jobs.append((p["tag"], p["idx"], T, 1, 22, 800, 2800, 10, 4.0, 0.65, 50.0, 0.0, 0.0, 1.0, False, False, 0.01))

    with open(args.out_json, "w") as f:
        json.dump(jobs, f)
    print(f"Wrote {len(jobs)} jobs to {args.out_json}")


if __name__ == "__main__":
    main()
