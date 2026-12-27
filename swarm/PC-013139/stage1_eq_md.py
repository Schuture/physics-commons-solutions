"""Stage 1: Swap-MC equilibration, physical NVT MD relaxation times tau_alpha(T),
and fast reheating measurement of E_a(T) and t_0(T) for 3D poly-IPL10.

Saves equilibrated configurations to .tmp/PC-013139/configs/ and compact
summary tables to submission/PC-013139/data/.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import sys
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL

CONFIG_DIR = os.path.join(os.environ.get("PC_TMP_DIR", os.path.abspath(os.path.join(_DIR, "..", ".tmp", "PC-013139"))), "configs")
DATA_DIR = os.path.join(_DIR, "data")


def _equilibrate_one(args):
    N, seed, temps, n_eq_base, n_check = args
    os.makedirs(CONFIG_DIR, exist_ok=True)
    s = PolyIPL(N=N, rho=0.58, seed=seed)
    # Initial high-T melt
    s.swap_mc(1000, T=1.2, p_swap=0.2, adapt_sweeps=400)
    results = []
    # Cool step-by-step down the temperature list (descending)
    for T in sorted(temps, reverse=True):
        n_eq = n_eq_base if T >= 0.45 else int(n_eq_base * 2)
        n_chk = n_check if T >= 0.45 else int(n_check * 2)
        if T <= 0.36:
            n_eq = int(n_eq_base * 3)
            n_chk = int(n_check * 3)
        atr1, asw1 = s.swap_mc(n_eq, T=T, p_swap=0.2, adapt_sweeps=min(400, n_eq // 4))
        pos1 = s.get_pos()
        sig1 = s.get_sigma()
        e1 = s.energy() / N
        s.fire_min(ftol=1e-10, max_steps=15000)
        eis1 = s.energy() / N
        s.set_pos(pos1)
        s.set_sigma(sig1)

        # Second half check (stationarity / aging test)
        atr2, asw2 = s.swap_mc(n_chk, T=T, p_swap=0.2, adapt_sweeps=0)
        pos2 = s.get_pos()
        sig2 = s.get_sigma()
        e2 = s.energy() / N
        p2 = s.virial() / (3.0 * N / 0.58) + 0.58 * T
        s.fire_min(ftol=1e-10, max_steps=15000)
        pos_is = s.get_pos()
        eis2 = s.energy() / N
        s.set_pos(pos2)
        s.set_sigma(sig2)

        tag = f"N{N}_T{T:.2f}_s{seed}"
        np.savez_compressed(
            os.path.join(CONFIG_DIR, f"{tag}.npz"),
            pos=pos2, pos_is=pos_is, sigma=sig2, L=s.L, N=N, T=T, seed=seed,
            e_pot=e2, e_is=eis2, pressure=p2,
            e_pot_half=e1, e_is_half=eis1,
        )
        results.append({
            "N": N, "T": T, "seed": seed,
            "e_pot_1": e1, "e_pot_2": e2, "e_is_1": eis1, "e_is_2": eis2,
            "pressure": p2, "acc_tr": atr2, "acc_sw": asw2,
            "n_eq": n_eq, "n_chk": n_chk,
        })
    return results


def _md_eq_one(args):
    N, T, seed, max_time, dt, tau_T = args
    tag = f"N{N}_T{T:.2f}_s{seed}"
    d = np.load(os.path.join(CONFIG_DIR, f"{tag}.npz"))
    s = PolyIPL(N=N, rho=0.58, seed=seed + 100000 + int(round(T * 1000)))
    s.set_sigma(d["sigma"])
    s.set_pos(d["pos"])
    n_steps = int(round(max_time / dt))
    # Log-spaced sample steps (plus 0)
    raw = np.unique(np.geomspace(1, n_steps, num=160).astype(np.int32))
    sample_steps = np.concatenate(([np.int32(0)], raw))
    t0 = time.time()
    Q, msd, e, Ti = s.run_nvt_md(n_steps, dt, T, tau_T, sample_steps, reset_vel=1, com_every=1000)
    wall = time.time() - t0
    times = sample_steps * dt
    # Estimate tau_alpha where Q crosses 1/e (linear interpolation in log t)
    target = np.e ** (-1)
    tau = np.nan
    idx = np.where(Q <= target)[0]
    if len(idx) > 0:
        i = idx[0]
        if i == 0:
            tau = times[0]
        else:
            f = (Q[i - 1] - target) / max(1e-12, Q[i - 1] - Q[i])
            tau = np.exp(np.log(max(times[i - 1], 1e-12)) + f * (np.log(times[i]) - np.log(max(times[i - 1], 1e-12))))
    return {
        "N": N, "T": T, "seed": seed, "tau": float(tau), "wall": wall,
        "Q_final": float(Q[-1]), "T_mean": float(np.mean(Ti[1:])),
        "e_mean": float(np.mean(e[1:])), "e_std": float(np.std(e[1:])),
        "times": times.tolist(), "Q": Q.tolist(), "msd": msd.tolist(),
    }


def _reheat_one(args):
    N, T_par, T_prime, seed, max_time, dt, tau_T, n_rep = args
    tag = f"N{N}_T{T_par:.2f}_s{seed}"
    d = np.load(os.path.join(CONFIG_DIR, f"{tag}.npz"))
    taus = []
    q_finals = []
    q_tgt = np.e ** (-1)
    q_half = 0.5
    taus_half = []
    max_steps = int(round(max_time / dt))
    check_every = max(10, min(200, max_steps // 500))
    for r in range(n_rep):
        s = PolyIPL(N=N, rho=0.58, seed=seed * 1009 + r * 313 + int(round(T_par * 100)) * 17 + int(round(T_prime * 100)))
        s.set_sigma(d["sigma"])
        s.set_pos(d["pos"])
        st, qf = s.run_md_until_q(max_steps, dt, T_prime, tau_T, q_tgt, check_every)
        taus.append(st * dt if st > 0 else np.nan)
        q_finals.append(qf)
        # Also measure Q=0.5 crossing for robustness check (just like SI Fig. S7 of Ciamarra et al. 2024)
        s.set_pos(d["pos"])
        st2, _ = s.run_md_until_q(max_steps, dt, T_prime, tau_T, q_half, check_every)
        taus_half.append(st2 * dt if st2 > 0 else np.nan)
    return {
        "N": N, "T_par": T_par, "T_prime": T_prime, "seed": seed,
        "taus": [float(x) for x in taus],
        "taus_half": [float(x) for x in taus_half],
        "q_finals": [float(x) for x in q_finals],
    }


def _reheat_fullq_one(args):
    """Run reheating from T_par to T_prime recording full Q(t) averaged over n_rep vel seeds."""
    N, T_par, T_prime, seed, max_time, dt, tau_T, n_rep = args
    tag = f"N{N}_T{T_par:.2f}_s{seed}"
    d = np.load(os.path.join(CONFIG_DIR, f"{tag}.npz"))
    n_steps = int(round(max_time / dt))
    raw = np.unique(np.geomspace(1, n_steps, num=140).astype(np.int32))
    sample_steps = np.concatenate(([np.int32(0)], raw))
    Q_acc = np.zeros(len(sample_steps))
    e_acc = np.zeros(len(sample_steps))
    for r in range(n_rep):
        s = PolyIPL(N=N, rho=0.58, seed=seed * 1009 + r * 313 + int(round(T_par * 100)) * 17 + int(round(T_prime * 100)))
        s.set_sigma(d["sigma"])
        s.set_pos(d["pos"])
        Q, _, e, _ = s.run_nvt_md(n_steps, dt, T_prime, tau_T, sample_steps, reset_vel=1, com_every=1000)
        Q_acc += Q
        e_acc += e
    Q_avg = Q_acc / n_rep
    e_avg = e_acc / n_rep
    times = sample_steps * dt
    def interp_tau(tgt):
        idx = np.where(Q_avg <= tgt)[0]
        if len(idx) == 0:
            return float("nan")
        i = idx[0]
        if i == 0:
            return float(times[0])
        f = (Q_avg[i - 1] - tgt) / max(1e-12, Q_avg[i - 1] - Q_avg[i])
        return float(np.exp(np.log(max(times[i - 1], 1e-12)) + f * (np.log(times[i]) - np.log(max(times[i - 1], 1e-12)))))
    return {
        "N": N, "T_par": T_par, "T_prime": T_prime, "seed": seed,
        "tau_1e": interp_tau(np.e ** (-1)),
        "tau_half": interp_tau(0.5),
        "Q_final": float(Q_avg[-1]),
        "times": times.tolist(),
        "Q": Q_avg.tolist(),
        "e_final": float(e_avg[-1]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["eq", "md", "reheat", "all"], default="all")
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--seeds", type=str, default="0,1,2,3,4,5,6,7")
    ap.add_argument("--temps", type=str, default="0.70,0.65,0.60,0.54,0.50,0.47,0.45,0.40,0.35,0.30")
    ap.add_argument("--n_eq", type=int, default=2000)
    ap.add_argument("--n_check", type=int, default=1500)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--dt", type=float, default=0.01)
    ap.add_argument("--tau_T", type=float, default=0.5)
    ap.add_argument("--md_temps", type=str, default="0.80:15,0.70:30,0.65:60,0.60:150,0.56:400,0.54:800,0.52:1600,0.50:3500")
    ap.add_argument("--reheat_plan", type=str, default="")
    args = ap.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(CONFIG_DIR, exist_ok=True)
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    temps = [float(x) for x in args.temps.split(",") if x.strip()]

    if args.mode in ("eq", "all"):
        print(f"=== Equilibrating N={args.N}, seeds={seeds}, temps={temps} ===", flush=True)
        t0 = time.time()
        jobs = [(args.N, sd, temps, args.n_eq, args.n_check) for sd in seeds]
        all_res = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for r in ex.map(_equilibrate_one, jobs):
                all_res.extend(r)
        out_path = os.path.join(DATA_DIR, f"eq_summary_N{args.N}.json")
        with open(out_path, "w") as f:
            json.dump(all_res, f, indent=2)
        print(f"Equilibration done in {time.time() - t0:.1f}s. Saved {out_path}", flush=True)
        # Print temperature-averaged table
        for T in sorted(temps, reverse=True):
            sub = [r for r in all_res if abs(r["T"] - T) < 1e-6]
            e1 = np.mean([r["e_pot_1"] for r in sub])
            e2 = np.mean([r["e_pot_2"] for r in sub])
            ei1 = np.mean([r["e_is_1"] for r in sub])
            ei2 = np.mean([r["e_is_2"] for r in sub])
            ei_se = np.std([r["e_is_2"] for r in sub], ddof=1) / np.sqrt(len(sub)) if len(sub) > 1 else 0.0
            sw = np.mean([r["acc_sw"] for r in sub])
            p = np.mean([r["pressure"] for r in sub])
            print(f"  T={T:.2f}: e_pot=({e1:.4f}->{e2:.4f}) e_IS=({ei1:.4f}->{ei2:.4f}±{ei_se:.4f}) P={p:.3f} sw={sw:.3f}", flush=True)

    if args.mode in ("md", "all"):
        print(f"=== Equilibrium MD N={args.N} ===", flush=True)
        plan = []
        for item in args.md_temps.split(","):
            if not item.strip():
                continue
            t_s, mt_s = item.split(":")
            plan.append((float(t_s), float(mt_s)))
        # Ensure configs exist for md_temps (some high T like 0.80 may need quick eq)
        jobs = []
        for T, mt in plan:
            for sd in seeds:
                tag = f"N{args.N}_T{T:.2f}_s{sd}"
                if os.path.exists(os.path.join(CONFIG_DIR, f"{tag}.npz")):
                    jobs.append((args.N, T, sd, mt, args.dt, args.tau_T))
        t0 = time.time()
        res = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for r in ex.map(_md_eq_one, jobs):
                res.append(r)
                print(f"  MD N={r['N']} T={r['T']:.2f} s={r['seed']}: tau={r['tau']:.2f} Q_end={r['Q_final']:.3f} <T>={r['T_mean']:.4f} ({r['wall']:.1f}s)", flush=True)
        out_path = os.path.join(DATA_DIR, f"md_eq_N{args.N}.json")
        # Save compact summary + averaged Q(t)
        summary = {}
        for T, mt in plan:
            sub = [r for r in res if abs(r["T"] - T) < 1e-6]
            if not sub:
                continue
            times = np.array(sub[0]["times"])
            Q_avg = np.mean([r["Q"] for r in sub], axis=0)
            msd_avg = np.mean([r["msd"] for r in sub], axis=0)
            tgt = np.e ** (-1)
            idx = np.where(Q_avg <= tgt)[0]
            if len(idx) > 0:
                i = idx[0]
                f = (Q_avg[i - 1] - tgt) / max(1e-12, Q_avg[i - 1] - Q_avg[i]) if i > 0 else 0.0
                tau_avg = float(np.exp(np.log(max(times[i - 1], 1e-12)) + f * (np.log(times[i]) - np.log(max(times[i - 1], 1e-12))))) if i > 0 else float(times[0])
            else:
                tau_avg = float("nan")
            taus_ind = [r["tau"] for r in sub if np.isfinite(r["tau"])]
            summary[f"{T:.2f}"] = {
                "T": T, "tau_from_Qavg": tau_avg,
                "tau_geo_mean": float(np.exp(np.mean(np.log(taus_ind)))) if taus_ind else float("nan"),
                "tau_log_se": float(np.std(np.log(taus_ind), ddof=1) / np.sqrt(len(taus_ind))) if len(taus_ind) > 1 else 0.0,
                "n_seeds": len(sub), "n_relaxed": len(taus_ind),
                "T_mean": float(np.mean([r["T_mean"] for r in sub])),
                "e_mean": float(np.mean([r["e_mean"] for r in sub])),
                "times": times.tolist(), "Q_avg": Q_avg.tolist(), "msd_avg": msd_avg.tolist(),
                "individual_taus": [r["tau"] for r in sub],
            }
            print(f"  => T={T:.2f}: tau(Qavg)={tau_avg:.3f}, n_rel={len(taus_ind)}/{len(sub)}", flush=True)
        with open(out_path, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"MD eq done in {time.time() - t0:.1f}s. Saved {out_path}", flush=True)

    if args.mode == "reheat":
        # plan format: "T_par:T_prime:max_time:n_rep,..."
        print(f"=== Reheating MD N={args.N} ===", flush=True)
        jobs = []
        for item in args.reheat_plan.split(","):
            if not item.strip():
                continue
            tp, tpr, mt, nr = item.split(":")
            for sd in seeds:
                tag = f"N{args.N}_T{float(tp):.2f}_s{sd}"
                if os.path.exists(os.path.join(CONFIG_DIR, f"{tag}.npz")):
                    jobs.append((args.N, float(tp), float(tpr), sd, float(mt), args.dt, args.tau_T, int(nr)))
        t0 = time.time()
        res = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for r in ex.map(_reheat_fullq_one, jobs):
                res.append(r)
                print(f"  Reheat T={r['T_par']:.2f}->{r['T_prime']:.2f} s={r['seed']}: tau_1e={r['tau_1e']:.2f} tau_half={r['tau_half']:.2f} Q_end={r['Q_final']:.3f}", flush=True)
        # Aggregate per (T_par, T_prime)
        keys = sorted(set((r["T_par"], r["T_prime"]) for r in res))
        agg = []
        for tp, tpr in keys:
            sub = [r for r in res if abs(r["T_par"] - tp) < 1e-6 and abs(r["T_prime"] - tpr) < 1e-6]
            times = np.array(sub[0]["times"])
            Q_avg = np.mean([r["Q"] for r in sub], axis=0)
            def interp(tgt):
                idx = np.where(Q_avg <= tgt)[0]
                if len(idx) == 0:
                    return float("nan")
                i = idx[0]
                if i == 0:
                    return float(times[0])
                f = (Q_avg[i - 1] - tgt) / max(1e-12, Q_avg[i - 1] - Q_avg[i])
                return float(np.exp(np.log(max(times[i - 1], 1e-12)) + f * (np.log(times[i]) - np.log(max(times[i - 1], 1e-12)))))
            t1e = [r["tau_1e"] for r in sub if np.isfinite(r["tau_1e"])]
            agg.append({
                "N": args.N, "T_par": tp, "T_prime": tpr,
                "tau_1e_Qavg": interp(np.e ** (-1)),
                "tau_half_Qavg": interp(0.5),
                "tau_1e_geo": float(np.exp(np.mean(np.log(t1e)))) if t1e else float("nan"),
                "tau_1e_log_se": float(np.std(np.log(t1e), ddof=1) / np.sqrt(len(t1e))) if len(t1e) > 1 else 0.0,
                "n_seeds": len(sub), "n_relaxed": len(t1e),
                "Q_final_avg": float(Q_avg[-1]),
                "times": times.tolist(), "Q_avg": Q_avg.tolist(),
            })
        out_path = os.path.join(DATA_DIR, f"reheat_N{args.N}.json")
        with open(out_path, "w") as f:
            json.dump(agg, f, indent=2)
        print(f"Reheat done in {time.time() - t0:.1f}s. Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
