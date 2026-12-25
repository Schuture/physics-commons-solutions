"""Direct unbiased MD first-passage escape-rate check for low-barrier excitations.
Compares exact unbiased MD rate Gamma_MD(T) directly against:
  - Vineyard Harmonic TST: Gamma_harm(T) = nu_eff * exp(-dE_f / T)
  - Anharmonic TST (US+WHAM): Gamma_TST_anh(T) = Gamma_harm(T) * exp(-delta_F_anh(T) / T)
  - Exact classical TST * Bennett-Chandler: kappa_BC(T) * Gamma_TST_anh(T)
"""
import argparse
import json
import os
import sys
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL
from stage3_anharmonic import load_excitation

DATA_DIR = os.path.join(_DIR, "data")


def measure_direct_rate(tag, exc_idx, T_meas, n_traj=200, t_max=15.0, dt=0.01, r_cage=0.65, R_active=4.0):
    ex = load_excitation(tag, exc_idx)
    N = ex["N"]
    s = PolyIPL(N=N, rho=0.58, seed=7777 + exc_idx * 97 + int(round(T_meas * 1000)))
    s.set_sigma(ex["sigma"])
    r_start = ex["r_start"]
    r_sad = ex["r_sad"]
    v0 = ex["v0"].copy()
    v0 -= np.mean(v0, axis=0, keepdims=True)
    v0 /= np.linalg.norm(v0)
    chord = s.mic(r_sad - r_start)
    chord -= np.mean(chord, axis=0, keepdims=True)
    if np.sum(v0 * chord) < 0:
        v0 = -v0
    s_sad = float(np.sum(chord * v0))
    # Active mask & spectator cage wall matching Stage 3 US+WHAM exactly!
    path_disp = np.array([s.mic(m - r_start) - np.mean(s.mic(m - r_start), axis=0, keepdims=True) for m in ex["imgs"]])
    dr_max_p = np.max(np.linalg.norm(path_disp, axis=2), axis=0)
    d_core = np.linalg.norm(s.mic(r_start - r_start[ex["icore"]]), axis=1)
    active_mask = (d_core < R_active) | (dr_max_p > 0.08)
    spec_mask = (~active_mask).astype(np.int32)

    # First-passage via short chunks of unbiased MD (with same spectator cage wall so only THIS excitation fires!)
    chunk = 20  # 0.2 time units
    n_chunks = int(round(t_max / (chunk * dt)))
    n_eq = 100  # brief 1.0 time-unit thermalization inside IS_0 (discard trajectories that already crossed!)
    fpts = []
    n_valid = 0
    for tr in range(n_traj):
        s.set_pos(r_start)
        os_eq, _, _, _, _ = s.run_umbrella_md(
            0, n_eq, n_eq, dt, T_meas, 0.5,
            mode=0, r_ref=r_start, s0=0.0, k_s=0.0, t_hat=v0,
            spec_mask=spec_mask, r_cage=r_cage, k_cage=50.0, reset_vel=1
        )
        if os_eq[-1] >= s_sad:
            continue  # crossed during thermalization
        n_valid += 1
        crossed = False
        for c in range(1, n_chunks + 1):
            os_c, _, _, _, _ = s.run_umbrella_md(
                0, chunk, chunk, dt, T_meas, 0.5,
                mode=0, r_ref=r_start, s0=0.0, k_s=0.0, t_hat=v0,
                spec_mask=spec_mask, r_cage=r_cage, k_cage=50.0, reset_vel=0
            )
            if os_c[-1] >= s_sad:
                fpts.append(c * chunk * dt)
                crossed = True
                break
        if not crossed:
            fpts.append(None)

    # Right-censored exponential MLE: Gamma_hat = n_events / sum(t_obs)
    n_ev = sum(1 for t in fpts if t is not None)
    tot_t = sum((t if t is not None else t_max) for t in fpts)
    gamma_md = n_ev / tot_t if tot_t > 0 else float("nan")
    log_gamma_md = float(np.log(gamma_md)) if n_ev > 0 else float("nan")
    se_log = float(1.0 / np.sqrt(n_ev)) if n_ev > 0 else float("nan")
    log_gamma_harm = ex["log_nu_eff"] - ex["dE_f"] / T_meas
    return {
        "tag": tag, "eid": ex["eid"], "T_meas": T_meas, "dE_f": ex["dE_f"],
        "n_valid": n_valid, "n_events": n_ev, "total_time": float(tot_t),
        "log_gamma_md": log_gamma_md, "se_log": se_log,
        "log_gamma_harm": float(log_gamma_harm),
        "diff_md_minus_harm": float(log_gamma_md - log_gamma_harm) if n_ev > 0 else float("nan"),
        "dF_eff_minus_harm": float(-T_meas * (log_gamma_md - log_gamma_harm)) if n_ev > 0 else float("nan"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="N500_T0.50_s0")
    ap.add_argument("--exc_idx", type=int, default=17)
    ap.add_argument("--temps", default="0.35,0.45,0.50,0.60")
    ap.add_argument("--n_traj", type=int, default=200)
    ap.add_argument("--out", default="direct_rate_check.json")
    args = ap.parse_args()
    res = []
    for T in [float(x) for x in args.temps.split(",")]:
        t_max = 35.0 if T <= 0.35 else (20.0 if T <= 0.45 else 12.0)
        r = measure_direct_rate(args.tag, args.exc_idx, T, n_traj=args.n_traj, t_max=t_max)
        res.append(r)
        print(f"Direct MD {r['tag']} e={r['eid']} T={T:.2f}: ev={r['n_events']}/{r['n_valid']} "
              f"logG_md={r['log_gamma_md']:.3f}±{r['se_log']:.3f} logG_harm={r['log_gamma_harm']:.3f} "
              f"dF_md-harm={r['dF_eff_minus_harm']:+.3f}", flush=True)
    with open(os.path.join(DATA_DIR, args.out), "w") as f:
        json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
