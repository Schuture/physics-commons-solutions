"""Experiment 2: Controlled kink-population scaling of instantaneous damping rates
and early power spectrum excess across N_k = 4 .. 512 per mover (up to 1024 kinks!).

Sub-families (all built on canonical KT(alpha=0.1, phi=pi/2), Gamma=68.02):
  Ia: sharp square-wave kinks of fixed angle amplitude a_w=0.15 (theta_k ~ 17.1 deg)
      at N_k = 8, 16, 32, 64, 128, 256, 512 per mover (k_w = N_k/2).
  Ib: sharp square-wave kinks with fixed total angle^2 budget (a_w = 1.2 / sqrt(N_k))
      at N_k = 16, 32, 64, 128, 256, 512.
  Ic: smooth sinusoidal wiggles sin(k_w * v) at same a_w=0.15 and k_w = 4, 8, 16, 32, 64
      with N_seg = 4 * k_w (and 8 * k_w convergence check!) to separate smooth wiggle damping
      from sharp-kink rounding!
  Id: discretization convergence check on Ia at N_k = 8, 16, 32, 64 with subdiv factor = 1, 2, 4!
"""
import argparse, json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loop_analysis import load_brxn, brxn_rhs, enforce_closure, loop_length, find_loop_intersections, kink_angle_stats, compute_Pn

def kt_unit_and_perp(alpha, phi, v):
    Ap = np.stack([(1-alpha)*np.cos(v)+alpha*np.cos(3*v),
                   (1-alpha)*np.sin(v)+alpha*np.sin(3*v),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(v)], 1)
    Bp = np.stack([np.cos(v), np.sin(v)*np.cos(phi), np.sin(v)*np.sin(phi)], 1)
    App = np.stack([-(1-alpha)*np.sin(v)-3*alpha*np.sin(3*v),
                    (1-alpha)*np.cos(v)+3*alpha*np.cos(3*v),
                    2*math.sqrt(alpha*(1-alpha))*np.cos(v)], 1)
    Bpp = np.stack([-np.sin(v), np.cos(v)*np.cos(phi), np.cos(v)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    # Normal on unit sphere perpendicular to curve tangent
    eA = np.cross(Ap, App); eA /= np.linalg.norm(eA, axis=1, keepdims=True)
    eB = np.cross(Bp, Bpp); eB /= np.linalg.norm(eB, axis=1, keepdims=True)
    return Ap, Bp, eA, eB

def make_kt_wiggle(Nk, a_w, mode="square", subdiv=1, alpha=0.1, phi=math.pi/2, L=2*math.pi):
    """Nk must be even. mode in ('square', 'sin', 'square_Aonly', 'square_Bonly')."""
    N_seg = Nk * subdiv
    v = (np.arange(N_seg) + 0.5) * (2*math.pi / N_seg)
    Ap0, Bp0, eA, eB = kt_unit_and_perp(alpha, phi, v)
    kw = Nk // 2
    if mode.startswith("square"):
        # Piecewise-constant alternating +-1 over each interval of length 2pi/Nk
        block = (np.arange(N_seg) // subdiv)
        sw = np.where(block % 2 == 0, 1.0, -1.0)
    elif mode == "sin":
        sw = np.sin(kw * v)
    else:
        raise ValueError(mode)
    sA = sw if mode != "square_Bonly" else np.zeros_like(sw)
    sB = sw if mode != "square_Aonly" else np.zeros_like(sw)
    Ap = Ap0 + (a_w * sA)[:, None] * eA
    Bp = Bp0 + (a_w * sB)[:, None] * eB
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    da, db = enforce_closure((L / N_seg) * Ap, (L / N_seg) * Bp)
    # Recompute exact perturbation projection vectors after closure
    return da, db, Ap0, Bp0, eA, eB, sA, sB

def measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, a_w, eps_rel=1e-10):
    t0 = time.perf_counter()
    dda, ddb, diag = brxn_rhs(lib, da, db, eps_rel=eps_rel)
    dt = time.perf_counter() - t0
    sa = np.linalg.norm(da, axis=1); sb = np.linalg.norm(db, axis=1)
    A3 = da / sa[:, None]; B3 = db / sb[:, None]
    # dA'/ds = (dda - a3*(a3.dda)) / sa
    dAp_ds = (dda - A3 * np.sum(A3 * dda, axis=1, keepdims=True)) / sa[:, None]
    dBp_ds = (ddb - B3 * np.sum(B3 * ddb, axis=1, keepdims=True)) / sb[:, None]
    # Project perturbation & its rate onto the exact wiggle mode s*e_perp
    amp_A = np.sum(sa * np.sum((A3 - Ap0) * (sA[:, None] * eA), axis=1)) / (np.sum(sa * sA * sA) + 1e-30)
    amp_B = np.sum(sb * np.sum((B3 - Bp0) * (sB[:, None] * eB), axis=1)) / (np.sum(sb * sB * sB) + 1e-30)
    rate_A = -np.sum(sa * np.sum(dAp_ds * (sA[:, None] * eA), axis=1)) / (np.sum(sa * sA * sA) * amp_A + 1e-30)
    rate_B = -np.sum(sb * np.sum(dBp_ds * (sB[:, None] * eB), axis=1)) / (np.sum(sb * sB * sB) * amp_B + 1e-30)
    # Also energy loss rate in units of s and in units of chi: d ln(a_w)/d chi = (d ln a_w / ds) / (Gamma/2)
    G = diag["Gamma"]
    # Energy loss rate of the wiggle-excess Gamma_ex = Gamma - 68.016
    gamma_chi_A = rate_A / (0.5 * G)
    gamma_chi_B = rate_B / (0.5 * G)
    # Also raw -d(sum theta^2)/(2*sum theta^2 * ds) via kink angle evolution
    ka = kink_angle_stats(da, db)
    # Also self-intersection count (only for N <= 256 to keep fast)
    n_isect = -1
    if len(da) <= 256:
        n_isect, _ = find_loop_intersections(lib, da, db, max_out=8)
    return {
        "N_seg": len(da), "a_w": a_w, "amp_A": float(amp_A), "amp_B": float(amp_B),
        "rate_s_A": float(rate_A), "rate_s_B": float(rate_B), "rate_s_avg": float(0.5*(rate_A+rate_B)),
        "rate_chi_A": float(gamma_chi_A), "rate_chi_B": float(gamma_chi_B), "rate_chi_avg": float(0.5*(gamma_chi_A+gamma_chi_B)),
        "Gamma": G, "Gamma_A": diag["Gamma_A"], "Gamma_B": diag["Gamma_B"],
        "Gamma_excess": G - 68.0161, "cl_max": max(diag["cl_A"], diag["cl_B"]),
        "max_act": diag["max_act"], "n_isect": int(n_isect),
        "median_ang_deg": ka["median_deg"], "t_s": dt,
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="all", choices=["all", "Ia", "Ia_big", "Ib", "Ic", "Id", "check_both_vs_one"])
    ap.add_argument("--out", default=".tmp/PC-002468/exp2_damping.json")
    args = ap.parse_args()

    lib = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    rows = []

    if args.part in ("all", "Ia"):
        print("=== Ia: Fixed-amplitude sharp kinks (a_w=0.15, theta_k~17.1 deg) ===")
        for Nk in [8, 16, 32, 64, 128, 256]:
            da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(Nk, 0.15, "square", subdiv=1)
            r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, 0.15)
            r.update({"family": "Ia", "Nk": Nk, "kw": Nk//2, "subdiv": 1})
            rows.append(r)
            print(f"  Ia Nk={Nk:3d} kw={Nk//2:3d}: G={r['Gamma']:8.3f} (ex={r['Gamma_excess']:7.3f}) rate_s={r['rate_s_avg']:7.2f} rate_chi={r['rate_chi_avg']:6.3f} isect={r['n_isect']} t={r['t_s']:.2f}s", flush=True)

    if args.part == "Ia_big":
        print("=== Ia_big: Nk=512 (1024 total physical kinks!) ===")
        da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(512, 0.15, "square", subdiv=1)
        r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, 0.15)
        r.update({"family": "Ia", "Nk": 512, "kw": 256, "subdiv": 1})
        rows.append(r)
        print(f"  Ia Nk=512 kw=256: G={r['Gamma']:8.3f} (ex={r['Gamma_excess']:7.3f}) rate_s={r['rate_s_avg']:7.2f} rate_chi={r['rate_chi_avg']:6.3f} t={r['t_s']:.2f}s", flush=True)

    if args.part in ("all", "Ib"):
        print("=== Ib: Fixed sum(theta^2) budget (a_w=1.2/sqrt(Nk)) ===")
        for Nk in [16, 32, 64, 128, 256]:
            aw = 1.2 / math.sqrt(Nk)
            da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(Nk, aw, "square", subdiv=1)
            r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, aw)
            r.update({"family": "Ib", "Nk": Nk, "kw": Nk//2, "subdiv": 1})
            rows.append(r)
            print(f"  Ib Nk={Nk:3d} aw={aw:.4f}: G={r['Gamma']:8.3f} (ex={r['Gamma_excess']:7.3f}) rate_s={r['rate_s_avg']:7.2f} rate_chi={r['rate_chi_avg']:6.3f} isect={r['n_isect']} t={r['t_s']:.2f}s", flush=True)

    if args.part in ("all", "Ic"):
        print("=== Ic: Smooth sinusoidal wiggles (a_w=0.15) ===")
        for kw, subdiv in [(4, 8), (8, 8), (16, 8), (32, 4), (32, 8)]:
            Nk = 2 * kw
            da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(Nk, 0.15, "sin", subdiv=subdiv)
            r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, 0.15)
            r.update({"family": "Ic_sin", "Nk": Nk, "kw": kw, "subdiv": subdiv})
            rows.append(r)
            print(f"  Ic kw={kw:2d} sub={subdiv} (N={len(da):3d}): G={r['Gamma']:8.3f} (ex={r['Gamma_excess']:7.3f}) rate_s={r['rate_s_avg']:7.2f} rate_chi={r['rate_chi_avg']:6.3f} t={r['t_s']:.2f}s", flush=True)

    if args.part in ("all", "Id"):
        print("=== Id: Discretization convergence of Ia (subdiv=1,2,4 at fixed Nk) ===")
        for Nk, subs in [(8, [1, 2, 4, 8]), (16, [1, 2, 4, 8]), (32, [1, 2, 4]), (64, [1, 2, 4])]:
            for subdiv in subs:
                da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(Nk, 0.15, "square", subdiv=subdiv)
                r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, 0.15)
                r.update({"family": "Id_conv", "Nk": Nk, "kw": Nk//2, "subdiv": subdiv})
                rows.append(r)
                print(f"  Id Nk={Nk:2d} sub={subdiv} (N={len(da):3d}): G={r['Gamma']:8.3f} rate_s={r['rate_s_avg']:7.2f} rate_chi={r['rate_chi_avg']:6.3f} t={r['t_s']:.2f}s", flush=True)

    if args.part == "check_both_vs_one":
        print("=== Check: wiggle on A only vs B only vs both (a_w=0.15, Nk=32,64) ===")
        for Nk in [32, 64]:
            for md in ["square_Aonly", "square_Bonly", "square"]:
                da, db, Ap0, Bp0, eA, eB, sA, sB = make_kt_wiggle(Nk, 0.15, md, subdiv=1)
                r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, 0.15)
                r.update({"family": md, "Nk": Nk, "kw": Nk//2, "subdiv": 1})
                rows.append(r)
                print(f"  {md:14s} Nk={Nk:2d}: G={r['Gamma']:8.3f} rateA={r['rate_s_A']:7.2f} rateB={r['rate_s_B']:7.2f} t={r['t_s']:.2f}s", flush=True)

    with open(args.out, "w") as f:
        json.dump(rows, f, indent=2)
    print(f"Saved {len(rows)} rows to {args.out}")

if __name__ == "__main__":
    main()
