#!/usr/bin/env python3
"""
Compute the actual full-wave 2D periodic dielectric phase-delay feasible map:
For fixed n_max, h/lam0, fractional bandwidth bw = dw/w0, and subwavelength p < lam_min,
sweep target band-center transmission phase phi(w_0) mod 2*pi in [0, 2*pi)
and target excess delay tau_av_ex = tau_av - h (equivalently DBP = tau_av_ex * dw),
optimizing lossless binary 2D grating geometries under |t|^2 >= 0.80 and
|tau - tau_av| <= 0.10 * tau_av.
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
from rcwa2d import precompute_layers, solve_rcwa, sweep_spectrum
from opt_2d import build_layers, arch_dim


def optimize_fixed_delay_phase(arch, h, n_max, pol, bw_frac, target_dbp, target_phi,
                               M_c=7, M_p=12, n_f_c=45, n_f_p=121, n_rand=50, n_local=2, seed=0):
    rng = np.random.default_rng(seed)
    f1, f2 = 1.0 - 0.5 * bw_frac, 1.0 + 0.5 * bw_frac
    p_max = 0.96 / f2
    p_min = max(0.35, 0.55 * p_max)
    ws_c = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f_c)
    ws_p = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f_p)
    ws_v = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 301)
    dim = arch_dim(arch)
    dw = float(ws_c[-1] - ws_c[0])
    target_tau_av = h + target_dbp / dw
    mid_c = n_f_c // 2
    mid_p = n_f_p // 2

    def cost(x, ws, mid_idx, M):
        p, layers = build_layers(x, arch, h, n_max, p_max, p_min)
        pc = precompute_layers(layers, M, pol=pol)
        ts = np.empty(len(ws), dtype=np.complex128)
        for i, w in enumerate(ws):
            _, ts[i] = solve_rcwa(pc, p, M, w, pol=pol)
        T = np.abs(ts)**2
        minT = float(np.min(T))
        t_viol = np.maximum(0.0, 0.805 - T)
        if minT < 0.25:
            return 200.0 + 300.0 * float(np.mean(t_viol**2))
        phi = np.unwrap(np.angle(ts))
        tau = np.gradient(phi, ws, edge_order=2)
        tav = float((phi[-1] - phi[0]) / dw)
        dbp = (tav - h) * dw
        r_viol = np.maximum(0.0, np.abs(tau - tav) / max(tav, 1e-6) - 0.097)
        # Wrapped center phase error in [-pi, pi]
        ph0 = float(phi[mid_idx])
        perr = abs(((ph0 - target_phi + np.pi) % (2.0 * np.pi)) - np.pi)
        # Target DBP error (match within 5% or hit >= target)
        derr = (dbp - target_dbp) / max(1.0, target_dbp)
        return (12.0 * derr**2 + 4.0 * perr**2 +
                120.0 * float(np.mean(t_viol**2)) + 220.0 * float(np.max(t_viol)**2) +
                100.0 * float(np.mean(r_viol**2)) + 220.0 * float(np.max(r_viol)**2))

    # Screen
    cands = []
    for _ in range(n_rand):
        x = rng.normal(0.0, 1.2, dim)
        x[0] = rng.uniform(-1.0, 2.5)
        cands.append((cost(x, ws_c, mid_c, M_c), x))
    cands.sort(key=lambda c: c[0])

    best = {"feasible": False, "err_score": 1e9}
    for k in range(min(n_local, len(cands))):
        res = minimize(lambda z: cost(z, ws_c, mid_c, M_c), cands[k][1], method="Nelder-Mead",
                       options={"maxiter": 300, "xatol": 1e-3, "fatol": 1e-3})
        res = minimize(lambda z: cost(z, ws_p, mid_p, M_p), res.x, method="Nelder-Mead",
                       options={"maxiter": 250, "xatol": 5e-4, "fatol": 5e-4})
        p, layers = build_layers(res.x, arch, h, n_max, p_max, p_min)
        spec = sweep_spectrum(layers, p, M_p + 4, ws_v, pol=pol)
        Tmin = float(np.min(spec["T"]))
        tav = float((spec["phi"][-1] - spec["phi"][0]) / (ws_v[-1] - ws_v[0]))
        rip = float(np.max(np.abs(spec["tau"] - tav)) / tav)
        dbp = float((tav - h) * (ws_v[-1] - ws_v[0]))
        ph0 = float(spec["phi"][len(ws_v) // 2])
        perr = float(abs(((ph0 - target_phi + np.pi) % (2.0 * np.pi)) - np.pi))
        derr = float(abs(dbp - target_dbp) / max(1.0, target_dbp))
        feas = (Tmin >= 0.80) and (rip <= 0.10) and (perr <= 0.15) and (derr <= 0.08)
        es = perr + 3.0 * derr + 10.0 * max(0.0, 0.80 - Tmin) + 10.0 * max(0.0, rip - 0.10)
        if (feas and not best["feasible"]) or (feas == best["feasible"] and es < best["err_score"]):
            best = {
                "feasible": bool(feas), "err_score": float(es),
                "target_dbp": float(target_dbp), "target_phi_rad": float(target_phi),
                "achieved_dbp": dbp, "achieved_phi_rad": float(ph0 % (2.0 * np.pi)),
                "phi_err_rad": perr, "dbp_rel_err": derr,
                "T_min": Tmin, "ripple": rip, "tau_av_ex": tav - h, "p": float(p),
            }
    return best


def main():
    t0 = time.time()
    # Map (DBP, phi_0 mod 2pi) for 2L_asym_2bar (n=3.5, h=0.8, TE, bw=0.20)
    dbp_targets = [2.0, 4.0, 6.0, 8.0]
    phi_targets = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    print("=== 2D Full-Wave Phase-Delay Map (2L_asym_2bar, n=3.5, h=0.8, TE, bw=0.20) ===")
    results = []
    for dbp_t in dbp_targets:
        row_ok = 0
        for j, phi_t in enumerate(phi_targets):
            r = optimize_fixed_delay_phase("2L_asym_2bar", 0.8, 3.5, "TE", 0.20, dbp_t, phi_t,
                                           M_c=6, M_p=10, n_f_c=41, n_f_p=101,
                                           n_rand=40, n_local=2, seed=7000 + int(100 * dbp_t) + j)
            results.append(r)
            if r["feasible"]:
                row_ok += 1
            print(f"  DBP_t={dbp_t:.1f}, phi_t={phi_t/np.pi:.2f}pi -> feas={r['feasible']}, "
                  f"DBP={r['achieved_dbp']:.2f}, phi={r['achieved_phi_rad']/np.pi:.2f}pi (err={r['phi_err_rad']:.3f}), "
                  f"Tmin={r['T_min']:.3f}, rip={r['ripple']:.3f}", flush=True)
        print(f"  ==> DBP_t={dbp_t:.1f}: {row_ok}/{len(phi_targets)} target phases achieved!", flush=True)

    with open("submission/PC-012845/phase_map_2d.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s. Saved submission/PC-012845/phase_map_2d.json")


if __name__ == "__main__":
    main()
