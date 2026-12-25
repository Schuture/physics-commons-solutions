#!/usr/bin/env python3
"""
Optimize 1D stratified lossless dielectric stacks (invariant in x, y)
with 1 <= n(z) <= n_max and total thickness h < lambda_0
for maximum excess delay-bandwidth product (tau_av - h/c) * Delta_omega
under |t|^2 >= 0.80 and |tau - tau_av| <= 0.10 * tau_av.

Uses exact 1D S-matrix (transfer matrix stabilized for evanescent/thick stacks).
"""
import json
import time
import numpy as np
from scipy.optimize import minimize


def tmm_1d_sweep(ds, ns, omegas):
    """
    Exact 1D normal-incidence lossless multilayer S-matrix sweep.
    Units: c = 1, lam0 = 1 => omega = 2*pi*f.
    Time dependence exp(-i*omega*t), forward wave exp(+i*n*omega*z).
    Returns r, t, T, phi, tau.
    """
    n_w = len(omegas)
    s11 = np.zeros(n_w, dtype=np.complex128)
    s12 = np.ones(n_w, dtype=np.complex128)
    s21 = np.ones(n_w, dtype=np.complex128)
    s22 = np.zeros(n_w, dtype=np.complex128)
    for d, n in zip(ds, ns):
        if d <= 0:
            continue
        r0 = (1.0 - n) / (1.0 + n)
        x = np.exp(1j * n * omegas * d)
        x2 = x * x
        den = 1.0 - (r0 * r0) * x2
        l11 = r0 * (1.0 - x2) / den
        l21 = (1.0 - r0 * r0) * x / den
        D = 1.0 / (1.0 - l11 * s22)
        ns11 = s11 + s12 * D * l11 * s21
        ns12 = s12 * D * l21
        ns21 = l21 * D * s21
        ns22 = l11 + l21 * D * s22 * l21
        s11, s12, s21, s22 = ns11, ns12, ns21, ns22
    phi = np.unwrap(np.angle(s21))
    tau = np.gradient(phi, omegas, edge_order=2)
    return s11, s21, np.abs(s21)**2, phi, tau


def find_best_band(ws, T, phi, tau, h, T_min=0.80, rho=0.10):
    ok = T >= T_min
    n = len(ws)
    best = {"dbp_ex": 0.0}
    i = 0
    while i < n:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j < n and ok[j]:
            j += 1
        if j - i >= 5:
            seg_len = j - i
            stride = max(1, seg_len // 150)
            idxs = np.arange(i, j, stride)
            if idxs[-1] != j - 1:
                idxs = np.append(idxs, j - 1)
            for ak in range(len(idxs) - 1):
                a = idxs[ak]
                for bk in range(ak + 1, len(idxs)):
                    b = idxs[bk]
                    seg = tau[a:b + 1]
                    t_hi = float(np.max(seg))
                    t_lo = float(np.min(seg))
                    if t_lo <= 0 or t_hi / t_lo > (1.0 + rho) / (1.0 - rho) * 1.02:
                        break
                    tav = float((phi[b] - phi[a]) / (ws[b] - ws[a]))
                    if tav <= h:
                        continue
                    rip = max(abs(t_hi - tav), abs(t_lo - tav)) / tav
                    if rip <= rho:
                        dbp = (tav - h) * float(ws[b] - ws[a])
                        if dbp > best["dbp_ex"]:
                            best = {
                                "dbp_ex": float(dbp),
                                "w1": float(ws[a]), "w2": float(ws[b]),
                                "dw": float(ws[b] - ws[a]),
                                "wc": float(0.5 * (ws[a] + ws[b])),
                                "dw_over_wc": float((ws[b] - ws[a]) / (0.5 * (ws[a] + ws[b]))),
                                "tau_av": tav, "tau_av_ex": tav - h,
                                "T_min": float(np.min(T[a:b + 1])),
                                "ripple": float(rip),
                                "dphi": float(phi[b] - phi[a]),
                            }
        i = j
    return best


def optimize_1d(n_max, h, binary=True, n_layers=9, bw_frac=0.40, symmetric=True, restarts=20, seed=0):
    """
    Optimize 1D stack of total thickness h on f in [1 - bw_frac/2, 1 + bw_frac/2].
    If binary=True, alternate [n_max, 1, n_max, 1, ...] (or starting with 1); optimize layer thicknesses.
    If binary=False, fixed equal thickness sublayers; optimize n_l in [1, n_max].
    """
    rng = np.random.default_rng(seed)
    f1, f2 = 1.0 - 0.5 * bw_frac, 1.0 + 0.5 * bw_frac
    ws = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 121)
    dw = ws[-1] - ws[0]

    best = {"dbp_ex": -1.0, "score": 1e9}

    def eval_cost(ds, ns, T_t=0.805, r_t=0.098):
        _, _, T, phi, tau = tmm_1d_sweep(ds, ns, ws)
        tav = float((phi[-1] - phi[0]) / dw)
        dbp = (tav - h) * dw
        t_viol = np.maximum(0.0, T_t - T)
        r_viol = np.maximum(0.0, np.abs(tau - tav) / max(tav, 1e-6) - r_t)
        # strict max violations + mean violations
        pen = 80.0 * np.mean(t_viol**2) + 250.0 * float(np.max(t_viol)**2)
        pen += 80.0 * np.mean(r_viol**2) + 250.0 * float(np.max(r_viol)**2)
        return -dbp + pen, dbp, float(np.min(T)), float(np.max(np.abs(tau - tav)) / max(tav, 1e-6))

    for r in range(restarts):
        if binary:
            start_hi = (r % 2 == 0)
            m = (n_layers + 1) // 2 if symmetric else n_layers
            if start_hi:
                ns = np.array([n_max if (i % 2 == 0) else 1.0 for i in range(n_layers)])
            else:
                ns = np.array([1.0 if (i % 2 == 0) else n_max for i in range(n_layers)])

            def unpack(x):
                w = np.exp(np.clip(x, -10.0, 10.0))
                if symmetric:
                    if n_layers % 2 == 1:
                        full = np.concatenate([w[:-1], [w[-1]], w[:-1][::-1]])
                    else:
                        full = np.concatenate([w, w[::-1]])
                else:
                    full = w
                return h * full / np.sum(full)

            # Initialize: quarter-wave or random
            if r < 2:
                # quarter-wave optical thickness heuristic
                d0 = 0.25 / ns[:m]
                x0 = np.log(d0)
            else:
                x0 = rng.normal(0.0, 0.8, m)
            res = minimize(lambda x: eval_cost(unpack(x), ns)[0], x0, method="Nelder-Mead",
                           options={"maxiter": 350, "xatol": 2e-3, "fatol": 2e-3})
            res = minimize(lambda x: eval_cost(unpack(x), ns, 0.801, 0.0995)[0], res.x, method="Nelder-Mead",
                           options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-3})
            ds = unpack(res.x)
            ns_opt = ns
        else:
            m = (n_layers + 1) // 2 if symmetric else n_layers
            ds = np.full(n_layers, h / n_layers)

            def unpack_n(x):
                s = 1.0 / (1.0 + np.exp(-np.clip(x, -12.0, 12.0)))
                nv = 1.0 + (n_max - 1.0) * s
                if symmetric:
                    if n_layers % 2 == 1:
                        return np.concatenate([nv[:-1], [nv[-1]], nv[:-1][::-1]])
                    return np.concatenate([nv, nv[::-1]])
                return nv

            if r == 0:
                # AR-coated high-index slab initial guess!
                prof = np.full(m, 2.5)
                prof[0] = -0.3
                if m > 2:
                    prof[1] = 0.8
                x0 = prof
            elif r == 1:
                # alternating Bragg
                x0 = np.array([2.5 if i % 2 == 0 else -2.5 for i in range(m)])
            else:
                x0 = rng.normal(0.0, 2.0, m)
            res = minimize(lambda x: eval_cost(ds, unpack_n(x))[0], x0, method="L-BFGS-B",
                           options={"maxiter": 80})
            res = minimize(lambda x: eval_cost(ds, unpack_n(x), 0.801, 0.0995)[0], res.x, method="L-BFGS-B",
                           options={"maxiter": 80})
            ns_opt = unpack_n(res.x)

        # Verify on fine grid (1601 pts) and extract best strictly feasible band
        ws_f = np.linspace(ws[0], ws[-1], 1601)
        _, _, Tf, phif, tauf = tmm_1d_sweep(ds, ns_opt, ws_f)
        band = find_best_band(ws_f, Tf, phif, tauf, h, T_min=0.80, rho=0.10)
        if band["dbp_ex"] > best["dbp_ex"]:
            best = dict(band)
            best["ds"] = ds.tolist()
            best["ns"] = ns_opt.tolist()
            best["h_design"] = h
            best["bw_target"] = bw_frac
            best["binary"] = binary
            best["n_max"] = n_max
    return best


def main():
    t0 = time.time()
    results = []
    # Also test AR-coated uniform slab analytic baseline!
    print("=== 1D Stratified Dielectric Stacks (h < lam0) ===")
    for n_max in [2.4, 3.5]:
        for h in [0.5, 0.8, 0.95]:
            tucker = 2.0 * np.pi * h * (n_max - 1.0)
            miller = (np.pi / np.sqrt(3.0)) * h * (n_max**2 - 1.0)
            best_overall = {"dbp_ex": 0.0}
            for bw in [0.15, 0.30, 0.50, 0.70, 0.90]:
                # Binary 5/7/9 layers
                rb = optimize_1d(n_max, h, binary=True, n_layers=7, bw_frac=bw, symmetric=True, restarts=4, seed=10 + int(100 * h + 10 * bw))
                # Continuous 16 layers (GRIN + AR + cavities)
                rc = optimize_1d(n_max, h, binary=False, n_layers=16, bw_frac=bw, symmetric=True, restarts=3, seed=500 + int(100 * h + 10 * bw))
                for label, r in [("bin7", rb), ("cont16", rc)]:
                    r["label"] = label
                    results.append(r)
                    if r["dbp_ex"] > best_overall["dbp_ex"]:
                        best_overall = r
            # Also check asymmetric binary 8 layers at bw=0.40, 0.70
            for bw in [0.40, 0.70]:
                ra = optimize_1d(n_max, h, binary=True, n_layers=8, bw_frac=bw, symmetric=False, restarts=4, seed=900 + int(100 * h + 10 * bw))
                ra["label"] = "bin8_asym"
                results.append(ra)
                if ra["dbp_ex"] > best_overall["dbp_ex"]:
                    best_overall = ra
            b = best_overall
            print(f"  n={n_max}, h/l0={h}: BEST={b['label']} DBP={b['dbp_ex']:.4f} rad "
                  f"(dw/wc={b.get('dw_over_wc',0):.3f}, Tmin={b.get('T_min',0):.4f}, rip={b.get('ripple',0):.4f}) "
                  f"| Tucker={tucker:.3f} ({b['dbp_ex']/tucker*100:.1f}%), Miller={miller:.3f} ({b['dbp_ex']/miller*100:.1f}%)", flush=True)

    # Quick double-check best designs on ultra-fine grid (6401 pts) and exact rescaling to center wc = 2*pi
    verified = []
    for n_max in [2.4, 3.5]:
        for h in [0.5, 0.8, 0.95]:
            cands = [r for r in results if r.get("n_max") == n_max and r.get("h_design") == h]
            best = max(cands, key=lambda r: r["dbp_ex"])
            if best["dbp_ex"] > 0:
                ds = np.array(best["ds"])
                ns = np.array(best["ns"])
                wc = best["wc"]
                scale = wc / (2.0 * np.pi)
                ds_s = ds * scale
                h_s = float(np.sum(ds_s))
                w1_s, w2_s = best["w1"] / scale, best["w2"] / scale
                ws_v = np.linspace(w1_s, w2_s, 6401)
                _, _, Tv, phiv, tauv = tmm_1d_sweep(ds_s, ns, ws_v)
                tav_v = float((phiv[-1] - phiv[0]) / (w2_s - w1_s))
                rip_v = float(np.max(np.abs(tauv - tav_v)) / tav_v)
                dbp_v = float((tav_v - h_s) * (w2_s - w1_s))
                verified.append({
                    "n_max": n_max, "h_orig": h, "h_rescaled": h_s, "label": best["label"],
                    "dbp_ex_6401": dbp_v, "T_min_6401": float(np.min(Tv)), "ripple_6401": rip_v,
                    "dw_over_w0": float((w2_s - w1_s) / (2.0 * np.pi)),
                    "tau_av": tav_v, "tau_av_ex": tav_v - h_s,
                    "tucker_rescaled": float(2.0 * np.pi * h_s * (n_max - 1.0)),
                    "miller_rescaled": float((np.pi / np.sqrt(3.0)) * h_s * (n_max**2 - 1.0)),
                    "ds": ds_s.tolist(), "ns": ns.tolist(),
                })
                print(f"  [VERIFIED 6401] n={n_max}, h_resc={h_s:.4f}: DBP={dbp_v:.4f}, Tmin={np.min(Tv):.4f}, rip={rip_v:.4f}, dw/w0={(w2_s-w1_s)/(2*np.pi):.4f}")

    with open("submission/PC-012845/opt_1d_results.json", "w") as f:
        json.dump({"verified_best": verified, "all_runs": results}, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s. Saved submission/PC-012845/opt_1d_results.json")


if __name__ == "__main__":
    main()
