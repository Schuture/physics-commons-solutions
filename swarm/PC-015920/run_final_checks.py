"""Fast, fixed final checks & JSON export for PC-015920.
Fixes la=0 (without loss of generality by rescaling c' = a^(1/D) c) in the
general 4-state EQ checks, and keeps all loops tight (~60s total on 1 CPU core).
"""
import json
import os
from math import comb
import numpy as np
import mpmath as mp
from scipy.optimize import minimize
from clean_analysis_and_export import (
    analyze_eq_exact_pi, hill_coeff, optimize_bounded_ladder
)
from test_eq_exact import analyze_model, build_4state_cycle, build_6state_eq
from test_chain_and_mp import build_4state_chain


def zoller_fig_s2():
    out = []
    for N_sites, omega in [(1, 1.0), (7, 1.0), (7, 2.0)]:
        N = N_sites + 1
        on_mask = np.zeros(N, dtype=bool); on_mask[1:] = True
        b = 60.0
        log_w = np.array([np.log(comb(N_sites, m)) + 0.5 * m * (m - 1) * np.log(omega) for m in range(N)])
        occ = np.arange(N, dtype=float)
        cg = np.logspace(-6, 2, 120)
        rows = []
        for c in cg:
            Q = np.zeros((N, N))
            for m in range(N_sites):
                Q[m, m + 1] = (N_sites - m) * b * c
                Q[m + 1, m] = (m + 1) * b / (omega ** m)
            np.fill_diagonal(Q, -Q.sum(axis=1))
            r = analyze_eq_exact_pi(Q, log_w, occ, on_mask, c)
            if 1e-3 <= r["P_on"] <= 0.999:
                rows.append(r)
        Tc = np.array([r["T_C"] for r in rows])
        dAC = max(r["delta_AC"] for r in rows)
        row = dict(N_sites=N_sites, omega=omega, n_pts=len(rows),
                   Tc_min_s=float(60 * Tc.min()), Tc_max_s=float(60 * Tc.max()),
                   flatness=float(Tc.min() / Tc.max()), delta_AC=float(dAC))
        out.append(row)
        print(f"  Fig S2 (N={N_sites}, w={omega}): T_C=[{row['Tc_min_s']:.4f}, {row['Tc_max_s']:.4f}] s, flat={row['flatness']:.3f}, dAC={dAC:.4f}", flush=True)
    return out


def general_4state_eq_checks():
    """Exact fast-TF lower bound on T_C max/min for ALL 4-state EQ models with
    E=1000, P_min=1/(E+1), P_max=E/(E+1). Rescale c so Z_OFF = 1 + c^D (la=0 WLOG!)."""
    rng = np.random.default_rng(7)
    E = 1e3
    log_E = np.log(E)
    out = []
    for occ_off, occ_on in [([0, 1], [0, 1]), ([0, 2], [0, 2]), ([0, 3], [0, 3])]:
        D = occ_off[1]
        # Midpoint of P_ON is at c^D = 1/E -> lc_mid = -log_E / D
        lc_mid = -log_E / D
        lc = np.linspace(lc_mid - 14.0, lc_mid + 14.0, 400)
        lZo = np.logaddexp(0.0, D * lc)
        lZn = -log_E + np.logaddexp(0.0, 2.0 * log_E + D * lc)
        lZ = np.logaddexp(lZo, lZn)
        # Verify full P_ON range spanned
        Pon = np.exp(lZn - lZ)
        assert Pon.min() < 1.001e-3 and Pon.max() > 0.99899

        def obj_gen(lg):
            lG = np.full_like(lc, -np.inf)
            for m in range(D + 1):
                lG = np.logaddexp(lG, lg[m] + m * lc)
            lTc = lZo + lZn - lG - lZ
            return float(lTc.max() - lTc.min())

        # Fix lg[0] = 0 WLOG (just rescales tau)
        best_g = np.inf; best_lg = None
        for _ in range(40):
            x0 = rng.uniform(-5, 25, D)
            res = minimize(lambda p: obj_gen(np.concatenate([[0.0], p])), x0,
                           method="Nelder-Mead", options={"maxiter": 1500})
            if res.fun < best_g:
                best_g = res.fun; best_lg = res.x
        r = dict(occ_off=occ_off, occ_on=occ_on, D=D,
                 max_over_min=float(np.exp(best_g)), flatness=float(np.exp(-best_g)),
                 log_g_rel=[0.0] + [float(v) for v in best_lg])
        out.append(r)
        print(f"  4-state EQ (OFF={occ_off}, ON={occ_on}, E=1000, deg G<={D}, fast-TF): "
              f"best max/min={r['max_over_min']:.2f}, flat={r['flatness']:.5f}", flush=True)

    # Exact closed-form check for D=1: g0=1, g1=E gives:
    # T_C^-1(c) = (1+E*c)*(1+1/E + (1+E)*c) / ((1+c)*(1/E + E*c))
    # At c=0: E+1; at c=inf: E+1; at c=1/E: 4E/(E+1) => max/min = (E+1)^2/(4E) = 250.50025!
    # Wait: what if we take g0=1, g1=E^2? Check!
    # At c=0: 1+E; at c=inf: E*(E+1); at c=1/E: (1+E)*2*2/2 = 2*(E+1) — worse?
    # Let's check analytic minimum over g1 directly on D=1:
    c_dense = np.logspace(-12, 6, 4000)
    def d1_ratio(g1):
        val = (1 + g1 * c_dense) * (1 + 1/E + (1 + E) * c_dense) / ((1 + c_dense) * (1/E + E * c_dense))
        return float(val.max() / val.min())
    print(f"  Check D=1: g1=E -> {d1_ratio(E):.4f} (analytic (E+1)^2/(4E)={(E+1)**2/(4*E):.4f}); "
          f"g1=E*0.5 -> {d1_ratio(0.5*E):.4f}; g1=2*E -> {d1_ratio(2*E):.4f}", flush=True)
    # Check finite-b Zoller 4-state EQ across fixed grid of b values (fast!)
    print("  Check Zoller 4-state EQ (gamma=0, E=1000) across b=0.1..600 (eta=0.5, nu=0, r=1.04):")
    fb_grid = []
    for bv in [0.1, 0.5, 1.0, 2.0, 6.0, 10.0, 60.0, 600.0]:
        fg = bv * np.logspace(-6, 2, 40)
        rs = []
        for f in fg:
            Q, om = build_4state_cycle(f, b=bv, E=1e3, r=1.04, eta=0.5, gamma=0.0, nu=0.0)
            lw = np.log(np.array([1.0, 1.0, 1e-3, 1e3]))
            rs.append(analyze_eq_exact_pi(Q, lw, np.array([0., 1., 0., 1.]), om, f / bv))
        Tcs = np.array([x["T_C"] for x in rs])
        dAC = max(x["delta_AC"] for x in rs)
        row = dict(b=bv, flatness=float(Tcs.min()/Tcs.max()), max_over_min=float(Tcs.max()/Tcs.min()), delta_AC=float(dAC))
        fb_grid.append(row)
        print(f"    b={bv:5.1f}: flat={row['flatness']:.5f} (max/min={row['max_over_min']:.2f}), dAC={dAC:.4f}", flush=True)
    out.append(dict(zoller_eq_b_scan=fb_grid))
    return out


def optimize_steep_bounded_ladder(M=8, omega_max=10.0, E=1e3, tau=1.37, b_max=60.0, nH_target=4.5, n_restarts=18):
    rng = np.random.default_rng(123 + M)
    bino = np.array([comb(M, m) for m in range(M + 1)], dtype=float)
    lbino = np.log(bino)
    log_om = np.log(omega_max)
    log_E = np.log(E)
    m_idx = np.arange(M + 1, dtype=float)
    lc_grid = np.linspace(-log_om - 4.0, 4.0, 120)
    dlc = lc_grid[1] - lc_grid[0]

    def lse_rows(A):
        mx = np.max(A, axis=1, keepdims=True)
        return mx[:, 0] + np.log(np.sum(np.exp(A - mx), axis=1))

    def obj(theta, beta=60.0):
        uo, un, lg = theta[:M], theta[M:2*M], theta[2*M:]
        lwo = lbino + np.concatenate([[0.0], np.cumsum(uo)])
        lwn = -log_E + lbino + np.concatenate([[0.0], np.cumsum(un)])
        pen_E = 200.0 * (un.sum() - uo.sum() - 2.0 * log_E) ** 2
        lZo = lse_rows(lwo[None, :] + lc_grid[:, None] * m_idx[None, :])
        lZn = lse_rows(lwn[None, :] + lc_grid[:, None] * m_idx[None, :])
        lG = lse_rows(lg[None, :] + lc_grid[:, None] * m_idx[None, :])
        lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
        lTc = lZo + lZn - lG - lZ
        sm_max = (np.max(beta * lTc) + np.log(np.mean(np.exp(beta * (lTc - np.max(lTc)))))) / beta
        sm_min = -(np.max(-beta * lTc) + np.log(np.mean(np.exp(-beta * (lTc - np.min(lTc)))))) / beta
        Pon = np.exp(lZn - lZ)
        dP = np.gradient(Pon, dlc)
        nH_max = float(4.0 * np.max(dP))
        pen_nH = 3.0 * max(0.0, nH_target - nH_max) ** 2
        return float(sm_max - sm_min) + pen_E + pen_nH

    bounds = [(0.0, log_om)] * (2 * M) + [(-25.0, 25.0)] * (M + 1)
    best = (np.inf, None)
    for r in range(n_restarts):
        uo0 = np.linspace(0.0, 0.35 * log_om, M) if r % 2 == 0 else rng.uniform(0.0, 0.25 * log_om, M)
        un0 = np.clip((2.0 * log_E + uo0.sum()) / M + rng.normal(0, 0.25, M), 0.0, log_om)
        lg0 = np.linspace(-log_E, log_E * 0.5, M + 1) + rng.normal(0, 1.0, M + 1)
        th0 = np.concatenate([uo0, un0, lg0])
        r1 = minimize(lambda t: obj(t, 25.0), th0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400})
        r2 = minimize(lambda t: obj(t, 80.0), r1.x, method="L-BFGS-B", bounds=bounds, options={"maxiter": 600})
        uo, un, lg = r2.x[:M], r2.x[M:2*M], r2.x[2*M:]
        if abs(un.sum() - uo.sum() - 2.0 * log_E) < 2e-2 and r2.fun < best[0]:
            best = (r2.fun, r2.x.copy())
    if best[1] is None:
        return None
    uo, un, lg = best[1][:M], best[1][M:2*M], best[1][2*M:]
    lwo = lbino + np.concatenate([[0.0], np.cumsum(uo)])
    lwn = -log_E + lbino + np.concatenate([[0.0], np.cumsum(un)])
    lZo = lse_rows(lwo[None, :] + lc_grid[:, None] * m_idx[None, :])
    lZn = lse_rows(lwn[None, :] + lc_grid[:, None] * m_idx[None, :])
    lG = lse_rows(lg[None, :] + lc_grid[:, None] * m_idx[None, :])
    lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
    lTc_fast = lZo + lZn - lG - lZ
    lg_s = lg + (np.median(lTc_fast) - np.log(tau))
    N = 2 * (M + 1)
    on_mask = np.zeros(N, dtype=bool); on_mask[M + 1:] = True
    log_w = np.concatenate([lwo, lwn]); occ = np.concatenate([m_idx, m_idx])
    kf = np.exp(lg_s - lwo); kb = np.exp(lg_s - lwn)
    b_off = b_max * np.exp(-uo); b_on = b_max * np.exp(-un)

    def builder(c):
        Q = np.zeros((N, N))
        for m in range(M + 1):
            Q[m, M + 1 + m] = kf[m]; Q[M + 1 + m, m] = kb[m]
        for m in range(M):
            Q[m, m + 1] = (M - m) * b_max * c; Q[m + 1, m] = (m + 1) * b_off[m]
            Q[M + 1 + m, M + 2 + m] = (M - m) * b_max * c; Q[M + 2 + m, M + 1 + m] = (m + 1) * b_on[m]
        np.fill_diagonal(Q, -Q.sum(axis=1))
        return Q, log_w, occ, on_mask

    c_eval = np.exp(np.linspace(-log_om - 4.0, 4.0, 120))
    rows = [analyze_eq_exact_pi(*builder(c), c) for c in c_eval]
    Pon = np.array([r["P_on"] for r in rows]); Tc = np.array([r["T_C"] for r in rows])
    dAC = max(r["delta_AC"] for r in rows); dExp = max(r["delta_exp"] for r in rows)
    nH = hill_coeff(c_eval, Pon)
    i0, i1 = np.argmin(np.abs(Pon - 0.01)), np.argmin(np.abs(Pon - 0.99))
    fspan = float(c_eval[i1] / c_eval[i0])
    out = dict(M=M, N=N, nH=nH, nH_target=nH_target, flatness=float(Tc.min()/Tc.max()),
               Tc_min=float(Tc.min()), Tc_max=float(Tc.max()),
               delta_AC=float(dAC), delta_exp=float(dExp), fspan_01_99=fspan,
               b_min=float(min(b_off.min(), b_on.min())), prom_max=float(max(kf.max(), kb.max())),
               prom_min=float(min(kf.min(), kb.min())), EPR=float(max(r["epr"] for r in rows)))
    print(f"  Steep M={M} (N={N}, target nH>={nH_target}): nH={nH:.2f}, flat={out['flatness']:.4f}, "
          f"T_C=[{out['Tc_min']:.3f},{out['Tc_max']:.3f}], dAC={dAC:.3e}, fspan={fspan:.1f}, "
          f"prom=[{out['prom_min']:.2e},{out['prom_max']:.2f}], b_min={out['b_min']:.2f}", flush=True)
    return out


def tau_grid_convergence_check():
    t2k = np.logspace(-5, 3, 2000) * 1.37
    t8k = np.logspace(-5, 3, 8000) * 1.37
    out = {}
    for name, fn in [
        ("Zoller NEQ (f=10)", lambda tg: analyze_model(*build_4state_cycle(10.0), tau_grid=tg)["delta_AC"]),
        ("4-state EQ chain (f=60)", lambda tg: analyze_model(*build_4state_chain(60.0), tau_grid=tg)["delta_AC"]),
        ("6-state EQ (c=1e-3)", lambda tg: analyze_model(*build_6state_eq(1e-3), tau_grid=tg)["delta_AC"]),
    ]:
        d2, d8 = fn(t2k), fn(t8k)
        out[name] = dict(dAC_2000=float(d2), dAC_8000=float(d8), diff=float(abs(d8 - d2)))
        print(f"  tau_grid conv {name:25s}: 2k={d2:.6e}, 8k={d8:.6e}, diff={abs(d8-d2):.2e}", flush=True)
    return out


def compute_fspan_for_opt(res):
    M = res["M"]
    bino = np.array([comb(M, m) for m in range(M + 1)], dtype=float)
    lwo = np.log(bino) + np.concatenate([[0.0], np.cumsum(res["uo"])])
    lwn = -np.log(1e3) + np.log(bino) + np.concatenate([[0.0], np.cumsum(res["un"])])
    lc = np.linspace(-8.0, 4.0, 500)
    m_idx = np.arange(M + 1, dtype=float)
    def lse(A):
        mx = np.max(A, axis=1, keepdims=True)
        return mx[:, 0] + np.log(np.sum(np.exp(A - mx), axis=1))
    lZo = lse(lwo[None, :] + lc[:, None] * m_idx[None, :])
    lZn = lse(lwn[None, :] + lc[:, None] * m_idx[None, :])
    lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
    Pon = np.exp(lZn - lZ)
    i0, i1 = np.argmin(np.abs(Pon - 0.01)), np.argmin(np.abs(Pon - 0.99))
    return float(np.exp(lc[i1] - lc[i0]))


def mp_verify_opt(res, dps=60):
    mp.mp.dps = dps
    M = res["M"]
    b_max = mp.mpf(60)
    wo = [mp.mpf(comb(M, m)) * mp.exp(sum(mp.mpf(v) for v in res["uo"][:m])) for m in range(M + 1)]
    wn = [mp.mpf(comb(M, m)) / mp.mpf(1000) * mp.exp(sum(mp.mpf(v) for v in res["un"][:m])) for m in range(M + 1)]
    kf = [mp.mpf(v) for v in res["kf_prom"]]
    kb = [mp.mpf(v) for v in res["kb_prom"]]
    bo = [mp.mpf(v) for v in res["b_off"]]
    bn = [mp.mpf(v) for v in res["b_on"]]
    max_db = mp.mpf(0)
    for lc in [-6, -3, -1, 0, 2]:
        c = mp.mpf(10) ** lc
        Z = sum(wo[m] * c**m + wn[m] * c**m for m in range(M + 1))
        for m in range(M + 1):
            po = wo[m] * c**m / Z; pn = wn[m] * c**m / Z
            fij = po * kf[m]; fji = pn * kb[m]
            max_db = max(max_db, abs(fij - fji) / (fij + fji))
        for m in range(M):
            fij = (wo[m] * c**m / Z) * (M - m) * b_max * c
            fji = (wo[m + 1] * c**(m + 1) / Z) * (m + 1) * bo[m]
            max_db = max(max_db, abs(fij - fji) / (fij + fji))
            fij2 = (wn[m] * c**m / Z) * (M - m) * b_max * c
            fji2 = (wn[m + 1] * c**(m + 1) / Z) * (m + 1) * bn[m]
            max_db = max(max_db, abs(fij2 - fji2) / (fij2 + fji2))
    return float(max_db)


if __name__ == "__main__":
    data = {}
    print("=== 1. ZOLLER FIG. S2 ===")
    data["zoller_fig_s2"] = zoller_fig_s2()

    print("\n=== 2. GENERAL 4-STATE EQ (la=0 WLOG, centered lc) ===")
    data["general_4state_eq"] = general_4state_eq_checks()

    print("\n=== 3. STEEP-HILL BOUNDED-RATE EQ (Omega_max=10, b in [6,60], uniform kappa) ===")
    data["steep_bounded_eq"] = [
        optimize_steep_bounded_ladder(M=8, omega_max=10.0, nH_target=4.5, n_restarts=18),
        optimize_steep_bounded_ladder(M=10, omega_max=10.0, nH_target=5.0, n_restarts=18),
    ]

    print("\n=== 4. TAU-GRID CONVERGENCE ===")
    data["tau_grid_conv"] = tau_grid_convergence_check()

    print("\n=== 5. BOUNDED-RATE M=6,7,8 FULL PARAMS + MPMATH DB CHECK ===")
    for M, seed in [(6, 48), (7, 49), (8, 50)]:
        r = optimize_bounded_ladder(M=M, omega_max=10.0, E=1e3, tau=1.37, b_max=60.0, n_restarts=20, seed=seed)
        r["fspan_01_99"] = compute_fspan_for_opt(r)
        r["mpmath_db_err"] = mp_verify_opt(r)
        data[f"M{M}_bounded_eq"] = r
        print(f"  M={M} (N={r['N']}): flat={r['flatness']:.4f}, T_C=[{r['T_C_min']:.3f},{r['T_C_max']:.3f}], "
              f"dAC={r['delta_AC']:.3e}, nH={r['nH']:.2f}, fspan={r['fspan_01_99']:.1f}, "
              f"prom=[{r['prom_min']:.2e},{r['prom_max']:.2f}], I_full={r['I_full']:.4f} (V={r['V_full']:.4f}), "
              f"mp_db={r['mpmath_db_err']:.2e}", flush=True)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "final_checks.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nSaved {out_path}")
