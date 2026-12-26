"""Post-verification fix script for PC-015920.
Recomputes exact full-range (including c->0 and c->inf asymptotic limits)
metrics, exact derivative Hill coefficients n_H, exact bisection f_0.99/f_0.01,
dense-grid Delta_AC and EPR_max, exact 5s/6s const_b kappa ratios, and exports
+ full-range-verifies Steep M=10 (N=22) parameters.
Saves submission/PC-015920/verified_metrics.json.
"""
import json
from math import comb
import numpy as np
from scipy.optimize import minimize
from test_eq_exact import analyze_model, build_4state_cycle, build_5state_eq, build_6state_eq
from test_chain_and_mp import build_4state_chain
from clean_analysis_and_export import analyze_eq_exact_pi, build_mwc_sq_exact
from compute_info_flow import multistate_mrna_dist, poisson_mrna_dist, blahut_arimoto


def exact_nH_and_fspan(P_fn, logx_lo, logx_hi, P_min, P_max):
    """Exact derivative n_H = 4 * dP/d(ln x) at P=0.5 (if bracketed) and exact f_0.99/f_0.01 via bisection."""
    def bisect_P(target):
        lo, hi = logx_lo, logx_hi
        assert P_fn(lo) < target < P_fn(hi), f"Target {target} not in [{P_fn(lo)}, {P_fn(hi)}]"
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if P_fn(mid) < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    lx_mid = bisect_P(0.5)
    h = 1e-5
    nH = float(4.0 * (P_fn(lx_mid + h) - P_fn(lx_mid - h)) / (2.0 * h))
    lx_01 = bisect_P(0.01)
    lx_99 = bisect_P(0.99)
    return nH, float(np.exp(lx_99 - lx_01)), float(np.exp(lx_mid))


def eval_ladder_full_range(res, b_max=60.0, E=1e3, compute_I=True):
    """Evaluate an exported 2(M+1)-state bounded-rate ladder across FULL c in (0, inf)
    including exact analytic endpoints c=0 and c=inf!"""
    M = res["M"]
    bino = np.array([comb(M, m) for m in range(M + 1)], dtype=float)
    lwo = np.log(bino) + np.concatenate([[0.0], np.cumsum(res["uo"])])
    lwn = -np.log(E) + np.log(bino) + np.concatenate([[0.0], np.cumsum(res["un"])])
    kf = np.array(res["kf_prom"])
    kb = np.array(res["kb_prom"])
    bo = np.array(res["b_off"])
    bn = np.array(res["b_on"])
    N = 2 * (M + 1)
    on_mask = np.zeros(N, dtype=bool); on_mask[M + 1:] = True
    log_w = np.concatenate([lwo, lwn])
    occ = np.concatenate([np.arange(M + 1, dtype=float), np.arange(M + 1, dtype=float)])

    # Exact endpoints c -> 0 and c -> inf
    Tc_0 = float(1.0 / (kf[0] + kb[0]))
    Tc_inf = float(1.0 / (kf[M] + kb[M]))
    P_min = float(kf[0] / (kf[0] + kb[0]))
    P_max = float(kf[M] / (kf[M] + kb[M]))

    def builder(c):
        Q = np.zeros((N, N))
        for m in range(M + 1):
            Q[m, M + 1 + m] = kf[m]; Q[M + 1 + m, m] = kb[m]
        for m in range(M):
            Q[m, m + 1] = (M - m) * b_max * c; Q[m + 1, m] = (m + 1) * bo[m]
            Q[M + 1 + m, M + 2 + m] = (M - m) * b_max * c; Q[M + 2 + m, M + 1 + m] = (m + 1) * bn[m]
        np.fill_diagonal(Q, -Q.sum(axis=1))
        return Q, log_w, occ, on_mask

    def P_fast(lc):
        m = np.arange(M + 1, dtype=float)
        ao = lwo + m * lc; an = lwn + m * lc
        lzo = np.max(ao) + np.log(np.sum(np.exp(ao - np.max(ao))))
        lzn = np.max(an) + np.log(np.sum(np.exp(an - np.max(an))))
        return float(1.0 / (1.0 + np.exp(lzo - lzn)))

    nH, fspan, c_mid = exact_nH_and_fspan(P_fast, -25.0, 25.0, P_min, P_max)

    # Full-range fast-TF T_C scan from log c = -20 to +20 (plus analytic endpoints!)
    lc_full = np.linspace(-20.0, 20.0, 2000)
    m_idx = np.arange(M + 1, dtype=float)
    def lse_r(A):
        mx = np.max(A, axis=1, keepdims=True)
        return mx[:, 0] + np.log(np.sum(np.exp(A - mx), axis=1))
    lZo = lse_r(lwo[None, :] + lc_full[:, None] * m_idx[None, :])
    lZn = lse_r(lwn[None, :] + lc_full[:, None] * m_idx[None, :])
    lg = np.log(kf) + lwo
    lG = lse_r(lg[None, :] + lc_full[:, None] * m_idx[None, :])
    lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
    Tc_fast = np.exp(lZo + lZn - lG - lZ)
    Tc_min = float(min(Tc_0, Tc_inf, Tc_fast.min()))
    Tc_max = float(max(Tc_0, Tc_inf, Tc_fast.max()))

    # Exact spectral scan covering P_ON in [1.0005*P_min, 0.9995*P_max] (and wide log c)
    lc_spec = np.linspace(np.log(c_mid) - 10.0, np.log(c_mid) + 10.0, 160)
    rows = [analyze_eq_exact_pi(*builder(np.exp(lc)), np.exp(lc)) for lc in lc_spec]
    ti_vals = [r["tau_int"] for r in rows if r["P_on"] * (1 - r["P_on"]) > 1e-10]
    ti_min = float(min([Tc_0, Tc_inf] + ti_vals))
    ti_max = float(max([Tc_0, Tc_inf] + ti_vals))
    dAC = float(max(r["delta_AC"] for r in rows))
    dExp = float(max(r["delta_exp"] for r in rows))
    dBox = float(max(r["delta_box"] for r in rows))
    dOn = float(max(r["dwell_on_dev"] for r in rows))
    dOff = float(max(r["dwell_off_dev"] for r in rows))
    epr = float(max(r["epr"] for r in rows))

    out = dict(
        M=M, N=N, P_min=P_min, P_max=P_max, E_exact=P_max / P_min,
        Tc_0=Tc_0, Tc_inf=Tc_inf, Tc_min=Tc_min, Tc_max=Tc_max,
        flatness=Tc_min / Tc_max, ti_min=ti_min, ti_max=ti_max,
        delta_AC=dAC, delta_exp=dExp, delta_box=dBox,
        dwell_on=dOn, dwell_off=dOff, nH=nH, fspan_01_99=fspan,
        b_off_min=float(bo.min()), b_off_max=float(bo.max()),
        b_on_min=float(bn.min()), b_on_max=float(bn.max()),
        prom_min=float(min(kf.min(), kb.min())), prom_max=float(max(kf.max(), kb.max())),
        EPR_max=epr,
    )
    if compute_I:
        # Use 45 pts mapped across P_ON in [0.0012, 0.9988]
        p_t = np.linspace(0.0012, 0.9988, 45)
        cs = []
        for pt in p_t:
            lo, hi = -25.0, 25.0
            for _ in range(70):
                md = 0.5 * (lo + hi)
                if P_fast(md) < pt: lo = md
                else: hi = md
            cs.append(np.exp(0.5 * (lo + hi)))
        W = np.zeros((len(cs), 211))
        Tcs_ch = np.zeros(len(cs))
        for i, c in enumerate(cs):
            Q, lw, oc, om = builder(c)
            r = analyze_eq_exact_pi(Q, lw, oc, om, c)
            Tcs_ch[i] = r["T_C"]
            W[i, :] = multistate_mrna_dist(Q, om, K=6.0, T_M=20.0, M_max=210)
        I_full, pstar = blahut_arimoto(W)
        out["I_full"] = float(I_full)
        out["V_full"] = float(np.sum(pstar / Tcs_ch))
        # Also compute 80-pt check for M8 if desired
    return out


def optimize_and_export_steep_M10():
    rng = np.random.default_rng(133)
    M, omega_max, E, tau, b_max, nH_target = 10, 10.0, 1e3, 1.37, 60.0, 5.0
    bino = np.array([comb(M, m) for m in range(M + 1)], dtype=float)
    lbino = np.log(bino); log_om = np.log(omega_max); log_E = np.log(E)
    m_idx = np.arange(M + 1, dtype=float)
    lc_grid = np.linspace(-log_om - 6.0, 6.0, 180)
    dlc = lc_grid[1] - lc_grid[0]

    def lse_r(A):
        mx = np.max(A, axis=1, keepdims=True)
        return mx[:, 0] + np.log(np.sum(np.exp(A - mx), axis=1))

    def obj(theta, beta=60.0):
        uo, un, lg = theta[:M], theta[M:2*M], theta[2*M:]
        lwo = lbino + np.concatenate([[0.0], np.cumsum(uo)])
        lwn = -log_E + lbino + np.concatenate([[0.0], np.cumsum(un)])
        pen_E = 200.0 * (un.sum() - uo.sum() - 2.0 * log_E) ** 2
        lZo = lse_r(lwo[None, :] + lc_grid[:, None] * m_idx[None, :])
        lZn = lse_r(lwn[None, :] + lc_grid[:, None] * m_idx[None, :])
        lG = lse_r(lg[None, :] + lc_grid[:, None] * m_idx[None, :])
        lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
        lTc = lZo + lZn - lG - lZ
        # Explicitly include exact endpoints c=0 and c=inf in minimax!
        lTc_all = np.concatenate([[lwo[0] + lwn[0] - lg[0] - np.logaddexp(lwo[0], lwn[0])],
                                  lTc,
                                  [lwo[-1] + lwn[-1] - lg[-1] - np.logaddexp(lwo[-1], lwn[-1])]])
        sm_max = (np.max(beta * lTc_all) + np.log(np.mean(np.exp(beta * (lTc_all - np.max(lTc_all)))))) / beta
        sm_min = -(np.max(-beta * lTc_all) + np.log(np.mean(np.exp(-beta * (lTc_all - np.min(lTc_all)))))) / beta
        Pon = np.exp(lZn - lZ)
        nH_max = float(4.0 * np.max(np.gradient(Pon, dlc)))
        pen_nH = 3.0 * max(0.0, nH_target - nH_max) ** 2
        return float(sm_max - sm_min) + pen_E + pen_nH

    bounds = [(0.0, log_om)] * (2 * M) + [(-25.0, 25.0)] * (M + 1)
    best = (np.inf, None)
    for r in range(20):
        uo0 = np.linspace(0.0, 0.35 * log_om, M) if r % 2 == 0 else rng.uniform(0.0, 0.25 * log_om, M)
        un0 = np.clip((2.0 * log_E + uo0.sum()) / M + rng.normal(0, 0.25, M), 0.0, log_om)
        lg0 = np.linspace(-log_E, log_E * 0.5, M + 1) + rng.normal(0, 1.0, M + 1)
        th0 = np.concatenate([uo0, un0, lg0])
        r1 = minimize(lambda t: obj(t, 25.0), th0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400})
        r2 = minimize(lambda t: obj(t, 80.0), r1.x, method="L-BFGS-B", bounds=bounds, options={"maxiter": 600})
        if abs(r2.x[M:2*M].sum() - r2.x[:M].sum() - 2.0 * log_E) < 2e-2 and r2.fun < best[0]:
            best = (r2.fun, r2.x.copy())

    uo, un, lg = best[1][:M], best[1][M:2*M], best[1][2*M:]
    lwo = lbino + np.concatenate([[0.0], np.cumsum(uo)])
    lwn = -log_E + lbino + np.concatenate([[0.0], np.cumsum(un)])
    lZo = lse_r(lwo[None, :] + lc_grid[:, None] * m_idx[None, :])
    lZn = lse_r(lwn[None, :] + lc_grid[:, None] * m_idx[None, :])
    lG = lse_r(lg[None, :] + lc_grid[:, None] * m_idx[None, :])
    lZ = np.maximum(lZo, lZn) + np.log1p(np.exp(-np.abs(lZo - lZn)))
    lg_s = lg + (np.median(lZo + lZn - lG - lZ) - np.log(tau))
    res = dict(
        M=M, uo=uo.tolist(), un=un.tolist(),
        b_off=(b_max * np.exp(-uo)).tolist(),
        b_on=(b_max * np.exp(-un)).tolist(),
        kf_prom=np.exp(lg_s - lwo).tolist(),
        kb_prom=np.exp(lg_s - lwn).tolist(),
    )
    metrics = eval_ladder_full_range(res, b_max=b_max, E=E, compute_I=True)
    res["metrics"] = metrics
    return res


if __name__ == "__main__":
    out = {}
    # 1. Exact 5s and 6s const_b per-site kappa check
    for name, w, edges in [
        ("5s_const_b", np.array([1 + 1e-3, 1e3, (1 + 1e-3)/1e3, 2 + 1e3, 1e6]), [(0,1),(2,3),(3,4)]),
        ("6s_const_b", np.array([1 + 1e-3, 2 + 1e3 + 1e-3, 1 + 1e3, (1 + 1e-3)/1e3, 1e3 + 2 + 1e-3 + 1e-6, 1e3*(1+1e3)]), [(0,1),(1,2),(3,4),(4,5)]),
    ]:
        kappas = [float(60.0 * w[j] / w[i]) for i, j in edges]
        out[f"{name}_kappas"] = dict(kappas=kappas, ratio=float(max(kappas) / min(kappas)))
        print(f"{name}: kappas={np.round(kappas, 4)}, max/min={max(kappas)/min(kappas):.4e}")

    # 2. Exact analytic Zoller NEQ, EQ, 4s chain, 5s, 6s metrics (dense grid!)
    fg_z = np.logspace(-7, 7, 500)
    rs_neq = [analyze_model(*build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69)) for f in fg_z]
    nH_neq, fsp_neq, _ = exact_nH_and_fspan(
        lambda lf: analyze_model(*build_4state_cycle(np.exp(lf), b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69))["P_on"],
        -15.0, 15.0, 1e-3, 0.999)
    out["zoller_4s_neq"] = dict(
        EPR_max=float(max(r["epr"] for r in rs_neq)),
        delta_AC=float(max(r["delta_AC"] for r in rs_neq)),
        Tc_min=float(min(r["T_C"] for r in rs_neq)),
        Tc_max=float(max(r["T_C"] for r in rs_neq)),
        flatness=float(min(r["T_C"] for r in rs_neq) / max(r["T_C"] for r in rs_neq)),
        nH=nH_neq, fspan_01_99=fsp_neq,
    )
    print("Zoller 4s NEQ exact:", out["zoller_4s_neq"])

    # Poisson capacity on [0, 1] and [1e-3, 0.999] for KT_M = 120 and KT_M = 150
    for kt in [120.0, 150.0]:
        for lo, hi, lbl in [(0.0, 1.0, "[0,1]"), (1e-3, 0.999, "[1e-3,0.999]")]:
            pg = np.linspace(lo, hi, 80)
            W = np.array([poisson_mrna_dist(p, K=kt/20.0, T_M=20.0, M_max=280) for p in pg])
            cap, _ = blahut_arimoto(W)
            out[f"poisson_KT{int(kt)}_{lbl}"] = float(cap)
            print(f"Poisson KT_M={kt:.0f} {lbl}: {cap:.4f} bits")

    # 3. Exact MWC-sq n=6,7,8 analytic n_H, exact bisection fspan, dense Delta_AC!
    mwc_exact = []
    for n in [6, 7, 8]:
        E = 1e3; alpha = E ** (2.0 / n)
        nH_an = float(n * np.tanh(np.log(E) / (2.0 * n)))
        def P_mwc(lc):
            lo = n * np.log1p(np.exp(lc))
            ln = -np.log(E) + n * np.log1p(alpha * np.exp(lc))
            return float(1.0 / (1.0 + np.exp(lo - ln)))
        nH_num, fspan, _ = exact_nH_and_fspan(P_mwc, -20.0, 20.0, 1/1001, 1000/1001)
        builder, info = build_mwc_sq_exact(n, E=E, tau=1.37, b_max=60.0)
        grid = info["ct_mid"] * np.logspace(-5, 5, 250)
        rs = [analyze_eq_exact_pi(*builder(x), x) for x in grid]
        dAC = float(max(r["delta_AC"] for r in rs))
        row = dict(n=n, N=info["N"], M=info["M"], alpha=info["alpha"], b_min=info["b_min"],
                   nH_analytic=nH_an, nH_num=nH_num, fspan_01_99=fspan, delta_AC=dAC)
        mwc_exact.append(row)
        print(f"MWC-sq n={n} (N={info['N']}): nH_an={nH_an:.4f} (num={nH_num:.4f}), fspan={fspan:.3f}, dAC={dAC:.4e}")
    out["mwc_sq_exact_refined"] = mwc_exact

    # 4. Exact full-range re-evaluation of exported M=6,7,8 from final_checks.json
    fc = json.load(open("submission/PC-015920/final_checks.json"))
    for k in ["M6_bounded_eq", "M7_bounded_eq", "M8_bounded_eq"]:
        m = eval_ladder_full_range(fc[k], b_max=60.0, E=1e3, compute_I=True)
        out[f"{k}_fullrange"] = m
        print(f"{k}_fullrange: Tc=[{m['Tc_min']:.3f},{m['Tc_max']:.3f}] (Tc0={m['Tc_0']:.3f}, Tci={m['Tc_inf']:.3f}), "
              f"flat={m['flatness']:.4f}, ti=[{m['ti_min']:.3f},{m['ti_max']:.3f}], dAC={m['delta_AC']:.3e}, "
              f"nH={m['nH']:.3f}, fspan={m['fspan_01_99']:.2f}, I={m['I_full']:.4f} (V={m['V_full']:.4f}), "
              f"prom=[{m['prom_min']:.2e},{m['prom_max']:.2f}]")

    # 5. Export + full-range verify Steep M=10 (N=22) including exact endpoints!
    s10 = optimize_and_export_steep_M10()
    out["steep_M10_exported"] = s10
    m10 = s10["metrics"]
    print(f"Steep M=10 exported: Tc=[{m10['Tc_min']:.3f},{m10['Tc_max']:.3f}] (Tc0={m10['Tc_0']:.3f}, Tci={m10['Tc_inf']:.3f}), "
          f"flat={m10['flatness']:.4f}, ti=[{m10['ti_min']:.3f},{m10['ti_max']:.3f}], dAC={m10['delta_AC']:.3e}, "
          f"nH={m10['nH']:.3f}, fspan={m10['fspan_01_99']:.2f}, I={m10['I_full']:.4f} (V={m10['V_full']:.4f}), "
          f"prom=[{m10['prom_min']:.2e},{m10['prom_max']:.2f}], b_min={min(m10['b_off_min'], m10['b_on_min']):.2f}")

    with open("submission/PC-015920/verified_metrics.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-015920/verified_metrics.json")
