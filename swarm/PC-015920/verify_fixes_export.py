"""Post-verification fix script for PC-015920.
Recomputes exact full-range (including c->0 and c->inf asymptotic limits)
metrics, exact derivative Hill coefficients n_H, exact bisection f_0.99/f_0.01,
dense-grid Delta_AC and EPR_max, exact 5s/6s const_b kappa ratios, and exports
+ full-range-verifies Steep M=10 (N=22) parameters.
Saves verified_metrics.json alongside this script.
"""
import json
import os
from math import comb
import numpy as np
import mpmath as mp
from scipy.optimize import minimize, minimize_scalar
from test_eq_exact import analyze_model, build_4state_cycle, build_5state_eq, build_6state_eq
from test_chain_and_mp import build_4state_chain
from clean_analysis_and_export import analyze_eq_exact_pi, build_mwc_sq_exact
from compute_info_flow import (
    multistate_mrna_dist, poisson_mrna_dist, blahut_arimoto,
    eval_channel_2state, eval_channel_full, eval_channel_exact_pi,
)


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


def mp_tau_int_range_5s_6s(model_n, tau_val, E_val=1000, b_val=60, dps=50):
    """High-precision mpmath evaluation of tau_int(c) for 5-state and 6-state const_b models,
    avoiding float64 eigensolver precision loss when Q has condition number ~1e12 at large c."""
    mp.mp.dps = dps
    E = mp.mpf(E_val); b = mp.mpf(b_val); tau = mp.mpf(str(tau_val))
    tis = []
    for exp_c in np.linspace(-9.0, 5.0, 141):
        c = mp.mpf(10) ** float(exp_c)
        if model_n == 5:
            N = 5
            w = [1 + 1 / E, E, (1 + 1 / E) / E, 2 + E, E ** 2]
            occ = [0, 1, 0, 1, 2]
            on = [0, 0, 1, 1, 1]
            Q = mp.zeros(5, 5)
            g0, g1 = 1 / (tau * E), E / tau
            Q[0, 2] = g0 / w[0]; Q[2, 0] = g0 / w[2]
            Q[1, 3] = g1 / w[1]; Q[3, 1] = g1 / w[3]
            edges = [(0, 1), (2, 3), (3, 4)]
        else:
            N = 6
            w = [1 + 1 / E, 2 + E + 1 / E, 1 + E, (1 + 1 / E) / E, E + 2 + 1 / E + 1 / E ** 2, E * (1 + E)]
            occ = [0, 1, 2, 0, 1, 2]
            on = [0, 0, 0, 1, 1, 1]
            Q = mp.zeros(6, 6)
            g = [1 / (tau * E), (E + 1 / E) / tau, E / tau]
            for m in range(3):
                Q[m, m + 3] = g[m] / w[m]; Q[m + 3, m] = g[m] / w[m + 3]
            edges = [(0, 1), (1, 2), (3, 4), (4, 5)]
        for i, j in edges:
            Q[j, i] = b; Q[i, j] = b * (w[j] / w[i]) * c
        for i in range(N):
            Q[i, i] = -sum(Q[i, j] for j in range(N) if j != i)
        pi = [w[i] * c ** occ[i] for i in range(N)]
        Z = sum(pi); pi = [p / Z for p in pi]
        Pon = sum(pi[i] * on[i] for i in range(N))
        A = -Q.copy()
        rhs = mp.matrix([on[i] - Pon for i in range(N)])
        for j in range(N):
            A[N - 1, j] = pi[j]
        rhs[N - 1] = mp.mpf(0)
        u = mp.lu_solve(A, rhs)
        ti = sum(pi[i] * (on[i] - Pon) * u[i] for i in range(N)) / (Pon * (1 - Pon))
        tis.append(float(ti))
    return float(min(tis)), float(max(tis))


def eval_exact_const_tc_param_set(tau, K=6.0, T_M=20.0, M_max=210):
    """Evaluate all exact constant-T_C models (ideal 2-state, 4s chain, 5s, 6s, 26s n=6, 30s n=7)
    strictly from ONE parameter set specified by tau = T_C (so V = 1/tau identically)."""
    res = {"tau": float(tau), "V": float(1.0 / tau)}
    p_grid = np.linspace(1e-3, 0.999, 80)
    I_2s, V_2s, _, _ = eval_channel_2state(p_grid, np.full_like(p_grid, tau), K, T_M, M_max)
    res["ideal_2state"] = dict(T_C=float(tau), V=float(V_2s), I_full=float(I_2s))

    # 4-state EQ linear chain (exact analytic P_ON = f/(f+b), tau_int = tau + 1/(b+f), n_H = 1, fspan = 9801)
    f_ch_I = 60.0 * np.logspace(-3.0, 3.0, 55)
    I4, V4, P4, _, _ = eval_channel_full(lambda f: build_4state_chain(f, b=60.0, tau=tau), f_ch_I, K, T_M, M_max)
    rs4_1e3 = [analyze_model(*build_4state_chain(f, b=60.0, tau=tau)) for f in 60.0 * np.logspace(-3.0, 3.0, 250)]
    rs4_all = [analyze_model(*build_4state_chain(f, b=60.0, tau=tau)) for f in 60.0 * np.logspace(-6.0, 6.0, 250)]
    res["4s_chain"] = dict(
        N=4, M=2, T_C=float(tau), V=float(V4), I_full=float(I4),
        P_range_I=[float(P4.min()), float(P4.max())],
        tau_int_min=float(tau), tau_int_max=float(tau + 1.0 / 60.0),
        delta_AC_1e3=float(max(r["delta_AC"] for r in rs4_1e3)),
        delta_AC_sup=float(max(r["delta_AC"] for r in rs4_all)),
        delta_exp=float(max(r["delta_exp"] for r in rs4_1e3)),
        delta_box=float(max(r["delta_box"] for r in rs4_1e3)),
        dwell_on=float(max(r["dwell_on_dev"] for r in rs4_1e3)),
        dwell_off=float(max(r["dwell_off_dev"] for r in rs4_1e3)),
        nH_exact=1.0, fspan_01_99_exact=9801.0, b_min=60.0,
        prom_min=float(1.0 / tau), prom_max=float(1.0 / tau),
        EPR_max=float(max(r["epr"] for r in rs4_1e3)),
    )

    # 5-state EQ exact (const_b)
    c5_I = np.logspace(-6.5, 0.5, 55)
    I5, V5, P5, _, _ = eval_channel_full(lambda c: build_5state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b"), c5_I, K, T_M, M_max)
    rs5 = [analyze_model(*build_5state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b")) for c in np.logspace(-9.0, 5.0, 250)]
    ti5_min, ti5_max = mp_tau_int_range_5s_6s(5, tau)
    Q5_s, _ = build_5state_eq(1e-3, b=60.0, E=1e3, tau=tau, mode="const_b")
    p5_rates = [Q5_s[0, 2], Q5_s[2, 0], Q5_s[1, 3], Q5_s[3, 1]]
    E = 1e3
    fspan5 = ((0.99 * (1 + 1 / E) - 1 / E) / 0.01) / ((0.01 * (1 + 1 / E) - 1 / E) / 0.99)
    res["5s_eq_const_b"] = dict(
        N=5, M=2, T_C=float(tau), V=float(V5), I_full=float(I5),
        P_range_I=[float(P5.min()), float(P5.max())],
        tau_int_min=ti5_min, tau_int_max=ti5_max,
        delta_AC=float(max(r["delta_AC"] for r in rs5)),
        delta_exp=float(max(r["delta_exp"] for r in rs5)),
        delta_box=float(max(r["delta_box"] for r in rs5)),
        dwell_on=float(max(r["dwell_on_dev"] for r in rs5)),
        dwell_off=float(max(r["dwell_off_dev"] for r in rs5)),
        nH_exact=float(1.0 - 1.0 / E), fspan_01_99_exact=float(fspan5), b_min=60.0,
        prom_min=float(min(p5_rates)), prom_max=float(max(p5_rates)),
        EPR_max=float(max(r["epr"] for r in rs5)),
    )

    # 6-state EQ exact (const_b)
    c6_I = np.logspace(-6.5, 0.5, 55)
    I6, V6, P6, _, _ = eval_channel_full(lambda c: build_6state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b"), c6_I, K, T_M, M_max)
    rs6 = [analyze_model(*build_6state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b")) for c in np.logspace(-9.0, 5.0, 250)]
    ti6_min, ti6_max = mp_tau_int_range_5s_6s(6, tau)
    Q6_s, _ = build_6state_eq(1e-3, b=60.0, E=1e3, tau=tau, mode="const_b")
    p6_rates = [Q6_s[0, 3], Q6_s[3, 0], Q6_s[1, 4], Q6_s[4, 1], Q6_s[2, 5], Q6_s[5, 2]]
    fspan6 = ((0.99 * (1 + 1 / E) - 1 / E) / (E - 0.99 * (1 + E))) / ((0.01 * (1 + 1 / E) - 1 / E) / (E - 0.01 * (1 + E)))
    res["6s_eq_const_b"] = dict(
        N=6, M=2, T_C=float(tau), V=float(V6), I_full=float(I6),
        P_range_I=[float(P6.min()), float(P6.max())],
        tau_int_min=ti6_min, tau_int_max=ti6_max,
        delta_AC=float(max(r["delta_AC"] for r in rs6)),
        delta_exp=float(max(r["delta_exp"] for r in rs6)),
        delta_box=float(max(r["delta_box"] for r in rs6)),
        dwell_on=float(max(r["dwell_on_dev"] for r in rs6)),
        dwell_off=float(max(r["dwell_off_dev"] for r in rs6)),
        nH_exact=float((E - 1.0) / (E + 1.0)), fspan_01_99_exact=float(fspan6), b_min=60.0,
        prom_min=float(min(p6_rates)), prom_max=float(max(p6_rates)),
        EPR_max=float(max(r["epr"] for r in rs6)),
    )

    # 26-state (n=6) and 30-state (n=7) MWC-squared EQ (const_kappa)
    for n in [6, 7]:
        alpha = E ** (2.0 / n)
        nH_an = float(n * np.tanh(np.log(E) / (2.0 * n)))
        def P_mwc(lc, _n=n, _a=alpha):
            lo = _n * np.log1p(np.exp(lc))
            ln = -np.log(E) + _n * np.log1p(_a * np.exp(lc))
            return float(1.0 / (1.0 + np.exp(lo - ln)))
        _, fspan_m, _ = exact_nH_and_fspan(P_mwc, -20.0, 20.0, 1 / (E + 1), E / (E + 1))
        b_mwc, info_mwc = build_mwc_sq_exact(n, E=E, tau=tau, b_max=60.0)
        c_spec = info_mwc["ct_mid"] * np.logspace(-5.0, 5.0, 250)
        rs_m = [analyze_eq_exact_pi(*b_mwc(x), x) for x in c_spec]
        # Continuous supremum of delta_AC via bounded scalar optimization
        lxs = np.log(c_spec)
        i_pk = int(np.argmax([r["delta_AC"] for r in rs_m]))
        opt_pk = minimize_scalar(
            lambda lx: -analyze_eq_exact_pi(*b_mwc(np.exp(lx)), np.exp(lx))["delta_AC"],
            bounds=(lxs[max(0, i_pk - 2)], lxs[min(len(lxs) - 1, i_pk + 2)]),
            method="bounded",
        )
        r_pk = analyze_eq_exact_pi(*b_mwc(np.exp(opt_pk.x)), np.exp(opt_pk.x))
        c_I = info_mwc["ct_mid"] * np.logspace(-3.5, 3.5, 45)
        I_m, V_m, P_m, _, _ = eval_channel_exact_pi(b_mwc, c_I, K, T_M, M_max)
        # Also extract per-site b_off, b_on, and sequential cooperativity omega ranges
        Q_tmp, _, _, _ = b_mwc(info_mwc["ct_mid"])
        D_m = 2 * n
        b_off_v = np.array([Q_tmp[m + 1, m] / (m + 1) for m in range(D_m)])
        b_on_v = np.array([Q_tmp[D_m + 2 + m, D_m + 1 + m] / (m + 1) for m in range(D_m)])
        om_off = b_off_v[:-1] / b_off_v[1:]
        om_on = b_on_v[:-1] / b_on_v[1:]
        row_m = dict(
            n=n, N=info_mwc["N"], M=info_mwc["M"], alpha=info_mwc["alpha"],
            T_C=float(tau), V=float(V_m), I_full=float(I_m),
            P_range_I=[float(P_m.min()), float(P_m.max())],
            tau_int_min=float(min(r["tau_int"] for r in rs_m)),
            tau_int_max=float(max(r["tau_int"] for r in rs_m)),
            delta_AC=float(max(r["delta_AC"] for r in rs_m)),
            delta_AC_sup=float(r_pk["delta_AC"]),
            delta_exp=float(max(r["delta_exp"] for r in rs_m)),
            delta_box=float(max(r["delta_box"] for r in rs_m)),
            dwell_on=float(max(r["dwell_on_dev"] for r in rs_m)),
            dwell_off=float(max(r["dwell_off_dev"] for r in rs_m)),
            nH_exact=nH_an, fspan_01_99_exact=float(fspan_m),
            b_min=info_mwc["b_min"], b_max=info_mwc["b_max"],
            b_off_range=[float(b_off_v.min()), float(b_off_v.max())],
            b_on_range=[float(b_on_v.min()), float(b_on_v.max())],
            omega_range=[float(min(om_off.min(), om_on.min())), float(max(om_off.max(), om_on.max()))],
            prom_min=info_mwc["prom_min"], prom_max=info_mwc["prom_max"],
            EPR_max=float(max(r["epr"] for r in rs_m)),
        )
        if n == 7:
            # Uniform-P_ON grid convergence check (60 pts on [0.00105, 0.99895])
            p_unif = np.linspace(0.00105, 0.99895, 60)
            lc0 = np.log(info_mwc["ct_mid"])
            def P_mwc_ct(lct):
                Qt, lwt, oct_, omt = b_mwc(np.exp(lct))
                return analyze_eq_exact_pi(Qt, lwt, oct_, omt, np.exp(lct))["P_on"]
            c_unif = []
            for pt in p_unif:
                lo_u, hi_u = lc0 - 15.0, lc0 + 15.0
                for _ in range(70):
                    md_u = 0.5 * (lo_u + hi_u)
                    if P_mwc_ct(md_u) < pt: lo_u = md_u
                    else: hi_u = md_u
                c_unif.append(np.exp(0.5 * (lo_u + hi_u)))
            I_u, V_u, _, _, _ = eval_channel_exact_pi(b_mwc, c_unif, K, T_M, M_max)
            row_m["I_full_uniformP_60"] = float(I_u)
            row_m["V_uniformP_60"] = float(V_u)
        res[f"mwc_sq_n{n}"] = row_m
    return res


if __name__ == "__main__":
    HERE = os.path.dirname(os.path.abspath(__file__))
    out = {}
    # 1. Exact 5s and 6s const_b per-site kappa check
    for name, w, edges in [
        ("5s_const_b", np.array([1 + 1e-3, 1e3, (1 + 1e-3)/1e3, 2 + 1e3, 1e6]), [(0,1),(2,3),(3,4)]),
        ("6s_const_b", np.array([1 + 1e-3, 2 + 1e3 + 1e-3, 1 + 1e3, (1 + 1e-3)/1e3, 1e3 + 2 + 1e-3 + 1e-6, 1e3*(1+1e3)]), [(0,1),(1,2),(3,4),(4,5)]),
    ]:
        kappas = [float(60.0 * w[j] / w[i]) for i, j in edges]
        out[f"{name}_kappas"] = dict(kappas=kappas, ratio=float(max(kappas) / min(kappas)))
        print(f"{name}: kappas={np.round(kappas, 4)}, max/min={max(kappas)/min(kappas):.4e}")

    # 2. Exact analytic Zoller NEQ, EQ, and full Master-equation baseline
    fg_z = np.logspace(-7, 7, 500)
    rs_neq = [analyze_model(*build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69)) for f in fg_z]
    nH_neq, fsp_neq, _ = exact_nH_and_fspan(
        lambda lf: analyze_model(*build_4state_cycle(np.exp(lf), b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69))["P_on"],
        -15.0, 15.0, 1e-3, 0.999)
    f_neq_I = np.logspace(-3.5, 4.5, 55)
    I_neq, V_neq, P_neq, _, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69),
        f_neq_I, K=6.0, T_M=20.0, M_max=210)
    tau_neq = 1.0 / V_neq
    out["zoller_4s_neq"] = dict(
        EPR_max=float(max(r["epr"] for r in rs_neq)),
        delta_AC=float(max(r["delta_AC"] for r in rs_neq)),
        Tc_min=float(min(r["T_C"] for r in rs_neq)),
        Tc_max=float(max(r["T_C"] for r in rs_neq)),
        flatness=float(min(r["T_C"] for r in rs_neq) / max(r["T_C"] for r in rs_neq)),
        nH=nH_neq, fspan_01_99=fsp_neq,
        I_full=float(I_neq), V_full=float(V_neq), tau_Vneq=float(tau_neq),
    )
    print("Zoller 4s NEQ exact:", out["zoller_4s_neq"])

    # Zoller 4-state EQ exact (r=1.04 and matched-V* r_match)
    rs_zeq = [analyze_model(*build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.5, gamma=0.0, nu=0.0)) for f in fg_z]
    f_eq4_I = np.logspace(-4.5, 4.5, 55)
    I_eq4, V_eq4, _, _, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.5, gamma=0.0, nu=0.0),
        f_eq4_I, K=6.0, T_M=20.0, M_max=210)
    r_match = 1.04 * (V_neq / V_eq4)
    I_eq4m, V_eq4m, _, _, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=r_match, eta=0.5, gamma=0.0, nu=0.0),
        f_eq4_I * (r_match / 1.04), K=6.0, T_M=20.0, M_max=210)
    rs_zeqm = [analyze_model(*build_4state_cycle(f, b=60.0, E=1e3, r=r_match, eta=0.5, gamma=0.0, nu=0.0)) for f in fg_z]
    E = 1e3
    fspan_zeq = ((0.99 * (1 + 1 / E) - 1 / E) / (E - 0.99 * (1 + E))) / ((0.01 * (1 + 1 / E) - 1 / E) / (E - 0.01 * (1 + E)))
    out["zoller_4s_eq"] = dict(
        r_base=1.04, I_full=float(I_eq4), V_full=float(V_eq4),
        Tc_min=float(min(r["T_C"] for r in rs_zeq)), Tc_max=float(max(r["T_C"] for r in rs_zeq)),
        ti_min=float(min(r["tau_int"] for r in rs_zeq)), ti_max=float(max(r["tau_int"] for r in rs_zeq)),
        flatness=float(min(r["T_C"] for r in rs_zeq) / max(r["T_C"] for r in rs_zeq)),
        delta_AC=float(max(r["delta_AC"] for r in rs_zeq)),
        dwell_on=float(max(r["dwell_on_dev"] for r in rs_zeq)), dwell_off=float(max(r["dwell_off_dev"] for r in rs_zeq)),
        EPR_max=float(max(r["epr"] for r in rs_zeq)),
        nH_exact=float((E - 1.0) / (E + 1.0)), fspan_01_99_exact=float(fspan_zeq),
        r_matched_V=float(r_match), I_full_matched_V=float(I_eq4m), V_full_matched_V=float(V_eq4m),
        Tc_min_matched_V=float(min(r["T_C"] for r in rs_zeqm)), Tc_max_matched_V=float(max(r["T_C"] for r in rs_zeqm)),
        ti_min_matched_V=float(min(r["tau_int"] for r in rs_zeqm)), ti_max_matched_V=float(max(r["tau_int"] for r in rs_zeqm)),
        flatness_matched_V=float(min(r["T_C"] for r in rs_zeqm) / max(r["T_C"] for r in rs_zeqm)),
        delta_AC_matched_V=float(max(r["delta_AC"] for r in rs_zeqm)),
        dwell_on_matched_V=float(max(r["dwell_on_dev"] for r in rs_zeqm)), dwell_off_matched_V=float(max(r["dwell_off_dev"] for r in rs_zeqm)),
        EPR_max_matched_V=float(max(r["epr"] for r in rs_zeqm)),
    )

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

    # 4. Exact single-parameter-set consistent suites at tau=1.37 min and tau=1/V_NEQ=1.254 min
    print("\nComputing self-consistent constant-T_C suite at tau=1.37 min...")
    out["exact_const_Tc_tau137"] = eval_exact_const_tc_param_set(1.37, K=6.0, T_M=20.0, M_max=210)
    print("Computing self-consistent constant-T_C suite at tau=1/V_NEQ...")
    out["exact_const_Tc_tau_Vneq"] = eval_exact_const_tc_param_set(tau_neq, K=6.0, T_M=20.0, M_max=210)

    # 5. Exact full-range re-evaluation of exported M=6,7,8 from final_checks.json
    fc = json.load(open(os.path.join(HERE, "final_checks.json")))
    for k in ["M6_bounded_eq", "M7_bounded_eq", "M8_bounded_eq"]:
        m = eval_ladder_full_range(fc[k], b_max=60.0, E=1e3, compute_I=True)
        out[f"{k}_fullrange"] = m
        print(f"{k}_fullrange: Tc=[{m['Tc_min']:.3f},{m['Tc_max']:.3f}] (Tc0={m['Tc_0']:.3f}, Tci={m['Tc_inf']:.3f}), "
              f"flat={m['flatness']:.4f}, ti=[{m['ti_min']:.3f},{m['ti_max']:.3f}], dAC={m['delta_AC']:.3e}, "
              f"nH={m['nH']:.3f}, fspan={m['fspan_01_99']:.2f}, I={m['I_full']:.4f} (V={m['V_full']:.4f}), "
              f"prom=[{m['prom_min']:.2e},{m['prom_max']:.2f}]")

    # 6. Export + full-range verify Steep M=10 (N=22) including exact endpoints!
    s10 = optimize_and_export_steep_M10()
    out["steep_M10_exported"] = s10
    m10 = s10["metrics"]
    print(f"Steep M=10 exported: Tc=[{m10['Tc_min']:.3f},{m10['Tc_max']:.3f}] (Tc0={m10['Tc_0']:.3f}, Tci={m10['Tc_inf']:.3f}), "
          f"flat={m10['flatness']:.4f}, ti=[{m10['ti_min']:.3f},{m10['ti_max']:.3f}], dAC={m10['delta_AC']:.3e}, "
          f"nH={m10['nH']:.3f}, fspan={m10['fspan_01_99']:.2f}, I={m10['I_full']:.4f} (V={m10['V_full']:.4f}), "
          f"prom=[{m10['prom_min']:.2e},{m10['prom_max']:.2f}], b_min={min(m10['b_off_min'], m10['b_on_min']):.2f}")

    out_path = os.path.join(HERE, "verified_metrics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")
