"""Exact information flow (channel capacity I(P_ON; M) in bits) vs switching speed
V = <1/T_C> for:
  - Poisson limit (V -> inf)
  - Ideal constant-T_C two-state telegraph model
  - Zoller et al. (PNAS 2026) 4-state NEQ cycle (best-fit: r=1.04, eta=0.48, gamma=-6.32, nu=-1.69)
  - Zoller et al. (PNAS 2026) 4-state EQ cycle (gamma=0, eta=0.5, matched V*)
  - 4-state EQ linear chain (exact T_C === tau, EPR = 0)
  - 5-state EQ exact model (P_min=1/(E+1), P_max=1, T_C === tau, EPR = 0)
  - 6-state EQ exact model (P_min=1/(E+1), P_max=E/(E+1), T_C === tau, EPR = 0)
  - 30-state (n=7) MWC-squared EQ exact model (const_kappa: uniform binding, 1/b in [1,7.15] s, EPR = 0)

Uses exact steady-state birth-death Master equation (NOT approximation!):
  d/dt P_s(m) = sum_s' Q_{s',s} P_{s'}(m) + K I(s in ON) [P_s(m-1) - P_s(m)]
                + gamma_m [(m+1) P_s(m+1) - m P_s(m)]
with K = 6 mRNA/min, T_M = 1/gamma_m = 20 min (mean max mRNA = K*T_M = 120).
Cross-checks full N-state promoter+mRNA solver vs 2-state telegraph solver (truncation M_max = 200 vs 240)!
"""
import numpy as np
from scipy import sparse
from scipy.sparse import linalg as spla
from scipy.special import gammaln
from test_eq_exact import analyze_model, build_4state_cycle, build_5state_eq, build_6state_eq
from test_chain_and_mp import build_4state_chain


def telegraph_mrna_dist(k_on, k_off, K=6.0, T_M=20.0, M_max=220):
    """Exact steady-state mRNA distribution p(m) for 2-state telegraph model via
    block-tridiagonal linear solve (guarantees machine-precision normalization & positivity)."""
    g = 1.0 / T_M
    # States ordered as (0,0), (1,0), (0,1), (1,1), ..., (0,M_max), (1,M_max)
    # Build sparse matrix A p = 0, replace last row with normalization = 1
    n = 2 * (M_max + 1)
    rows, cols, vals = [], [], []
    for m in range(M_max + 1):
        i0, i1 = 2 * m, 2 * m + 1
        # outflow
        d0 = k_on + m * g
        d1 = k_off + m * g + (K if m < M_max else 0.0)
        rows += [i0, i1]; cols += [i0, i1]; vals += [-d0, -d1]
        # switching
        rows += [i0, i1]; cols += [i1, i0]; vals += [k_off, k_on]
        # birth (from m-1 -> m in state 1)
        if m > 0:
            rows.append(i1); cols.append(2 * (m - 1) + 1); vals.append(K)
        # death (from m+1 -> m in both states)
        if m < M_max:
            rows += [i0, i1]; cols += [2 * (m + 1), 2 * (m + 1) + 1]; vals += [(m + 1) * g, (m + 1) * g]
    A = sparse.lil_matrix((n, n))
    for r, c, v in zip(rows, cols, vals):
        A[r, c] += v
    # Replace row 0 with sum = 1
    A[0, :] = 1.0
    rhs = np.zeros(n)
    rhs[0] = 1.0
    p = spla.spsolve(A.tocsc(), rhs)
    p = np.maximum(p, 0.0)
    pm = p[0::2] + p[1::2]
    pm /= pm.sum()
    return pm


def multistate_mrna_dist(Q, on_mask, K=6.0, T_M=20.0, M_max=220):
    """Exact steady-state mRNA distribution p(m) for arbitrary N-state promoter Q."""
    N = Q.shape[0]
    g = 1.0 / T_M
    n = N * (M_max + 1)
    # Build block tridiagonal using kron: faster!
    # Block m: Q^T - m*g*I - K*diag(on_mask)*(m<M_max)
    # Lower block (from m-1 to m): K*diag(on_mask)
    # Upper block (from m+1 to m): (m+1)*g*I
    QT = sparse.csr_matrix(Q.T)
    I_N = sparse.eye(N, format="csr")
    D_on = sparse.diags(on_mask.astype(float), format="csr")
    I_M = sparse.eye(M_max + 1, format="csr")
    m_diag = sparse.diags(np.arange(M_max + 1, dtype=float), format="csr")
    birth_mask = np.ones(M_max + 1)
    birth_mask[-1] = 0.0
    D_bmask = sparse.diags(birth_mask, format="csr")
    sub = sparse.diags(np.ones(M_max), offsets=-1, format="csr")
    sup = sparse.diags(np.arange(1, M_max + 1, dtype=float), offsets=1, format="csr")

    A = (sparse.kron(I_M, QT)
         - g * sparse.kron(m_diag, I_N)
         - K * sparse.kron(D_bmask, D_on)
         + K * sparse.kron(sub, D_on)
         + g * sparse.kron(sup, I_N)).tolil()
    A[0, :] = 1.0
    rhs = np.zeros(n)
    rhs[0] = 1.0
    p = spla.spsolve(A.tocsc(), rhs)
    p = np.maximum(p, 0.0)
    pm = p.reshape(M_max + 1, N).sum(axis=1)
    pm /= pm.sum()
    return pm


def poisson_mrna_dist(P_on, K=6.0, T_M=20.0, M_max=220):
    lam = K * T_M * P_on
    ms = np.arange(M_max + 1, dtype=float)
    if lam == 0:
        pm = np.zeros(M_max + 1); pm[0] = 1.0; return pm
    logp = ms * np.log(lam) - lam - gammaln(ms + 1.0)
    pm = np.exp(logp)
    pm /= pm.sum()
    return pm


def blahut_arimoto(W, max_iter=3000, tol=1e-10):
    """W[i, j] = p(output=j | input=i). Returns capacity (bits), optimal p*(i)."""
    n_x, n_y = W.shape
    p = np.full(n_x, 1.0 / n_x)
    eps = 1e-300
    logW = np.where(W > 0, np.log(np.maximum(W, eps)), -1e30)
    C_prev = -1.0
    for it in range(max_iter):
        q = p @ W  # p(y)
        q_safe = np.maximum(q, eps)
        # D_i = sum_j W[i,j] * (log W[i,j] - log q[j])
        D = np.sum(W * (logW - np.log(q_safe)[None, :]), axis=1)
        I_lb = float(np.sum(p * D) / np.log(2.0))
        I_ub = float(np.max(D) / np.log(2.0))
        if I_ub - I_lb < tol:
            return I_ub, p
        D_shift = D - np.max(D)
        p = p * np.exp(D_shift)
        p /= p.sum()
        C_prev = I_ub
    return float(np.max(D) / np.log(2.0)), p


def eval_channel_2state(P_on_vec, T_C_vec, K=6.0, T_M=20.0, M_max=220):
    W = np.zeros((len(P_on_vec), M_max + 1))
    for i, (pon, tc) in enumerate(zip(P_on_vec, T_C_vec)):
        k_on = pon / tc
        k_off = (1.0 - pon) / tc
        W[i, :] = telegraph_mrna_dist(k_on, k_off, K=K, T_M=T_M, M_max=M_max)
    cap, pstar = blahut_arimoto(W)
    V = float(np.sum(pstar / T_C_vec))
    return cap, V, pstar, W


def eval_channel_full(builder, x_grid, K=6.0, T_M=20.0, M_max=220):
    W = np.zeros((len(x_grid), M_max + 1))
    Pons = np.zeros(len(x_grid))
    Tcs = np.zeros(len(x_grid))
    for i, x in enumerate(x_grid):
        Q, on_mask = builder(x)
        r = analyze_model(Q, on_mask)
        Pons[i] = r["P_on"]
        Tcs[i] = r["T_C"]
        W[i, :] = multistate_mrna_dist(Q, on_mask, K=K, T_M=T_M, M_max=M_max)
    cap, pstar = blahut_arimoto(W)
    V = float(np.sum(pstar / Tcs))
    return cap, V, Pons, Tcs, pstar


def eval_channel_exact_pi(builder, x_grid, K=6.0, T_M=20.0, M_max=220):
    from clean_analysis_and_export import analyze_eq_exact_pi
    W = np.zeros((len(x_grid), M_max + 1))
    Pons = np.zeros(len(x_grid))
    Tcs = np.zeros(len(x_grid))
    for i, x in enumerate(x_grid):
        Q, lw, oc, om = builder(x)
        r = analyze_eq_exact_pi(Q, lw, oc, om, x)
        Pons[i] = r["P_on"]
        Tcs[i] = r["T_C"]
        W[i, :] = multistate_mrna_dist(Q, om, K=K, T_M=T_M, M_max=M_max)
    cap, pstar = blahut_arimoto(W)
    V = float(np.sum(pstar / Tcs))
    return cap, V, Pons, Tcs, pstar


def eval_exact_const_tc_suite(tau, label, K=6.0, T_M=20.0, M_max=210):
    """Evaluate all exact constant-T_C equilibrium models from ONE consistent parameter set (fixed tau)."""
    from clean_analysis_and_export import analyze_eq_exact_pi, build_mwc_sq_exact
    print(f"\n--- Exact constant-T_C EQ suite at {label} (T_C = {tau:.6f} min, V = 1/T_C = {1/tau:.6f} min^-1) ---")
    p_grid = np.linspace(1e-3, 0.999, 80)
    I_ideal, V_ideal, _, _ = eval_channel_2state(p_grid, np.full_like(p_grid, tau), K, T_M, M_max)
    print(f"Ideal const-T_C 2-state:       I_2s  ={I_ideal:.4f} bits, V={V_ideal:.4f} min^-1")

    # 4-state EQ linear chain
    f_ch = 60.0 * np.logspace(-3.0, 3.0, 55)
    I_ch, V_ch, P_ch, _, _ = eval_channel_full(
        lambda f: build_4state_chain(f, b=60.0, tau=tau), f_ch, K, T_M, M_max)
    rs_ch = [analyze_model(*build_4state_chain(f, b=60.0, tau=tau)) for f in 60.0 * np.logspace(-3.0, 3.0, 250)]
    dAC_ch = max(r["delta_AC"] for r in rs_ch)
    print(f"4-state EQ linear chain:       I_full={I_ch:.4f} bits, V={V_ch:.4f} min^-1, Delta_AC={dAC_ch:.3e}, P=[{P_ch.min():.4f},{P_ch.max():.4f}]")

    # 5-state EQ exact (const_b)
    c_5 = np.logspace(-6.5, 0.5, 55)
    I_5, V_5, P_5, _, _ = eval_channel_full(
        lambda c: build_5state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b"), c_5, K, T_M, M_max)
    rs_5 = [analyze_model(*build_5state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b")) for c in np.logspace(-9.0, 5.0, 250)]
    dAC_5 = max(r["delta_AC"] for r in rs_5)
    print(f"5-state EQ exact (const_b):    I_full={I_5:.4f} bits, V={V_5:.4f} min^-1, Delta_AC={dAC_5:.3e}, P=[{P_5.min():.4f},{P_5.max():.4f}]")

    # 6-state EQ exact (const_b)
    c_6 = np.logspace(-6.5, 0.5, 55)
    I_6, V_6, P_6, _, _ = eval_channel_full(
        lambda c: build_6state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b"), c_6, K, T_M, M_max)
    rs_6 = [analyze_model(*build_6state_eq(c, b=60.0, E=1e3, tau=tau, mode="const_b")) for c in np.logspace(-9.0, 5.0, 250)]
    dAC_6 = max(r["delta_AC"] for r in rs_6)
    print(f"6-state EQ exact (const_b):    I_full={I_6:.4f} bits, V={V_6:.4f} min^-1, Delta_AC={dAC_6:.3e}, P=[{P_6.min():.4f},{P_6.max():.4f}]")

    # 26-state (n=6) and 30-state (n=7) MWC-squared EQ exact (const_kappa)
    for n in [6, 7]:
        b_mwc, info_mwc = build_mwc_sq_exact(n, E=1e3, tau=tau, b_max=60.0)
        c_mwc = info_mwc["ct_mid"] * np.logspace(-3.5, 3.5, 45)
        I_m, V_m, P_m, Tc_m, _ = eval_channel_exact_pi(b_mwc, c_mwc, K, T_M, M_max)
        I_m_2s, _, _, _ = eval_channel_2state(P_m, Tc_m, K, T_M, M_max)
        rs_m = [analyze_eq_exact_pi(*b_mwc(x), x) for x in info_mwc["ct_mid"] * np.logspace(-5.0, 5.0, 250)]
        dAC_m = max(r["delta_AC"] for r in rs_m)
        print(f"{info_mwc['N']}-state (n={n}) EQ const_kappa: I_full={I_m:.4f} bits, I_2s={I_m_2s:.4f}, V={V_m:.4f} min^-1, "
              f"Delta_AC={dAC_m:.3e}, prom=[{info_mwc['prom_min']:.2e},{info_mwc['prom_max']:.3f}], "
              f"b_min={info_mwc['b_min']:.2f}, P=[{P_m.min():.4f},{P_m.max():.4f}]")
    return I_ch


if __name__ == "__main__":
    K, T_M, M_max = 6.0, 20.0, 210
    # 1. Poisson limit (check M_max truncation!)
    p_grid = np.linspace(1e-3, 0.999, 80)
    W_pois_210 = np.array([poisson_mrna_dist(p, K, T_M, 210) for p in p_grid])
    W_pois_260 = np.array([poisson_mrna_dist(p, K, T_M, 260) for p in p_grid])
    I_p210, _ = blahut_arimoto(W_pois_210)
    I_p260, _ = blahut_arimoto(W_pois_260)
    print(f"Poisson limit (P_ON in [1e-3,0.999]): I(M_max=210)={I_p210:.6f} bits, I(M_max=260)={I_p260:.6f} bits (tail max={W_pois_210[:,-1].max():.2e})")

    # 2. Zoller 2026 4-state NEQ and EQ baselines
    print("\n=== FULL N-STATE EXACT MASTER EQUATION CHANNEL CAPACITY (K=6, T_M=20, M_max=210) ===")
    f_neq = np.logspace(-3.5, 4.5, 55)
    I_neq, V_neq, P_neq, Tc_neq, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69),
        f_neq, K, T_M, M_max)
    I_neq_2s, V_neq_2s, _, _ = eval_channel_2state(P_neq, Tc_neq, K, T_M, M_max)
    print(f"Zoller 4-state NEQ best-fit:   I_full={I_neq:.4f} bits, I_2s={I_neq_2s:.4f}, V={V_neq:.4f} min^-1, P=[{P_neq.min():.4f},{P_neq.max():.4f}]")

    f_eq4 = np.logspace(-4.5, 4.5, 55)
    I_eq4, V_eq4, P_eq4, Tc_eq4, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.5, gamma=0.0, nu=0.0),
        f_eq4, K, T_M, M_max)
    I_eq4_2s, _, _, _ = eval_channel_2state(P_eq4, Tc_eq4, K, T_M, M_max)
    print(f"Zoller 4-state EQ (r=1.04):    I_full={I_eq4:.4f} bits, I_2s={I_eq4_2s:.4f}, V={V_eq4:.4f} min^-1")
    r_match = 1.04 * (V_neq / V_eq4)
    I_eq4m, V_eq4m, P_eq4m, Tc_eq4m, _ = eval_channel_full(
        lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=r_match, eta=0.5, gamma=0.0, nu=0.0),
        f_eq4 * (r_match / 1.04), K, T_M, M_max)
    print(f"Zoller 4-state EQ (r={r_match:.2f}, matched V*): I_full={I_eq4m:.4f} bits, V={V_eq4m:.4f} min^-1")

    # 3. Parameter Set A: Chen 2025 tau_AC = 1.37 min (V = 1/1.37 = 0.7299 min^-1)
    eval_exact_const_tc_suite(1.37, "tau = 1.370 min", K=K, T_M=T_M, M_max=M_max)

    # 4. Parameter Set B: V-matched to Zoller NEQ, tau = 1/V_NEQ = 1.2537 min (V = 0.7977 min^-1)
    tau_m = 1.0 / V_neq
    I_ch_m = eval_exact_const_tc_suite(tau_m, "tau = 1/V_NEQ = 1.254 min", K=K, T_M=T_M, M_max=M_max)

    # 5. Grid convergence check on 4-state EQ chain (110 pts, M_max=250 vs 55 pts, M_max=210)
    f_ch_hi = 60.0 * np.logspace(-3.0, 3.0, 110)
    I_ch_hi, _, _, _, _ = eval_channel_full(
        lambda f: build_4state_chain(f, b=60.0, tau=tau_m), f_ch_hi, K, T_M, 250)
    print(f"\nConvergence check (4-state EQ chain, tau=1/V_NEQ, 110 pts, M_max=250): I_full={I_ch_hi:.4f} bits (diff={abs(I_ch_hi-I_ch_m):.2e})")
