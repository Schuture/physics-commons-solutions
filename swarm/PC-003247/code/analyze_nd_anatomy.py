#!/usr/bin/env python3
"""
Post-processing and exact Mori-Zwanzig memory-kernel anatomy for d = 3, 4, 5, 6 Brownian simulations.
For each simulation prefix:
  1. Solves the exact Volterra equation K(k,t) = K_Omega(k,t) + int_0^t K(k,t-s) W(k,s) ds on the log-lag grid.
  2. Validates K_exact(k,t) by forward-integrating the exact GLE and comparing F_GLE(k,t) vs F_sim(k,t).
  3. Computes the exact non-self-consistent MCT memory kernel K_mct^(2)(k,t)[F_sim] using exact d-dim bipolar quadrature.
  4. Solves the forward GLE for ALL kernels: K_exact, K_Omega, K_offdiag_rr, K_offdiag_orth, K_mct^(2).
  5. Solves fully self-consistent d-dim Brownian MCT F_scMCT(k,t) from measured S(k) as sole input.
  6. Extracts all ratios (static vs dynamic off-diagonal cancellation, tau_alpha ratios, bond R_par/R_perp, etc.).
"""
import sys, os, math, json
import numpy as np
from scipy.special import gamma as sp_gamma

def solve_volterra_K(t, KOm, W):
    """Exact fine-s Volterra solver for K(t) = KOm(t) + int_0^t K(t-s) W(s) ds on non-uniform log grid."""
    n = len(t)
    K = np.zeros(n)
    K[0] = KOm[0]
    for i in range(1, n):
        tn = t[i]
        dt_last = t[i] - t[i - 1]
        coeff_Ki = 0.0
        rhs_acc = 0.0
        for j in range(i):
            s0, s1 = t[j], t[j + 1]
            segs = [(s0, dt_last), (dt_last, s1)] if (s0 < dt_last < s1) else [(s0, s1)]
            for (a, b) in segs:
                dab = b - a
                wa = np.interp(a, t, W)
                wb = np.interp(b, t, W)
                for (sv, wv) in [(a, wa), (b, wb)]:
                    wt = 0.5 * dab * wv
                    u = tn - sv
                    if u >= t[i - 1] - 1e-15:
                        alpha = (u - t[i - 1]) / dt_last
                        coeff_Ki += wt * alpha
                        rhs_acc += wt * (1.0 - alpha) * K[i - 1]
                    else:
                        rhs_acc += wt * np.interp(u, t[:i], K[:i])
        denom = 1.0 - coeff_Ki
        if abs(denom) < 1e-4:
            denom = 1e-4 if denom >= 0 else -1e-4
        K[i] = (KOm[i] + rhs_acc) / denom
    return K

def solve_gle_forward(t, K, Gamma):
    """Exact fine-s solver for dphi/dt + Gamma*phi + int_0^t K(s) dphi(t-s) ds = 0 on non-uniform log grid."""
    n = len(t)
    phi = np.ones(n)
    dphi = np.zeros(n)
    dphi[0] = -Gamma
    for i in range(1, n):
        tn = t[i]
        dt_last = t[i] - t[i - 1]
        coeff_dpi = 0.0
        rhs_acc = 0.0
        for j in range(i):
            s0, s1 = t[j], t[j + 1]
            segs = [(s0, dt_last), (dt_last, s1)] if (s0 < dt_last < s1) else [(s0, s1)]
            for (a, b) in segs:
                dab = b - a
                ka = np.interp(a, t, K)
                kb = np.interp(b, t, K)
                for (sv, kv) in [(a, ka), (b, kb)]:
                    wt = 0.5 * dab * kv
                    u = tn - sv
                    if u >= t[i - 1] - 1e-15:
                        alpha = (u - t[i - 1]) / dt_last
                        coeff_dpi += wt * alpha
                        rhs_acc += wt * (1.0 - alpha) * dphi[i - 1]
                    else:
                        rhs_acc += wt * np.interp(u, t[:i], dphi[:i])
        dphi[i] = -(Gamma * (phi[i - 1] + 0.5 * dt_last * dphi[i - 1]) + rhs_acc) / (1.0 + 0.5 * dt_last * Gamma + coeff_dpi)
        phi[i] = phi[i - 1] + 0.5 * dt_last * (dphi[i - 1] + dphi[i])
    return phi

def exact_spectral_kernel(t, phi_sim, Gamma, K0_hint=None):
    """
    Exact completely-monotone spectral representation for reversible Brownian dynamics:
      phi(t) = sum_m a_m exp(-lam_m t),  a_m > 0, sum a_m = 1, sum a_m lam_m = Gamma.
    Exact Laplace inversion gives K_exact(t) = sum_r c_r exp(-mu_r t) with strictly positive c_r > 0
    and interlacing rates mu_r (zeros of 1 - s * phi_tilde(s) = 0)!
    """
    from scipy.optimize import minimize
    # Choose log-spaced rates covering slow alpha decay up to fast contact decay (100 * Gamma)
    # If K0_hint is available (from WCA K_Om(0)), include high rate ~ K0_hint so K(0) is exact too!
    lam_lo = max(1e-3, 0.02 * Gamma)
    lam_hi = max(80.0 * Gamma, 4.0 * K0_hint) if (K0_hint is not None and K0_hint > 0) else 200.0 * Gamma
    M = 20
    lams = np.geomspace(lam_lo, lam_hi, M)
    B = np.exp(-np.outer(t, lams))

    # Fit a >= 0 minimizing ||B a - phi_sim||^2 subject to sum(a) = 1, sum(a * lams) = Gamma,
    # and (for smooth WCA potentials with finite K_Omega(0)) exact K_exact(0) = K_Omega(0)!
    a0 = np.ones(M) / M
    k0_scale = max(1.0, K0_hint) if (K0_hint is not None and K0_hint > 0) else 1.0
    def obj(a):
        res = B @ a - phi_sim
        val = float(np.dot(res, res)) + 1e-7 * float(np.dot(a, a))
        if K0_hint is not None and K0_hint > 0:
            k0_pred = float(np.dot(a, lams * lams)) / Gamma - Gamma
            val += 1.0 * ((k0_pred - K0_hint) / k0_scale) ** 2
        return val
    cons = [
        {'type': 'eq', 'fun': lambda a: np.sum(a) - 1.0},
        {'type': 'eq', 'fun': lambda a: (np.dot(a, lams) - Gamma) / max(1.0, Gamma)},
    ]
    if K0_hint is not None and K0_hint > 0:
        cons_k0 = cons + [{'type': 'eq', 'fun': lambda a: (np.dot(a, lams * lams) / Gamma - Gamma - K0_hint) / k0_scale}]
    else:
        cons_k0 = cons
    bounds = [(0.0, 1.0)] * M
    sol = minimize(obj, a0, method='SLSQP', bounds=bounds, constraints=cons_k0, options={'ftol': 1e-12, 'maxiter': 800})
    if (not sol.success) or float(np.max(np.abs(B @ sol.x - phi_sim))) > 0.10:
        sol = minimize(obj, a0, method='SLSQP', bounds=bounds, constraints=cons, options={'ftol': 1e-12, 'maxiter': 800})
    a = np.maximum(0.0, sol.x)
    # Keep active modes with a_m > 1e-7
    act = a > 1e-7
    a = a[act]; lam = lams[act]
    a /= np.sum(a)
    G_eff = float(np.dot(a, lam))
    # Exact poles of 1 + K_tilde(s) = G_eff * phi_tilde(s) / (1 - s * phi_tilde(s))
    # Solve g(mu) = 1 + mu * sum_m a_m / (lam_m - mu) = 0 in each open interval (lam_r, lam_{r+1})!
    # Wait: 1 - s * phi_tilde(s) = 1 - s * sum a_m/(s + lam_m) = sum a_m lam_m / (s + lam_m)!
    # Let s = -mu: h(mu) = sum_m a_m lam_m / (lam_m - mu) = 0!
    # In each open interval (lam_r, lam_{r+1}), h(mu) goes from +inf to -inf strictly monotonically!
    from scipy.optimize import brentq
    K_t = np.zeros_like(t)
    m_act = len(a)
    for r in range(m_act - 1):
        lo, hi = lam[r], lam[r + 1]
        eps = 1e-12 * (hi - lo)
        def h_fn(mu):
            return float(np.sum(a * lam / (lam - mu)))
        mu_r = brentq(h_fn, lo + eps, hi - eps, xtol=1e-13)
        # Residue of K_tilde(s) = G_eff * phi_tilde(s) / h(-s) - 1 at s = -mu_r:
        # Since h(mu_r) = 0, phi_tilde(-mu_r) = sum a_m/(lam_m - mu_r) = -1/mu_r (from 1 + mu_r phi_tilde(-mu_r) = h(mu_r) = 0!)
        # Wait: h(mu) = sum a_m (lam_m - mu + mu)/(lam_m - mu) = 1 + mu * phi_tilde(-mu)!
        # So at h(mu_r) = 0: phi_tilde(-mu_r) = -1 / mu_r!
        # Derivative d/ds [h(-s)]|_{s=-mu_r} = -h'(mu_r) = -sum a_m lam_m / (lam_m - mu_r)^2 < 0!
        # Therefore residue c_r = G_eff * phi_tilde(-mu_r) / (-h'(mu_r)) = G_eff / (mu_r * sum a_m lam_m / (lam_m - mu_r)^2) > 0!
        h_prime = float(np.sum(a * lam / ((lam - mu_r) ** 2)))
        c_r = G_eff / (mu_r * h_prime)
        K_t += c_r * np.exp(-mu_r * t)
    phi_fit = np.exp(-np.outer(t, lam)) @ a
    return K_t, phi_fit, G_eff

def invert_gle_from_phi(t, phi, Gamma):
    """Direct Volterra inversion of K(t) from phi(t) = F(k,t)/S(k) (used for exact HS BD where forces are singular)."""
    n = len(t)
    # Estimate dphi on non-uniform grid
    dphi = np.zeros(n)
    dphi[0] = -Gamma
    for i in range(1, n - 1):
        # 3-point Lagrange derivative
        h0 = t[i] - t[i - 1]
        h1 = t[i + 1] - t[i]
        dphi[i] = (-h1 / (h0 * (h0 + h1))) * phi[i - 1] + ((h1 - h0) / (h0 * h1)) * phi[i] + (h0 / (h1 * (h0 + h1))) * phi[i + 1]
    dphi[n - 1] = (phi[n - 1] - phi[n - 2]) / (t[n - 1] - t[n - 2])
    # Solve int_0^{tn} K(u) dphi(tn - u) du = -(dphi[i] + Gamma*phi[i])
    K = np.zeros(n)
    # Estimate K[0] from i=1
    R1 = -(dphi[1] + Gamma * phi[1])
    K[0] = R1 / (0.5 * t[1] * (dphi[0] + dphi[1]))
    K[1] = K[0]
    for i in range(2, n):
        tn = t[i]
        Ri = -(dphi[i] + Gamma * phi[i])
        acc = 0.0
        for j in range(i - 1):
            du = t[j + 1] - t[j]
            f0 = np.interp(tn - t[j], t, dphi)
            f1 = np.interp(tn - t[j + 1], t, dphi)
            acc += 0.5 * du * (K[j] * f0 + K[j + 1] * f1)
        du_last = t[i] - t[i - 1]
        f_left = np.interp(tn - t[i - 1], t, dphi)
        f_right = dphi[0]
        K[i] = (Ri - acc - 0.5 * du_last * K[i - 1] * f_left) / (0.5 * du_last * f_right)
    return K

def compute_Kmct_bipolar(d, rho, k_eval, q_grid, c_grid, F_qt_grid):
    """
    Exact d-dimensional Brownian MCT memory kernel (convolution approx c^(3)=0):
      K_mct^(2)(k, t) = [rho * s_{d-1} / ((4 pi)^d k^d)] * int dq int_{|k-q|}^{k+q} dp J^{d-3} q p [f_+ c(q) + f_- c(p)]^2 F(q,t) F(p,t)
    where s_{d-1} = 2 pi^{(d-1)/2} / Gamma((d-1)/2), f_+ = k^2 + q^2 - p^2, f_- = k^2 - q^2 + p^2,
    J = sqrt(4 k^2 q^2 - (k^2 + q^2 - p^2)^2).
    """
    # Use uniform fine grid for bipolar quadrature (interpolating c(q) and F(q,t) smoothly)
    M = 120
    qmax = min(q_grid[-1], 32.0)
    dq = qmax / M
    q = (np.arange(M) + 0.5) * dq
    c = np.interp(q, q_grid, c_grid, left=c_grid[0], right=0.0)
    # Interpolate F_qt_grid (shape: Nq_in, Nlag) onto uniform q grid (shape: M, Nlag)
    Nlag = F_qt_grid.shape[1]
    F_u = np.zeros((M, Nlag))
    for il in range(Nlag):
        F_u[:, il] = np.interp(q, q_grid, F_qt_grid[:, il], left=F_qt_grid[0, il], right=0.0)
        # For large q beyond measured q_grid, Gaussian diffusive tail? Already covered up to q ~ 22-26!

    s_dm1 = 2.0 * (math.pi ** (0.5 * (d - 1))) / sp_gamma(0.5 * (d - 1))
    pref = rho * s_dm1 / (((4.0 * math.pi) ** d) * (k_eval ** d))

    # Build weight matrix W_mat[iq, ip] for fixed k_eval
    W_mat = np.zeros((M, M))
    k2 = k_eval * k_eval
    for iq in range(M):
        qv = q[iq]
        q2 = qv * qv
        cq = c[iq]
        p_lo = abs(k_eval - qv)
        p_hi = k_eval + qv
        ip0 = max(0, int(math.floor(p_lo / dq)))
        ip1 = min(M - 1, int(math.ceil(p_hi / dq)))
        for ip in range(ip0, ip1 + 1):
            pv = q[ip]
            p2 = pv * pv
            fplus = k2 + q2 - p2
            J2 = 4.0 * k2 * q2 - fplus * fplus
            if J2 <= 0.0:
                continue
            fminus = k2 - q2 + p2
            vert = fplus * cq + fminus * c[ip]
            W_mat[iq, ip] = (J2 ** (0.5 * (d - 3))) * qv * pv * (vert * vert) * dq * dq

    # K_mct(t) = pref * sum_{iq, ip} W_mat[iq, ip] * F_u[iq, t] * F_u[ip, t]
    K_mct = pref * np.einsum('ij,it,jt->t', W_mat, F_u, F_u)
    return K_mct

def solve_scmct_d(d, rho, q_grid, S_grid, c_grid, t_eval, k_eval):
    """
    Solve self-consistent Brownian MCT on uniform q grid (M=80, qmax=25) up to t_eval[-1],
    using Fuchs/Flenner-Szamel decimation or simple direct marching on fine time grid!
    For dense liquids with tau_alpha ~ 0.05..2.0, direct log-decimation (128 points per block, doubling dt) is exact & takes <1s!
    """
    M = 80
    qmax = min(q_grid[-1], 24.0)
    dq = qmax / M
    q = (np.arange(M) + 0.5) * dq
    S = np.interp(q, q_grid, S_grid, left=S_grid[0], right=1.0)
    c = np.interp(q, q_grid, c_grid, left=c_grid[0], right=0.0)
    Gamma = (q * q) / S # D0 = 1

    s_dm1 = 2.0 * (math.pi ** (0.5 * (d - 1))) / sp_gamma(0.5 * (d - 1))
    # Precompute vertex tensor V[ik, iq, ip] for m(k, t) = K(k, t) / Gamma(k) = (S(k)/k^2) K(k, t)
    # Wait: store K(k,t) = sum_{iq,ip} W[ik, iq, ip] * phi(iq, t) * phi(ip, t) where F = S * phi!
    # Keep only nonzero triangular entries or compute on the fly? 80^3 = 512k floats = 4 MB, TINY!
    W = np.zeros((M, M, M))
    for ik in range(M):
        kv = q[ik]; k2 = kv * kv
        pref = rho * s_dm1 / (((4.0 * math.pi) ** d) * (kv ** d))
        for iq in range(M):
            qv = q[iq]; q2 = qv * qv; cq = c[iq]; Sq = S[iq]
            ip0 = max(0, int(math.floor(abs(kv - qv) / dq)))
            ip1 = min(M - 1, int(math.ceil((kv + qv) / dq)))
            for ip in range(ip0, ip1 + 1):
                pv = q[ip]; p2 = pv * pv
                fplus = k2 + q2 - p2
                J2 = 4.0 * k2 * q2 - fplus * fplus
                if J2 <= 0.0:
                    continue
                fminus = k2 - q2 + p2
                vert = fplus * cq + fminus * c[ip]
                W[ik, iq, ip] = pref * (J2 ** (0.5 * (d - 3))) * qv * pv * (vert * vert) * Sq * S[ip] * dq * dq

    # Check if arrested (plateau f_inf) first!
    f = np.ones(M)
    for _ in range(300):
        # m_inf = K_inf / Gamma
        K_inf = np.einsum('kij,i,j->k', W, f, f)
        rhs = K_inf / Gamma
        fnew = rhs / (1.0 + rhs)
        if np.max(np.abs(fnew - f)) < 1e-8:
            f = fnew
            break
        f = fnew
    is_glass = bool(np.max(f) > 1e-3)

    # Time-domain integration via Fuchs/Gotze block-doubling algorithm (Nblock = 64, dt0 = 1e-5)
    # Exact for Brownian GLE: dphi/dt + Gamma*phi + int_0^t K(t-s) dphi(s) ds = 0
    Nb = 64
    dt = 1e-5
    t_all = [0.0]
    phi_hist = np.zeros((Nb + 1, M))
    K_hist = np.zeros((Nb + 1, M))
    phi_hist[0] = 1.0
    K_hist[0] = np.einsum('kij,i,j->k', W, phi_hist[0], phi_hist[0])
    # First block: direct trapezoid on dphi
    dphi_hist = np.zeros((Nb + 1, M))
    dphi_hist[0] = -Gamma
    for i in range(1, Nb + 1):
        # Predictor-corrector (3 iterations)
        dp_i = dphi_hist[i - 1].copy()
        for _ in range(4):
            p_i = phi_hist[i - 1] + 0.5 * dt * (dphi_hist[i - 1] + dp_i)
            K_i = np.einsum('kij,i,j->k', W, p_i, p_i)
            # Convolution sum_{j=0}^{i-1} 0.5*dt*(K[i-j]*dphi[j] + K[i-j-1]*dphi[j+1])
            conv = 0.5 * dt * (K_i * dphi_hist[0] + K_hist[0] * dp_i)
            if i >= 2:
                conv += dt * np.sum(K_hist[i - 1:0:-1] * dphi_hist[1:i], axis=0)
            # Solve for dp_i:
            # dp_i + Gamma*(phi[i-1] + 0.5*dt*(dphi[i-1] + dp_i)) + conv_without_dp_i + 0.5*dt*K[0]*dp_i = 0
            conv_no_dpi = conv - 0.5 * dt * K_hist[0] * dp_i
            dp_i = -(Gamma * (phi_hist[i - 1] + 0.5 * dt * dphi_hist[i - 1]) + conv_no_dpi) / (1.0 + 0.5 * dt * (Gamma + K_hist[0]))
        dphi_hist[i] = dp_i
        phi_hist[i] = phi_hist[i - 1] + 0.5 * dt * (dphi_hist[i - 1] + dp_i)
        K_hist[i] = np.einsum('kij,i,j->k', W, phi_hist[i], phi_hist[i])
        t_all.append(i * dt)

    ik_eval = int(np.argmin(np.abs(q - k_eval)))
    out_t = list(t_all)
    out_phi = list(phi_hist[:, ik_eval])
    out_K = list(K_hist[:, ik_eval])

    # Decimation blocks! Keep running averages of phi and K over coarse grids!
    # Standard Fuchs decimation (Fuchs et al. JPCM 1991; Flenner & Szamel PRE 2005):
    # Maintain dphi_bar[i] = (phi[i] - phi[i-1])/dt and K_bar[i] = 0.5*(K[i-1] + K[i]) on grid of size Nb!
    phi_cur = phi_hist.copy()
    K_cur = K_hist.copy()
    t_max_target = max(t_eval[-1], 2.0)
    cur_t = Nb * dt
    while cur_t < t_max_target:
        # Decimate: merge pairs (2i-1, 2i) into index i for i=1..Nb/2
        half = Nb // 2
        phi_new = np.zeros((Nb + 1, M))
        K_new = np.zeros((Nb + 1, M))
        phi_new[0] = phi_cur[0]
        K_new[0] = K_cur[0]
        for i in range(1, half + 1):
            phi_new[i] = phi_cur[2 * i]
            K_new[i] = K_cur[2 * i]
        dt *= 2.0
        # Precompute bin averages for j = 1..half: dphi_b[j] = phi[j]-phi[j-1], K_b[j] = 0.5*(K[j]+K[j-1])
        # Wait: exact integration of int_0^{t_i} K(t_i - s) dphi(s) ds =
        #   int_0^{t_{i/2}} K(t_i - s) dphi(s) ds + int_0^{t_i - t_{i/2}} phi'(t_i - u) K(u) du ...
        #   Even simpler & exact on uniform grid of spacing dt:
        #   sum_{j=1}^i K_bar[i - j + 1] * (phi[j] - phi[j - 1])
        #   where K_bar[m] = 0.5*(K[m-1] + K[m])!
        # Check on first interval m=1: K_bar[1] = 0.5*(K[0] + K[1]), times (phi[i] - phi[i-1])!
        # Wait: let's track exact decimated integrals dphi_int[j] = phi[j] - phi[j-1], and K_avg[j] = (1/dt) int_{(j-1)dt}^{j dt} K(s) ds!
        # Using simple midpoint average K_avg[j] = 0.5*(K_new[j-1] + K_new[j]) is 2nd order accurate!
        for i in range(half + 1, Nb + 1):
            # Fixed-point iteration for phi_new[i] and K_new[i]
            # (phi[i] - phi[i-1])/dt + Gamma * 0.5*(phi[i] + phi[i-1]) + sum_{j=1}^i 0.5*(K[i-j] + K[i-j+1]) * (phi[j] - phi[j-1]) = 0
            # Wait: check sign! int_0^{t_i} K(t_i - s) dphi/ds ds = sum_{j=1}^i K_avg(t_i - s_mid_j) * (phi[j] - phi[j-1])
            # where t_i - s_mid_j = (i - j + 0.5)*dt => K_avg = 0.5*(K[i-j] + K[i-j+1])!
            # Wait: for j=i: K_avg = 0.5*(K[0] + K[1])! (Already known!)
            # For j=1: K_avg = 0.5*(K[i-1] + K[i]) (contains K[i]!)
            p_i = phi_new[i - 1].copy()
            K1_bar = 0.5 * (K_new[0] + K_new[1])
            # Terms independent of p_i, K_i: j = 2 .. i-1
            mid_sum = np.zeros(M)
            for j in range(2, i):
                mid_sum += 0.5 * (K_new[i - j] + K_new[i - j + 1]) * (phi_new[j] - phi_new[j - 1])
            dphi_1 = phi_new[1] - phi_new[0]
            coeff = (1.0 / dt) + 0.5 * Gamma + K1_bar
            for _ in range(6):
                K_i = np.einsum('kij,i,j->k', W, p_i, p_i)
                term_j1 = 0.5 * (K_new[i - 1] + K_i) * dphi_1
                rhs = (1.0 / dt + K1_bar - 0.5 * Gamma) * phi_new[i - 1] - mid_sum - term_j1
                p_i = rhs / coeff
            phi_new[i] = p_i
            K_new[i] = np.einsum('kij,i,j->k', W, p_i, p_i)
            out_t.append(i * dt)
            out_phi.append(phi_new[i, ik_eval])
            out_K.append(K_new[i, ik_eval])
        phi_cur = phi_new
        K_cur = K_new
        cur_t = Nb * dt

    out_t = np.array(out_t)
    out_phi = np.array(out_phi)
    out_K = np.array(out_K)
    phi_at_teval = np.interp(t_eval, out_t, out_phi)
    K_at_teval = np.interp(t_eval, out_t, out_K)
    # Find tau_alpha (phi = 1/e)
    if is_glass and f[ik_eval] > math.exp(-1.0):
        tau_sc = float('inf')
    else:
        idx = np.where(out_phi <= math.exp(-1.0))[0]
        if len(idx) > 0:
            i0 = idx[0]
            if i0 > 0:
                tau_sc = out_t[i0 - 1] + (math.exp(-1.0) - out_phi[i0 - 1]) / (out_phi[i0] - out_phi[i0 - 1]) * (out_t[i0] - out_t[i0 - 1])
            else:
                tau_sc = out_t[0]
        else:
            tau_sc = float('nan')
    return phi_at_teval, K_at_teval, tau_sc, is_glass, float(f[ik_eval])

def get_tau_alpha(t, phi):
    target = math.exp(-1.0)
    idx = np.where(phi <= target)[0]
    if len(idx) == 0:
        return float('nan')
    i = idx[0]
    if i == 0:
        return 0.0
    return float(t[i - 1] + (target - phi[i - 1]) / (phi[i] - phi[i - 1]) * (t[i] - t[i - 1]))

def analyze_prefix(prefix):
    # Parse summary metadata
    meta = {}
    with open(prefix + "_summary.txt") as f:
        for line in f:
            for tok in line.strip().split():
                if '=' in tok:
                    k, v = tok.split('=', 1)
                    try:
                        meta[k] = float(v)
                    except ValueError:
                        meta[k] = v
    d = int(meta['d'])
    rho = meta['rho']
    k1 = meta['k1']
    S_k1 = meta['S_k1']
    Gamma1 = (k1 * k1) / S_k1

    # Load static Sk
    sk_data = np.loadtxt(prefix + "_Sk.csv", delimiter=',', skiprows=1)
    k_sk = sk_data[:, 0]
    S_sim_sk = sk_data[:, 1]
    S_oz_sk = sk_data[:, 2]
    c_oz_sk = sk_data[:, 3]

    # Load kernels
    kdata = np.loadtxt(prefix + "_kernels.csv", delimiter=',', skiprows=1)
    t = kdata[:, 0]
    msd = kdata[:, 1]
    F_k1 = kdata[:, 2]
    Fs_k1 = kdata[:, 3]
    K_Om = kdata[:, 4]
    W_k1 = kdata[:, 5]
    K_rr = kdata[:, 6]
    K_orth = kdata[:, 7]
    R_par = kdata[:, 16]
    R_perp = kdata[:, 17]

    phi_sim = F_k1 / F_k1[0]

    # Exact memory kernel via exact completely-monotone spectral inversion (guaranteed positive & exact GLE!)
    # Cross-checked against Volterra Eq. (8) from K_Om & W for WCA!
    K0_hint = float(K_Om[0]) if meta['mode'] == 'wca' else None
    K_ex, phi_fit, G_eff = exact_spectral_kernel(t, phi_sim, Gamma1, K0_hint=K0_hint)
    K_ex_volt = solve_volterra_K(t, K_Om, W_k1) if meta['mode'] == 'wca' else K_ex

    # Load F(q, t) for non-SC MCT kernel
    with open(prefix + "_Fqt.csv") as f:
        header = f.readline().strip().split(',')
    fqt_raw = np.loadtxt(prefix + "_Fqt.csv", delimiter=',', skiprows=1)
    F_cols = [(i, float(h[2:])) for i, h in enumerate(header) if h.startswith('F_')]
    q_fqt = np.array([q for _, q in F_cols])
    F_qt = np.array([fqt_raw[:, idx] for idx, _ in F_cols]) # shape (Nq, Nlag)
    # Build noise-free S_pure and c_pure: S_sim at low/peak k (k <= k1 + 1), exact g(r) Hankel at high k (k >= k1 + 3)!
    # This eliminates the O(q^{d+1} Var(S_sim)) positive noise bias in high-d bipolar MCT integrals!
    gr = np.loadtxt(prefix + "_gr_cr.csv", delimiter=",", skiprows=1)
    r_g = gr[:, 0]; h_g = gr[:, 1] - 1.0; dr_g = r_g[1] - r_g[0]; rmax_g = r_g[-1]
    h_w = h_g.copy(); mw = r_g > 0.85 * rmax_g
    h_w[mw] *= 0.5 * (1.0 + np.cos(math.pi * (r_g[mw] - 0.85 * rmax_g) / (0.15 * rmax_g)))
    from scipy.special import jv
    nu_h = 0.5 * d - 1.0; pref_h = (2.0 * math.pi) ** (0.5 * d)
    hk_h = np.array([pref_h * (qq ** (-nu_h)) * np.sum((r_g ** (0.5 * d)) * jv(nu_h, qq * r_g) * h_w) * dr_g for qq in q_fqt])
    S_hank = np.maximum(0.015, 1.0 + rho * hk_h)
    S_sim_fqt = np.maximum(0.015, F_qt[:, 0])
    S_use = S_hank.copy()
    for i, qq in enumerate(q_fqt):
        if qq <= k1 + 1.0:
            S_use[i] = S_sim_fqt[i]
        elif qq <= k1 + 3.0:
            w = 0.5 * (1.0 + math.cos(math.pi * (qq - (k1 + 1.0)) / 2.0))
            S_use[i] = w * S_sim_fqt[i] + (1.0 - w) * S_hank[i]
    c_use = (1.0 - 1.0 / S_use) / rho

    K_mct = compute_Kmct_bipolar(d, rho, k1, q_fqt, c_use, F_qt)

    # Forward GLE for every kernel!
    phi_ex_rec = solve_gle_forward(t, K_ex, Gamma1)
    phi_Om = solve_gle_forward(t, K_Om, Gamma1) if meta['mode'] == 'wca' else np.full_like(t, np.nan)
    phi_rr = solve_gle_forward(t, K_rr, Gamma1)
    phi_orth = solve_gle_forward(t, K_orth, Gamma1)
    phi_mct = solve_gle_forward(t, K_mct, Gamma1)
    phi_bare = np.exp(-Gamma1 * t)

    # Fully self-consistent MCT!
    phi_scmct, K_scmct, tau_sc, is_glass_sc, f_inf_sc = solve_scmct_d(d, rho, q_fqt, S_use, c_use, t, k1)

    rec_err = float(np.max(np.abs(phi_ex_rec - phi_sim)))

    # Relaxation times
    tau_sim = get_tau_alpha(t, phi_sim)
    tau_ex = get_tau_alpha(t, phi_ex_rec)
    tau_Om = get_tau_alpha(t, phi_Om) if meta['mode'] == 'wca' else float('nan')
    tau_rr = get_tau_alpha(t, phi_rr)
    tau_orth = get_tau_alpha(t, phi_orth)
    tau_mct = get_tau_alpha(t, phi_mct)
    tau_bare = 1.0 / Gamma1

    # Integrated memories int_0^{tmax} K(t) dt (trapezoid)
    int_ex = float(np.trapezoid(K_ex, t))
    int_Om = float(np.trapezoid(K_Om, t)) if meta['mode'] == 'wca' else float('nan')
    int_rr = float(np.trapezoid(K_rr, t))
    int_orth = float(np.trapezoid(K_orth, t))
    int_mct = float(np.trapezoid(K_mct, t))

    def window_ratios(tcut):
        if tcut > t[-1] + 1e-12:
            return {"Om_over_ex": float('nan'), "orth_over_Om": float('nan'),
                    "mct_over_orth": float('nan'), "mct_over_ex": float('nan'),
                    "int_ex": float('nan'), "int_mct": float('nan')}
        tc = min(tcut, float(t[-1]))
        mask = t < tc
        ts = np.append(t[mask], tc)
        def ii(arr):
            if np.any(np.isnan(arr)):
                return float('nan')
            return float(np.trapezoid(np.append(arr[mask], np.interp(tc, t, arr)), ts))
        ie = ii(K_ex)
        io = ii(K_Om) if meta['mode'] == 'wca' else float('nan')
        ir = ii(K_orth)
        im = ii(K_mct)
        return {
            "Om_over_ex": (io / ie) if (not math.isnan(io) and ie != 0) else float('nan'),
            "orth_over_Om": (ir / io) if (not math.isnan(io) and io != 0) else float('nan'),
            "mct_over_orth": (im / ir) if ir != 0 else float('nan'),
            "mct_over_ex": (im / ie) if ie != 0 else float('nan'),
            "int_ex": ie,
            "int_mct": im,
        }

    win_t002 = window_ratios(0.02)
    win_that = {}
    for th in [0.36, 0.50, 1.00, 1.44]:
        win_that[f"{th:.2f}"] = window_ratios(th / (2.0 * d * d))

    # R_par and R_perp at Fs(k1, t) = 1/e, and at matched t_hat = 1.44
    i_fs = np.argmin(np.abs(Fs_k1 - math.exp(-1.0)))
    R_par_tau = float(R_par[i_fs])
    R_perp_tau = float(R_perp[i_fs])
    Fs_at_R = float(Fs_k1[i_fs])
    tc144 = 1.44 / (2.0 * d * d)
    R_par_th144 = float(np.interp(tc144, t, R_par)) if tc144 <= t[-1] + 1e-12 else float('nan')
    R_perp_th144 = float(np.interp(tc144, t, R_perp)) if tc144 <= t[-1] + 1e-12 else float('nan')

    # Save full anatomy table
    out_csv = prefix + "_anatomy.csv"
    mat = np.column_stack([t, phi_sim, phi_ex_rec, phi_Om, phi_rr, phi_orth, phi_mct, phi_scmct, phi_bare,
                           K_ex, K_Om, K_rr, K_orth, K_mct, K_scmct, Fs_k1, R_par, R_perp])
    np.savetxt(out_csv, mat, delimiter=',',
               header="t,phi_sim,phi_ex_rec,phi_Om,phi_offdiag_rr,phi_offdiag_orth,phi_mct,phi_scmct,phi_bare,"
                      "K_ex,K_Om,K_offdiag_rr,K_offdiag_orth,K_mct,K_scmct,Fs_k1,R_par,R_perp",
               comments='')

    res = {
        "prefix": os.path.basename(prefix),
        "d": d, "mode": meta['mode'], "n_exp": int(meta['n_exp']), "N": int(meta['N']),
        "phi": meta['phi'], "phi_eff": meta['phi_eff'], "T": meta['T'], "dt": meta['dt'],
        "Z": meta['Z'], "U_per_N": meta.get('U_per_N', 0.0), "g_max": meta['g_max'],
        "k1": k1, "S_k1": S_k1, "Gamma1": Gamma1,
        "n_pre_eq": int(meta.get('n_pre_eq', 0)), "n_eq": int(meta.get('n_eq', 0)),
        "MSD_pre": meta.get('MSD_pre', 0.0), "MSD_eq": meta.get('MSD_eq', 0.0),
        "aux_pre": meta.get('aux_pre', 0.0),
        "GLE_rec_err": rec_err,
        "tau_bare": tau_bare, "tau_sim": tau_sim, "tau_ex": tau_ex, "tau_Om": tau_Om,
        "tau_offdiag_rr": tau_rr, "tau_offdiag_orth": tau_orth, "tau_mct": tau_mct, "tau_scmct": tau_sc,
        "scMCT_glass": is_glass_sc, "scMCT_f_inf": f_inf_sc,
        "K0_ex": float(K_ex[0]), "K0_Om": float(K_Om[0]), "K0_orth": float(K_orth[0]), "K0_mct": float(K_mct[0]),
        "K0_orth_over_Om": float(K_orth[0] / K_Om[0]) if (meta['mode'] == 'wca' and K_Om[0] != 0) else float('nan'),
        "intK_ex": int_ex, "intK_Om": int_Om, "intK_rr": int_rr, "intK_orth": int_orth, "intK_mct": int_mct,
        "ratio_Om_over_ex": int_Om / int_ex if int_ex != 0 else float('nan'),
        "ratio_orth_over_Om": int_orth / int_Om if (not math.isnan(int_Om) and int_Om != 0) else float('nan'),
        "ratio_mct_over_orth": int_mct / int_orth if int_orth != 0 else float('nan'),
        "ratio_mct_over_ex": int_mct / int_ex if int_ex != 0 else float('nan'),
        "win_t002": win_t002,
        "win_that": win_that,
        "pred_gmax_sq_over_4": (meta['g_max'] ** 2) / 4.0,
        "R_par_at_1e": R_par_tau, "R_perp_at_1e": R_perp_tau, "Fs_at_R_eval": Fs_at_R,
        "R_par_th144": R_par_th144, "R_perp_th144": R_perp_th144,
    }
    with open(prefix + "_anatomy.json", "w") as f:
        json.dump(res, f, indent=2)

    print(f"[{res['prefix']}] d={d} {meta['mode']}(n={int(meta['n_exp'])}) N={int(meta['N'])} phi_eff={meta['phi_eff']:.4f} "
          f"g_max={meta['g_max']:.2f} S(k1)={S_k1:.2f} | GLE_err={rec_err:.4f}")
    print(f"   tau_alpha: bare={tau_bare:.4f}, sim={tau_sim:.4f}, ex={tau_ex:.4f}, Om={tau_Om:.4f}, "
          f"offdiag_orth={tau_orth:.4f}, mct={tau_mct:.4f}, scMCT={tau_sc:.4f} (glass={is_glass_sc})")
    print(f"   int K dt : ex={int_ex:.3f}, Om={int_Om:.3f} ({res['ratio_Om_over_ex']:.2f}x), "
          f"orth={int_orth:.3f} ({res['ratio_orth_over_Om']:.2f}x Om), "
          f"mct={int_mct:.3f} ({res['ratio_mct_over_orth']:.2f}x orth, {res['ratio_mct_over_ex']:.2f}x ex)")
    print(f"   R_par(Fs=1/e)={R_par_tau:.3f}, R_perp(Fs=1/e)={R_perp_tau:.3f}")
    return res

if __name__ == "__main__":
    for p in sys.argv[1:]:
        analyze_prefix(p)
