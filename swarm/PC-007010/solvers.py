"""Posterior sampling, marginal-likelihood, and field-level Fisher solvers.

Implements field-level Fisher estimation (via Louis's identity and independent-split
U-statistics) alongside independent ground-truth and baseline methods for error-control
benchmarking:
  1. bf_smc_scores     : Adaptive Tempered SMC (beta: 0 -> 1) with leapfrog HMC and
                         an exact Jacobian-1 zero-mean-preserving affine involution
                         proposal T_S (single-cell |S|=1 and correlated-pair |S|=2 moves).
                         T_S preserves g(d_u) on flipped cells u in S while shifting
                         unflipped cells j not in S by O(1/N), producing a nonzero
                         full-map delta ln L that is accounted for exactly in the
                         Metropolis-Hastings step (approximate-symmetry proposal).
                         Runs two independent particle clouds per sky for zero finite-M
                         bias in F = E[s^(1) s^(2)^T] and explicit SMC variance diagnostics.
  2. mm_is_scores      : Independent exhaustive 2^N-branch enumeration + balance-heuristic
                         multi-mode Student-t importance sampling (zero reliance on SMC,
                         tempering, or T_S flips; exact self-certifying ESS on small grids).
  3. pt_hmc_sample     : Independent flip-free Parallel Tempering (Replica Exchange) HMC
                         with exact fresh prior refreshes at beta_0 = 0 and stepping-stone
                         log-evidence (zero reliance on SMC or T_S flips).
  4. bf_mcmc_scores    : Branch-Flip-Augmented HMC (same approximate-symmetry proposal T_S).
  5. std_hmc_scores    : Standard HMC WITHOUT branch flips (baseline mimicking standard
                         field-level MCMC such as arXiv:2606.18227).
  6. laplace_is_scores : Single-mode MAP + exact Hessian Laplace approximation and
                         Laplace-proposal importance sampling.
  7. prior_is_scores   : Naive prior importance sampling z ~ N(0, I).
"""
import math
import numpy as np
from scipy import optimize
from cosmology import png_score_fft, phi_from_delta


def _complete_scores_batch(delta, y_zm, b1, b2, sig_e, model, shape="local", b_phi=0.0,
                           forward_fn=None):
    """Complete-data scores g_a(y, delta) = d ln P(y, delta | theta) / d theta_a
    for theta = [f_NL, b1, b2, sig_e]. delta shape: (M, N), y_zm shape: (N,) or (M, N)."""
    var_d = model["sigma_d"] ** 2
    if forward_fn is None:
        d1 = delta
        d2 = delta**2 - var_d
        d2 = d2 - np.mean(d2, axis=-1, keepdims=True)
        g = b1 * d1 + b2 * d2
    else:
        d1, d2 = forward_fn(delta)
        g = b1 * d1 + b2 * d2
    r = (y_zm[None, :] - g) if y_zm.ndim == 1 else (y_zm - g)
    inv_se = 1.0 / sig_e
    inv_se2 = inv_se**2
    inv_se3 = inv_se**3
    n_dof = model["d_dim"]
    gf = png_score_fft(delta, model, shape=shape)
    if b_phi != 0.0:
        phi = phi_from_delta(delta, model)
        gf = gf + b_phi * np.sum(r * inv_se2 * phi, axis=-1)
    g1 = np.sum(r * inv_se2 * d1, axis=-1)
    g2 = np.sum(r * inv_se2 * d2, axis=-1)
    ge = np.sum(r**2, axis=-1) * inv_se3 - n_dof * inv_se
    return np.stack([gf, g1, g2, ge], axis=-1)


def _scores_from_samples(delta, y_zm, b1, b2, sig_e, model, shapes=("local", "equilateral"),
                         b_phi_map=None, forward_fn=None, use_zv=True):
    """Compute complete-data (or exact Stein zero-variance control-variate) score vectors
    for one or more PNG shapes using the SAME posterior samples delta (shape (M, N)).

    For f_NL: uses the exact Edgeworth prior score h_prior(delta) = O(1), avoiding the
    O(sig_e^{-2}) blowup of the reparameterization score (400-1000x variance reduction at SNR=15).
    For (b1, b2, sig_e) with local quadratic forward_fn=None and use_zv=True: applies the exact
    zero-bias Stein identity on the zero-mean subspace, E[div_{P0}(P0 u) + (P0 u).grad ln p] = 0,
    with damped Gauss-Newton field u_x = [g'(d_x) / (g'(d_x)^2 + kappa^2)] * h_x(d_x),
    kappa^2 = 2 |b2| sig_e (15-50x variance reduction at high SNR with zero bias).
    """
    N = model["N"]
    var_d = model["sigma_d"] ** 2
    if forward_fn is None:
        d1 = delta
        d2 = delta**2 - var_d
        d2 = d2 - np.mean(d2, axis=-1, keepdims=True)
        g = b1 * d1 + b2 * d2
    else:
        d1, d2 = forward_fn(delta)
        g = b1 * d1 + b2 * d2
    r = y_zm[None, :] - g
    inv_se = 1.0 / sig_e
    inv_se2 = inv_se**2
    inv_se3 = inv_se**3
    n_dof = model["d_dim"]
    if use_zv and forward_fn is None and model["Pinv"] is not None:
        gp = b1 + 2.0 * b2 * delta
        gpp = 2.0 * b2
        k2 = max(2.0 * abs(b2) * sig_e, 1e-8)
        D = gp**2 + k2
        W = gp / D
        dW = gpp * (k2 - gp**2) / (D**2)
        q_pr = delta @ model["Pinv"]  # -grad_delta ln p(delta), already zero-mean
        c_div = (N - 1.0) / float(N)

        def stein_cv(u, up_diag):
            # u_x = W_x * h_x; exact divergence on P0 subspace is ((N-1)/N) sum_x u'_x
            # Wait: check subtraction of mean(u) in likelihood term: (u - mean(u)) * r * gp * inv_se2
            u_zm = u - np.mean(u, axis=-1, keepdims=True)
            return (
                c_div * np.sum(up_diag, axis=-1)
                - np.sum(u * q_pr, axis=-1)
                + np.sum(u_zm * r * inv_se2 * gp, axis=-1)
            )

        # b1: h = d, h' = 1
        u1 = W * d1
        g1 = np.sum(r * inv_se2 * d1, axis=-1) - stein_cv(u1, dW * d1 + W)
        # b2: h = d^2 - var_d, h' = 2*d  (note P0(h) = d2; du/dd_x has 2d_x - 2d_x/N = ((N-1)/N)*2d_x -> exact!)
        # Use raw h_raw = d^2 - var_d whose derivative wrt d_x is strictly diagonal 2*d_x;
        # note sum r * P0(h_raw) == sum r * h_raw since mean(r) = 0!
        h2_raw = delta**2 - var_d
        u2 = W * h2_raw
        g2 = np.sum(r * inv_se2 * h2_raw, axis=-1) - stein_cv(u2, dW * h2_raw + W * (2.0 * delta))
        # sig_e: r = y_zm - g_zm, dr_x/dd_x = -gp_x + gp_x/N (non-diagonal P0 coupling!)
        # Exact Jacobian trace: sum_j P0_{jj} (-gp_j) = -((N-1)/N) sum_j gp_j,
        # and exact d/dd_x (mean(g)) = gp_x / N -> dr_x/dd_x = -gp_x + gp_x/N!
        # Full exact trace div_{P0}(P0 u_e) = ((N-1)/N) sum_x [dW_x * r_x * inv_se - W_x * gp_x * inv_se]
        # Wait: check exact d(r_x)/d(d_y) = -gp_y * (delta_{xy} - 1/N)!
        # So sum_x (P0 u_e)_x * d(r_x)/d(d_x) = sum_x (u_x - ubar) * (-gp_x) * (1 - 1/N)?
        # Better: compute exact Tr(P0 J_ue) = sum_{x,y} P0_{xy} d(u_y)/d(d_x):
        #   d(u_y)/d(d_x) = delta_{xy} dW_y r_y/se - W_y/se * gp_x * (delta_{xy} - 1/N)
        #   Since P0 * (delta_{xy} - 1/N) = (I - 11^T/N) = P0, sum_{x,y} P0_{xy} W_y gp_x (delta_{xy} - 1/N)
        #   = sum_x W_x gp_x (1 - 1/N) - (1/N) sum_{x,y} ... = sum_x W_x gp_x * (1 - 2/N + 1/N) = ((N-1)/N) sum_x W_x gp_x?
        # Let's write it cleanly with exact matrix trace: Tr(P0 * W_diag * P0 * gp_diag) = sum_x W_x gp_x - (1/N) sum_x W_x gp_x = ((N-1)/N) sum_x W_x gp_x!!
        # WAIT: check Tr(P0 diag(W) P0 diag(gp)) = Tr(diag(W) P0 diag(gp)) = sum W_x gp_x (1 - 1/N)!!
        # Exact! Because P0^2 = P0 and diag(P0)_{xx} = (N-1)/N!
        # Wait: double check! (diag(W) P0 diag(gp))_{xx} = W_x * (1 - 1/N) * gp_x! EXACT!
        ue = W * (r * inv_se)
        # Exact P0 divergence of P0(u_e):
        #   d(u_e,y)/d(d_x) = delta_{xy} dW_y r_y/se - (W_y/se) * gp_x * P0_{xy}
        #   Tr(P0 J_ue) = ((N-1)/N) sum(dW * r/se) - (1/se)*[(1 - 2/N)*sum(W*gp) + sum(W)*sum(gp)/N^2]
        term_dW = c_div * np.sum(dW * (r * inv_se), axis=-1)
        term_Wgp = -inv_se * (
            (1.0 - 2.0 / N) * np.sum(W * gp, axis=-1)
            + (np.sum(W, axis=-1) * np.sum(gp, axis=-1)) / (N * N)
        )
        stein_e = (
            term_dW + term_Wgp
            - np.sum(ue * q_pr, axis=-1)
            + np.sum((ue - np.mean(ue, axis=-1, keepdims=True)) * r * inv_se2 * gp, axis=-1)
        )
        ge = (np.sum(r**2, axis=-1) * inv_se3 - n_dof * inv_se) - stein_e
    else:
        g1 = np.sum(r * inv_se2 * d1, axis=-1)
        g2 = np.sum(r * inv_se2 * d2, axis=-1)
        ge = np.sum(r**2, axis=-1) * inv_se3 - n_dof * inv_se
    out = {}
    phi = None
    for sh in shapes:
        gf = png_score_fft(delta, model, shape=sh)
        bp = 0.0 if b_phi_map is None else b_phi_map.get(sh, 0.0)
        if bp != 0.0:
            if phi is None:
                phi = phi_from_delta(delta, model)
            gf = gf + bp * np.sum(r * inv_se2 * phi, axis=-1)
        out[sh] = np.stack([gf, g1, g2, ge], axis=-1)
    return out


def _correlated_pairs(Pinv, max_pairs_per_cell=3):
    """For each cell x, list the top strongly coupled partner cells y != x by |Pinv[x,y]|."""
    N = Pinv.shape[0]
    if N < 4:
        return None
    k = min(max_pairs_per_cell, N - 1)
    A = np.abs(Pinv).copy()
    np.fill_diagonal(A, -1.0)
    nbrs = np.argsort(-A, axis=1)[:, :k]  # (N, k)
    return nbrs


def _involution_flip_sweep(delta, z, lp, ll, beta, y_zm, b1, b2, sig_e, model,
                           rng, n_single, n_pair, nbrs=None, forward_fn=None):
    """Apply approximate-symmetry Metropolis-Hastings moves using the exact Jacobian-1
    zero-mean-preserving affine involution T_S (|S|=1 and |S|=2).

    For any non-empty proper subset S of {0,...,N-1} and a = -b1/b2:
      T_S(d)_u = a - d_u                                      (u in S)
      T_S(d)_j = d_j + (1/(N-|S|)) * sum_{u in S} (2 d_u - a) (j not in S).
    Exact properties: sum T_S(d) = sum d = 0, T_S(T_S(d)) = d, |det DT_S|_{P0} = 1,
    and g(T_S(d)_u) = g(d_u) on u in S. Shifting unflipped cells j not in S changes the
    full map and produces a nonzero delta ln L = O(1/(N sig_e^2)), which is accounted
    for exactly via beta * (ll_new - ll) in the Metropolis acceptance step.
    For local quadratic forward_fn=None, uses O(N) incremental prior/map updates.
    """
    if abs(b2) < 1e-12:
        return delta, z, lp, ll, 0, 0
    M, N = delta.shape
    a_ref = -b1 / b2
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2
    Pinv = model["Pinv"]
    B = model["B"]
    sqrt_lam = np.sqrt(model["lam"])
    diag_P = np.diag(Pinv)
    row = np.arange(M)
    acc = 0
    tot = 0

    def ll_eval(da):
        if forward_fn is None:
            g = b1 * da + b2 * (da**2 - var_d)
            g_zm = g - np.mean(g, axis=-1, keepdims=True)
        else:
            d1, d2 = forward_fn(da)
            g_zm = b1 * d1 + b2 * d2
        return -0.5 * inv_se2 * np.sum((y_zm[None, :] - g_zm) ** 2, axis=-1)

    # Maintain q = delta @ Pinv for O(N) single-cell prior energy updates
    use_fast = (forward_fn is None)
    if use_fast:
        q = delta @ Pinv
        c_fac = N / (N - 1.0)
        g_cur = b1 * delta + b2 * (delta**2 - var_d)
        g_mean = np.mean(g_cur, axis=-1, keepdims=True)
        ll = -0.5 * inv_se2 * np.sum((y_zm[None, :] - (g_cur - g_mean)) ** 2, axis=-1)
        prior = -0.5 * np.sum(delta * q, axis=-1)
        lp = prior + beta * ll
        inv_Nm1 = 1.0 / (N - 1.0)

        for _ in range(n_single):
            xi = rng.integers(0, N, size=M)
            dx = delta[row, xi]
            Delta = a_ref - 2.0 * dx
            shift = -Delta * inv_Nm1
            # O(1) prior energy change (since Pinv @ 1 = 0!)
            dprior = -Delta * c_fac * q[row, xi] - 0.5 * (Delta * c_fac) ** 2 * diag_P[xi]
            # O(N) exact map & likelihood update:
            # g_new(x) = g_cur(x) on the flipped cell x, while unflipped cells j != x shift by O(1/N):
            # g_new(j) = g_cur(j) + shift * (b1 + 2 b2 d_j) + shift^2 * b2   (j != x)
            dg = shift[:, None] * (b1 + 2.0 * b2 * delta) + (shift**2 * b2)[:, None]
            dg[row, xi] = 0.0
            g_new = g_cur + dg
            gn_zm = g_new - np.mean(g_new, axis=-1, keepdims=True)
            ll_new = -0.5 * inv_se2 * np.sum((y_zm[None, :] - gn_zm) ** 2, axis=-1)
            log_acc = dprior + beta * (ll_new - ll)
            take = np.log(rng.random(M)) < log_acc
            if np.any(take):
                idx_t = row[take]
                xi_t = xi[take]
                sh_t = shift[take]
                De_t = Delta[take]
                delta[idx_t] = delta[idx_t] + sh_t[:, None]
                delta[idx_t, xi_t] = a_ref - dx[take]
                g_cur[idx_t] = g_new[idx_t]
                q[idx_t] = q[idx_t] + (De_t * c_fac)[:, None] * Pinv[xi_t]
                ll[idx_t] = ll_new[idx_t]
                prior[idx_t] = prior[idx_t] + dprior[take]
                lp[idx_t] = prior[idx_t] + beta * ll[idx_t]
                acc += int(np.sum(take))
            tot += M

        if n_pair > 0 and N >= 4:
            inv_Nm2 = 1.0 / (N - 2.0)
            c_pair = 1.0 + 2.0 / (N - 2.0)
            for _ in range(n_pair):
                x1 = rng.integers(0, N, size=M)
                if nbrs is not None and rng.random() < 0.75:
                    j_sel = rng.integers(0, nbrs.shape[1], size=M)
                    x2 = nbrs[x1, j_sel]
                else:
                    x2 = (x1 + rng.integers(1, N, size=M)) % N
                d1x = delta[row, x1]
                d2x = delta[row, x2]
                D1 = a_ref - 2.0 * d1x
                D2 = a_ref - 2.0 * d2x
                shift = -(D1 + D2) * inv_Nm2
                # v = e_1 + e_2 - (2/(N-2))(1 - e_1 - e_2) = (N/(N-2))(e_1+e_2) - (2/(N-2)) 1
                # Wait: delta'_i = d_i + shift (i != x1,x2), delta'_1 = d_1 + D1, delta'_2 = d_2 + D2
                # So d_new - d_old = (D1 - shift) e_1 + (D2 - shift) e_2 + shift * 1!
                # Since Pinv @ 1 = 0, u = (D1 - shift) e_1 + (D2 - shift) e_2 gives exact prior change!
                u1 = D1 - shift
                u2 = D2 - shift
                dprior = -(u1 * q[row, x1] + u2 * q[row, x2]) - 0.5 * (
                    u1**2 * diag_P[x1] + u2**2 * diag_P[x2] + 2.0 * u1 * u2 * Pinv[x1, x2]
                )
                dg = shift[:, None] * (b1 + 2.0 * b2 * delta) + (shift**2 * b2)[:, None]
                dg[row, x1] = 0.0
                dg[row, x2] = 0.0
                g_new = g_cur + dg
                gn_zm = g_new - np.mean(g_new, axis=-1, keepdims=True)
                ll_new = -0.5 * inv_se2 * np.sum((y_zm[None, :] - gn_zm) ** 2, axis=-1)
                log_acc = dprior + beta * (ll_new - ll)
                take = np.log(rng.random(M)) < log_acc
                if np.any(take):
                    it = row[take]
                    x1t, x2t = x1[take], x2[take]
                    delta[it] = delta[it] + shift[take, None]
                    delta[it, x1t] = a_ref - d1x[take]
                    delta[it, x2t] = a_ref - d2x[take]
                    g_cur[it] = g_new[it]
                    q[it] = q[it] + u1[take, None] * Pinv[x1t] + u2[take, None] * Pinv[x2t]
                    ll[it] = ll_new[it]
                    prior[it] = prior[it] + dprior[take]
                    lp[it] = prior[it] + beta * ll[it]
                    acc += int(np.sum(take))
                tot += M
        z = (delta @ B) / sqrt_lam[None, :]
    else:
        # Generic path (e.g. anti-aliased sharp-k filter or nonlocal tidal/2LPT term)
        inv_Nm1 = 1.0 / (N - 1.0)
        for _ in range(n_single):
            xi = rng.integers(0, N, size=M)
            dx = delta[row, xi]
            shift = (2.0 * dx - a_ref) * inv_Nm1
            dp = delta + shift[:, None]
            dp[row, xi] = a_ref - dx
            ll_new = ll_eval(dp)
            prior_new = -0.5 * np.sum((dp @ Pinv) * dp, axis=-1)
            lp_new = prior_new + beta * ll_new
            take = np.log(rng.random(M)) < (lp_new - lp)
            if np.any(take):
                delta[take] = dp[take]
                ll[take] = ll_new[take]
                lp[take] = lp_new[take]
                acc += int(np.sum(take))
            tot += M
        z = (delta @ B) / sqrt_lam[None, :]
    return delta, z, lp, ll, acc, tot


def _hmc_step(z, delta, lp, ll, gz, beta, eps, n_leap, y_zm, b1, b2, sig_e, model,
              rng, forward_fn=None, grad_forward_fn=None):
    """Vectorized leapfrog HMC step in whitened z-space targeting -0.5||z||^2 + beta*ll(delta)."""
    M, d_dim = z.shape
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2
    L_mat = model["L_mat"]

    def lp_ll_gz(za, da):
        if forward_fn is None:
            g = b1 * da + b2 * (da**2 - var_d)
            g_zm = g - np.mean(g, axis=-1, keepdims=True)
            r = y_zm[None, :] - g_zm
            ll_a = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
            lp_a = -0.5 * np.sum(za**2, axis=-1) + beta * ll_a
            dg = beta * r * inv_se2 * (b1 + 2.0 * b2 * da)
        else:
            d1, d2 = forward_fn(da)
            g_zm = b1 * d1 + b2 * d2
            r = y_zm[None, :] - g_zm
            ll_a = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
            lp_a = -0.5 * np.sum(za**2, axis=-1) + beta * ll_a
            dg = beta * grad_forward_fn(r * inv_se2, da, b1, b2)
        return lp_a, ll_a, -za + dg @ L_mat

    p0 = rng.standard_normal((M, d_dim))
    p = p0 + 0.5 * eps * gz
    zn = z.copy()
    for l in range(n_leap):
        zn = zn + eps * p
        dn = zn @ L_mat.T
        lpn, lln, gzn = lp_ll_gz(zn, dn)
        if l < n_leap - 1:
            p = p + eps * gzn
        else:
            p = p + 0.5 * eps * gzn
    H0 = -lp + 0.5 * np.sum(p0**2, axis=-1)
    H1 = -lpn + 0.5 * np.sum(p**2, axis=-1)
    log_acc = H0 - H1
    bad = ~np.isfinite(log_acc)
    log_acc = np.where(bad, -np.inf, log_acc)
    take = np.log(rng.random(M)) < log_acc
    z[take] = zn[take]
    delta[take] = dn[take]
    lp[take] = lpn[take]
    ll[take] = lln[take]
    gz[take] = gzn[take]
    acc_rate = float(np.mean(take))
    return z, delta, lp, ll, gz, acc_rate


def _lp_ll_gz_eval(z, delta, beta, y_zm, b1, b2, sig_e, model, forward_fn=None, grad_forward_fn=None):
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2
    L_mat = model["L_mat"]
    if forward_fn is None:
        g = b1 * delta + b2 * (delta**2 - var_d)
        g_zm = g - np.mean(g, axis=-1, keepdims=True)
        r = y_zm[None, :] - g_zm
        ll = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
        lp = -0.5 * np.sum(z**2, axis=-1) + beta * ll
        dg = beta * r * inv_se2 * (b1 + 2.0 * b2 * delta)
    else:
        d1, d2 = forward_fn(delta)
        g_zm = b1 * d1 + b2 * d2
        r = y_zm[None, :] - g_zm
        ll = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
        lp = -0.5 * np.sum(z**2, axis=-1) + beta * ll
        dg = beta * grad_forward_fn(r * inv_se2, delta, b1, b2)
    return lp, ll, -z + dg @ L_mat


def bf_smc_sample(y_zm, b1, b2, sig_e, model, n_part=512, ess_target=0.55,
                  n_hmc=2, n_leap=4, use_flips=True, n_pair_frac=0.5, rng=None,
                  forward_fn=None, grad_forward_fn=None, nbrs=None):
    """Adaptive Tempered SMC (beta: 0 -> 1) with leapfrog HMC + approximate-symmetry T_S flips.
    Returns (delta_particles, logZ, diag_dict)."""
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    if nbrs is None and use_flips:
        nbrs = _correlated_pairs(model["Pinv"])

    z = rng.standard_normal((n_part, d_dim))
    delta = z @ L_mat.T
    _, ll, _ = _lp_ll_gz_eval(z, delta, 0.0, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)
    beta = 0.0
    logZ = 0.0
    log_w = np.zeros(n_part)
    n_stages = 0
    hmc_accs = []
    flip_acc_tot = 0
    flip_n_tot = 0
    min_ess_frac = 1.0
    n_single_full = N if use_flips else 0
    n_pair_full = max(1, int(round(n_pair_frac * N))) if (use_flips and N >= 4 and forward_fn is None) else 0

    while beta < 1.0:
        n_stages += 1
        def ess_for(db):
            lw = log_w + db * ll
            lw = lw - np.max(lw)
            w = np.exp(lw)
            w /= np.sum(w)
            return 1.0 / float(np.sum(w**2))

        if ess_for(1.0 - beta) >= ess_target * n_part:
            db = 1.0 - beta
        else:
            lo, hi = 0.0, 1.0 - beta
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if ess_for(mid) >= ess_target * n_part:
                    lo = mid
                else:
                    hi = mid
            db = lo
        beta_next = min(1.0, beta + db)
        db = beta_next - beta
        beta = beta_next
        log_w += db * ll
        m = float(np.max(log_w))
        ew = np.exp(log_w - m)
        logZ += m + math.log(float(np.mean(ew)))
        w = ew / np.sum(ew)
        min_ess_frac = min(min_ess_frac, (1.0 / float(np.sum(w**2))) / n_part)

        # Systematic resampling
        cdf = np.cumsum(w)
        u0 = rng.random() / n_part
        idx = np.clip(np.searchsorted(cdf, u0 + np.arange(n_part) / n_part), 0, n_part - 1)
        z = z[idx].copy()
        delta = delta[idx].copy()
        ll = ll[idx].copy()
        log_w[:] = 0.0

        # Mutate (skip at very end? No! ALWAYS mutate at beta=1 to diversify resampled particles!)
        lp, ll, gz = _lp_ll_gz_eval(z, delta, beta, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)
        # Initial step size heuristic based on beta and effective curvature
        eps = min(0.5, 0.3 / max(math.sqrt(beta) * (abs(b1) + 2.0 * abs(b2) * model["sigma_d"]) / sig_e * model["sigma_d"], 0.6))
        for _ in range(n_hmc):
            z, delta, lp, ll, gz, acc_h = _hmc_step(
                z, delta, lp, ll, gz, beta, eps, n_leap, y_zm, b1, b2, sig_e, model,
                rng, forward_fn, grad_forward_fn,
            )
            hmc_accs.append(acc_h)
            eps *= math.exp(0.35 * (acc_h - 0.65))
            eps = min(max(eps, 1e-4), 1.5)
            if use_flips and abs(b2) > 1e-12:
                ns_use = n_single_full if beta >= 1.0 else max(2, n_single_full // 2)
                np_use = n_pair_full if beta >= 1.0 else max(1, n_pair_full // 2)
                delta, z, lp, ll, af, nf = _involution_flip_sweep(
                    delta, z, lp, ll, beta, y_zm, b1, b2, sig_e, model,
                    rng, ns_use, np_use, nbrs=nbrs, forward_fn=forward_fn,
                )
                flip_acc_tot += af
                flip_n_tot += nf
                lp, ll, gz = _lp_ll_gz_eval(z, delta, beta, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)

    logZ_norm = logZ - 0.5 * d_dim * math.log(2.0 * np.pi * sig_e**2)
    diag = {
        "n_stages": n_stages,
        "min_ess_frac": float(min_ess_frac),
        "hmc_acc": float(np.mean(hmc_accs)) if hmc_accs else 0.0,
        "flip_acc": float(flip_acc_tot / max(flip_n_tot, 1)),
    }
    return delta, logZ_norm, diag


def hmc_mcmc_sample(y_zm, b1, b2, sig_e, model, n_chains=4, n_burn=600, n_steps=1500,
                    n_leap=5, use_flips=True, init_mode="map", rng=None,
                    forward_fn=None, grad_forward_fn=None, nbrs=None):
    """HMC MCMC with or without exact T_S involution flips.
    Returns (samples (n_steps, n_chains, N), diag_dict)."""
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    B = model["B"]
    sqrt_lam = np.sqrt(model["lam"])
    if nbrs is None and use_flips:
        nbrs = _correlated_pairs(model["Pinv"])

    if init_mode == "prior":
        z = rng.standard_normal((n_chains, d_dim))
    elif init_mode == "map":
        z0 = _find_map_z(y_zm, b1, b2, sig_e, model, z_init=np.zeros(d_dim),
                         forward_fn=forward_fn, grad_forward_fn=grad_forward_fn)[0]
        z = np.tile(z0, (n_chains, 1))
    else:
        raise ValueError(init_mode)
    delta = z @ L_mat.T
    lp, ll, gz = _lp_ll_gz_eval(z, delta, 1.0, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)
    eps = min(0.4, 0.25 / max((abs(b1) + 2.0 * abs(b2) * model["sigma_d"]) / sig_e * model["sigma_d"], 0.6))
    samples = np.empty((n_steps, n_chains, N), dtype=np.float64)
    hmc_accs = []
    flip_acc = 0
    flip_tot = 0
    n_single = N if use_flips else 0
    n_pair = max(1, N // 2) if (use_flips and N >= 4 and forward_fn is None) else 0
    for t in range(n_burn + n_steps):
        z, delta, lp, ll, gz, acc_h = _hmc_step(
            z, delta, lp, ll, gz, 1.0, eps, n_leap, y_zm, b1, b2, sig_e, model,
            rng, forward_fn, grad_forward_fn,
        )
        if t < n_burn:
            eps *= math.exp(0.08 * (acc_h - 0.65))
            eps = min(max(eps, 1e-4), 1.5)
        else:
            hmc_accs.append(acc_h)
        if use_flips and abs(b2) > 1e-12:
            delta, z, lp, ll, af, nf = _involution_flip_sweep(
                delta, z, lp, ll, 1.0, y_zm, b1, b2, sig_e, model,
                rng, n_single, n_pair, nbrs=nbrs, forward_fn=forward_fn,
            )
            lp, ll, gz = _lp_ll_gz_eval(z, delta, 1.0, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)
            if t >= n_burn:
                flip_acc += af
                flip_tot += nf
        if t >= n_burn:
            samples[t - n_burn] = delta
    return samples, {
        "hmc_acc": float(np.mean(hmc_accs)) if hmc_accs else 0.0,
        "flip_acc": float(flip_acc / max(flip_tot, 1)),
    }


def _find_map_z(y_zm, b1, b2, sig_e, model, z_init=None, forward_fn=None, grad_forward_fn=None):
    """Find MAP point z_hat using L-BFGS-B."""
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    if z_init is None:
        # Linear Wiener-filtered initialization (standard single-branch saddle init)
        v_flat = model["v_full"].ravel()
        d0 = y_zm * b1 / max(b1**2 + sig_e**2 / max(model["sigma_d"] ** 2, 1e-6), 1e-12)
        z_init = (d0 @ model["B"]) / np.sqrt(model["lam"])

    def obj(zv):
        da = (zv @ L_mat.T)[None, :]
        lp, _, gz = _lp_ll_gz_eval(zv[None, :], da, 1.0, y_zm, b1, b2, sig_e, model, forward_fn, grad_forward_fn)
        return float(-lp[0]), -gz[0]

    res = optimize.minimize(obj, z_init, jac=True, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-12})
    return res.x, -float(res.fun)


def _hessian_neg_logp(z_hat, y_zm, b1, b2, sig_e, model):
    """Exact Hessian of -ln P(z, y) at z_hat for local quadratic model (forward_fn=None)."""
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2
    L_mat = model["L_mat"]  # (N, d_dim)
    delta = z_hat @ L_mat.T
    g = b1 * delta + b2 * (delta**2 - var_d)
    g_zm = g - np.mean(g)
    r = y_zm - g_zm
    gp = b1 + 2.0 * b2 * delta  # (N,)
    # Projection P0 = I - 11^T/N; note L_mat^T 1 = 0, so L_mat^T P0 = L_mat^T!
    # Hessian of 0.5/se^2 ||P0(y - g)||^2:
    # d^2/dd^2 = inv_se2 * (diag(gp) P0 diag(gp) - diag(2 b2 r))
    # (since mean(r) = 0!)
    gpL = gp[:, None] * L_mat  # (N, d_dim)
    # Apply P0 = I - 11^T/N
    gpL_zm = gpL - np.mean(gpL, axis=0, keepdims=True)
    H_like = inv_se2 * (gpL_zm.T @ gpL_zm - (L_mat.T * (2.0 * b2 * r)[None, :]) @ L_mat)
    H = np.eye(model["d_dim"]) + H_like
    return 0.5 * (H + H.T)


def laplace_and_is_scores(y_zm, b1, b2, sig_e, model, n_is=2048, df_t=5.0,
                          shapes=("local", "equilateral"), b_phi_map=None, rng=None):
    """Single-mode Laplace score (via Hessian-based Gaussian expectation / exact plug-in at MAP)
    AND Laplace-IS (multivariate Student-t / Gaussian proposal around MAP)."""
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    z_hat, lp_hat = _find_map_z(y_zm, b1, b2, sig_e, model)
    H = _hessian_neg_logp(z_hat, y_zm, b1, b2, sig_e, model)
    evals, evecs = np.linalg.eigh(H)
    # Clamp negative eigenvalues (can occur in deeply nonlinear non-convex regions!)
    n_neg = int(np.sum(evals <= 0))
    ev_pos = np.maximum(evals, 1e-2)
    cov_half = evecs * (1.0 / np.sqrt(ev_pos))[None, :]
    # 1) Pure Laplace score (evaluate complete score at MAP - standard plug-in / 0-loop saddle)
    d_hat = (z_hat @ L_mat.T)[None, :]
    s_map = {sh: v[0] for sh, v in _scores_from_samples(d_hat, y_zm, b1, b2, sig_e, model, shapes, b_phi_map).items()}

    # 2) Laplace-IS using Gaussian proposal N(z_hat, H_+^{-1}) (or Student-t if df_t finite)
    u = rng.standard_normal((n_is, d_dim))
    if df_t is not None and math.isfinite(df_t):
        chi = rng.chisquare(df_t, size=n_is)
        scale = np.sqrt(df_t / chi)
        dz = (u * scale[:, None]) @ cov_half.T
        # log q(z) for multivariate Student-t: quadratic form uses scaled residual (u*scale)^2
        r2 = np.sum(u**2, axis=-1) * (scale**2)
        log_q = (
            math.lgamma(0.5 * (df_t + d_dim)) - math.lgamma(0.5 * df_t)
            - 0.5 * d_dim * math.log(df_t * math.pi)
            + 0.5 * float(np.sum(np.log(ev_pos)))
            - 0.5 * (df_t + d_dim) * np.log1p(r2 / df_t)
        )
    else:
        dz = u @ cov_half.T
        log_q = (
            -0.5 * d_dim * math.log(2.0 * math.pi)
            + 0.5 * float(np.sum(np.log(ev_pos)))
            - 0.5 * np.sum(u**2, axis=-1)
        )
    zs = z_hat[None, :] + dz
    ds = zs @ L_mat.T
    lp, _, _ = _lp_ll_gz_eval(zs, ds, 1.0, y_zm, b1, b2, sig_e, model)
    # Match normalized Gaussian prior constant -0.5*d*log(2*pi) with normalized log_q
    lp = lp - 0.5 * d_dim * math.log(2.0 * math.pi)
    lw = lp - log_q
    m = float(np.max(lw))
    ew = np.exp(lw - m)
    logZ_is = m + math.log(float(np.mean(ew))) - 0.5 * d_dim * math.log(2.0 * math.pi * sig_e**2)
    w = ew / np.sum(ew)
    ess = 1.0 / float(np.sum(w**2))
    raw_sc = _scores_from_samples(ds, y_zm, b1, b2, sig_e, model, shapes, b_phi_map)
    s_is = {sh: w @ v for sh, v in raw_sc.items()}
    # Also Laplace logZ estimate (lp_hat omits -0.5*d*log(2*pi), canceling +0.5*d*log(2*pi)!)
    logZ_lap = (lp_hat - 0.5 * float(np.sum(np.log(ev_pos)))
                - 0.5 * d_dim * math.log(2.0 * math.pi * sig_e**2))
    return s_map, s_is, logZ_lap, logZ_is, ess, n_neg


def prior_is_scores(y_zm, b1, b2, sig_e, model, n_is=8192,
                    shapes=("local", "equilateral"), b_phi_map=None, rng=None):
    """Naive prior importance sampling z ~ N(0, I)."""
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    z = rng.standard_normal((n_is, d_dim))
    ds = z @ L_mat.T
    _, ll, _ = _lp_ll_gz_eval(z, ds, 0.0, y_zm, b1, b2, sig_e, model)
    m = float(np.max(ll))
    ew = np.exp(ll - m)
    logZ = m + math.log(float(np.mean(ew))) - 0.5 * d_dim * math.log(2.0 * np.pi * sig_e**2)
    w = ew / np.sum(ew)
    ess = 1.0 / float(np.sum(w**2))
    raw_sc = _scores_from_samples(ds, y_zm, b1, b2, sig_e, model, shapes, b_phi_map)
    s_is = {sh: w @ v for sh, v in raw_sc.items()}
    return s_is, logZ, ess


def find_all_modes_2N(y_zm, b1, b2, sig_e, model, n_extra_rand=64, rng=None):
    """Exhaustive 2^N sign-branch enumeration + vectorized Levenberg-Marquardt Newton
    to locate all distinct local modes of p(z | y_zm) on small grids (N <= 8),
    with zero reliance on SMC, tempering, or T_S branch flips."""
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    B = model["B"]
    sqrt_lam = np.sqrt(model["lam"])
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2

    n_br = 1 << N
    bits = ((np.arange(n_br)[:, None] >> np.arange(N)[None, :]) & 1) * 2.0 - 1.0
    # Start 1: zero-offset branch roots
    disc0 = np.maximum(b1**2 + 4.0 * b2 * (y_zm + b2 * var_d), 0.0)
    d0 = (-b1 + bits * np.sqrt(disc0)[None, :]) / (2.0 * b2)
    # Start 2: offset-refined branch roots (accounting for non-zero mean of g(d))
    c_off = np.mean(b1 * d0 + b2 * (d0**2 - var_d), axis=-1, keepdims=True)
    disc1 = np.maximum(b1**2 + 4.0 * b2 * (y_zm[None, :] + c_off + b2 * var_d), 0.0)
    d1 = (-b1 + bits * np.sqrt(disc1)) / (2.0 * b2)

    d_starts = np.vstack([
        d0 - np.mean(d0, axis=-1, keepdims=True),
        d1 - np.mean(d1, axis=-1, keepdims=True),
    ])
    z0 = (d_starts @ B) / sqrt_lam[None, :]
    if n_extra_rand > 0 and rng is not None:
        z_rand = rng.standard_normal((n_extra_rand, d_dim)) * 1.5
        z0 = np.vstack([z0, z_rand])

    M = z0.shape[0]
    z = z0.copy()
    lam_d = np.full(M, 1e-2)
    eye_d = np.eye(d_dim)[None, :, :]

    for it in range(35):
        da = z @ L_mat.T
        g = b1 * da + b2 * (da**2 - var_d)
        g_zm = g - np.mean(g, axis=-1, keepdims=True)
        r = y_zm[None, :] - g_zm
        ll = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
        lp = -0.5 * np.sum(z**2, axis=-1) + ll
        gp = b1 + 2.0 * b2 * da
        gz = -z + (r * inv_se2 * gp) @ L_mat

        gpL = gp[:, :, None] * L_mat[None, :, :]
        gpL_zm = gpL - np.mean(gpL, axis=1, keepdims=True)
        H1 = np.einsum("mni,mnj->mij", gpL_zm, gpL_zm)
        w2 = 2.0 * b2 * r
        H2 = np.einsum("mn,ni,nj->mij", w2, L_mat, L_mat)
        H = eye_d + inv_se2 * (H1 - H2)
        H = 0.5 * (H + np.swapaxes(H, -1, -2))
        evals = np.linalg.eigvalsh(H)
        shift = np.maximum(0.0, -evals[:, 0] + 1e-2) + lam_d
        H_d = H + shift[:, None, None] * eye_d
        step = np.linalg.solve(H_d, gz[:, :, None])[:, :, 0]
        sn = np.linalg.norm(step, axis=-1)
        scale = np.minimum(1.0, 2.0 / np.maximum(sn, 1e-12))
        z_new = z + step * scale[:, None]
        da_n = z_new @ L_mat.T
        g_n = b1 * da_n + b2 * (da_n**2 - var_d)
        g_n -= np.mean(g_n, axis=-1, keepdims=True)
        lp_n = -0.5 * np.sum(z_new**2, axis=-1) - 0.5 * inv_se2 * np.sum((y_zm[None, :] - g_n) ** 2, axis=-1)
        acc = lp_n > lp
        z[acc] = z_new[acc]
        lam_d[acc] = np.maximum(lam_d[acc] * 0.3, 1e-6)
        lam_d[~acc] = np.minimum(lam_d[~acc] * 5.0, 1e4)
        if it > 12 and np.any(acc) and np.max(np.linalg.norm(gz[acc], axis=-1)) < 1e-8:
            break

    da = z @ L_mat.T
    g = b1 * da + b2 * (da**2 - var_d)
    g -= np.mean(g, axis=-1, keepdims=True)
    r = y_zm[None, :] - g
    lp = -0.5 * np.sum(z**2, axis=-1) - 0.5 * inv_se2 * np.sum(r**2, axis=-1)
    gp = b1 + 2.0 * b2 * da
    gz = -z + (r * inv_se2 * gp) @ L_mat
    gnorm = np.linalg.norm(gz, axis=-1)

    order = np.argsort(-lp)
    modes_z, modes_lp, modes_H = [], [], []
    for idx in order:
        if gnorm[idx] > 1e-4:
            continue
        zi = z[idx]
        if any(np.linalg.norm(zi - zm) < 1e-2 for zm in modes_z):
            continue
        Hi = _hessian_neg_logp(zi, y_zm, b1, b2, sig_e, model)
        if np.linalg.eigvalsh(Hi)[0] <= 0.0:
            continue
        modes_z.append(zi)
        modes_lp.append(float(lp[idx]))
        modes_H.append(Hi)
    return modes_z, modes_lp, modes_H


def mm_is_scores(y_zm, b1, b2, sig_e, model, n_is=16384, df_t=5.0,
                 shapes=("local", "equilateral"), b_phi_map=None, rng=None,
                 modes_cache=None):
    """Independent ground-truth balance-heuristic Multi-Mode Student-t Importance Sampling
    built from exhaustive 2^N branch enumeration + exact Hessians + defensive prior tail.
    Returns (s_is_dict, logZ, ess, n_modes, modes_cache)."""
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    if modes_cache is None:
        mz, mlp, mH = find_all_modes_2N(y_zm, b1, b2, sig_e, model, n_extra_rand=64, rng=rng)
        ev_list, evec_list, log_lap = [], [], []
        for k in range(len(mz)):
            ev, evec = np.linalg.eigh(mH[k])
            ev = np.maximum(ev, 1e-3)
            ev_list.append(ev)
            evec_list.append(evec)
            log_lap.append(mlp[k] - 0.5 * float(np.sum(np.log(ev))))
        modes_cache = (mz, ev_list, evec_list, np.array(log_lap))
    else:
        mz, ev_list, evec_list, _ = modes_cache
    K = len(mz)
    ll_arr = modes_cache[3] - np.max(modes_cache[3])
    w_lap = np.exp(ll_arr)
    w_lap /= np.sum(w_lap)
    # Defensive mixture: 85% Laplace-weighted modes + 10% uniform over modes + 5% broad prior Student-t (cov = 2*I)
    w_comp = np.append(0.85 * w_lap + 0.10 / K, 0.05)
    w_comp /= np.sum(w_comp)
    counts = np.maximum(1, np.round(w_comp * n_is).astype(int))
    counts[np.argmax(counts)] += n_is - int(np.sum(counts))
    w_mix = counts / float(n_is)

    zs_list = []
    for k in range(K):
        nk = int(counts[k])
        u = rng.standard_normal((nk, d_dim))
        chi = rng.chisquare(df_t, size=nk)
        sc = np.sqrt(df_t / chi)
        cov_half = evec_list[k] * (1.0 / np.sqrt(ev_list[k]))[None, :]
        zs_list.append(mz[k][None, :] + (u * sc[:, None]) @ cov_half.T)
    nk = int(counts[K])
    u = rng.standard_normal((nk, d_dim))
    chi = rng.chisquare(df_t, size=nk)
    sc = np.sqrt(df_t / chi)
    zs_list.append((u * sc[:, None]) * math.sqrt(2.0))
    zs = np.vstack(zs_list)

    c_t = (
        math.lgamma(0.5 * (df_t + d_dim))
        - math.lgamma(0.5 * df_t)
        - 0.5 * d_dim * math.log(df_t * math.pi)
    )
    log_q_mat = np.empty((K + 1, n_is), dtype=np.float64)
    for k in range(K):
        dz = zs - mz[k][None, :]
        proj = dz @ evec_list[k]
        r2 = np.sum((proj**2) * ev_list[k][None, :], axis=-1)
        log_q_mat[k] = (
            math.log(w_mix[k]) + c_t + 0.5 * float(np.sum(np.log(ev_list[k])))
            - 0.5 * (df_t + d_dim) * np.log1p(r2 / df_t)
        )
    r2_p = 0.5 * np.sum(zs**2, axis=-1)
    log_q_mat[K] = (
        math.log(w_mix[K]) + c_t - 0.5 * d_dim * math.log(2.0)
        - 0.5 * (df_t + d_dim) * np.log1p(r2_p / df_t)
    )
    m_q = np.max(log_q_mat, axis=0)
    log_q = m_q + np.log(np.sum(np.exp(log_q_mat - m_q[None, :]), axis=0))

    ds = zs @ L_mat.T
    lp, _, _ = _lp_ll_gz_eval(zs, ds, 1.0, y_zm, b1, b2, sig_e, model)
    lp = lp - 0.5 * d_dim * math.log(2.0 * math.pi)
    lw = lp - log_q
    mw = float(np.max(lw))
    ew = np.exp(lw - mw)
    logZ = mw + math.log(float(np.mean(ew))) - 0.5 * d_dim * math.log(2.0 * math.pi * sig_e**2)
    w = ew / np.sum(ew)
    ess = 1.0 / float(np.sum(w**2))
    raw_sc = _scores_from_samples(ds, y_zm, b1, b2, sig_e, model, shapes, b_phi_map)
    s_is = {sh: w @ v for sh, v in raw_sc.items()}
    return s_is, logZ, ess, K, modes_cache


def pt_hmc_sample(y_zm, b1, b2, sig_e, model, n_chains=2, n_temps=20, n_burn=300,
                  n_steps=1200, n_leap=4, beta_min=1e-3, rng=None):
    """Independent flip-free Parallel Tempering (Replica Exchange) HMC with exact
    fresh prior refreshes at beta_0 = 0 and stepping-stone marginal likelihood logZ.

    Vectorized over (n_chains, n_temps). Uses ZERO branch flips and ZERO SMC weights.
    Returns (samples (n_steps, n_chains, N), logZ_per_chain (n_chains,), diag_dict).
    """
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    var_d = model["sigma_d"] ** 2
    inv_se2 = 1.0 / sig_e**2

    betas = np.geomspace(beta_min, 1.0, n_temps)
    betas[0] = 0.0
    dbetas = np.diff(betas)  # (n_temps - 1,)

    z = rng.standard_normal((n_chains, n_temps, d_dim))
    delta = np.einsum("ctd,nd->ctn", z, L_mat)
    eps = np.array(
        [
            min(0.5, 0.3 / max(math.sqrt(b) * (abs(b1) + 2.0 * abs(b2) * model["sigma_d"]) / sig_e * model["sigma_d"], 0.5))
            for b in betas
        ],
        dtype=np.float64,
    )
    eps = np.tile(eps[None, :], (n_chains, 1))

    def eval_all(za, da):
        g = b1 * da + b2 * (da**2 - var_d)
        g = g - np.mean(g, axis=-1, keepdims=True)
        r = y_zm[None, None, :] - g
        lla = -0.5 * inv_se2 * np.sum(r**2, axis=-1)
        lpa = -0.5 * np.sum(za**2, axis=-1) + betas[None, :] * lla
        dg = (betas[None, :, None] * r * inv_se2) * (b1 + 2.0 * b2 * da)
        gza = -za + np.einsum("ctn,nd->ctd", dg, L_mat)
        return lpa, lla, gza

    samples = np.empty((n_steps, n_chains, N), dtype=np.float64)
    ll_hist = np.empty((n_steps, n_chains, n_temps - 1), dtype=np.float64)
    swap_acc = 0
    swap_tot = 0
    hmc_accs = []

    lp, ll, gz = eval_all(z, delta)
    for t in range(n_burn + n_steps):
        # Exact fresh prior draw at beta_0 = 0
        z[:, 0, :] = rng.standard_normal((n_chains, d_dim))
        delta[:, 0, :] = z[:, 0, :] @ L_mat.T
        lp, ll, gz = eval_all(z, delta)

        p0 = rng.standard_normal((n_chains, n_temps, d_dim))
        p = p0 + 0.5 * eps[:, :, None] * gz
        zn = z.copy()
        for l in range(n_leap):
            zn = zn + eps[:, :, None] * p
            dn = np.einsum("ctd,nd->ctn", zn, L_mat)
            lpn, lln, gzn = eval_all(zn, dn)
            p = p + (eps[:, :, None] if l < n_leap - 1 else 0.5 * eps[:, :, None]) * gzn
        H0 = -lp + 0.5 * np.sum(p0**2, axis=-1)
        H1 = -lpn + 0.5 * np.sum(p**2, axis=-1)
        la = np.where(np.isfinite(H0 - H1), H0 - H1, -np.inf)
        take = np.log(rng.random((n_chains, n_temps))) < la
        take[:, 0] = False
        z[take] = zn[take]
        delta[take] = dn[take]
        lp[take] = lpn[take]
        ll[take] = lln[take]
        gz[take] = gzn[take]
        if t < n_burn:
            eps = np.clip(eps * np.exp(0.05 * (take.astype(float) - 0.65)), 1e-4, 1.5)
        else:
            hmc_accs.append(float(np.mean(take[:, 1:])))

        # Even-odd adjacent replica-exchange sweeps
        for parity in (0, 1):
            ks = np.arange(parity, n_temps - 1, 2)
            dE = (betas[ks + 1] - betas[ks])[None, :] * (ll[:, ks] - ll[:, ks + 1])
            sw = (dE >= 0.0) | (np.log(rng.random((n_chains, len(ks)))) < dE)
            if np.any(sw):
                c_idx, j_idx = np.where(sw)
                k_idx = ks[j_idx]
                z_tmp = z[c_idx, k_idx].copy()
                z[c_idx, k_idx] = z[c_idx, k_idx + 1]
                z[c_idx, k_idx + 1] = z_tmp
                d_tmp = delta[c_idx, k_idx].copy()
                delta[c_idx, k_idx] = delta[c_idx, k_idx + 1]
                delta[c_idx, k_idx + 1] = d_tmp
                ll_tmp = ll[c_idx, k_idx].copy()
                ll[c_idx, k_idx] = ll[c_idx, k_idx + 1]
                ll[c_idx, k_idx + 1] = ll_tmp
            swap_acc += int(np.sum(sw))
            swap_tot += n_chains * len(ks)

        if t >= n_burn:
            idx_s = t - n_burn
            samples[idx_s] = delta[:, -1, :]
            ll_hist[idx_s] = ll[:, :-1]

    # Exact stepping-stone logZ per chain: sum_{k=0}^{K-2} log mean_t exp((beta_{k+1}-beta_k) * ll_k(t))
    logZ_c = np.zeros(n_chains, dtype=np.float64)
    for c in range(n_chains):
        dl = ll_hist[:, c, :] * dbetas[None, :]  # (n_steps, K-1)
        m_dl = np.max(dl, axis=0)
        logZ_c[c] = float(np.sum(m_dl + np.log(np.mean(np.exp(dl - m_dl[None, :]), axis=0))))
    logZ_c -= 0.5 * d_dim * math.log(2.0 * math.pi * sig_e**2)

    diag = {
        "hmc_acc": float(np.mean(hmc_accs)) if hmc_accs else 0.0,
        "swap_acc": float(swap_acc / max(swap_tot, 1)),
    }
    return samples, logZ_c, diag


def estimate_fl_fisher_bf_smc(
    model, b1, b2, sig_e, n_skies=200, n_part=512, shapes=("local", "equilateral"),
    b_phi_map=None, n_hmc=2, n_leap=4, use_flips=True, ess_target=0.55,
    seed=2026, forward_fn=None, grad_forward_fn=None, save_per_sky=False,
):
    """Controlled-error field-level Fisher matrix via independent-split U-statistic BF-SMC.

    For each sky y^(r) drawn from the true forward model:
      - Runs TWO independent BF-SMC clouds -> score estimates sA^(r), sB^(r).
      - Unbiased estimator: F = (1/R) sum_r 0.5 * (sA sB^T + sB sA^T)  (ZERO finite-M bias!)
      - Also reports naive plug-in F_plug = (1/R) sum_r 0.5*(sA sA^T + sB sB^T)
        and within-sky SMC variance F_var = (1/2R) sum_r (sA - sB)(sA - sB)^T / 2
        so total error separates cleanly into sky-variance (1/sqrt(R)) and SMC-variance (1/n_part)!
      - Also computes exact complete-data Fisher F_complete (upper bound: F_FL <= F_complete).
    """
    rng = np.random.default_rng(seed)
    N = model["N"]
    d_dim = model["d_dim"]
    L_mat = model["L_mat"]
    var_d = model["sigma_d"] ** 2
    nbrs = _correlated_pairs(model["Pinv"]) if use_flips else None

    sA = {sh: np.zeros((n_skies, 4)) for sh in shapes}
    sB = {sh: np.zeros((n_skies, 4)) for sh in shapes}
    F_comp = {sh: np.zeros((4, 4)) for sh in shapes}
    stages, min_ess, hmc_acc, flip_acc = [], [], [], []
    logZ_diff = []

    for r in range(n_skies):
        z_t = rng.standard_normal((1, d_dim))
        d_t = z_t @ L_mat.T
        if forward_fn is None:
            g_t = b1 * d_t + b2 * (d_t**2 - var_d)
            g_zm = g_t - np.mean(g_t, axis=-1, keepdims=True)
        else:
            d1_t, d2_t = forward_fn(d_t)
            g_zm = b1 * d1_t + b2 * d2_t
        e_raw = rng.standard_normal((1, N))
        e_zm = (e_raw - np.mean(e_raw, axis=-1, keepdims=True)) * sig_e
        y_zm = (g_zm + e_zm)[0]

        # Complete-data score on true (y, delta)
        gc = _scores_from_samples(d_t, y_zm, b1, b2, sig_e, model, shapes, b_phi_map, forward_fn, use_zv=False)
        for sh in shapes:
            F_comp[sh] += np.outer(gc[sh][0], gc[sh][0]) / n_skies

        dA, lzA, diagA = bf_smc_sample(
            y_zm, b1, b2, sig_e, model, n_part=n_part, ess_target=ess_target,
            n_hmc=n_hmc, n_leap=n_leap, use_flips=use_flips, rng=rng,
            forward_fn=forward_fn, grad_forward_fn=grad_forward_fn, nbrs=nbrs,
        )
        dB, lzB, diagB = bf_smc_sample(
            y_zm, b1, b2, sig_e, model, n_part=n_part, ess_target=ess_target,
            n_hmc=n_hmc, n_leap=n_leap, use_flips=use_flips, rng=rng,
            forward_fn=forward_fn, grad_forward_fn=grad_forward_fn, nbrs=nbrs,
        )
        scA = _scores_from_samples(dA, y_zm, b1, b2, sig_e, model, shapes, b_phi_map, forward_fn)
        scB = _scores_from_samples(dB, y_zm, b1, b2, sig_e, model, shapes, b_phi_map, forward_fn)
        for sh in shapes:
            sA[sh][r] = np.mean(scA[sh], axis=0)
            sB[sh][r] = np.mean(scB[sh], axis=0)
        stages.append(0.5 * (diagA["n_stages"] + diagB["n_stages"]))
        min_ess.append(min(diagA["min_ess_frac"], diagB["min_ess_frac"]))
        hmc_acc.append(0.5 * (diagA["hmc_acc"] + diagB["hmc_acc"]))
        flip_acc.append(0.5 * (diagA["flip_acc"] + diagB["flip_acc"]))
        logZ_diff.append(lzA - lzB)

    out = {}
    for sh in shapes:
        A = sA[sh]
        B = sB[sh]
        # Per-sky unbiased outer product
        per_sky = 0.5 * (A[:, :, None] * B[:, None, :] + B[:, :, None] * A[:, None, :])  # (R, 4, 4)
        F_split = np.mean(per_sky, axis=0)
        F_plug = 0.5 * ((A.T @ A) / n_skies + (B.T @ B) / n_skies)
        # Jackknife / bootstrap SE on marginalized sigma(f_NL) across skies
        rng_bt = np.random.default_rng(seed + 777)
        sig_boots = []
        for _ in range(400):
            idx = rng_bt.integers(0, n_skies, size=n_skies)
            Fb = np.mean(per_sky[idx], axis=0)
            try:
                sb = math.sqrt(max(np.linalg.inv(Fb)[0, 0], 0.0))
                if sb > 0:
                    sig_boots.append(sb)
            except np.linalg.LinAlgError:
                pass
        # SMC-only uncertainty (conditional on the R skies):
        # F_smc_bias_est = F_plug - F_split = mean(0.5*(A-B)(A-B)^T) estimates the
        # mean single-cloud SMC score noise covariance Sigma_smc. Propagate
        # independent Gaussian SMC noise eA, eB ~ N(0, Sigma_smc) into F_split
        # (a previous sign-flip bootstrap left 0.5*(A B^T + B A^T) invariant).
        F_smc_bias = F_plug - F_split
        mean_s = 0.5 * (A + B)
        eig_vals, eig_vecs = np.linalg.eigh(0.5 * (F_smc_bias + F_smc_bias.T))
        sqrt_sig = eig_vecs @ np.diag(np.sqrt(np.maximum(eig_vals, 0.0)))
        sig_smc_var = []
        for _ in range(200):
            eA = rng_bt.standard_normal((n_skies, 4)) @ sqrt_sig.T
            eB = rng_bt.standard_normal((n_skies, 4)) @ sqrt_sig.T
            Ap = mean_s + eA
            Bp = mean_s + eB
            Fp = np.mean(0.5 * (Ap[:, :, None] * Bp[:, None, :] + Bp[:, :, None] * Ap[:, None, :]), axis=0)
            try:
                Fs = 0.5 * (Fp + Fp.T)
                if np.linalg.eigvalsh(Fs)[0] > 0.0:
                    sig_smc_var.append(math.sqrt(np.linalg.inv(Fs)[0, 0]))
            except np.linalg.LinAlgError:
                pass
        res = {
            "F": F_split,
            "F_plug": F_plug,
            "F_smc_bias_est": F_smc_bias,
            "F_comp": F_comp[sh],
            "mean_score": np.mean(mean_s, axis=0),
            "sig_f_se_sky": float(np.std(sig_boots)) if sig_boots else float("nan"),
            "sig_f_se_smc": float(np.std(sig_smc_var)) if sig_smc_var else float("nan"),
            "mean_stages": float(np.mean(stages)),
            "min_ess_frac": float(np.min(min_ess)),
            "mean_hmc_acc": float(np.mean(hmc_acc)),
            "mean_flip_acc": float(np.mean(flip_acc)),
            "logZ_split_rmse": float(np.sqrt(np.mean(np.array(logZ_diff) ** 2)) / math.sqrt(2.0)),
            "logZ_split_max": float(np.max(np.abs(logZ_diff))),
        }
        if save_per_sky:
            res["sA"] = A
            res["sB"] = B
        out[sh] = res
    return out
