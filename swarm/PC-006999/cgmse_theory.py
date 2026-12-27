"""Constrained-Gaussian Multi-Shell Ensemble (CGMSE) predictor for cosmic void
real-space matter density profiles delta_m(r) and enclosed contrasts Delta_m(<r).

Zero free profile parameters: given cosmology (FlatLCDM), redshift z, smoothing/grid
scale R_g, void threshold delta_v, and void radius R_v (or R_L), computes:
  T0: Linear theory conditional mean (threshold only) * D(a)
  T1: Threshold-only mean profile + Bernardeau (1994) single-stream mapping
  T2: EST mean profile (y0, y1>0, x_H>0) + exact LambdaCDM single-stream mapping
  T3: EST mean profile + exact N_s-shell LambdaCDM (handles shell crossing, no variance)
  T4: CGMSE-Lagrangian: conditional Gaussian ensemble + global first-crossing
      (d_bar_L(q) > d_v^L for q > R_L) + N_s-shell LambdaCDM (handles non-commutation
      & variance smoothing!)
  T5: CGMSE-Lagrangian + Desjacques-Sheth / Massara-Sheth void-motion bias evolution
      term delta_2(r, a) = D(a)^2 int dk k^2/(2pi^2) P_L(k) b_v(kR_p) W_p(kR_p) j_0(kr)
  T6: CGMSE-Eulerian (direct Eulerian selection!): importance-samples conditional
      Gaussian Lagrangian profiles around minima (no fixed y0=d_v^L lock), evolves
      every realization through exact N_s-shell LambdaCDM, applies the exact Eulerian
      spherical-underdensity first-crossing selection Delta_m(<R_v) = delta_v
      (with Delta_m(<r) > delta_v for all r > R_v), and stacks delta_m(r/R_v)!
"""
from __future__ import annotations

import numpy as np
from numba import njit

from cosmology import FlatLCDM, bbks_F, compute_profile_covariance, j0
from spherical_model import (
    _rk4_integrate_one,
    bernardeau_dL_to_dE,
    delta_E_to_delta_L_exact,
    evolve_shells_batch,
    evolve_single_profile,
    make_shell_grid,
)


def _psd_sqrt(mat: np.ndarray, tol: float = 1e-13) -> np.ndarray:
    """Symmetric eigendecomposition square root L such that L @ L.T == mat (clips tiny neg eigs)."""
    mat = 0.5 * (mat + mat.T)
    vals, vecs = np.linalg.eigh(mat)
    max_v = np.max(vals) if vals.size else 1.0
    vals_c = np.where(vals > tol * max(max_v, 1e-30), vals, 0.0)
    return vecs * np.sqrt(vals_c)[None, :]


def _sample_est_constraints(
    cov_info: dict,
    delta_v_L_z0: float,
    n_pool: int,
    rng: np.random.Generator,
    mode: str = "est",
) -> tuple[np.ndarray, np.ndarray]:
    """Sample constraint vectors c = (y0, y1, x_H) at fixed y0 = delta_v_L_z0.
    mode:
      'threshold': y0 fixed, (y1, x_H) unconditional given y0 (no peak/crossing filter).
      'upcrossing': y0 fixed, y1 > 0 weighted by y1 (Musso & Sheth 2012).
      'bbks': y0 fixed, x_H > 0 weighted by BBKS F(x_H) (no radial derivative constraint).
      'est': y0 fixed, y1 > 0 and x_H > 0 weighted by y1 * F(x_H) (Paranjape & Sheth 2012).
    Returns (c_samples (M, 3), weights (M,)) normalized to sum=1.
    """
    C_cc = cov_info["C_cc"]
    C00 = C_cc[0, 0]
    C20 = C_cc[1:, 0]
    C22 = C_cc[1:, 1:]

    if mode == "threshold":
        mu2 = C20 * (delta_v_L_z0 / C00)
        return np.array([[delta_v_L_z0, mu2[0], mu2[1]]]), np.array([1.0])

    # Handle exact/near degeneracy (e.g. Gaussian filter where y1 = R*sigma2*x_H)
    if cov_info["filter_type"] == "gaussian":
        # Only 2 independent variables: (y0, x_H); y1 = R_L * sigma2 * x_H
        scale_y1 = cov_info["R_L"] * cov_info["sigma2"]
        mu_x = C_cc[2, 0] * (delta_v_L_z0 / C00)
        var_x = max(C_cc[2, 2] - C_cc[2, 0] ** 2 / C00, 1e-30)
        sd_x = np.sqrt(var_x)
        # Draw truncated positive x_H by sampling wide grid for exact quadrature
        x_lo = max(1e-5, mu_x - 6.0 * sd_x)
        x_hi = max(mu_x + 7.0 * sd_x, 6.0 * sd_x)
        x_grid = np.linspace(x_lo, x_hi, max(2000, min(n_pool, 4000)))
        pdf = np.exp(-0.5 * ((x_grid - mu_x) / sd_x) ** 2)
        if mode == "upcrossing":
            w = pdf * x_grid
        elif mode == "bbks":
            w = pdf * bbks_F(x_grid)
        else:
            w = pdf * x_grid * bbks_F(x_grid)
        w = np.maximum(w, 0.0)
        w /= np.sum(w)
        c = np.column_stack([
            np.full_like(x_grid, delta_v_L_z0),
            scale_y1 * x_grid,
            x_grid,
        ])
        return c, w

    mu2 = C20 * (delta_v_L_z0 / C00)
    Sig2 = C22 - np.outer(C20, C20) / C00
    Sig2 = 0.5 * (Sig2 + Sig2.T)
    L2 = _psd_sqrt(Sig2)

    # Proposal centered slightly shifted into the positive quadrant if mu is very negative
    shift = np.zeros(2)
    sd = np.sqrt(np.maximum(np.diag(Sig2), 1e-30))
    if mode in ("upcrossing", "est") and mu2[0] < -0.5 * sd[0]:
        shift[0] = max(0.0, -mu2[0] + 0.5 * sd[0])
    if mode in ("bbks", "est") and mu2[1] < 0.0:
        shift[1] = max(0.0, -mu2[1] + 0.8 * sd[1])

    # Importance sample from N(mu2 + shift, Sig2)
    z = rng.standard_normal((n_pool, 2))
    c2 = (mu2 + shift)[None, :] + z @ L2.T
    if np.any(shift != 0.0):
        invS = np.linalg.pinv(Sig2, rcond=1e-12)
        d0 = c2 - mu2[None, :]
        dp = c2 - (mu2 + shift)[None, :]
        log_iw = -0.5 * (np.sum((d0 @ invS) * d0, axis=1) - np.sum((dp @ invS) * dp, axis=1))
        log_iw -= np.max(log_iw)
        iw = np.exp(log_iw)
    else:
        iw = np.ones(n_pool)

    y1 = c2[:, 0]
    xH = c2[:, 1]
    if mode == "upcrossing":
        w = np.where(y1 > 0.0, y1 * iw, 0.0)
    elif mode == "bbks":
        w = np.where(xH > 0.0, bbks_F(xH) * iw, 0.0)
    elif mode == "est":
        w = np.where((y1 > 0.0) & (xH > 0.0), y1 * bbks_F(xH) * iw, 0.0)
    else:
        raise ValueError(f"Unknown mode={mode}")

    keep = w > 0.0
    if not np.any(keep):
        raise RuntimeError(f"No valid constraint draws for mode={mode}, d_v_L={delta_v_L_z0}")
    c2 = c2[keep]
    w = w[keep]
    w /= np.sum(w)
    c = np.column_stack([np.full(c2.shape[0], delta_v_L_z0), c2])
    return c, w


def conditional_mean_and_cov(cov_info: dict, c_mode: str, delta_v_L_z0: float, rng: np.random.Generator, n_pool: int = 80000, use_all: bool = False) -> dict:
    """Compute exact conditional mean <d_bar_L(q) | c_mode, y0=d_v_L> and the
    constraint-projection matrix A = C_qc C_cc^{-1} and residual covariance Sigma_{q|c}.
    If use_all=True, operates on the combined (q_grid, q_check) vector so the
    global first-crossing test uses the exact same filter W_p as y0.
    """
    C_cc = cov_info["C_cc"]
    C_qc = cov_info["C_qc_all"] if (use_all and cov_info.get("q_check") is not None) else cov_info["C_qc"]
    C_qq = cov_info["C_all"] if (use_all and cov_info.get("q_check") is not None) else cov_info["C_qq"]

    if c_mode == "threshold":
        A = C_qc[:, :1] / C_cc[0, 0]
        Sigma = C_qq - A @ C_qc[:, :1].T
        c_s, w = np.array([[delta_v_L_z0]]), np.array([1.0])
    elif cov_info["filter_type"] == "gaussian":
        idx = [0, 2]
        Csub = C_cc[np.ix_(idx, idx)]
        Cqsub = C_qc[:, idx]
        A = Cqsub @ np.linalg.inv(Csub)
        Sigma = C_qq - A @ Cqsub.T
        c_full, w = _sample_est_constraints(cov_info, delta_v_L_z0, n_pool, rng, mode=c_mode)
        c_s = c_full[:, idx]
    elif c_mode == "upcrossing":
        idx = [0, 1]
        Csub = C_cc[np.ix_(idx, idx)]
        Cqsub = C_qc[:, idx]
        A = Cqsub @ np.linalg.inv(Csub)
        Sigma = C_qq - A @ Cqsub.T
        c_full, w = _sample_est_constraints(cov_info, delta_v_L_z0, n_pool, rng, mode=c_mode)
        c_s = c_full[:, idx]
    elif c_mode == "bbks":
        idx = [0, 2]
        Csub = C_cc[np.ix_(idx, idx)]
        Cqsub = C_qc[:, idx]
        A = Cqsub @ np.linalg.inv(Csub)
        Sigma = C_qq - A @ Cqsub.T
        c_full, w = _sample_est_constraints(cov_info, delta_v_L_z0, n_pool, rng, mode=c_mode)
        c_s = c_full[:, idx]
    elif c_mode == "est":
        A = C_qc @ np.linalg.pinv(C_cc, rcond=1e-12)
        Sigma = C_qq - A @ C_qc.T
        c_s, w = _sample_est_constraints(cov_info, delta_v_L_z0, n_pool, rng, mode=c_mode)
    else:
        raise ValueError(f"Unknown c_mode={c_mode}")

    Sigma = 0.5 * (Sigma + Sigma.T)
    c_mean = np.sum(w[:, None] * c_s, axis=0)
    mu_mean = A @ c_mean
    # Effective sample size for constraint draws
    ess_c = float(1.0 / np.sum(w * w))
    return dict(A=A, Sigma=Sigma, c_samples=c_s, c_weights=w, c_mean=c_mean, mu_mean=mu_mean, ess_c=ess_c)


def _enclosed_to_shell(q: np.ndarray, Delta_q: np.ndarray) -> np.ndarray:
    """Convert enclosed contrast Delta(<q) to differential shell contrast delta(q)
    via delta(q) = Delta(q) + (1/3) * d Delta / d ln q.
    """
    return Delta_q + (q / 3.0) * np.gradient(Delta_q, q)


def _single_stream_map(q: np.ndarray, dL_bar_z: np.ndarray, method: str = "bernardeau", cosmo: FlatLCDM | None = None, a_end: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Map enclosed linear profile dL_bar(q) -> (x_E, Delta_E(<x_E)) in single-stream approx.
    Handles monotonic branch (stops / reports where shell crossing occurs: dx/dq <= 0).
    """
    if method == "bernardeau":
        Delta_E = bernardeau_dL_to_dE(dL_bar_z)
    elif method == "exact_lcdm":
        assert cosmo is not None
        from spherical_model import evolve_tophat_exact
        D_a = cosmo.growth_D(a_end)
        Delta_E = np.array([evolve_tophat_exact(cosmo, d / D_a, a_end=a_end)[0] for d in dL_bar_z])
    else:
        raise ValueError(method)
    x_E = q * (1.0 + Delta_E) ** (-1.0 / 3.0)
    return x_E, Delta_E


def _delta2_shell(cov_info: dict, r_grid: np.ndarray, D_a: float) -> np.ndarray:
    """Compute exact void-motion bias evolution differential shell profile delta_2(r, a)
    (Massara & Sheth 2018 Eqs. 14, 17):
      delta_2(r, a) = D(a)^2 int dk k^2/(2pi^2) P_L(k) b_v(k R_p) W_p(k R_p) j_0(k r)
    """
    k = cov_info["k"]
    wt = cov_info["P_wt"] * cov_info["b_vk"] * cov_info["W_p"]
    return (D_a * D_a) * np.array([float(np.sum(wt * j0(k * rv))) for rv in r_grid])


def predict_void_profile(
    cosmo: FlatLCDM,
    z: float,
    R_v: float,
    delta_v: float,
    R_g: float = 0.0,
    filter_type: str = "tophat",
    c_mode: str = "est",
    n_shells: int = 160,
    q_max_fac: float = 5.0,
    r_max_fac: float = 3.0,
    n_rbins: int = 30,
    n_mc: int = 4000,
    n_steps: int = 200,
    k_max: float = 50.0,
    n_k: int = 8192,
    global_first_cross: bool = True,
    seed: int = 42,
    include_t0_t3: bool = True,
    soft_frac: float = 0.05,
    r_edges_override: np.ndarray | None = None,
    q_spacing: str = "linear",
    use_pure_tophat_shells: bool = True,
    max_attempts_fac: int = 12,
) -> dict:
    """Predict real-space matter density profile delta_m(r) and Delta_m(<r)
    for spherical-underdensity voids of Eulerian radius R_v and enclosed nonlinear
    contrast delta_v at redshift z.
    """
    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)

    # Exact flat-LambdaCDM mapping delta_v (nonlinear at z) -> delta_v^L (linearly extrapolated to z=0)
    delta_v_L_z0, R_ratio = delta_E_to_delta_L_exact(cosmo, delta_v, a_end=a_end)
    delta_v_L_z = delta_v_L_z0 * D_a
    R_L = R_v / R_ratio

    # Radial binning in Eulerian space
    if r_edges_override is None:
        r_edges = np.linspace(0.0, r_max_fac * R_v, n_rbins + 1)
    else:
        r_edges = np.asarray(r_edges_override, dtype=np.float64)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    r_vol_mid = ((0.5 * (r_edges[:-1] ** 3 + r_edges[1:] ** 3)) ** (1.0 / 3.0))

    # Concentric Lagrangian shells + fixed filter-consistent first-crossing check grid
    q_max = q_max_fac * R_v
    q_grid, dm3 = make_shell_grid(q_max, n_shells, spacing=q_spacing)
    q_check = np.geomspace(1.01 * R_L, q_max, 64) if global_first_cross else None

    # Exact Gaussian covariance of (d_bar_L(q_1..N_s), d_p(q_check), y0, y1, x_H)
    cov_info = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=R_g, filter_type=filter_type, k_max=k_max, n_k=n_k,
        q_check=q_check, smooth_mass_shells=(not use_pure_tophat_shells),
    )
    cond = conditional_mean_and_cov(
        cov_info, c_mode=c_mode, delta_v_L_z0=delta_v_L_z0, rng=rng, use_all=global_first_cross,
    )
    L_sig = _psd_sqrt(cond["Sigma"])
    n_tot = cond["Sigma"].shape[0]

    # Compute T4: CGMSE-Lagrangian ensemble
    # Sample constraint draws proportional to c_weights, add conditional Gaussian fluctuations,
    # optionally enforce global first-crossing d_p(q_check) > delta_v_L_z0 using the EXACT SAME
    # filter W_p as y0 = d_p(R_L) (makes accept_frac strictly invariant to n_shells!).
    ens = np.empty((n_mc, n_shells), dtype=np.float64)
    n_acc = 0
    n_tried = 0
    n_ok_tot = 0
    batch_sz = max(256, min(n_mc, 2048))
    c_s = cond["c_samples"]
    c_w = cond["c_weights"]
    A = cond["A"]
    max_tries = max_attempts_fac * n_mc

    while n_acc < n_mc and n_tried < max_tries:
        m = min(batch_sz, max_tries - n_tried)
        c_idx = rng.choice(c_s.shape[0], size=m, p=c_w)
        mu_b = c_s[c_idx] @ A.T  # (m, n_tot)
        z_g = rng.standard_normal((m, n_tot))
        draws = mu_b + z_g @ L_sig.T
        n_tried += m
        if global_first_cross and q_check is not None:
            ok = np.all(draws[:, n_shells:] > delta_v_L_z0, axis=1)
            n_ok_tot += int(np.sum(ok))
            good = draws[ok, :n_shells]
        else:
            n_ok_tot += m
            good = draws[:, :n_shells]
        take = min(good.shape[0], n_mc - n_acc)
        if take > 0:
            ens[n_acc : n_acc + take] = good[:take]
            n_acc += take

    if n_acc < n_mc:
        raise RuntimeError(f"Only accepted {n_acc}/{n_mc} draws after {n_tried} tries (increase max_attempts_fac)!")
    ens = ens[:n_acc]
    accept_frac = n_ok_tot / max(n_tried, 1)

    # Evolve ensemble through exact N_s-shell LambdaCDM dynamics (handles shell crossing!)
    a_init = min(1e-2, 0.1 * a_end)
    D_init = cosmo.growth_D(a_init)
    f_init = cosmo.growth_f(a_init)
    nb = r_edges.shape[0] - 1
    delta_t4 = np.zeros(nb, dtype=np.float64)
    Delta_t4 = np.zeros(nb, dtype=np.float64)
    vrad_t4 = np.zeros(nb, dtype=np.float64)
    x_fin = np.empty((n_acc, n_shells), dtype=np.float64)
    v_fin = np.empty((n_acc, n_shells), dtype=np.float64)

    evolve_shells_batch(
        q_grid, dm3, ens, cosmo.Omega_m, cosmo.Omega_L,
        D_init, f_init, np.log(a_init), np.log(a_end),
        n_steps, soft_frac, r_edges,
        delta_t4, Delta_t4, vrad_t4, x_fin, v_fin,
    )

    # Compute dispersion (realization-to-realization scatter of delta_m(r) inside the ensemble)
    # Using subset/all x_fin
    vol_bin = np.diff(r_edges ** 3)
    bin_idx = np.searchsorted(r_edges, x_fin, side="right") - 1
    # Fast per-realization variance check via 64 chunks (gives MC standard error too!)
    n_chk = min(32, max(4, n_acc // 32))
    chk_sz = n_acc // n_chk
    chk_prof = np.zeros((n_chk, nb), dtype=np.float64)
    for ic in range(n_chk):
        sl = slice(ic * chk_sz, (ic + 1) * chk_sz)
        bi = bin_idx[sl].ravel()
        wt = np.broadcast_to(dm3[None, :], (chk_sz, n_shells)).ravel()
        ok = (bi >= 0) & (bi < nb)
        mb = np.bincount(bi[ok], weights=wt[ok], minlength=nb) / chk_sz
        chk_prof[ic] = mb / vol_bin - 1.0
    delta_t4_mc_err = np.std(chk_prof, axis=0, ddof=1) / np.sqrt(n_chk)

    # Compute T5: CGMSE + void-motion bias evolution delta_2(r, a) (Massara & Sheth 2018)
    delta2_r = _delta2_shell(cov_info, r_vol_mid, D_a)
    # Enclosed delta_2(<r_edges[1:])
    cov_edges = compute_profile_covariance(
        cosmo, r_edges[1:], R_L=R_L, R_g=R_g, filter_type=filter_type, k_max=k_max, n_k=n_k
    )
    Delta2_r = (D_a * D_a) * cov_edges["delta2_enclosed"]
    delta_t5 = delta_t4 + delta2_r
    Delta_t5 = Delta_t4 + Delta2_r
    delta_t4_d2_mult = (1.0 + delta_t4) * (1.0 + delta2_r) - 1.0
    Delta_t4_d2_mult = (1.0 + Delta_t4) * (1.0 + Delta2_r) - 1.0

    # Mean Lagrangian profile of the accepted global-first-crossing ensemble
    dL_mean_acc = np.mean(ens, axis=0)
    dL_std_acc = np.std(ens, axis=0)

    res = dict(
        z=z,
        a=a_end,
        D_a=D_a,
        R_v=R_v,
        R_L=R_L,
        R_g=R_g,
        delta_v=delta_v,
        delta_v_L_z0=delta_v_L_z0,
        delta_v_L_z=delta_v_L_z,
        filter_type=filter_type,
        c_mode=c_mode,
        global_first_cross=global_first_cross,
        sigma0=cov_info["sigma0"],
        sigma1=cov_info["sigma1"],
        sigma2=cov_info["sigma2"],
        gamma=cov_info["gamma"],
        R_star=cov_info["R_star"],
        ess_constraints=cond["ess_c"],
        n_mc_accepted=n_acc,
        n_mc_tried=n_tried,
        accept_frac=accept_frac,
        r_edges=r_edges,
        r_mid=r_mid,
        r_over_Rv=r_mid / R_v,
        q_grid=q_grid,
        dL_mean_local=cond["mu_mean"][:n_shells] * D_a,
        dL_mean_accepted=dL_mean_acc * D_a,
        dL_std_accepted=dL_std_acc * D_a,
        delta_t4=delta_t4,
        Delta_t4=Delta_t4,
        delta_t4_mc_err=delta_t4_mc_err,
        vrad_dlna_t4=vrad_t4,
        delta2_r=delta2_r,
        Delta2_r=Delta2_r,
        delta_t5=delta_t5,
        Delta_t5=Delta_t5,
        delta_t4_d2_mult=delta_t4_d2_mult,
        Delta_t4_d2_mult=Delta_t4_d2_mult,
    )

    if include_t0_t3:
        # T0: Linear threshold-only mean profile
        cond_th = conditional_mean_and_cov(cov_info, c_mode="threshold", delta_v_L_z0=delta_v_L_z0, rng=rng)
        dL_th_z = cond_th["mu_mean"] * D_a
        Delta_t0 = np.interp(r_edges[1:], q_grid, dL_th_z)
        delta_t0 = _enclosed_to_shell(r_vol_mid, np.interp(r_vol_mid, q_grid, dL_th_z))

        # T1: Threshold-only + Bernardeau single-stream
        x_b, dE_b = _single_stream_map(q_grid, dL_th_z, method="bernardeau")
        # Interpolate on monotonic region (note shell crossing if x_b non-monotonic!)
        mono_ok = np.concatenate([[True], np.diff(x_b) > 0])
        # Track cumulative first monotonic segment for clean diagnostic
        first_cross_idx = np.where(np.diff(x_b) <= 0)[0]
        if first_cross_idx.size > 0:
            cut = first_cross_idx[0] + 1
            x_bm, dE_bm = x_b[:cut], dE_b[:cut]
        else:
            x_bm, dE_bm = x_b, dE_b
        Delta_t1 = np.interp(r_edges[1:], x_bm, dE_bm)
        delta_t1 = _enclosed_to_shell(r_vol_mid, np.interp(r_vol_mid, x_bm, dE_bm))

        # T2: EST mean (local) + exact LambdaCDM single-stream
        dL_est_z = cond["mu_mean"][:n_shells] * D_a
        x_s, dE_s = _single_stream_map(q_grid, dL_est_z, method="exact_lcdm", cosmo=cosmo, a_end=a_end)
        sc_idx = np.where(np.diff(x_s) <= 0)[0]
        res["t2_shell_crossed"] = bool(sc_idx.size > 0)
        cut_s = sc_idx[0] + 1 if sc_idx.size > 0 else len(x_s)
        Delta_t2 = np.interp(r_edges[1:], x_s[:cut_s], dE_s[:cut_s])
        delta_t2 = _enclosed_to_shell(r_vol_mid, np.interp(r_vol_mid, x_s[:cut_s], dE_s[:cut_s]))
        M_edges_t2 = np.concatenate([[0.0], (r_edges[1:] ** 3) * (1.0 + Delta_t2)])
        delta_t2_exactbin = np.diff(M_edges_t2) / np.diff(r_edges ** 3) - 1.0
        delta_t2_d2_mult = (1.0 + delta_t2) * (1.0 + delta2_r) - 1.0
        delta_t2_d2_add = delta_t2 + delta2_r

        # T3: EST mean (accepted global-first-crossing) + exact N_s-shell (no variance / no non-commutation!)
        # Use finer grid for noiseless deterministic single-profile binning
        q_fine, dm3_fine = make_shell_grid(q_max, max(n_shells * 4, 640), spacing="linear")
        dL_fine = np.interp(q_fine, q_grid, dL_mean_acc)
        delta_t3 = np.zeros(nb, dtype=np.float64)
        Delta_t3 = np.zeros(nb, dtype=np.float64)
        vrad_t3 = np.zeros(nb, dtype=np.float64)
        xf3 = np.empty((1, q_fine.shape[0]), dtype=np.float64)
        vf3 = np.empty((1, q_fine.shape[0]), dtype=np.float64)
        evolve_shells_batch(
            q_fine, dm3_fine, dL_fine[None, :], cosmo.Omega_m, cosmo.Omega_L,
            D_init, f_init, np.log(a_init), np.log(a_end),
            n_steps, soft_frac, r_edges,
            delta_t3, Delta_t3, vrad_t3, xf3, vf3,
        )

        res.update(
            delta_t0=delta_t0, Delta_t0=Delta_t0,
            delta_t1=delta_t1, Delta_t1=Delta_t1,
            delta_t2=delta_t2, Delta_t2=Delta_t2,
            delta_t2_exactbin=delta_t2_exactbin,
            delta_t2_d2_mult=delta_t2_d2_mult,
            delta_t2_d2_add=delta_t2_d2_add,
            delta_t3=delta_t3, Delta_t3=Delta_t3,
        )

    return res


def predict_t2_spherical_baseline(
    cosmo: FlatLCDM,
    z: float,
    R_v: float,
    delta_v: float,
    R_g: float = 0.0,
    filter_type: str = "tophat",
    c_mode: str = "est",
    n_shells: int = 128,
    q_max_fac: float = 5.0,
    r_max_fac: float = 3.0,
    n_rbins: int = 15,
    k_max: float = 50.0,
    n_k: int = 8192,
    r_edges_override: np.ndarray | None = None,
    smooth_mass_shells: bool = True,
    compute_velocity: bool = False,
    seed: int = 7,
) -> dict:
    """Fast exact computation of the simple spherical baseline T2 (local EST mean
    mapped via exact flat-LambdaCDM single-stream spherical evolution), together with
    both multiplicative and Massara & Sheth (2018, Eq. 13) additive delta_2 couplings,
    exact mass-conserving bin-averaged T2_exactbin, and optional single-stream radial
    outflow velocity v_r/(a H R_v). Matches `predict_void_profile(..., include_t0_t3=True)`
    to machine precision without running Monte Carlo multi-shell evolutions.
    """
    from spherical_model import evolve_tophat_exact_with_yp

    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)
    delta_v_L_z0, R_ratio = delta_E_to_delta_L_exact(cosmo, delta_v, a_end=a_end)
    R_L = R_v / R_ratio

    if r_edges_override is None:
        r_edges = np.linspace(0.0, r_max_fac * R_v, n_rbins + 1)
    else:
        r_edges = np.asarray(r_edges_override, dtype=np.float64)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    r_vol_mid = ((0.5 * (r_edges[:-1] ** 3 + r_edges[1:] ** 3)) ** (1.0 / 3.0))

    q_max = q_max_fac * R_v
    q_grid, _ = make_shell_grid(q_max, n_shells, spacing="linear")
    q_check = np.geomspace(1.01 * R_L, q_max, 64)
    cov_info = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=R_g, filter_type=filter_type, k_max=k_max, n_k=n_k,
        q_check=q_check, smooth_mass_shells=smooth_mass_shells,
    )
    cond = conditional_mean_and_cov(
        cov_info, c_mode=c_mode, delta_v_L_z0=delta_v_L_z0, rng=rng, use_all=True,
    )
    dL_est_z0 = cond["mu_mean"][:n_shells]
    dL_est_z = dL_est_z0 * D_a

    if compute_velocity:
        dE_s = np.empty(n_shells, dtype=np.float64)
        x_s = np.empty(n_shells, dtype=np.float64)
        vr_s = np.empty(n_shells, dtype=np.float64)
        for j in range(n_shells):
            dE_j, y_j, yp_j = evolve_tophat_exact_with_yp(cosmo, float(dL_est_z0[j]), a_end=a_end)
            dE_s[j] = dE_j
            x_s[j] = q_grid[j] * y_j
            vr_s[j] = q_grid[j] * yp_j / R_v
    else:
        x_s, dE_s = _single_stream_map(q_grid, dL_est_z, method="exact_lcdm", cosmo=cosmo, a_end=a_end)
        vr_s = None

    sc_idx = np.where(np.diff(x_s) <= 0)[0]
    cut_s = sc_idx[0] + 1 if sc_idx.size > 0 else len(x_s)
    Delta_t2 = np.interp(r_edges[1:], x_s[:cut_s], dE_s[:cut_s])
    delta_t2 = _enclosed_to_shell(r_vol_mid, np.interp(r_vol_mid, x_s[:cut_s], dE_s[:cut_s]))
    M_edges_t2 = np.concatenate([[0.0], (r_edges[1:] ** 3) * (1.0 + Delta_t2)])
    delta_t2_exactbin = np.diff(M_edges_t2) / np.diff(r_edges ** 3) - 1.0
    d2_r = _delta2_shell(cov_info, r_vol_mid, D_a)

    out = dict(
        z=z, R_v=R_v, R_L=R_L, R_g=R_g, delta_v=delta_v,
        r_edges=r_edges, r_mid=r_mid, u_mid=r_mid / R_v,
        t2_shell_crossed=bool(sc_idx.size > 0),
        delta_t2=delta_t2,
        Delta_t2=Delta_t2,
        delta_t2_exactbin=delta_t2_exactbin,
        d2_r=d2_r,
        delta_t2_d2_mult=(1.0 + delta_t2) * (1.0 + d2_r) - 1.0,
        delta_t2_d2_add=delta_t2 + d2_r,
        delta_t2_exactbin_d2_mult=(1.0 + delta_t2_exactbin) * (1.0 + d2_r) - 1.0,
        delta_t2_exactbin_d2_add=delta_t2_exactbin + d2_r,
    )
    if compute_velocity and vr_s is not None:
        out["vrad_t2"] = np.interp(r_mid, x_s[:cut_s], vr_s[:cut_s])
    return out


@njit(cache=True)
def _find_eulerian_largest_crossing(
    x_f: np.ndarray,
    dm3: np.ndarray,
    delta_v: float,
    r_min_search: float,
    r_max_search: float,
    r_max_outer: float,
) -> float:
    """Find the TRUE LARGEST upward crossing radius R_E across ALL of (0, r_max_outer]
    at which the exact enclosed nonlinear density contrast crosses delta_v from below
    (rejecting realizations still <= delta_v at r_max_outer, no elif boundary pileup!).
    Returns -1.0 if unclosed at r_max_outer or crossing falls outside [r_min_search, r_max_search].
    """
    n = x_f.shape[0]
    order = np.argsort(x_f)
    m_cum = 0.0
    rv_largest = -1.0
    prev_r = 0.0
    prev_D = 0.0
    D_last = 0.0
    for i in range(n):
        idx = order[i]
        r = x_f[idx]
        m_cum += dm3[idx]
        if r <= 0.0:
            continue
        if r > r_max_outer:
            D = m_cum / (r * r * r) - 1.0
            if prev_r > 0.0 and prev_D <= delta_v and D > delta_v:
                frac = (delta_v - prev_D) / (D - prev_D)
                rv_largest = prev_r + frac * (r - prev_r)
            D_last = D
            break
        D = m_cum / (r * r * r) - 1.0
        if prev_r > 0.0 and prev_D <= delta_v and D > delta_v:
            frac = (delta_v - prev_D) / (D - prev_D)
            rv_largest = prev_r + frac * (r - prev_r)
        prev_r = r
        prev_D = D
        D_last = D
    if D_last <= delta_v:
        return -1.0
    if r_min_search <= rv_largest <= r_max_search:
        return rv_largest
    return -1.0


@njit(cache=True)
def _evolve_and_select_eulerian(
    q: np.ndarray,
    dm3: np.ndarray,
    ens: np.ndarray,
    imp_w: np.ndarray,
    Om: float,
    Ol: float,
    D_init: float,
    f_init: float,
    lna_start: float,
    lna_end: float,
    n_steps: int,
    soft_frac: float,
    delta_v: float,
    r_lo: float,
    r_hi: float,
    r_max_outer: float,
    u_edges: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, int]:
    """Evolve M realizations, select those whose largest Eulerian crossing radius
    R_v satisfies r_lo <= R_v <= r_hi, rescale radii u = r / R_v, and accumulate
    importance-weighted delta_m(u) and Delta_m(<u).
    """
    M, n_s = ens.shape
    nb = u_edges.shape[0] - 1
    x_f = np.empty(n_s, dtype=np.float64)
    v_f = np.empty(n_s, dtype=np.float64)
    vol_u = np.empty(nb, dtype=np.float64)
    for b in range(nb):
        vol_u[b] = u_edges[b + 1] ** 3 - u_edges[b] ** 3

    mass_acc = np.zeros(nb, dtype=np.float64)
    w_sum = 0.0
    w2_sum = 0.0
    n_sel = 0
    Rv_out = np.empty(M, dtype=np.float64)

    for m in range(M):
        _rk4_integrate_one(
            q, dm3, ens[m], Om, Ol, D_init, f_init,
            lna_start, lna_end, n_steps, soft_frac, x_f, v_f,
        )
        rv = _find_eulerian_largest_crossing(x_f, dm3, delta_v, r_lo, r_hi, r_max_outer)
        Rv_out[m] = rv
        if rv > 0.0:
            w = imp_w[m]
            w_sum += w
            w2_sum += w * w
            n_sel += 1
            rv3 = rv * rv * rv
            for j in range(n_s):
                u = x_f[j] / rv
                if u >= u_edges[0] and u < u_edges[nb]:
                    lo = 0
                    hi = nb - 1
                    while lo < hi:
                        mid = (lo + hi + 1) >> 1
                        if u_edges[mid] <= u:
                            lo = mid
                        else:
                            hi = mid - 1
                    mass_acc[lo] += w * (dm3[j] / rv3)

    delta_u = np.zeros(nb, dtype=np.float64)
    Delta_u = np.zeros(nb, dtype=np.float64)
    if w_sum > 0.0:
        mc = 0.0
        for b in range(nb):
            mb = mass_acc[b] / w_sum
            mc += mb
            delta_u[b] = mb / vol_u[b] - 1.0
            Delta_u[b] = mc / (u_edges[b + 1] ** 3) - 1.0
    return delta_u, Delta_u, Rv_out, w_sum, n_sel


def predict_eulerian_selected_profile(
    cosmo: FlatLCDM,
    z: float,
    R_v: float,
    delta_v: float,
    R_g: float = 0.0,
    Rv_bin_halfwidth_frac: float = 0.15,
    n_shells: int = 160,
    q_max_fac: float = 5.0,
    r_max_fac: float = 3.0,
    n_rbins: int = 30,
    n_mc: int = 8000,
    n_steps: int = 200,
    k_max: float = 50.0,
    n_k: int = 8192,
    seed: int = 42,
    soft_frac: float = 0.05,
    condition_on_minimum: bool = True,
    smooth_mass_shells: bool = False,
) -> dict:
    """T6: Direct Eulerian-selection CGMSE prediction!
    Instead of fixing y0 = delta_v^L at a single Lagrangian scale R_L, draws
    conditional Gaussian profiles around local minima (y0 drawn from a broad
    importance distribution around delta_v^L, weighted back to the exact Gaussian
    prior N(0, sigma_0^2), with optional BBKS minimum weight F(x_H) on scale R_p),
    evolves EVERY realization through the exact N_s-shell LambdaCDM solver,
    applies the exact Eulerian spherical-underdensity first-crossing condition
    Delta_m(<R_v) = delta_v (with Delta_m(<r) > delta_v for all r > R_v),
    rescales each selected void to u = r / R_v, and averages delta_m(u) + optional
    void-motion bias term delta_2(u*R_v, a).
    """
    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)
    delta_v_L_z0, R_ratio = delta_E_to_delta_L_exact(cosmo, delta_v, a_end=a_end)
    R_L = R_v / R_ratio

    q_max = q_max_fac * R_v
    q_grid, dm3 = make_shell_grid(q_max, n_shells, spacing="linear")
    cov_info = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=R_g, filter_type="tophat", k_max=k_max, n_k=n_k,
        smooth_mass_shells=smooth_mass_shells,
    )
    C_cc = cov_info["C_cc"]
    s0 = cov_info["sigma0"]
    # Importance distribution for y0 centered near delta_v_L_z0 with width ~ 0.9 * s0
    mu_imp = delta_v_L_z0
    sd_imp = max(0.8 * s0, 0.35 * abs(delta_v_L_z0))
    y0 = rng.normal(mu_imp, sd_imp, size=n_mc)
    # Exact log importance weight = log N(y0; 0, s0) - log N(y0; mu_imp, sd_imp)
    log_w = (
        -0.5 * (y0 / s0) ** 2
        + 0.5 * ((y0 - mu_imp) / sd_imp) ** 2
    )

    if condition_on_minimum:
        # Condition on (y0, x_H) with BBKS F(x_H) > 0 at scale R_L
        idx = [0, 2]
        Csub = C_cc[np.ix_(idx, idx)]
        Cqsub = cov_info["C_qc"][:, idx]
        A = Cqsub @ np.linalg.inv(Csub)
        Sigma = cov_info["C_qq"] - A @ Cqsub.T
        L_sig = _psd_sqrt(Sigma)
        mu_x = (C_cc[2, 0] / C_cc[0, 0]) * y0
        var_x = max(C_cc[2, 2] - C_cc[2, 0] ** 2 / C_cc[0, 0], 1e-30)
        sd_x = np.sqrt(var_x)
        # Draw x_H from N(mu_x, sd_x^2)
        xH = rng.normal(mu_x, sd_x)
        Fx = bbks_F(xH)
        keep = Fx > 0.0
        y0 = y0[keep]
        xH = xH[keep]
        log_w = log_w[keep] + np.log(Fx[keep])
        c_mat = np.column_stack([y0, xH])
    else:
        A = cov_info["C_qc"][:, :1] / C_cc[0, 0]
        Sigma = cov_info["C_qq"] - A @ cov_info["C_qc"][:, :1].T
        L_sig = _psd_sqrt(Sigma)
        c_mat = y0[:, None]

    # Stabilize weights (note absolute normalization cancels in weighted average)
    log_w -= np.max(log_w)
    imp_w = np.exp(log_w)
    # Build realizations in chunks
    M = c_mat.shape[0]
    ens = c_mat @ A.T + rng.standard_normal((M, n_shells)) @ L_sig.T

    u_edges = np.linspace(0.0, r_max_fac, n_rbins + 1)
    u_mid = 0.5 * (u_edges[:-1] + u_edges[1:])
    u_vol_mid = (0.5 * (u_edges[:-1] ** 3 + u_edges[1:] ** 3)) ** (1.0 / 3.0)
    r_lo = R_v * (1.0 - Rv_bin_halfwidth_frac)
    r_hi = R_v * (1.0 + Rv_bin_halfwidth_frac)
    r_max_outer = min(3.5 * R_v, 0.98 * q_max)
    a_init = min(1e-2, 0.1 * a_end)
    D_init = cosmo.growth_D(a_init)
    f_init = cosmo.growth_f(a_init)

    delta_t6, Delta_t6, Rv_out, w_sum, n_sel = _evolve_and_select_eulerian(
        q_grid, dm3, ens, imp_w, cosmo.Omega_m, cosmo.Omega_L,
        D_init, f_init, np.log(a_init), np.log(a_end),
        n_steps, soft_frac, delta_v, r_lo, r_hi, r_max_outer, u_edges,
    )
    sel = Rv_out > 0.0
    w_sel = imp_w[sel]
    ess = float((np.sum(w_sel) ** 2) / np.sum(w_sel ** 2)) if n_sel > 0 else 0.0
    delta2_u = _delta2_shell(cov_info, u_vol_mid * R_v, D_a)
    return dict(
        z=z,
        R_v=R_v,
        R_L=R_L,
        R_g=R_g,
        delta_v=delta_v,
        u_edges=u_edges,
        u_mid=u_mid,
        n_mc_total=M,
        n_selected=int(n_sel),
        ess_selected=ess,
        mean_Rv_selected=float(np.average(Rv_out[sel], weights=w_sel)) if n_sel > 0 else np.nan,
        delta_t6=delta_t6,
        Delta_t6=Delta_t6,
        delta2_u=delta2_u,
        delta_t6_plus_d2=delta_t6 + delta2_u,
    )
