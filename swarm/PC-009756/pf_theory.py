#!/usr/bin/env python3
"""
Pollard & Fielding (PRR 4, 043037, 2022; arXiv:2103.06782) theoretical predictors
for P(gamma_f):
  1. Weakest-link EVT (r(gamma) = 1): P(gam) = 1 - exp(-M * F(gam))
  2. Pollard & Fielding Eqs. (28)+(33) (with product typo in Eq.31 corrected, n>=1,
     using exact 1D Eshelby propagator E(m) = E_2D(0, m))
  3. Conditional-survival PF variant: p_nm = (F(gam') - F(gam)) / (1 - F(gam))
  4. Exact 1D-line Monte Carlo survival (captures non-contiguous skipping jumps)
  5. Finite-threshold / Weibull / Gumbel / Gaussian baselines
"""
import numpy as np
from scipy import stats, optimize

def eshelby_1d_kernel(N=512):
    k = np.fft.fftfreq(N) * 2.0 * np.pi
    kx, ky = np.meshgrid(k, k, indexing='ij')
    q2 = kx**2 + ky**2
    Gq = np.zeros_like(q2)
    m = q2 > 0
    Gq[m] = -4.0 * kx[m]**2 * ky[m]**2 / (q2[m]**2)
    Er = np.fft.ifft2(Gq).real
    return Er[0, :]  # E(0, y), note E(0,0) ~ -0.5708, E(0,1) ~ 0.0790

def pf_r_curve(gam_grid, cdf_func, E1d, N_events=16, M_neigh=2, conditional=False, boost_scale=1.0):
    """
    Compute r(gamma) on gam_grid using Eq. (29)-(33) of Pollard & Fielding (2022),
    correcting the printed sum->product typo in Eq. (31) and starting n=1 (first event yielded).
    When n sites (0, -1, ..., -(n-1) or 1..n) have yielded, site m ahead receives sum_{j=0}^{n-1} E1d[m+j].
    Wait: Eq. (29) writes sum_{n'=1}^n E(m + n'), which shifts index by 1; compare both!
    Here we use sum_{n'=0}^{n-1} E(m + n') so at n=1, site m=1 gets E(1), site m=2 gets E(2).
    """
    g = np.asarray(gam_grid, dtype=float)
    F0 = cdf_func(g)
    r = np.ones_like(g)
    # Precompute cumulative boost B[n, m] for n=1..N_events, m=1..M_neigh
    for n in range(1, N_events + 1):
        prod_none = np.ones_like(g)
        for m in range(1, M_neigh + 1):
            boost = boost_scale * float(np.sum(E1d[m:m + n]))
            # Wait: check E(m) + E(m+1) + ... + E(m+n-1)
            F1 = cdf_func(g + boost)
            if conditional:
                denom = np.maximum(1.0 - F0, 1e-15)
                pnm = np.clip((F1 - F0) / denom, 0.0, 1.0)
            else:
                pnm = np.clip(F1 - F0, 0.0, 1.0)
            prod_none *= (1.0 - pnm)**2
        r *= (1.0 - prod_none)
    return r

def pf_r_curve_eq29_literal(gam_grid, cdf_func, E1d, N_events=16, M_neigh=2, conditional=False):
    """Exact index convention of Eq. (29): sum_{n'=1}^n E(m + n') (for n>=1)."""
    g = np.asarray(gam_grid, dtype=float)
    F0 = cdf_func(g)
    r = np.ones_like(g)
    for n in range(1, N_events + 1):
        prod_none = np.ones_like(g)
        for m in range(1, M_neigh + 1):
            boost = float(np.sum(E1d[m + 1:m + 1 + n]))
            F1 = cdf_func(g + boost)
            if conditional:
                pnm = np.clip((F1 - F0) / np.maximum(1.0 - F0, 1e-15), 0.0, 1.0)
            else:
                pnm = np.clip(F1 - F0, 0.0, 1.0)
            prod_none *= (1.0 - pnm)**2
        r *= (1.0 - prod_none)
    return r

def pf_cdf_from_r(gam_grid, pdf_func, r_vals, M_sites):
    """Eq. (28): P_cumul(gam) = 1 - exp(-M_sites * int_0^gam r(g') f(g') dg')."""
    g = np.asarray(gam_grid, dtype=float)
    integrand = M_sites * r_vals * pdf_func(g)
    dg = np.diff(g)
    cum = np.zeros_like(g)
    cum[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dg)
    return 1.0 - np.exp(-cum), cum

def eval_distribution_metrics(samples, gam_grid, cdf_vals, pdf_vals=None):
    """Compute KS, Wasserstein-1, mean/std error, mean log-likelihood, and CRPS."""
    s = np.sort(np.asarray(samples, dtype=float))
    # KS statistic
    cdf_at_s = np.interp(s, gam_grid, cdf_vals, left=0.0, right=1.0)
    ecdf_hi = np.arange(1, len(s) + 1) / len(s)
    ecdf_lo = np.arange(0, len(s)) / len(s)
    ks = float(np.max(np.maximum(np.abs(ecdf_hi - cdf_at_s), np.abs(cdf_at_s - ecdf_lo))))
    # Wasserstein-1 = int |F_emp(x) - F_pred(x)| dx
    ecdf_grid = np.searchsorted(s, gam_grid, side='right') / len(s)
    w1 = float(np.trapezoid(np.abs(ecdf_grid - cdf_vals), gam_grid))
    # Log-likelihood
    if pdf_vals is None:
        pdf_vals = np.gradient(cdf_vals, gam_grid)
    pdf_at_s = np.maximum(np.interp(s, gam_grid, pdf_vals, left=0.0, right=0.0), 1e-12)
    nll = float(-np.mean(np.log(pdf_at_s)))
    # Predicted mean & std
    dg = np.diff(gam_grid)
    # Survive integral for mean = int (1 - F) dx (valid when support starts >= gam_grid[0])
    mean_pred = float(gam_grid[0] + np.trapezoid(1.0 - cdf_vals, gam_grid))
    ex2 = float(gam_grid[0]**2 + np.trapezoid(2.0 * gam_grid * (1.0 - cdf_vals), gam_grid))
    std_pred = float(np.sqrt(max(ex2 - mean_pred**2, 0.0)))
    # CRPS = int (F(x) - 1{x >= y})^2 dx
    crps_list = []
    for y in s:
        ind = (gam_grid >= y).astype(float)
        crps_list.append(np.trapezoid((cdf_vals - ind)**2, gam_grid))
    crps = float(np.mean(crps_list))
    return dict(ks=ks, w1=w1, nll=nll, crps=crps, mean_pred=mean_pred, std_pred=std_pred,
                mean_emp=float(s.mean()), std_emp=float(s.std()))

if __name__ == '__main__':
    E1d = eshelby_1d_kernel(512)
    print(f"E1d[0..6] = {np.round(E1d[:7], 5)}")
    # Test on Gaussian l0=0.025, 0.050, 0.075 with sig_eff = l0 * sqrt(0.45206)
    for l0 in [0.025, 0.050, 0.075]:
        sig_e = l0 * np.sqrt(0.452063)
        g = np.linspace(0.5, 1.05, 5001)
        cdf = lambda x, se=sig_e: stats.norm.cdf(x - 1.0, 0.0, se)
        pdf = lambda x, se=sig_e: stats.norm.pdf(x - 1.0, 0.0, se)
        r_wl = np.ones_like(g)
        r_pf = pf_r_curve(g, cdf, E1d, N_events=16, M_neigh=2, conditional=False)
        r_pf29 = pf_r_curve_eq29_literal(g, cdf, E1d, N_events=16, M_neigh=2, conditional=False)
        for name, rv in [('WL', r_wl), ('PF', r_pf), ('PF29', r_pf29)]:
            P, _ = pf_cdf_from_r(g, pdf, rv, 256**2)
            med = float(np.interp(0.5, P, g))
            q10 = float(np.interp(0.1, P, g))
            q90 = float(np.interp(0.9, P, g))
            print(f"N=256 l0={l0:.3f} {name:4s}: med={med:.5f} [{q10:.5f}, {q90:.5f}]")
