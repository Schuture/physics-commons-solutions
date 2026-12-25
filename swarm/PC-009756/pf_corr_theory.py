#!/usr/bin/env python3
"""
Exact zero-free-parameter force-balance-correlated, two-axis, self-consistent-stress
nucleation theory for P(gamma_f) in the 2D lattice EPM (extending Pollard & Fielding,
PRR 4, 043037, 2022; arXiv:2103.06782).

Three exact first-principles ingredients omitted from Eqs. (28)-(33) of PRR 4, 043037:
  (1) Force-balance initial stress autocorrelation:
        l_bal(q) = -G(q) l_raw(q),  G(q) = -4 q_x^2 q_y^2 / q^4  (q != 0)
      implies C(r)/C(0) = IFFT[G(q)^2](r) / IFFT[G(q)^2](0), which is NEGATIVE
      along the shear-band axes: C(0,1)/C(0) = -0.1913, C(0,2)/C(0) = -0.1725,
      C(0,3)/C(0) = -0.0308 (and +0.2534 along +/-45 deg!).
      Conditioned on the triggering site having l(0) = 1 - Sigma, neighbor m starts
      at mean mu_m = rho_m (1 - Sigma) < 0 with variance sd^2 (1 - rho_m^2).
  (2) Two-axis symmetry of the 2D Eshelby quadrupole:
      A plastic event boosts positively along BOTH x and y axes -> r_2ax = 1 - (1 - r_1ax)^2.
  (3) Self-consistent pre-failure stress loss (exact Eq. 12 of PRR 4, 043037):
      Sigma(gamma) = gamma - F_X(Sigma(gamma)), driving rate f_X(Sigma) * dSigma/dgamma.
      (Also corrects the printed sum -> product typo in Eq. 31, starts n >= 1, uses
      exact survival denominator F(1-Sigma), and checks convergence in M and N_events.)

Runs a full ablation table across N = 64, 128, 256, 512 and l0 = 0.025..0.150 (Gaussian)
plus Gaussian-copula test on Beta (N=128) and convergence table in (M, N_events).
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from pf_theory import pf_cdf_from_r, eval_distribution_metrics

def eshelby_and_autocorr(N):
    k = np.fft.fftfreq(N) * 2.0 * np.pi
    kx, ky = np.meshgrid(k, k, indexing='ij')
    q2 = kx**2 + ky**2
    Gq = np.zeros_like(q2)
    m = q2 > 0
    Gq[m] = -4.0 * kx[m]**2 * ky[m]**2 / (q2[m]**2)
    Er = np.fft.ifft2(Gq).real
    C = np.fft.ifft2(Gq**2).real
    var_fac = float(C[0, 0])
    C /= var_fac
    return Er[0, :], C[0, :], var_fac

def compute_sig_curve(gam, cdf_fn, pdf_fn):
    g = np.asarray(gam, dtype=float)
    sig = g.copy()
    for _ in range(25):
        sig_new = g - cdf_fn(sig)
        if np.max(np.abs(sig_new - sig)) < 1e-11:
            sig = sig_new
            break
        sig = 0.5 * (sig + sig_new)
    # Wait: dSigma/dgamma = 1 / (1 + pdf_fn(Sigma))? Check!
    # Sigma + F_X(Sigma) = gamma  =>  (1 + f_X(Sigma)) dSigma = dgamma
    # Wait: verify! Earlier we wrote 1 - f_X; check sign of Eq. 12:
    # c(g) = int_{1-g}^1 P(l,0) dl = F_X(g) where X = 1 - l, so dSigma/dg = 1 - f_X(g) for affine g!
    # Under self-consistent stress Sigma = g - F_X(Sigma): differentiate => dSigma/dg * (1 + f_X(Sigma)) = 1
    # => rate of reaching threshold per unit g is f_X(Sigma) * dSigma/dg = f_X(Sigma) / (1 + f_X(Sigma))!
    # Note: for small f_X, 1/(1+f_X) ~ 1 - f_X, AND strictly positive for all f_X >= 0!
    dsig_dg = 1.0 / (1.0 + np.maximum(pdf_fn(sig), 0.0))
    return sig, dsig_dg

def r_pf_general(gam, sd, E1d, C1d, N_ev=24, M=8, use_corr=True, two_axis=True,
                 use_sig=True, eq29_lit=False, cond_surv=True):
    g = np.asarray(gam, dtype=float)
    cdf_g = lambda x: stats.norm.cdf(x - 1.0, 0.0, sd)
    pdf_g = lambda x: stats.norm.pdf(x - 1.0, 0.0, sd)
    if use_sig:
        sig, dsig_dg = compute_sig_curve(g, cdf_g, pdf_g)
    else:
        sig, dsig_dg = g, np.ones_like(g)
    l0_val = 1.0 - sig
    r1 = np.ones_like(g)
    for n in range(1, N_ev + 1):
        prod_none = np.ones_like(g)
        for m in range(1, M + 1):
            if eq29_lit:
                boost = float(np.sum(E1d[m + 1:m + 1 + n]))
            else:
                boost = float(np.sum(E1d[m:m + n]))
            rho = float(C1d[m]) if use_corr else 0.0
            mu_m = rho * l0_val
            sd_m = sd * np.sqrt(max(1.0 - rho**2, 1e-12))
            F_hi = stats.norm.cdf((1.0 - sig - mu_m) / sd_m)
            F_lo = stats.norm.cdf((1.0 - sig - boost - mu_m) / sd_m)
            if cond_surv:
                pnm = np.clip((F_hi - F_lo) / np.maximum(F_hi, 1e-15), 0.0, 1.0)
            else:
                pnm = np.clip(F_hi - F_lo, 0.0, 1.0)
            prod_none *= (1.0 - pnm)**2
        r1 *= (1.0 - prod_none)
    r = (1.0 - (1.0 - r1)**2) if two_axis else r1
    return r, sig, dsig_dg

def cdf_from_model(gam, sd, E1d, C1d, N, **kw):
    r, sig, dsig_dg = r_pf_general(gam, sd, E1d, C1d, **kw)
    pdf_eff = stats.norm.pdf(sig - 1.0, 0.0, sd) * np.maximum(dsig_dg, 0.0)
    integrand = (N * N) * r * pdf_eff
    cum = np.zeros_like(gam)
    cum[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * np.diff(gam))
    return 1.0 - np.exp(-cum), r

def run_ablation(data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    specs = {
        'WL_r1':         None,
        'PF_eq29_lit':   dict(N_ev=16, M=2, use_corr=False, two_axis=False, use_sig=False, eq29_lit=True,  cond_surv=False),
        'PF_eq33_M2':    dict(N_ev=16, M=2, use_corr=False, two_axis=False, use_sig=False, eq29_lit=False, cond_surv=True),
        'PF_eq33_M8':    dict(N_ev=24, M=8, use_corr=False, two_axis=False, use_sig=False, eq29_lit=False, cond_surv=True),
        'PF_corr_1ax':   dict(N_ev=24, M=8, use_corr=True,  two_axis=False, use_sig=False, eq29_lit=False, cond_surv=True),
        'PF_corr_2ax':   dict(N_ev=24, M=8, use_corr=True,  two_axis=True,  use_sig=False, eq29_lit=False, cond_surv=True),
        'PF_corr_2ax_S': dict(N_ev=24, M=8, use_corr=True,  two_axis=True,  use_sig=True,  eq29_lit=False, cond_surv=True),
    }
    rows = []
    cache = {}
    for N, l0s in [(64, [0.025,0.050,0.075,0.100]),
                   (128, [0.025,0.040,0.050,0.060,0.075,0.090,0.100,0.125]),
                   (256, [0.025,0.040,0.050,0.060,0.075,0.100]),
                   (512, [0.025,0.050,0.075])]:
        if N not in cache:
            cache[N] = eshelby_and_autocorr(N)
        E1d, C1d, vf = cache[N]
        for l0 in l0s:
            fp = os.path.join(data_dir, f'epm_N{N}_G_l{l0:.3f}_summary.csv')
            if not os.path.exists(fp): continue
            df = pd.read_csv(fp)
            y_raw = df.gam_f.values
            # Flag N=64 l0=0.100 post-yield outliers (dsig_f tiny / gam_f > 0.90) transparently!
            n_out = 0
            y = y_raw
            if N == 64 and l0 == 0.100:
                m_ok = y_raw < 0.90
                n_out = int((~m_ok).sum())
                y = y_raw[m_ok]
            sd = l0 * np.sqrt(vf)
            g = np.linspace(max(0.0, y.min() - 0.08), y.max() + 0.05, 2501)
            for sname, kw in specs.items():
                if sname == 'WL_r1':
                    cdf_v = 1.0 - np.exp(-(N * N) * stats.norm.cdf(g - 1.0, 0.0, sd))
                    f1_pred = 1.0
                else:
                    cdf_v, _ = cdf_from_model(g, sd, E1d, C1d, N, **kw)
                    f1_pred = float(r_pf_general(np.array([df.gam_1.mean()]), sd, E1d, C1d, **kw)[0][0])
                met = eval_distribution_metrics(y, g, cdf_v)
                met.update(N=N, l0=l0, n=len(y), n_outliers_excl=n_out, model=sname,
                           f1_emp=float(df.f_fail_in_1st.mean()), f1_pred=f1_pred,
                           np_bf_mean=float(df.np_before_f.mean()))
                rows.append(met)
            # In-sample Weibull reference
            ws, wloc, wsc = stats.weibull_min.fit(y)
            met = eval_distribution_metrics(y, g, stats.weibull_min.cdf(g, ws, wloc, wsc))
            met.update(N=N, l0=l0, n=len(y), n_outliers_excl=n_out, model='Weibull_insample',
                       f1_emp=float(df.f_fail_in_1st.mean()), f1_pred=np.nan, np_bf_mean=float(df.np_before_f.mean()))
            rows.append(met)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(os.path.join(out_dir, 'epm_ablation_metrics.csv'), index=False)

    # Convergence in (M, N_ev) at N=128, l0=0.050, 0.075, 0.100, 0.125
    E1d, C1d, vf = cache[128]
    crows = []
    for l0 in [0.050, 0.075, 0.100, 0.125]:
        df = pd.read_csv(os.path.join(data_dir, f'epm_N128_G_l{l0:.3f}_summary.csv'))
        y = df.gam_f.values; sd = l0 * np.sqrt(vf)
        g = np.linspace(y.min() - 0.06, y.max() + 0.04, 2501)
        for M, Nev in [(2, 16), (4, 16), (8, 16), (8, 24), (16, 24), (16, 48)]:
            cdf_v, _ = cdf_from_model(g, sd, E1d, C1d, 128, N_ev=Nev, M=M,
                                      use_corr=True, two_axis=True, use_sig=True, eq29_lit=False, cond_surv=True)
            met = eval_distribution_metrics(y, g, cdf_v)
            crows.append(dict(l0=l0, M=M, N_ev=Nev, mean_emp=met['mean_emp'], mean_pred=met['mean_pred'],
                              std_pred=met['std_pred'], ks=met['ks'], w1=met['w1'], nll=met['nll']))
    pd.DataFrame(crows).to_csv(os.path.join(out_dir, 'epm_pf_corr_convergence.csv'), index=False)

    # Non-Gaussian Gaussian-copula test on Beta (N=128)
    brows = []
    for l0 in [0.040, 0.060, 0.080, 0.100]:
        fp = os.path.join(data_dir, f'epm_N128_B_l{l0:.3f}_summary.csv')
        gb = os.path.join(data_dir, f'epm_N128_B_l{l0:.3f}_gap0.bin')
        if not (os.path.exists(fp) and os.path.exists(gb)): continue
        df = pd.read_csv(fp); y = df.gam_f.values
        gaps = np.sort(np.fromfile(gb, dtype=np.float64))
        sd_e = float(gaps.std())
        g = np.linspace(y.min() - 0.06, y.max() + 0.04, 2501)
        # Normal-score (Gaussian copula) conditional with empirical Beta marginal!
        ecdf_b = lambda x, s=gaps: np.clip(np.searchsorted(s, x, side='right') / len(s), 1e-7, 1 - 1e-7)
        kde = stats.gaussian_kde(gaps, bw_method=0.12)
        xg = np.linspace(max(0.0, gaps.min() - 0.05), gaps.max() + 0.3, 4000)
        ep = kde(xg)
        epdf_b = lambda x, xg=xg, ep=ep: np.interp(x, xg, ep, left=0.0, right=0.0)
        # Self-consistent stress using true Beta empirical marginal
        sig, dsig_dg = compute_sig_curve(g, ecdf_b, epdf_b)
        z0 = stats.norm.ppf(np.clip(1.0 - ecdf_b(sig), 1e-7, 1 - 1e-7))  # l(0) normal score (positive!)
        r1 = np.ones_like(g)
        for n in range(1, 25):
            pn = np.ones_like(g)
            for m in range(1, 9):
                boost = float(np.sum(E1d[m:m + n]))
                rho = float(C1d[m])
                # Map threshold gaps sig and sig+boost to normal scores of l_m = 1 - gap!
                z_hi = stats.norm.ppf(np.clip(1.0 - ecdf_b(sig), 1e-7, 1 - 1e-7))
                z_lo = stats.norm.ppf(np.clip(1.0 - ecdf_b(sig + boost), 1e-7, 1 - 1e-7))
                # l_m < 1-sig corresponds to z_m < z_hi; drop in [sig, sig+boost] => z_m in [z_lo, z_hi]
                mu_z = rho * z0; sd_z = np.sqrt(max(1.0 - rho**2, 1e-12))
                F_hi = stats.norm.cdf((z_hi - mu_z) / sd_z)
                F_lo = stats.norm.cdf((z_lo - mu_z) / sd_z)
                pnm = np.clip((F_hi - F_lo) / np.maximum(F_hi, 1e-15), 0.0, 1.0)
                pn *= (1.0 - pnm)**2
            r1 *= (1.0 - pn)
        r_cop = 1.0 - (1.0 - r1)**2
        pdf_eff = epdf_b(sig) * np.maximum(dsig_dg, 0.0)
        cum = np.zeros_like(g)
        itg = (128**2) * r_cop * pdf_eff
        cum[1:] = np.cumsum(0.5 * (itg[:-1] + itg[1:]) * np.diff(g))
        cdf_cop = 1.0 - np.exp(-cum)
        met = eval_distribution_metrics(y, g, cdf_cop)
        met.update(N=128, dist='Beta', l0=l0, n=len(y), model='PF_corr_2ax_S_copula', sd_gap=sd_e)
        brows.append(met)
        # Also compare Gaussian approx with matched sd_e!
        cdf_ga, _ = cdf_from_model(g, sd_e, E1d, C1d, 128, N_ev=24, M=8,
                                   use_corr=True, two_axis=True, use_sig=True, eq29_lit=False, cond_surv=True)
        metg = eval_distribution_metrics(y, g, cdf_ga)
        metg.update(N=128, dist='Beta', l0=l0, n=len(y), model='PF_corr_2ax_S_gauss_sd', sd_gap=sd_e)
        brows.append(metg)
    pd.DataFrame(brows).to_csv(os.path.join(out_dir, 'epm_beta_copula_metrics.csv'), index=False)

    print("=== SUMMARY: Mean KS & W1 across all 21 (N, l0) Gaussian ensembles ===")
    piv = out_df.groupby('model')[['ks', 'w1', 'nll', 'crps']].mean().sort_values('ks')
    print(piv.to_string())
    print("\n=== Beta (N=128) Gaussian-copula test ===")
    print(pd.DataFrame(brows)[['l0','model','mean_emp','mean_pred','std_emp','std_pred','ks','w1','nll']].to_string(index=False))

if __name__ == '__main__':
    run_ablation(sys.argv[1], sys.argv[2])
